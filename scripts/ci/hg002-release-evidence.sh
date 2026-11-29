#!/usr/bin/env bash
# Produce or verify an HG002 release evidence bundle.
set -euo pipefail
cd "$(dirname "$0")/../.."

die() { echo "ERROR: $*" >&2; exit 1; }
files=(
    q100.extended.csv q100.extended.csv.provenance.json
    v421.extended.csv v421.extended.csv.provenance.json
    refine.variant_summary.json refine.variant_summary.json.provenance.json
    manta-chr20-coverage.tsv
)

gate() {
    local dir=$1
    bin/og dev evidence accuracy "$dir/q100.extended.csv" "$dir/v421.extended.csv" \
        "$dir/refine.variant_summary.json" assets/hg002-accuracy-gate.tsv versions.env
}

case ${1:-} in
    run)
        [[ $# == 3 && "$2" == /* && "$3" == /* ]] || die "run needs two absolute paths, DATA_DIR and EVIDENCE_DIR"
        data=$2 evidence=$3
        [[ ! -e "$data" && ! -e "$evidence" ]] || die "use fresh directories for release benchmark data and evidence"
        [[ -z "$(git status --porcelain)" ]] || die "run the release benchmark in a clean checkout"
        revision=$(git rev-parse HEAD)
        # shellcheck source=../../versions.env
        source versions.env
        scripts/ci/hg002-accuracy.sh reads "$data"
        scripts/ci/hg002-accuracy.sh reference "$data"
        rust/og.sh build
        GENOME_DIR="$data" INPUT=fastq TOOLS=manta SKIP_VALIDATION=true THREADS=16 \
            scripts/run-all.sh HG002 male --max_memory 30.GB --publish_dir_mode link
        scripts/ci/hg002-accuracy.sh score "$data" "$evidence"
        cp "$evidence"/q100-sv/refine.variant_summary.json{,.provenance.json} "$evidence/"
        docker run --rm --user "$(id -u):$(id -g)" \
            -v "$data/HG002/aligned:/aligned:ro" "$SAMTOOLS_IMAGE" \
            samtools coverage -r chr20 /aligned/HG002_sorted.bam > "$evidence/manta-chr20-coverage.tsv"
        gate "$evidence" > "$evidence/result.md"
        [[ "$(git rev-parse HEAD)" == "$revision" ]] && git diff --quiet HEAD \
            || die "pipeline checkout changed during the benchmark"
        args=()
        for file in "${files[@]}"; do args+=(--rawfile "$file" "$evidence/$file"); done
        # The expected summary CSVs fit in a workflow_dispatch input when compressed.
        jq -nc --arg source_revision "$revision" "${args[@]}" \
            '{source_revision: $source_revision, files: ($ARGS.named | del(.source_revision))}' \
            | gzip -n -c | base64 | tr -d '\n' > "$evidence/payload.txt"
        [[ "$(wc -c < "$evidence/payload.txt")" -lt 65000 ]] || die "encoded HG002 evidence exceeds the dispatch input limit"
        ;;
    verify)
        [[ $# == 4 && "$2" =~ ^[0-9a-f]{40}$ ]] || die "verify needs a commit SHA, PAYLOAD and a fresh output directory"
        revision=$2 payload=$3 evidence=$4
        [[ ! -e "$evidence" ]] || die "use a fresh output directory"
        [[ -s "$payload" && "$(wc -c < "$payload")" -lt 65000 ]] || die "invalid HG002 evidence payload size"
        mkdir "$evidence"
        bundle="$evidence/bundle.json"
        base64 -d < "$payload" | gzip -dc | head -c 524289 > "$bundle"
        [[ "$(wc -c < "$bundle")" -le 524288 ]] || die "decoded HG002 evidence exceeds the size limit"
        jq -e -s --arg sha "$revision" 'length == 1 and .[0].source_revision == $sha' "$bundle" >/dev/null \
            || die "HG002 evidence source revision does not match $revision"
        for file in "${files[@]}"; do
            jq -ej --arg name "$file" '.files[$name] | select(type == "string" and length > 0)' \
                "$bundle" > "$evidence/$file" || die "HG002 evidence is missing $file"
        done
        rm "$bundle"
        printf '%s\n' "$revision" > "$evidence/source-revision.txt"
        gate "$evidence" | tee "$evidence/result.md"
        printf '\n%s\n' "The mei-1 E2E case checks step 50 (MEGAnE) on chr20. Whole-genome MEGAnE execution awaits a completed all-in run." \
            | tee -a "$evidence/result.md"
        ;;
    *) die "usage: $0 {run DATA_DIR EVIDENCE_DIR | verify SHA PAYLOAD OUT_DIR}" ;;
esac
