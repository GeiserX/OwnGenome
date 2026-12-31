#!/usr/bin/env bash
# Exercise the real launcher through main.nf with the Docker calls outside
# Nextflow faked. Only replace the execution profile and add tracing. After
# each run the three readers of process_status.tsv must agree that steps 21
# and 32 are done: run-all.sh's record, pipeline_results_whole and og run state.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export REPO_ROOT="$root" CASE_WORK="$d" FAKE_DOCKER_LOG="$d/docker.log"
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "$root/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "$root/versions.env"
use_output_hook
og=${OG:-$root/bin/og}
export OG_REAL="$og"
cat >"$d/hook-publish" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ge 4 ] && [ "$2 $3 $4" = '/pgp-bin/og report publish' ]; then
  # shellcheck source=/dev/null
  . "${CASE_WORK:?}/host-path.sh"
  shift 2
  args=()
  for a in "$@"; do
    if [[ $a == /* ]] && h=$(host_path "$a"); then args+=("$h"); else args+=("$a"); fi
  done
  exec "${OG_REAL:?}" "${args[@]}"
fi
exec "${CASE_WORK:?}/hook-outputs" "$@"
HOOK
chmod +x "$d/hook-publish"
export FAKE_DOCKER_RUN_HOOK="$d/hook-publish"
mkdir "$d/bin"
ln -s "$root/scripts/ci/fake-docker/docker" "$d/bin/docker"
ln -s "$og" "$d/bin/og"
NEXTFLOW=$(command -v nextflow)
export NEXTFLOW PATH="$d/bin:$PATH" SKIP_VALIDATION=true
cat >"$d/bin/nextflow" <<'SH'
#!/usr/bin/env bash
set -eu
[[ $1 == run && " $* " == *' -profile docker '* ]]
main=$2
shift 2
args=()
last=''
for arg; do
    if [[ $last == -profile ]]; then arg=test; fi
    args+=("$arg")
    last=$arg
done
rm -f route.tsv
exec "$NEXTFLOW" run "$main" -stub -with-trace route.tsv "${args[@]}"
SH
chmod +x "$d/bin/nextflow"
if command -v sha256sum >/dev/null; then hash=$(sha256sum "$root/scripts/cyrius-constraints.txt")
else hash=$(shasum -a 256 "$root/scripts/cyrius-constraints.txt"); fi

# launch INPUT CASE TOOLS FILTER: one run in its folder $d/INPUT-CASE, and
# what it must leave. FILTER is step 21's, or - when Cyrius is not asked for.
launch() {
    local input=$1 kind=$2 tools=$3 filter=$4 dir trace steps='' step got
    export GENOME_DIR="$d/$input-$kind"
    dir="$GENOME_DIR/X" trace="$GENOME_DIR/X/nextflow/route.tsv"
    if [[ ! -d $GENOME_DIR ]]; then
        seed_reference "$GENOME_DIR"
        mkdir -p "$GENOME_DIR/reference/pypgx-bundle"
        if [[ $input == FASTQ ]]; then
            mkdir -p "$dir/fastq"
            touch "$dir/fastq/X_R1.fastq.gz" "$dir/fastq/X_R2.fastq.gz"
        else
            seed_sample "$GENOME_DIR" X
            printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr22\tLN:50818468\n@RG\tID:1\tPL:%s\n' "$input" |
                samtools view -b -o "$dir/aligned/X_sorted.bam"
            samtools index "$dir/aligned/X_sorted.bam"
        fi
        if [[ $kind == installed ]]; then
            mkdir -p "$GENOME_DIR/tools/cyrius-$CYRIUS_VERSION"
            printf 'python=%s lock=%s\n' "$PYTHON_IMAGE" "${hash%% *}" >"$GENOME_DIR/tools/cyrius-$CYRIUS_VERSION/INSTALLED"
        fi
    fi
    TOOLS=$tools bash "$root/scripts/run-all.sh" X female >"$d/launcher.log" 2>&1 || {
        echo "FAIL $input $kind launcher" >&2
        tail -n 30 "$d/launcher.log" >&2
        exit 1
    }
    grep -q ':CYP2D6_DEPTH (X)' "$trace"
    if [[ $filter != - ]]; then
        steps+=' 21'
        grep -q ':CYRIUS (X)' "$trace"
        [[ $(awk -F'\t' 'NR == 2 {print $3}' "$dir/cyrius/X_cyp2d6.tsv") == "$filter" ]]
    fi
    if [[ ",$tools," == *,pypgx,* ]]; then steps+=' 32'; fi
    rm -rf "$d/state"
    mkdir -p "$d/state/nextflow"
    cp "$dir/nextflow/process_status.tsv" "$d/state/nextflow/"
    "$og" run state --sample X --sample-dir "$d/state" --steps "$root/assets/steps.tsv" --out "$d/state.json" >/dev/null
    for step in $steps; do
        got=$(awk -F'\t' -v s="$step" '$1 == "step" && $2 == s {print $3}' "$dir/logs/run_status.tsv")
        [[ $got == ok ]] || { echo "FAIL $input $kind: run-all.sh says '$got' for step $step" >&2; exit 1; }
        got=$(jq -r --arg s "$step" '.steps[] | select(.step == $s) | .state' "$d/state.json")
        [[ $got == "done" ]] || { echo "FAIL $input $kind: og run state says '$got' for step $step" >&2; exit 1; }
    done
    # shellcheck disable=SC2016  # the inner bash expands them
    bash -c '. "$1/scripts/lib/common.sh"; pipeline_results_whole "$2"' _ "$root" "$dir/nextflow" ||
        { echo "FAIL $input $kind: pipeline_results_whole says that a part is missing" >&2; exit 1; }
}

launch ILLUMINA missing cyrius not_installed
grep -q 'not_installed.*setup.sh --cyrius' "$d/launcher.log"
echo 'PASS short reads without Cyrius'
launch FASTQ missing cyrius not_installed
grep -q ':ALIGN_MINIMAP2' "$GENOME_DIR/X/nextflow/route.tsv"
echo 'PASS FASTQ without Cyrius'
launch ILLUMINA installed pypgx,cyrius PASS
echo 'PASS short reads with Cyrius'
launch PACBIO missing cyrius not_run_long_reads
grep -q 'unsupported_platform' "$GENOME_DIR/X/cyrius/X_cyp2d6_depth_check.tsv"
echo 'PASS long reads with cyrius'
launch PACBIO pypgx pypgx -
echo 'PASS long reads with pypgx'
launch PACBIO both pypgx,cyrius not_run_long_reads
echo 'PASS long reads with both'
launch PACBIO both pypgx,cyrius not_run_long_reads
grep -q CACHED <<< "$(grep ':CYRIUS (X)' "$GENOME_DIR/X/nextflow/route.tsv")"
echo 'PASS the same run again, from the cache'
