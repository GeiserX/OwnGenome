#!/usr/bin/env bash
# A real launcher, schema and stub task, with report rendering isolated.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
checkout="$work/checkout"
mkdir -p "$checkout/scripts" "$checkout/bin"
for path in assets conf lib modules workflows; do
    if [ -e "$REPO/$path" ]; then ln -s "$REPO/$path" "$checkout/$path"; fi
done
cp "$REPO"/main.nf "$REPO"/nextflow.config "$REPO"/nextflow_schema.json "$REPO"/versions.env "$checkout/"
cp "$REPO"/scripts/run-all.sh "$REPO"/scripts/cyrius-constraints.txt "$checkout/scripts/"
cp -R "$REPO/scripts/lib" "$checkout/scripts/"
printf 'echo "report called"\n' > "$checkout/scripts/24-html-report.sh"
touch "$checkout/bin/write_manifest.sh" "$checkout/scripts/generate-report.sh" "$checkout/scripts/ownhealth-facts.sh"
export GENOME_DIR="$work/genome" INPUT=vcf SKIP_VALIDATION=true TOOLS=roh
export EH_CATALOG="$work/no-catalog" NXF_ANSI_LOG=false
sample=stub_sample
mkdir -p "$GENOME_DIR/$sample/vcf" "$GENOME_DIR/reference"
cp "$REPO/assets/stub/sample.vcf.gz" "$GENOME_DIR/$sample/vcf/$sample.vcf.gz"
cp "$REPO/assets/stub/sample.vcf.gz.tbi" "$GENOME_DIR/$sample/vcf/$sample.vcf.gz.tbi"
export REF_FASTA="$GENOME_DIR/reference/reference.fasta"
cp "$REPO"/assets/stub/reference.{fasta,fasta.fai,dict} "$GENOME_DIR/reference/"
printf "includeConfig '%s/conf/test.config'\ndocker.enabled = false\nprocess.resourceLimits = [cpus: 1, memory: '512 MB', time: '1 h']\n" "$checkout" > "$work/local.config"
rc=0
"$checkout/scripts/run-all.sh" "$sample" female -stub -c "$work/local.config" --publish_dir_mode copy > "$work/launch.log" 2>&1 || rc=$?
tail -60 "$work/launch.log"
if [ "$rc" -ne 0 ]; then
    if [ -f "$GENOME_DIR/$sample/nextflow/.nextflow.log" ]; then
        grep -E "ERROR|Caused by:|Exception:" "$GENOME_DIR/$sample/nextflow/.nextflow.log" | tail -6 || true
    fi
    echo "Real launcher regression: expected a successful stub workflow (exit $rc)." >&2
    exit 1
fi
status="$GENOME_DIR/$sample/nextflow/process_status.tsv"
awk -F'\t' '$1 ~ /(^|:)ROH$/ && $2 == 1 { ran = 1 } END {exit !ran}' "$status"
grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
echo 'Real launcher, schema, and ROH stub control passed.'
