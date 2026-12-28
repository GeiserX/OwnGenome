#!/usr/bin/env bash
# Step 29 (somatic Mutect2) on HG002's reads over CYP2D6 (chr22:42120000-42140000,
# inside the fixture's slice), with GATK itself: tests/fake-docker/ covers the
# command lines, not what GATK writes. Then:
#   - every output the step publishes is there: the calls with their index, the
#     filtering statistics, and the receipt beside them;
#   - the calls are Mutect2's, over that region alone. HG002 has inherited variants
#     in CYP2D6, and without a matched normal the step reports them;
#   - a second run finds the result finished and starts no container.
# Nothing here says that a call is somatic. The step's folder is removed at the
# end: the other cases do not expect it.
. "$(dirname "$0")/lib.sh"

DIR="${SAMPLE}/somatic"
OUT="${DIR}/${SAMPLE}_somatic_filtered.vcf.gz"
export INTERVALS=chr22:42120000-42140000

run_step 29-mutect2-somatic.sh "$SAMPLE"
check_step_exit 29-mutect2-somatic.sh
check "the filtered calls are a readable VCF" vcf_ok "$OUT"
for f in "${OUT}.tbi" "${OUT}.filteringStats.tsv" "${OUT}.ogkey"; do
  check "${f##*/} is there" nonempty "$f"
done
for role in vcf vcf_index filter_stats; do
  check "the receipt records ${role}" grep -q "\"${role}\": {" "${GENOME_DIR}/${OUT}.ogkey"
done
HEADER=$(bcf view -h "$OUT" 2> /dev/null)
check "the calls are Mutect2's over ${INTERVALS}" has "^##GATKCommandLine=<ID=Mutect2,.*--intervals ${INTERVALS}" "$HEADER"
check "FilterMutectCalls filtered them" has '^##GATKCommandLine=<ID=FilterMutectCalls,' "$HEADER"
check_ge "calls in the region" "$(vcf_count "$OUT")" 1
check_eq "calls outside the region" "$(vcf_count -t ^chr22:42120000-42140000 "$OUT")" 0
check "the index answers a region query" bcf view -H -r chr22:42120000-42140000 -o /dev/null "$OUT"
check_eq "staging folders left behind" "$(find "${GENOME_DIR}/${DIR}" -name '.owngenome-stage-*' | wc -l | tr -d ' ')" 0

# --- the second run: finished, and no container ----------------------------------------
# The engine is Docker behind a script that notes each container it starts. Its
# name is docker, since the steps read the engine's name.
SUMS=$(cd "${GENOME_DIR}/${DIR}" && sha256sum "${OUT##*/}"* | sort)
STARTED="${CASE_TMP}/started.txt"
mkdir -p "${CASE_TMP}/engine"
cat > "${CASE_TMP}/engine/docker" <<ENGINE
#!/bin/sh
case "\$1" in run | create | start) echo "\$*" >> "${STARTED}" ;; esac
exec "$(command -v docker)" "\$@"
ENGINE
chmod +x "${CASE_TMP}/engine/docker"
export CONTAINER_ENGINE="${CASE_TMP}/engine/docker"
: > "$STARTED"
"$CONTAINER_ENGINE" run --rm "$BCFTOOLS_IMAGE" true
check_eq "the engine script notes a container" "$(wc -l < "$STARTED" | tr -d ' ')" 1
: > "$STARTED"
run_step 29-mutect2-somatic.sh "$SAMPLE"
check_step_exit 29-mutect2-somatic.sh
check "the second run finds the result finished" grep -q '^Output already exists: ' "$STEP_LOG"
check_eq "containers the second run started" "$(wc -l < "$STARTED" | tr -d ' ')" 0
check_eq "the second run left the files as they were" "$(cd "${GENOME_DIR}/${DIR}" && sha256sum "${OUT##*/}"* | sort)" "$SUMS"

rm -rf "${GENOME_DIR:?}/${DIR}"
finish
