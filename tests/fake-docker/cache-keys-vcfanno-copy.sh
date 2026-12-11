#!/usr/bin/env bash
# Step 30 with no annotation tracks copies the VEP output as it is, and seals
# the copy with the run it declared before copying. A second run reuses it;
# a VEP output replaced at the same path, size and time copies again.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
VEP="${GENOME_DIR}/sample1/vep/sample1_vep.vcf.gz"
OUT="${GENOME_DIR}/sample1/vep/sample1_annotated.vcf.gz"
mkdir -p "$(dirname "$VEP")"
printf 'vep A\n' > "$VEP"
printf 'index\n' > "${VEP}.tbi"
touch -d '2020-01-01 00:00:00' "$VEP" 2>/dev/null || touch -t 202001010000 "$VEP"

run_expect 0 copy-first "${SCRIPTS}/30-vcfanno.sh" sample1
output_has copy-first 'Copying VEP output as-is'
[ -s "${OUT}.ogkey" ] || fail "step 30 left no receipt beside ${OUT}"
run_expect 0 copy-same "${SCRIPTS}/30-vcfanno.sh" sample1
output_has copy-same 'Output already exists'

# Another VEP output, same path, size and modification time.
touch -r "$VEP" "${CASE_WORK}/vep-time"
printf 'vep B\n' > "$VEP"
touch -r "${CASE_WORK}/vep-time" "$VEP"
run_expect 0 copy-replaced "${SCRIPTS}/30-vcfanno.sh" sample1
output_has copy-replaced 'Copying VEP output as-is'
cmp -s "$VEP" "$OUT" || fail "step 30 kept the copy of the VEP output that was replaced"
