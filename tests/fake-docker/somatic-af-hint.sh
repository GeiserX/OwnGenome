#!/usr/bin/env bash
# Step 29's closing hint must not tell the user that clonal hematopoiesis
# sits under 10% AF and filter to that range: at 30x a call there rests on
# one to three reads and is mostly noise, and the clones 30x can see sit
# above it (docs/29-mutect2-somatic.md). The hint shows every PASS call with
# its AF and depth and points to step 49.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"
use_output_hook

run_expect 0 somatic-hint "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_lacks somatic-hint 'typically have low AF'
output_lacks somatic-hint "awk '\\\$5 < 0\\.1'"
output_has somatic-hint 'at 30x a call under about 10% AF rests on one to three reads'
output_has somatic-hint 'Step 49 \(CHIP\)'
output_has somatic-hint "\\[%AF\\]\\\\t\\[%DP\\]"
echo "Step 29's hint shows each PASS call's AF and depth and points to step 49."
