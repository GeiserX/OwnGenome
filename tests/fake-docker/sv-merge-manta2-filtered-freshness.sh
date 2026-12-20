#!/usr/bin/env bash
# Step 22 lets Manta vote with step 15's depth-filtered calls unless Manta's
# own calls are newer. Step 15 reads manta2/ when a second Manta run left
# manta/ without diploidSV.vcf.gz, so the freshness check compares against
# that same file. Here manta2/'s calls are newer than the filtered ones:
# Manta votes with manta2/'s calls and the step says the filtered calls are
# stale. Red before the fix: the check compared against the missing manta/
# file, so the stale filtered calls voted.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
S="${GENOME_DIR}/sample1"
mkdir -p "${S}/manta2/results/variants" "${S}/duphold" "${S}/delly"
: > "${S}/duphold/sample1_sv_filtered.vcf.gz"
: > "${S}/duphold/sample1_sv_filtered.vcf.gz.tbi"
: > "${S}/delly/sample1_sv.vcf.gz"
touch -t 202601010000 "${S}/duphold/sample1_sv_filtered.vcf.gz" "${S}/duphold/sample1_sv_filtered.vcf.gz.tbi"
: > "${S}/manta2/results/variants/diploidSV.vcf.gz"
touch -t 202601020000 "${S}/manta2/results/variants/diploidSV.vcf.gz"

use_output_hook
run_rc survivor-manta2 "${SCRIPTS}/22-survivor-merge.sh" sample1
output_has survivor-manta2 'NOTE: duphold/sample1_sv_filtered.vcf.gz is unfinished or older than Manta'
output_has survivor-manta2 '\[OK\] manta: .*\(manta2/results/variants/diploidSV\.vcf\.gz\)'
docker_log_has 'survivor-prep --caller manta .*manta2/results/variants/diploidSV\.vcf\.gz' \
  "Manta did not vote with manta2/'s calls"
echo "[OK] Manta votes with manta2/'s newer calls, not the stale filtered ones"
