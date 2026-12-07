#!/usr/bin/env bash
# Step 51 (MoChA) needs the panel's list of common germline CNVs (cnps.bed,
# MoChA's --cnp) in both of its modes. With MOCHA_PHASED_VCF (an already
# phased VCF, no Beagle run) and no cnps.bed in MOCHA_DATA, the step stops
# before any container runs, as the Beagle mode does: without the list a
# short common inherited CNV can pass as a mosaic call. With only cnps.bed in
# the folder, the phased mode gets past the check and gives it to MoChA.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
printf 'placeholder\n' > "${G}/sample1/vcf/phased.vcf.gz"
printf 'placeholder\n' > "${G}/sample1/vcf/phased.vcf.gz.tbi"

# --- no cnps.bed: refused before any container ---------------------------------
mkdir -p "${G}/reference/no-cnps"
: > "$FAKE_DOCKER_LOG"
run_expect 1 mocha-no-cnp env MOCHA_DATA=reference/no-cnps MOCHA_PHASED_VCF=sample1/vcf/phased.vcf.gz \
  "${SCRIPTS}/51-mocha.sh" sample1
output_has mocha-no-cnp 'cnps\.bed'
output_lacks mocha-no-cnp 'MoChA runs with no --cnp list'
if grep -q 'run image=' "$FAKE_DOCKER_LOG"; then
  fail "51-mocha.sh ran a container without cnps.bed: $(cat "$FAKE_DOCKER_LOG")"
fi

# --- cnps.bed alone is enough for an already phased VCF ------------------------
mkdir -p "${G}/reference/cnps-only"
printf 'chr20\t0\t1000\n' > "${G}/reference/cnps-only/cnps.bed"
: > "$FAKE_DOCKER_LOG"
run_rc mocha-cnp-only env MOCHA_DATA=reference/cnps-only MOCHA_PHASED_VCF=sample1/vcf/phased.vcf.gz \
  "${SCRIPTS}/51-mocha.sh" sample1
output_has mocha-cnp-only 'Common germline CNVs \(--cnp\): .*cnps\.bed'
grep -q 'run image=' "$FAKE_DOCKER_LOG" || fail "51-mocha.sh did not reach MoChA with cnps.bed"
