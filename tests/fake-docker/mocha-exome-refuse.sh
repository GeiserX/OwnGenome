#!/usr/bin/env bash
# Step 51 (MoChA) reads a whole genome only. Its WGS model does not allow for
# the reference-allele bias of exome capture (MoChA's README), and the
# Nextflow WES workflow already leaves it out. The bash step stops, before
# any container, when the run is an exome: MODEL_TYPE=WES, a CAPTURE_BED, or
# the sample's run_manifest.tsv recording `run model_type WES`.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
MD="${G}/reference/mocha-${MOCHA_PANEL_VERSION}"
mkdir -p "${MD}/panel" "${MD}/maps"
printf 'ok\n' > "${MD}/DONE"
printf 'chr20\t0\t1000\n' > "${MD}/cnps.bed"
printf 'placeholder\n' > "${G}/capture.bed"

refused() {
  local name=$1; shift
  : > "$FAKE_DOCKER_LOG"
  run_expect 2 "$name" env "$@" "${SCRIPTS}/51-mocha.sh" sample1
  output_has "$name" 'whole genome only'
  if grep -q 'run image=' "$FAKE_DOCKER_LOG"; then
    fail "${name}: 51-mocha.sh ran a container on an exome: $(cat "$FAKE_DOCKER_LOG")"
  fi
}
refused mocha-wes-model MODEL_TYPE=WES
refused mocha-wes-capture CAPTURE_BED="${G}/capture.bed"
printf 'run\tmodel_type\tWES\n' > "${G}/sample1/run_manifest.tsv"
refused mocha-wes-manifest MODEL_TYPE=
rm -f "${G}/sample1/run_manifest.tsv"

# Control: a whole genome gets past the check and reaches MoChA's first step.
: > "$FAKE_DOCKER_LOG"
run_rc mocha-wgs env MODEL_TYPE=WGS "${SCRIPTS}/51-mocha.sh" sample1
output_lacks mocha-wgs 'whole genome only'
grep -q 'run image=' "$FAKE_DOCKER_LOG" || fail "51-mocha.sh did not reach MoChA on a whole genome"
