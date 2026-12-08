#!/usr/bin/env bash
# owngenome-lookup.sh and an annotated VCF older than the callset: the
# launcher warns and asks og to mark the genotypes it reads from it. A current
# annotation gets neither.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
ann="${GENOME_DIR}/sample1/vep/sample1_vep.vcf.gz"
mkdir -p "${ann%/*}"
printf 'placeholder\n' > "$ann"

touch -t 202001010000 "$ann"
: > "$FAKE_DOCKER_LOG"
run_expect 0 lookup-stale "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
output_has lookup-stale 'WARNING: the annotation is older than vcf/sample1[.]vcf[.]gz'
docker_log_has ' lookup query .*--annotated-older-than vcf/sample1[.]vcf[.]gz ' \
  'lookup did not pass the stale annotation to og'

touch "$ann"
: > "$FAKE_DOCKER_LOG"
run_expect 0 lookup-current "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
if grep -q 'older than' "${CASE_WORK}/lookup-current.out"; then fail 'a current annotation was called older'; fi
if grep -q 'annotated-older-than' "$FAKE_DOCKER_LOG"; then fail 'a current annotation was passed as older'; fi
