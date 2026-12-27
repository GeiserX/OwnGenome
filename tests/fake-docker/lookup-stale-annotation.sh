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

# Step 13 reran after step 30 (callset < step 30 < step 13): step 30's file is
# stale and step 13's newer one is read, so the genotypes are current.
raw="${GENOME_DIR}/sample1/vcf/sample1.vcf.gz"
enriched="${GENOME_DIR}/sample1/vep/sample1_annotated.vcf.gz"
printf 'placeholder\n' > "$enriched"
touch -t 202001010000 "$raw"
touch -t 202101010000 "$enriched"
touch -t 202201010000 "$ann"
: > "$FAKE_DOCKER_LOG"
run_expect 0 lookup-step13-newer "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
output_has lookup-step13-newer 'Annotation: .*/sample1_vep[.]vcf[.]gz'
output_has lookup-step13-newer 'NOTE: vep/sample1_annotated[.]vcf[.]gz [(]step 30[)] is older than vep/sample1_vep[.]vcf[.]gz'
docker_log_has ' lookup query .*--annotated /genome/sample1/vep/sample1_vep[.]vcf[.]gz' \
  'lookup read the stale step 30 annotation'
if grep -q 'annotated-older-than' "$FAKE_DOCKER_LOG"; then fail 'a current step 13 annotation was passed as older'; fi

# Step 30 newer than step 13: step 30's file is read, with no note.
touch -t 202301010000 "$enriched"
: > "$FAKE_DOCKER_LOG"
run_expect 0 lookup-step30-newer "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
output_has lookup-step30-newer 'Annotation: .*/sample1_annotated[.]vcf[.]gz'
if grep -q 'is older than vep/' "${CASE_WORK}/lookup-step30-newer.out"; then fail 'a current step 30 annotation was called older'; fi

# --why asks og for the reasons, with the same files.
: > "$FAKE_DOCKER_LOG"
run_expect 0 lookup-why "${SCRIPTS}/owngenome-lookup.sh" --why sample1 chr1:100
docker_log_has ' lookup why .*--annotated /genome/sample1/vep/sample1_annotated[.]vcf[.]gz.* -- chr1:100' \
  'lookup --why did not ask og for the reasons'
