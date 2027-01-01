#!/usr/bin/env bash
# A matching old run is kept with its record. A new image or changed
# reference invalidates the adopted receipt even if the old record remains.
# Use the current caller fixtures without the general skip loop.
# shellcheck disable=SC2034  # read by the sourced script
SPECS=()
# shellcheck source=cache-keys-step-skips.sh
. "${REPO_ROOT:?}/tests/fake-docker/cache-keys-step-skips.sh"

# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
ROOT="${CASE_WORK}/root"
mkdir -p "$ROOT"
for e in "$REPO_ROOT"/* "$REPO_ROOT"/.[!.]*; do
  [ -e "$e" ] && [ "${e##*/}" != versions.env ] && ln -s "$e" "${ROOT}/${e##*/}"
done
cp "${REPO_ROOT}/versions.env" "${ROOT}/versions.env"
STEP="${ROOT}/scripts/03c-strelka2-germline.sh"
# new_bcftools TAG: another bcftools image in the copy's versions.env.
new_bcftools() {
  sed -i.bak "s|^BCFTOOLS_IMAGE=.*|BCFTOOLS_IMAGE=\"staphb/bcftools:$1\"|" "${ROOT}/versions.env"
}
eval "$(awk '/^(_digest|input_stamp)\(\)/,/^}/' "${SCRIPTS}/lib/common.sh")"
# genome NAME: a new GENOME_DIR, so no earlier case's upgrade snapshot applies.
genome() {
  export GENOME_DIR="${CASE_WORK}/$1"
  seed_reference "$GENOME_DIR"
  seed_sample "$GENOME_DIR" sample1
  SD="${GENOME_DIR}/sample1/vcf_strelka2"
  BAM="${GENOME_DIR}/sample1/aligned/sample1_sorted.bam"
  REF="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
  truncate -s 3000000 "$REF"
  VCF="${SD}/results/variants/variants.vcf.gz"
}
# old_run: a finished run from before receipts, with the record 03c wrote then.
old_run() {
  rm -rf "$SD"
  mkdir -p "${SD}/results/variants"
  printf 'configured workflow\n' > "${SD}/runWorkflow.py"
  [ -s "${SD}/runWorkflow.py" ] || fail "Missing or empty legacy workflow"
  run_expect 0 seed-run "$STEP" sample1
  rm -f "$VCF.ogkey" "${VCF}.tbi.ogkey"
  rm -rf "${GENOME_DIR}/.owngenome-upgrade" "${GENOME_DIR}/sample1/.owngenome-upgrade"
  old_record
}
old_record() {
  printf 'bam=%s reference=%s image=%s\n%s\n%s\n' "$BAM" "$REF" "$STRELKA_IMAGE" "$(input_stamp "$BAM")" "$(input_stamp "$REF" "$REF.fai")" > "${SD}/sample1.run"
}
# new_reference: replace the reference under the same path, size and time.
new_reference() {
  touch -r "$REF" "${CASE_WORK}/time"
  printf '%s' "$1" | dd of="$REF" bs=1 seek=1000 conv=notrunc 2>/dev/null
  touch -r "${CASE_WORK}/time" "$REF"
}
called_again() {
  output_lacks "$1" 'already done'
  output_lacks "$1" 'Found an unfinished Strelka2 run'
  docker_log_has 'configureStrelkaGermlineWorkflow\.py --bam ' "$2: step 03c did not configure again"
  if ! ran "/runWorkflow.py " || ! gzip -t "$VCF"; then fail "$2: no fresh workflow output"; fi
}

# --- the first run after the upgrade, then a new image ------------------------------------
genome genome-image
old_run
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-upgrade "$STEP" sample1
output_has strelka-upgrade 'Strelka2 already done for '
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then fail "the first run after the upgrade ran a container over a run its record vouched for"; fi
if "$OG" cache memo "$BAM"; then [ -s "${VCF}.ogkey" ] || fail "step 03c did not write the receipt of the VCF it adopted"; fi
[ -s "${SD}/sample1.run" ] || fail "step 03c lost the run record"
output_has strelka-upgrade 'NOTE: kept, inputs unknown'
run_expect 0 strelka-upgrade-hit "$STEP" sample1
output_has strelka-upgrade-hit 'Strelka2 already done for '
output_has strelka-upgrade-hit 'NOTE: kept, inputs unknown'
output_lacks strelka-upgrade-hit 'Verified: made from these inputs'
new_bcftools 9.99
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-new-image "$STEP" sample1
called_again strelka-new-image "a bcftools image changed after the adoption"
run_expect 0 strelka-verified "$STEP" sample1
output_has strelka-verified 'Strelka2 already done for '
output_has strelka-verified "$VERIFIED|$NOT_READ"
output_lacks strelka-verified 'NOTE: kept, inputs unknown'

# --- the first run after the upgrade, then a new reference ----------------------------------
genome genome-ref
old_run
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-upgrade-ref "$STEP" sample1
output_has strelka-upgrade-ref 'Strelka2 already done for '
new_reference X
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-new-reference "$STEP" sample1
called_again strelka-new-reference "a reference replaced after the adoption"

# --- a record that outlived its adoption -----------------------------------------------------
genome genome2
old_run
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-upgrade-2 "$STEP" sample1
output_has strelka-upgrade-2 'Strelka2 already done for '
old_record
new_bcftools 9.98
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-stale-record "$STEP" sample1
called_again strelka-stale-record "a record left beside an adopted run"
