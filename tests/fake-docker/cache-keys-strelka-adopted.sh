#!/usr/bin/env bash
# Strelka2 (03c) adopts a finished run from before receipts once, and never
# again (scripts/lib/cache.sh):
# - the first run after the upgrade adopts the run its old run record vouches
#   for, calls nothing again and removes the record, and says the VCF it kept
#   is from before the upgrade and not verified; so does the next run, which
#   hits the adopted receipt; a run called again is then kept as verified;
# - an input the record does not name (a new bcftools image, or the reference
#   replaced under the same path, size and time) then configures and calls
#   again, and never resumes the finished workspace with its old VCF;
# - so does a workspace whose record outlived its adoption, as an earlier
#   version of the step left it.
# The steps run from a copy of the checkout made of links, whose versions.env
# the case can change.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

use_output_hook
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case " ${*:2} " in
  *" rm -rf /genome/"*)
    rm -rf "$(host_path "${*: -1}")" ;;
  *"/runWorkflow.py "*)
    # A resumed workflow that already finished writes nothing; a new one
    # writes its VCF and index under the runDir.
    d=$(host_path /genome/sample1/vcf_strelka2/results/variants)
    if [ ! -f "${d}/variants.vcf.gz" ]; then
      mkdir -p "$d"
      printf 'new\n' > "${d}/variants.vcf.gz"
      printf 'new\n' > "${d}/variants.vcf.gz.tbi"
    fi ;;
  *" configureStrelkaGermlineWorkflow.py "*)
    d=$(host_path /genome/sample1/vcf_strelka2)
    mkdir -p "$d" && printf 'configured workflow\n' > "${d}/runWorkflow.py"
    [ -s "${d}/runWorkflow.py" ] || { echo "Missing or empty configured workflow" >&2; exit 1; } ;;
  *" bcftools stats "*)
    printf 'SN\t0\tnumber of records:\t4242\n' ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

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
  VCF="${SD}/results/variants/variants.vcf.gz"
}
# old_run: a finished run from before receipts, with the record 03c wrote then.
old_run() {
  rm -rf "$SD"
  mkdir -p "${SD}/results/variants"
  printf 'configured workflow\n' > "${SD}/runWorkflow.py"
  [ -s "${SD}/runWorkflow.py" ] || fail "Missing or empty legacy workflow"
  printf 'old\n' > "$VCF"
  printf 'old\n' > "${VCF}.tbi"
  old_record
}
old_record() {
  printf 'bam=%s reference=%s image=%s\n%s\n' "$BAM" "$REF" "$STRELKA_IMAGE" "$(input_stamp "$BAM")" > "${SD}/sample1.run"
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
  [ "$(cat "$VCF")" = new ] || fail "$2: step 03c kept the VCF of the finished run from before"
}

# --- the first run after the upgrade, then a new image ------------------------------------
genome genome
old_run
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-upgrade "$STEP" sample1
output_has strelka-upgrade 'Strelka2 already done: '
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then fail "the first run after the upgrade ran a container over a run its record vouched for"; fi
[ -s "${VCF}.ogkey" ] || fail "step 03c did not write the receipt of the VCF it adopted"
[ ! -e "${SD}/sample1.run" ] || fail "step 03c kept the record from before receipts after adopting its run"
output_has strelka-upgrade 'Kept from before the upgrade, not verified'
run_expect 0 strelka-upgrade-hit "$STEP" sample1
output_has strelka-upgrade-hit 'Strelka2 already done: '
output_has strelka-upgrade-hit 'Kept from before the upgrade, not verified'
output_lacks strelka-upgrade-hit 'Verified: made from these inputs'
new_bcftools 9.99
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-new-image "$STEP" sample1
called_again strelka-new-image "a bcftools image changed after the adoption"
run_expect 0 strelka-verified "$STEP" sample1
output_has strelka-verified 'Strelka2 already done: '
output_has strelka-verified 'Verified: made from these inputs'
output_lacks strelka-verified 'Kept from before the upgrade'

# --- the first run after the upgrade, then a new reference ----------------------------------
genome genome-ref
old_run
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-upgrade-ref "$STEP" sample1
output_has strelka-upgrade-ref 'Strelka2 already done: '
new_reference X
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-new-reference "$STEP" sample1
called_again strelka-new-reference "a reference replaced after the adoption"

# --- a record that outlived its adoption -----------------------------------------------------
genome genome2
old_run
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-upgrade-2 "$STEP" sample1
output_has strelka-upgrade-2 'Strelka2 already done: '
old_record
new_bcftools 9.98
: > "$FAKE_DOCKER_LOG"
run_expect 0 strelka-stale-record "$STEP" sample1
called_again strelka-stale-record "a record left beside an adopted run"
