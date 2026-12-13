#!/usr/bin/env bash
# Strelka2 (03c) and Manta (04): a workspace configured before the upgrade,
# which the first run after it resumes without a check, makes results kept
# from before the upgrade too, so no later skip calls them verified, and the
# skip messages claim nothing about the BAM and resources beyond that line.
# That holds also when the results are lost and their receipts survive: the
# workspace is resumed again, and og cache seals from its receipt, not from
# what the step says.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

# Configure writes runWorkflow.py into its --runDir; runWorkflow.py writes the
# caller's results.
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
shift   # the image
host() { printf '%s%s' "${GENOME_DIR:?}" "${1#/genome}"; }
case "${1##*/}" in
  configManta.py|configureStrelkaGermlineWorkflow.py)
    run_dir=""
    while [ $# -gt 1 ]; do
      if [ "$1" = "--runDir" ]; then run_dir=$2; fi
      shift
    done
    d=$(host "$run_dir")
    mkdir -p "$d"
    printf 'configured workflow\n' > "${d}/runWorkflow.py"
    [ -s "${d}/runWorkflow.py" ] || { echo "Missing or empty configured workflow" >&2; exit 1; } ;;
  runWorkflow.py)
    d="$(dirname "$(host "$1")")/results/variants"
    mkdir -p "$d"
    for f in variants diploidSV candidateSV candidateSmallIndels; do
      printf '##fileformat=VCFv4.1\n' | gzip -c > "${d}/${f}.vcf.gz"
      : > "${d}/${f}.vcf.gz.tbi"
    done ;;
  bcftools)
    case " $* " in *" stats "*) printf 'SN\t0\tnumber of records:\t1\n' ;; esac ;;
esac
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"
# legacy NAME STEP DIR DONE RESULT: an unfinished workspace from before the
# upgrade (runWorkflow.py, no results, and for Strelka2 the record 03c wrote
# then) is resumed, and its results stay kept from before the upgrade, then
# and on the next run, which skips with DONE. With RESULT (under DIR) deleted
# and its receipt left, the workspace is resumed once more, and the results
# are still kept from before the upgrade.
eval "$(awk '/^(_digest|input_stamp)\(\)/,/^}/' "${SCRIPTS}/lib/common.sh")"
legacy() {
  local name=$1 step=$2 dir=$3 done=$4 result=$5
  export GENOME_DIR="${CASE_WORK}/${name}"
  seed_reference "$GENOME_DIR"
  seed_sample "$GENOME_DIR" sample1
  local d="${GENOME_DIR}/sample1/${dir}"
  mkdir -p "$d"
  printf 'configured workflow\n' > "${d}/runWorkflow.py"
  [ -s "${d}/runWorkflow.py" ] || fail "Missing or empty legacy workflow"
  if [ "$dir" = vcf_strelka2 ]; then
    local bam="${GENOME_DIR}/sample1/aligned/sample1_sorted.bam"
    printf 'bam=%s reference=%s image=%s\n%s\n' "$bam" "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta" \
      "$STRELKA_IMAGE" "$(input_stamp "$bam")" > "${d}/sample1.run"
  fi
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "${name}-resume" "${SCRIPTS}/${step}" sample1
  output_has "${name}-resume" 'unfinished .* run in .*; resuming it'
  output_has "${name}-resume" 'Kept from before the upgrade, not verified'
  if grep -qE 'config(Manta|ureStrelkaGermlineWorkflow)\.py ' "$FAKE_DOCKER_LOG"; then
    fail "${name}: the workspace from before the upgrade was configured again, not resumed"
  fi
  docker_log_has 'runWorkflow\.py' "${name}: the resumed workspace did not run"
  run_expect 0 "${name}-next" "${SCRIPTS}/${step}" sample1
  output_has "${name}-next" "$done"
  output_has "${name}-next" 'Kept from before the upgrade, not verified'
  output_lacks "${name}-next" 'Verified: made from these inputs'
  output_lacks "${name}-next" 'made from this BAM'
  [ -s "${d}/${result}.ogkey" ] || fail "${name}: no receipt beside ${result}"
  rm -f "${d}/${result}"
  run_expect 0 "${name}-receipt-left" "${SCRIPTS}/${step}" sample1
  output_has "${name}-receipt-left" 'unfinished .* run in .*; resuming it'
  run_expect 0 "${name}-receipt-left-next" "${SCRIPTS}/${step}" sample1
  output_has "${name}-receipt-left-next" "$done"
  output_has "${name}-receipt-left-next" 'Kept from before the upgrade, not verified'
  output_lacks "${name}-receipt-left-next" 'Verified: made from these inputs'
  echo "${name}: results of a workspace from before the upgrade stay kept from before it: PASS"
}
legacy strelka-legacy 03c-strelka2-germline.sh vcf_strelka2 'Strelka2 already done: ' \
  results/variants/variants.vcf.gz
legacy manta-legacy 04-manta.sh manta 'Manta already done: ' \
  results/variants/diploidSV.raw.vcf.gz
