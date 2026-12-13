#!/usr/bin/env bash
# Strelka2 (03c) and Manta (04) configure a workspace from the BAM and the
# reference, then run it. The run reads the workspace with its inputs at its
# token (cache_continue, scripts/lib/cache.sh): a reference replaced between
# the two stops the step with exit 2 before the workflow runs, since the
# workspace was made from another reference, and the next run configures
# again from the reference then on disk.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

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
# og: the checkout's, but right after the first seal that succeeds (the
# configured workspace's) while swap-ref exists, it replaces the reference
# under the same size, as a refresh between the two parts would.
cat > "${CASE_WORK}/og" <<'OG'
#!/usr/bin/env bash
rc=0
"${REPO_ROOT:?}/bin/og" "$@" || rc=$?
if [ "$1 ${2:-}" = "cache seal" ] && [ "$rc" -eq 0 ] && [ -f "${CASE_WORK:?}/swap-ref" ]; then
  rm -f "${CASE_WORK}/swap-ref"
  printf 'Y' | dd of="${GENOME_DIR:?}/reference/GRCh38_no_alt_analysis_set.fasta" bs=1 seek=2000 conv=notrunc 2>/dev/null
fi
exit "$rc"
OG
chmod +x "${CASE_WORK}/og"
export OG="${CASE_WORK}/og" REPO_ROOT CASE_WORK

# stops NAME STEP: the reference replaced after the configure stops STEP
# before its workflow runs; the next run configures again and runs.
stops() {
  local name=$1 step=$2
  export GENOME_DIR="${CASE_WORK}/${name}"
  seed_reference "$GENOME_DIR"
  seed_sample "$GENOME_DIR" sample1
  : > "${CASE_WORK}/swap-ref"
  : > "$FAKE_DOCKER_LOG"
  run_expect 2 "${name}-swap" "${SCRIPTS}/${step}" sample1
  [ ! -e "${CASE_WORK}/swap-ref" ] || fail "${name}: the planted swap never ran"
  output_has "${name}-swap" 'has no receipt of these inputs|was made from a different reference'
  if grep -q 'runWorkflow\.py' "$FAKE_DOCKER_LOG"; then
    fail "${name}: the workflow configured on the old reference ran after the reference was replaced"
  fi
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "${name}-after" "${SCRIPTS}/${step}" sample1
  docker_log_has 'config(Manta|ureStrelkaGermlineWorkflow)\.py ' "${name}: the run after the stop did not configure again"
  docker_log_has 'runWorkflow\.py' "${name}: the run after the stop did not run the workflow"
  echo "${name}: a reference replaced between configure and run stops the step: PASS"
}
stops strelka 03c-strelka2-germline.sh
stops manta 04-manta.sh
