#!/usr/bin/env bash
# A symlinked parent must not redirect TIDDIT writes, and two calls on
# the same sample must work in separate directories.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
for sample in sample1 sample2; do seed_sample "$GENOME_DIR" "$sample"; done
use_output_hook
cat > "${CASE_WORK}/tiddit-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${2:-} ${3:-}" in
  'tiddit --sv')
    while [ "$1" != -o ]; do shift; done
    prefix=$(host_path "$2")
    mkdir "${prefix}_tiddit"
    printf 'active\n' > "${prefix}_tiddit/sentinel"
    if [ "${HOLD_TIDDIT:-}" = 1 ]; then
      printf '%s\n' "${prefix}_tiddit/sentinel" > "${CASE_WORK}/first-ready"
      for ((i=0; i<200; i++)); do
        [ ! -e "${CASE_WORK}/release-first" ] || break
        sleep 0.05
      done
      [ -f "${CASE_WORK}/release-first" ] && [ -f "${prefix}_tiddit/sentinel" ]
    fi
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > "${prefix}.vcf"
    exit ;;
  'bcftools stats') printf 'SN\t0\tnumber of records:\t1\n'; exit ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tiddit-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tiddit-hook"

step="${SCRIPTS}/04a-tiddit.sh"
external="${CASE_WORK}/outside"
output="${GENOME_DIR}/sample1/sv_tiddit"
mkdir -p "${external}/sample1_tiddit" "${GENOME_DIR}/sample1/sv_tiddit/sample1_tiddit"
: > "${external}/sample1_tiddit/keep"
: > "${output}/sample1_tiddit/keep"
ln -s "$external" "${GENOME_DIR}/sample2/sv_tiddit"
mkdir -p "${external}/sample2_tiddit"
: > "${external}/sample2_tiddit/keep"
had_failure=0
run_rc linked-output "$step" sample2
if [ "$RC" -ne 2 ] || [ ! -f "${external}/sample2_tiddit/keep" ] || [ -e "${external}/sample2.vcf" ]; then
  echo "FAIL: symlinked output allowed a write outside the sample"
  had_failure=1
fi
ln -s "${GENOME_DIR}/sample1" "${GENOME_DIR}/alias"
mkdir -p "${GENOME_DIR}/sample1/aligned" "${output}/alias_tiddit"
: > "${output}/alias_tiddit/keep"
touch "${GENOME_DIR}/sample1/aligned/alias_sorted.bam"{,.bai}
run_rc linked-sample "$step" alias
if [ "$RC" -ne 2 ] || [ ! -f "${output}/alias_tiddit/keep" ] || [ -e "${output}/alias.vcf" ]; then
  echo "FAIL: symlinked sample allowed a write into another sample"
  had_failure=1
fi

HOLD_TIDDIT=1 "$step" sample1 > "${CASE_WORK}/first.out" 2>&1 &
first=$!
trap 'touch "${CASE_WORK}/release-first"; wait "$first" || true' EXIT
for ((i=0; i<200; i++)); do
  [ ! -e "${CASE_WORK}/first-ready" ] || break
  kill -0 "$first" 2>/dev/null || { cat "${CASE_WORK}/first.out"; fail "first TIDDIT call stopped before entering its workspace"; }
  sleep 0.05
done
[ -s "${CASE_WORK}/first-ready" ] || fail "first TIDDIT call did not enter its workspace"
sentinel=$(cat "${CASE_WORK}/first-ready")
run_rc concurrent-second "$step" sample1
if [ "$RC" -ne 0 ] || [ ! -f "$sentinel" ]; then
  echo "FAIL: the second TIDDIT call disturbed the first call's live workspace"
  had_failure=1
fi
touch "${CASE_WORK}/release-first"
if ! wait "$first"; then
  cat "${CASE_WORK}/first.out"
  echo "FAIL: the first TIDDIT call could not finish after the second"
  had_failure=1
fi
trap - EXIT
if [ ! -f "${output}/sample1_tiddit/keep" ]; then
  echo "FAIL: the run touched a workspace left by an earlier version"
  had_failure=1
fi
[ "$had_failure" -eq 0 ] || fail "TIDDIT did not isolate its workspace"
if [ ! -s "${output}/sample1_sv.vcf.gz" ] || [ ! -f "${output}/sample1_sv.vcf.gz.tbi" ]; then
  fail "the published VCF or index is missing"
fi
if compgen -G "${output}/.tiddit.*" >/dev/null; then fail "a successful TIDDIT call left its private workspace"; fi
