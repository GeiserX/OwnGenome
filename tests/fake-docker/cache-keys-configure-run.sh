#!/usr/bin/env bash
# Use the current caller fixtures without the general skip loop.
# shellcheck disable=SC2034  # read by the sourced script
SPECS=()
# shellcheck source=cache-keys-step-skips.sh
. "${REPO_ROOT:?}/tests/fake-docker/cache-keys-step-skips.sh"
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
  truncate -s 3000000 "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
  : > "${CASE_WORK}/swap-ref"
  : > "$FAKE_DOCKER_LOG"
  run_expect 2 "${name}-swap" "${SCRIPTS}/${step}" sample1
  [ ! -e "${CASE_WORK}/swap-ref" ] || fail "${name}: the planted swap never ran"
  output_has "${name}-swap" 'receipt|different reference|changed'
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
