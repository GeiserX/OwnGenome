#!/usr/bin/env bash
# Steps 38 and 39 write one folder per family, and the runs of two members can reach them at the same moment. Both steps
# take one lock for that folder: the second waits, so no run's files are mixed with or replaced by the other's.
# The lock goes when the step ends, fails or is stopped, and one left by a killed step does not block the next.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS FAKE_DOCKER_MEM_BYTES=68719476736
G=$GENOME_DIR F="${GENOME_DIR}/family_b" LOCK="${GENOME_DIR}/.og-family-lock.family_b"
seed_reference "$G"
mkdir -p "${G}/reference/somalier"
printf 'sites\n' > "${G}/reference/somalier/sites.hg38.vcf.gz"
for m in partner_x partner_y; do
  seed_fixture_pair "$G" "$m"
  mkdir -p "${G}/${m}/clinvar"
  fixture_vcf_header "$m" > "${G}/${m}/clinvar/${m}_clinvar_hits.vcf"
done
FAMS="${CASE_WORK}/families.tsv" OTHER="${CASE_WORK}/other.tsv"
cp "${REPO_ROOT}/tests/fixtures/families/two_families.tsv" "$FAMS"
awk -F'\t' -v OFS='\t' '$2 == "partner_x" { $4 = "old_dad" } { print }' "$FAMS" > "$OTHER"

# og family and og couple run for real. GLnexus writes its call in two halves, and step 38 stops after the joint call
# (exit 33). RUN names a run, and UNTIL the run it waits for inside its tool: until that one is in its own tool, or
# says that it waits for the lock.
use_output_hook
cat > "${CASE_WORK}/family-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
meet() {
  : > "${CASE_WORK}/${RUN}.in"
  [ -n "${UNTIL:-}" ] || return 0
  for ((i = 0; i < 600; i++)); do
    if [ -e "${CASE_WORK}/${UNTIL}.in" ] || grep -qs 'Waiting for .*family_b' "${CASE_WORK}/${UNTIL}.out"; then return 0; fi
    sleep 0.1
  done
}
case "${*:2}" in
  bash\ /pgp-input-validation.sh*) shift 3; fake_input_check "$@"; exit ;;
  glnexus_cli*) echo "${RUN}: first half"; meet; echo "${RUN}: second half"; exit ;;
  "bcftools view -Oz -o /genome/family_b/family.vcf.gz "*) cp "${GENOME_DIR}/family_b/family.bcf" "${CASE_WORK}/${RUN}.call"; exit 33 ;;
  /pgp-bin/og\ couple*) meet; cp "${GENOME_DIR}/family_b/pedigree.tsv" "${CASE_WORK}/${RUN}.pedigree" ;;
  /pgp-bin/og\ family*) ;;
  *) exec "${CASE_WORK}/hook-outputs" "$@" ;;
esac
shift
mapped=()
for a in "$@"; do
  if [[ "$a" = *=/* ]] && h=$(host_path "${a#*=}"); then mapped+=("${a%%=*}=${h}")
  elif [[ "$a" = /* ]] && h=$(host_path "$a"); then mapped+=("$h"); else mapped+=("$a"); fi
done
exec "${mapped[@]}"
HOOK
chmod +x "${CASE_WORK}/family-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/family-hook"

start() {  # start RUN UNTIL SCRIPT FILE: the step in the background, up to its tool; its process in PID
  RUN=$1 UNTIL=$2 "${SCRIPTS}/$3" family_b "$4" > "${CASE_WORK}/$1.out" 2>&1 &
  PID=$!
  for ((i = 0; i < 600; i++)); do [ ! -e "${CASE_WORK}/$1.in" ] || return 0; sleep 0.1; done
  cat "${CASE_WORK}/$1.out"; fail "$1 did not reach its tool"
}
ended() {  # ended RUN CODE: the exit code of the step in the background
  local rc=0
  wait "$PID" || rc=$?
  cat "${CASE_WORK}/$1.out"
  [ "$rc" -eq "$2" ] || fail "$1 exited ${rc}, expected $2"
}
no_lock() { [ ! -e "$LOCK" ] || fail "$1 left its lock"; }

# --- Two runs of step 38 at once: each keeps its own joint call -----------------------------
start one two 38-family.sh "$FAMS"
RUN=two run_rc two "${SCRIPTS}/38-family.sh" family_b "$FAMS"
ended one 33; expect_rc two 33
for r in one two; do
  [ "$(cat "${CASE_WORK}/${r}.call")" = "${r}: first half"$'\n'"${r}: second half" ] || fail "the joint call of ${r} is not its own: $(cat "${CASE_WORK}/${r}.call")"
done
no_lock 'a failed step 38'

# --- Step 38 with another pedigree while step 39 runs: the screen reads its own pedigree ----
start couple family 39-couple.sh "$FAMS"
RUN=family run_rc family "${SCRIPTS}/38-family.sh" family_b "$OTHER"
ended couple 0; expect_rc family 33
if grep -q old_dad "${CASE_WORK}/couple.pedigree"; then fail 'step 39 screened with the pedigree of the other run'; fi
grep -q old_dad "${F}/pedigree.tsv" || fail 'step 38 did not run with its own pedigree'
no_lock 'step 39'

# --- A stopped step releases the lock; one left by a killed step is taken over --------------
for sig in TERM KILL; do
  start "$sig" never 39-couple.sh "$FAMS"
  [ -d "$LOCK" ] || fail 'step 39 runs without the lock'
  kill -s "$sig" "$PID"
  ended "$sig" $((128 + $(kill -l "$sig")))
  : > "${CASE_WORK}/never.in"   # its tool ends
  [ "$sig" = KILL ] || no_lock 'a stopped step'
  RUN=after run_expect 0 "after-${sig}" "${SCRIPTS}/39-couple.sh" family_b "$FAMS"
  no_lock "the step after ${sig}"
  rm -f "${CASE_WORK}/never.in"
done
output_has after-KILL 'Removing stale lock .*family_b'
# A step stopped while it waits leaves the lock to the run that holds it.
mkdir "$LOCK"; echo $$ > "${LOCK}/pid"
"${SCRIPTS}/39-couple.sh" family_b "$FAMS" > "${CASE_WORK}/waiter.out" 2>&1 &
PID=$!
for ((i = 0; i < 600; i++)); do ! grep -q 'Waiting for' "${CASE_WORK}/waiter.out" || break; sleep 0.1; done
kill "$PID"
ended waiter 143
output_has waiter 'Waiting for .*family_b'
[ "$(cat "${LOCK}/pid")" = $$ ] || fail 'a stopped waiter took the lock away'
rm -r "$LOCK"
echo "Steps 38 and 39 of one family run one after the other."
