#!/usr/bin/env bash
# Steps 38 and 39 and the family check of step 48 write one folder per family, and the runs of two members can reach
# them at the same moment. Each takes one lock for that folder: the second waits, so no run's files are mixed with or
# replaced by the other's.
# The lock goes when the step has ended, failed or was stopped, but never before its container has ended. One left by a
# killed step does not block the next, and only one of the runs that find it takes it over.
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
  "bcftools view -Oz -o /genome/family_b/family.new.vcf.gz "*) cp "${GENOME_DIR}/family_b/family.bcf" "${CASE_WORK}/${RUN}.call"; exit 33 ;;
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

# --- The lock stays while a container still writes ------------------------------------------
# The engine: the fake one, which also lists the containers that still run with a label. A container is its hook's
# process, so it outlives a step that is killed.
mkdir "${CASE_WORK}/containers"
cat > "${CASE_WORK}/engine" <<'ENGINE'
#!/usr/bin/env bash
C="${CASE_WORK:?}/containers"
if [ "${1:-}" = ps ]; then
  [ ! -e "${CASE_WORK}/no-answer" ] || exit 1
  for f in "$C"/*; do
    [ -e "$f" ] && kill -0 "${f##*/}" 2>/dev/null && [[ " $* " == *" label=$(cat "$f") "* ]] && echo "box${f##*/}"
  done
  exit 0
fi
while [ "${1:-}" = run ] && read -r label; do printf '%s\n' "$label" > "${C}/$$"; break; done < <(printf '%s\n' "$@" | grep -A1 -x -e --label | tail -n 1)
exec docker "$@"
ENGINE
chmod +x "${CASE_WORK}/engine"
export CONTAINER_ENGINE="${CASE_WORK}/engine"
EX="${CASE_WORK}/exomiser-data"
mkdir -p "${EX}/1_hg38" "${EX}/1_phenotype"
until_line() {  # until_line NAME REGEX: wait until the output of NAME has the line
  for ((i = 0; i < 600; i++)); do ! grep -qsE -- "$2" "${CASE_WORK}/$1.out" || return 0; sleep 0.1; done
  cat "${CASE_WORK}/$1.out"; fail "$1 never said: $2"
}
for step in "39-couple.sh 0" "38-family.sh 33"; do
  read -r script end <<< "$step"
  # TERM to the step's shell alone: the step waits for its container, and the next run for the step.
  start "TERM-${script}" never "$script" "$FAMS"
  first=$PID
  kill -s TERM "$first"
  RUN=next "${SCRIPTS}/${script}" family_b "$FAMS" > "${CASE_WORK}/next.out" 2>&1 &
  next=$!
  until_line next 'Waiting for .*family_b'
  kill -0 "$first" 2>/dev/null || fail "${script} ended before its container"
  [ "$(cat "${LOCK}/pid")" = "$first" ] || fail "${script} gave its lock away while its container wrote"
  : > "${CASE_WORK}/never.in"   # its tool ends
  PID=$first; ended "TERM-${script}" 143
  PID=$next; ended next "$end"
  no_lock "a stopped ${script}"
  rm -f "${CASE_WORK}/never.in"

  # KILL: the step is gone and its container still writes, so the next run stops and names the container.
  start "KILL-${script}" never "$script" "$FAMS"
  kill -s KILL "$PID"
  ended "KILL-${script}" 137
  RUN=refused run_expect 1 "refused-${script}" "${SCRIPTS}/${script}" family_b "$FAMS"
  output_has "refused-${script}" 'its container still runs and writes results'
  output_has "refused-${script}" "stop it with: ${CONTAINER_ENGINE} stop box[0-9]+\$"
  [ "$(cat "${LOCK}/pid")" = "$PID" ] || fail "the lock of the killed ${script} is gone"
  : > "${CASE_WORK}/no-answer"
  RUN=refused run_expect 1 "unknown-${script}" "${SCRIPTS}/${script}" family_b "$FAMS"
  output_has "unknown-${script}" 'does not say whether its container still runs'
  rm "${CASE_WORK}/no-answer"
  # Step 48 on that family neither takes the lock nor removes it.
  run_expect 1 "exomiser-${script}" env HPO=HP:0001250 EXOMISER_DATA="$EX" EXOMISER_FAMILY=family_b "${SCRIPTS}/48-exomiser.sh" partner_x
  output_has "exomiser-${script}" 'its container still runs and writes results'
  output_lacks "exomiser-${script}" 'Removing stale lock'
  [ "$(cat "${LOCK}/pid" 2>/dev/null)" = "$PID" ] || fail "step 48 took or removed the lock of the killed ${script}"
  : > "${CASE_WORK}/never.in"
  for f in "${CASE_WORK}"/containers/*; do while kill -0 "${f##*/}" 2>/dev/null; do sleep 0.1; done; done
  RUN=after run_expect "$end" "after-${script}" "${SCRIPTS}/${script}" family_b "$FAMS"
  output_has "after-${script}" 'Removing stale lock .*family_b'
  no_lock "the ${script} after the killed one"
  rm -f "${CASE_WORK}/never.in"
done

# --- The lock helper ------------------------------------------------------------------------
lib() { SAMPLE='' bash -c 'set -euo pipefail; . "${SCRIPTS_DIR:?}/lib/common.sh"; '"$1" lib "${@:2}"; }
# lib_exec: the same in the background, where $! must be the process that waits for the lock
lib_exec() { export SAMPLE=''; exec bash -c 'set -euo pipefail; . "${SCRIPTS_DIR:?}/lib/common.sh"; '"$1" lib "${@:2}"; }
export SCRIPTS_DIR=$SCRIPTS
# dead_lock: the lock of a run that is gone
dead_lock() { rm -rf "$LOCK"; mkdir "$LOCK"; (exit 0) & wait $!; echo $! > "${LOCK}/pid"; echo long-ago > "${LOCK}/start"; }
# A container that a client still starts is not listed yet: the client's own command line names the lock.
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
dead_lock
label="org.owngenome.lock=$(cd "$GENOME_DIR" && pwd -P)/${LOCK##*/}"
bash -c '/bin/sleep 60; :' docker run --rm --label "$label" "$OG_IMAGE" &
client=$!
# shellcheck disable=SC2016  # the inner bash expands it
run_expect 1 starting lib 'CONTAINER_LOCK=$1; lock_acquire "$1"' "$LOCK"
output_has starting "stop it with: kill ${client}\$"
kill "$client"; wait "$client" || true

# Three runs find one dead lock. The first to rename it waits until a second one wants to as well, and that one until a
# run holds the lock: with nothing between the judgement and the rename, it would take the new lock away.
mkdir "${CASE_WORK}/bin"
cat > "${CASE_WORK}/bin/mv" <<'MV'
#!/usr/bin/env bash
case "${2:-}" in
  *.og-family-lock.*.stale.*)
    if (set -C; : > "${CASE_WORK:?}/mv-1") 2>/dev/null; then want=mv-2; else : > "${CASE_WORK}/mv-2"; want=holder; fi
    for ((i = 0; i < 10; i++)); do [ ! -e "${CASE_WORK}/${want}" ] || break; /bin/sleep 0.05; done ;;
esac
exec /bin/mv "$@"
MV
chmod +x "${CASE_WORK}/bin/mv"
# From round 3 on, mkdir is that of Ubuntu 26.04 (uutils) when two runs make one folder at the same moment: it looks,
# makes the folder, and says 0 when the folder is there by then. A folder that was there from the start is refused.
cat > "${CASE_WORK}/uutils-mkdir" <<'MKDIR'
#!/usr/bin/env bash
if [ $# -ne 1 ]; then exec /bin/mkdir "$@"; fi
[ ! -d "$1" ] || exit 1
/bin/sleep "${MKDIR_GAP:-0.3}"
/bin/mkdir "$1" 2>/dev/null || [ -d "$1" ]
MKDIR
chmod +x "${CASE_WORK}/uutils-mkdir"
for round in 1 2 3 4 5; do
  dead_lock
  [ "$round" -lt 3 ] || cp "${CASE_WORK}/uutils-mkdir" "${CASE_WORK}/bin/mkdir"
  # Round 5: no lock at all when the three start.
  [ "$round" -lt 5 ] || rm -r "$LOCK"
  rm -rf "${CASE_WORK}/mv-1" "${CASE_WORK}/mv-2"
  pids=()
  for w in 1 2 3; do
    # shellcheck disable=SC2016  # the inner bash expands it
    PATH="${CASE_WORK}/bin:${PATH}" lib 'lock_acquire "$1"
      (set -C; : > "${CASE_WORK}/holder") || { echo "TWO HOLDERS"; exit 9; }
      /bin/sleep 0.6; rm "${CASE_WORK}/holder"; lock_release "$1"' "$LOCK" > "${CASE_WORK}/w${w}.out" 2>&1 &
    pids+=($!)
  done
  for w in 1 2 3; do
    wait "${pids[w - 1]}" || { cat "${CASE_WORK}"/w?.out; fail "round ${round}: waiter ${w} of one dead lock failed: two held it, or it gave up"; }
  done
  [ "$(cat "${CASE_WORK}"/w?.out | grep -c 'Removing stale lock')" -eq "$((round < 5))" ] || fail "round ${round}: the dead lock was not removed once"
  left=$(find "$GENOME_DIR" -maxdepth 1 -name '.og-family-lock*')
  [ -z "$left" ] || fail "round ${round} leaves ${left}"
done

# The same mkdir and two runs in the same second: each moves its files to a folder of its own in previous/, and nothing
# else stays there.
mkdir "${CASE_WORK}/clock"
printf '#!/bin/sh\necho 20260102T030405Z\n' > "${CASE_WORK}/clock/date"
chmod +x "${CASE_WORK}/clock/date"
P=${CASE_WORK}/aside
mkdir -p "$P/previous"
pids=()
for w in 1 2 3 4; do
  echo "$w" > "${P}/aside-${w}"
  # shellcheck disable=SC2016  # the inner bash expands it
  if [ "$w" -le 2 ]; then body='set_previous_aside "$1"'; else body='d=$(previous_dir "${1%/*}"); mv "$1" "$d/"'; fi
  PATH="${CASE_WORK}/clock:${CASE_WORK}/bin:${PATH}" lib "$body" "${P}/aside-${w}" > "${CASE_WORK}/aside-${w}.out" 2>&1 &
  pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid" || { cat "${CASE_WORK}"/aside-?.out; fail 'a run could not move its files to previous/'; }; done
[ "$(find "${P}/previous" -mindepth 1 -maxdepth 1 -type d | wc -l)" -eq 4 ] && [ "$(find "${P}/previous" -type f | wc -l)" -eq 4 ] &&
  [ "$(find "${P}/previous" -mindepth 1 -maxdepth 1 ! -type d | wc -l)" -eq 0 ] ||
  fail "runs in the same second share a folder in previous/, or leave more there: $(find "${P}/previous" | sort | tr '\n' ' ')"

# A folder that is there is never a new one, also when mkdir says 0 for it.
mkdir "${CASE_WORK}/says-0"
# shellcheck disable=SC2016  # the text of a script
printf '#!/usr/bin/env bash\n/bin/mkdir "$@" 2>/dev/null || [ -d "${!#}" ]\n' > "${CASE_WORK}/says-0/mkdir"
chmod +x "${CASE_WORK}/says-0/mkdir"
mkdir "$LOCK"; echo $$ > "${LOCK}/pid"   # as an older version makes it, with a run that is active
# shellcheck disable=SC2016  # the inner bash expands it
PATH="${CASE_WORK}/says-0:${PATH}" lib_exec 'lock_acquire "$1"; echo TAKEN' "$LOCK" > "${CASE_WORK}/held.out" 2>&1 &
PID=$!
for ((i = 0; i < 100; i++)); do ! grep -qE 'TAKEN|Waiting for' "${CASE_WORK}/held.out" || break; sleep 0.1; done
kill "$PID" 2>/dev/null || true; wait "$PID" || true
output_has held 'Waiting for .*family_b'
[ "$(cat "${LOCK}/pid")" = $$ ] || fail 'a run took a lock that another run holds'
rm -r "$LOCK"

# A run killed while it made the lock leaves its claim, with or without the folder. The next run waits while the claim
# is new, and takes the lock when it is older than a minute.
for left in claim folder both; do
  if [ "$left" != folder ]; then echo 1 > "${LOCK}.claim"; fi
  if [ "$left" != claim ]; then mkdir "$LOCK"; fi
  # shellcheck disable=SC2016  # the inner bash expands it
  lib_exec 'lock_acquire "$1"; echo TAKEN' "$LOCK" > "${CASE_WORK}/new-${left}.out" 2>&1 &
  PID=$!
  until_line "new-${left}" 'Waiting for .*starting'
  kill "$PID"; wait "$PID" || true
  touch -t 202601010000 "$LOCK"* 2>/dev/null
  # shellcheck disable=SC2016  # the inner bash expands it
  run_expect 0 "old-${left}" lib 'lock_acquire "$1"; [ "$(cat "$1/pid")" = $$ ]; lock_release "$1"' "$LOCK"
  output_has "old-${left}" 'Removing stale lock .*no owner after a minute'
  stays=$(find "$GENOME_DIR" -maxdepth 1 -name '.og-family-lock*')
  [ -z "$stays" ] || fail "a lock left with its ${left}: ${stays} stays"
done

# A run killed while it took a lock over: the next ones stop, and say what to remove.
dead_lock
mkdir "${LOCK}.takeover"
# shellcheck disable=SC2016  # the inner bash expands it
run_expect 1 crashed lib 'lock_acquire "$1"' "$LOCK"
output_has crashed "remove it with: rmdir \"${LOCK}.takeover\""
[ -d "$LOCK" ] && [ -d "${LOCK}.takeover" ] || fail 'a second run went on with a takeover that another began'
rmdir "${LOCK}.takeover"
: > "${LOCK}.takeover.claim"
# shellcheck disable=SC2016  # the inner bash expands it
run_expect 1 crashed-claim lib 'lock_acquire "$1"' "$LOCK"
output_has crashed-claim "remove it with: rm \"${LOCK}.takeover.claim\""
rm "${LOCK}.takeover.claim"

# lock_release removes this run's lock, also from a subshell and before its process number is there, and no other's.
# shellcheck disable=SC2016  # the inner bash expands it
run_expect 0 release lib 'lock_acquire "$1"; (lock_release "$1"); [ ! -e "$1" ]; mkdir "$1"; lock_release "$1"; [ ! -e "$1" ]
  mkdir "$1"; echo 1 > "$1/pid"; lock_release "$1"; [ -e "$1/pid" ]' "$LOCK"
rm -r "$LOCK"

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
