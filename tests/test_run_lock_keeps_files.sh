#!/usr/bin/env bash
# The run lock of a sample is a folder with files of its own (pid, start, host,
# nextflow and step). A run or a step that takes over the lock of a killed one,
# or ends its own, deletes those files and nothing else: a file that somebody
# put into <sample>/.run-all.lock, or into the folders beside it that the lock
# uses for a moment (.before, .mine.PID, .stale.PID), is still there afterwards,
# and a message names it. The lock still works: the next run gets it.
#
# lock_acquire, lock_release and lock_hand_back of scripts/lib/common.sh run
# here as run-all.sh (plain) and step 34 (LOCK_KEEP=true) call them.
#
#   bash tests/test_run_lock_keeps_files.sh    No Docker, no og, no Nextflow.
# shellcheck disable=SC2016  # the commands of each case are for the process that take starts
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
export GENOME_DIR=$WORK
FAILS=0
ok() { echo "PASS $*"; }
bad() { FAILS=$((FAILS + 1)); echo "FAIL $*"; sed 's/^/  | /' "${WORK}/out"; find "${LOCK%/*}" | sed 's/^/  : /'; }
check() { local what=$1; shift; if "$@"; then ok "${CASE}: ${what}"; else bad "${CASE}: ${what}"; fi; }
said() { grep -q -- "$1" "${WORK}/out"; }

# new CASE: a sample folder with no lock
new() { CASE=$1 LOCK="${WORK}/$1/.run-all.lock"; mkdir -p "${WORK}/$1"; : > "${WORK}/out"; }
# left DIR [FILE]: the lock of a run that is gone, with FILE of somebody in it
left() { mkdir -p "$1"; echo 99999999 > "$1/pid"; [ -z "${2:-}" ] || echo mine > "$1/$2"; }
# take CODE [step] COMMANDS: a new process takes the lock, runs COMMANDS and must end with CODE
take() {
  local want=$1 keep="" rc=0; shift
  [ "$1" != step ] || { keep=true; shift; }
  LOCK_NOWAIT=true LOCK_KEEP=$keep "$BASH" -euo pipefail -c '. "$1/scripts/lib/common.sh"; LOCK=$2
    lock_acquire "$LOCK" || exit
    '"$1" step-of-this-test "$REPO" "$LOCK" >> "${WORK}/out" 2>&1 || rc=$?
  check "exit ${want}" test "$rc" -eq "$want"
}
mine() { [ "$(cat "$1" 2>/dev/null)" = mine ]; }
only() { [ "$(cd "${LOCK%/*}" && find . -mindepth 1 | LC_ALL=C sort | tr '\n' ' ')" = "$1" ]; }
RELEASE='[ "$(cat "$LOCK/pid")" = $$ ]; lock_release "$LOCK"'
BACK='[ "$(cat "$LOCK/pid")" = $$ ]; lock_hand_back "$LOCK"'

# --- a run takes over -------------------------------------------------------
new run-over-run
left "$LOCK"
take 0 "$RELEASE"
check "nothing is left" only ''

new run-over-run-with-before
left "$LOCK"; mkdir "${LOCK}.before"; echo mine > "${LOCK}.before/keep"
take 0 "$RELEASE"
check "the file in .before is still there" mine "${LOCK}.before/keep"
check "a message names the folder" said "^NOTE: ${LOCK}.before stays"

new run-over-run-with-folder-in-before
left "$LOCK"; mkdir -p "${LOCK}.before/pid"; echo mine > "${LOCK}.before/pid/keep"
take 0 "$RELEASE"
check "a folder with the name of a lock file keeps what is in it" mine "${LOCK}.before/pid/keep"

new run-over-run-with-linked-before
left "$LOCK"; mkdir "${WORK}/${CASE}/elsewhere"; echo mine > "${WORK}/${CASE}/elsewhere/pid"
ln -s elsewhere "${LOCK}.before"
take 0 "$RELEASE"
check "a folder that .before links to keeps its files" mine "${WORK}/${CASE}/elsewhere/pid"
check "the link stays" test -L "${LOCK}.before"

new run-over-lock-with-file
left "$LOCK" keep
take 0 "$RELEASE"
kept=$(find "${LOCK%/*}" -name keep)
check "the file in the lock is still there" mine "${kept:-none}"
check "a message names where" said "^NOTE: ${kept%/keep} stays"
check "the lock is free" test ! -e "$LOCK"
take 0 "$RELEASE"
check "the next run leaves the file too" mine "${kept:-none}"

# --- a run ends -------------------------------------------------------------
new end-with-file
take 0 'echo mine > "$LOCK/keep"; lock_release "$LOCK"'
kept=$(find "${LOCK%/*}" -name keep)
check "a file put into the lock of a run that goes on is still there" mine "${kept:-none}"
check "a message names where" said "^NOTE: ${kept%/keep} stays"
check "the lock is free" test ! -e "$LOCK"
take 0 "$RELEASE"

# --- step 34 takes over and gives back --------------------------------------
new step-over-run
left "$LOCK"
take 0 step '[ -f "$LOCK/step" ]; [ "$(cat "$LOCK.before/pid")" = 99999999 ]; '"$BACK"
check "the lock of the run that was cut off is back, alone" only './.run-all.lock ./.run-all.lock/pid '

new step-over-run-with-file
left "$LOCK" keep
take 0 step "$BACK"
check "the lock is back with the file of somebody in it" only './.run-all.lock ./.run-all.lock/keep ./.run-all.lock/pid '

new step-over-run-with-before
left "$LOCK"; left "${LOCK}.before" keep
take 2 step "$BACK"
check "the file in .before is still there" mine "${LOCK}.before/keep"
check "the lock of the run that was cut off is still there" test "$(cat "${LOCK}/pid")" = 99999999
check "an error names the folder" said "^ERROR: .*${LOCK}.before is in the way"

new step-with-file-in-its-lock
left "$LOCK"
take 0 step 'echo mine > "$LOCK/keep"; '"$BACK"
kept=$(find "${LOCK%/*}" -name keep)
check "a file put into the step's own lock is still there" mine "${kept:-none}"
check "the lock of the run that was cut off is back" test "$(cat "${LOCK}/pid")" = 99999999

# A step that was killed leaves its own lock, and beside it the one it kept: that is still the run's.
new step-over-killed-step
left "$LOCK"
take 137 step 'kill -KILL $$'
check "the killed step left its lock" test -e "${LOCK}/step"
take 0 step "$BACK"
check "the lock of the run that was cut off is back, alone" only './.run-all.lock ./.run-all.lock/pid '
check "it is that run's" test "$(cat "${LOCK}/pid")" = 99999999

new run-over-killed-step
left "$LOCK"
take 137 step 'kill -KILL $$'
take 0 "$RELEASE"
check "nothing is left" only ''

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "A lock that is taken over or ended deletes the files of a lock and nothing else."
