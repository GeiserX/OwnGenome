#!/usr/bin/env bash
# Whose a lock is, and whether its run still goes on:
#   - the run of another user goes on, though no signal of this one may reach
#     it, and its lock is not taken. The same when this user may not even read
#     the lock, however old it is;
#   - a lock that cannot be signed in full is no lock: whichever of its files
#     cannot be written, the run stops, and nothing is left that names a
#     process without its computer;
#   - a claim that cannot be written goes, and the error names the disk;
#   - a run whose claim another run took over leaves the claim of that run.
#
#   bash tests/test_lock_owner.sh    No Docker, no og. The cases with a second
# user need a process of another user: as root the test starts one and gives up
# its own rights, else process 1 is one.
# shellcheck disable=SC2016  # the commands of each case are for the process that lib starts
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
held=""
trap '[ -z "$held" ] || kill "$held" 2>/dev/null || true; rm -rf "$WORK"' EXIT
export GENOME_DIR=$WORK
FAILS=0
AS=()
check() {
  local what=$1; shift
  if "$@"; then echo "PASS ${CASE}: ${what}"; return; fi
  FAILS=$((FAILS + 1))
  echo "FAIL ${CASE}: ${what}"; sed 's/^/  | /' "${WORK}/out"; find "$DIR" -exec ls -ld {} + | sed 's/^/  : /'
}
new() { CASE=$1 DIR="${WORK}/$1" LOCK="${WORK}/$1/.run-all.lock"; mkdir "$DIR"; : > "${WORK}/out"; }
# lib COMMANDS: run them in a new process with common.sh sourced; LOCK is there, and RC gets the exit code
lib() {
  RC=0
  LOCK_NOWAIT=true LOCK=$LOCK ${AS[@]+"${AS[@]}"} "$BASH" -euo pipefail -c '. "$1/scripts/lib/common.sh"
'"$1" step-of-this-test "$REPO" 2>&1 | cat > "${WORK}/out" || RC=$?
}
exits() { [ "$RC" -eq "$1" ]; }
said() { grep -q -- "$1" "${WORK}/out"; }
empty() { [ -z "$(ls -A "$DIR")" ]; }

# --- the run of another user ------------------------------------------------
other=1
if [ "$(id -u)" -eq 0 ] && command -v setpriv > /dev/null; then
  sleep 600 &
  held=$! other=$held
  AS=(setpriv --reuid=65534 --regid=65534 --clear-groups)
  chmod 755 "$WORK"
fi
new other-user
lib 'if kill -0 "'"$other"'" 2>/dev/null; then exit 9; fi; ps -A -o pid= | grep -qx " *'"$other"'"'
if ! exits 0; then
  echo "SKIP the cases with a second user: process ${other} is none that this user may not signal"
else
  for start in recorded none; do
    new "other-user-start-$start"
    mkdir "$LOCK"
    lib 'process_start "'"$other"'"'
    if [ "$start" = recorded ]; then cp "${WORK}/out" "${LOCK}/start"; fi
    echo "$other" > "${LOCK}/pid"
    chmod -R a+rwX "$DIR"
    lib 'lock_acquire "$LOCK"'
    check "the lock is not taken" exits 1
    check "a message names the holder" said "is held by process ${other}[.]"
    check "the lock is as it was" test "$(cat "${LOCK}/pid")" = "$other"
    lib 'run_going_on "${LOCK%/*}"'
    check "its run goes on" exits 0
  done

  new other-user-number-reused
  mkdir "$LOCK"; echo "$other" > "${LOCK}/pid"; echo another-start > "${LOCK}/start"
  chmod -R a+rwX "$DIR"
  lib 'lock_acquire "$LOCK"; [ "$(cat "$LOCK/pid")" = $$ ]'
  check "the lock of an ended run whose number went to another user is taken" exits 0
fi

new other-user-nextflow
mkdir "$LOCK"; echo 99999999 > "${LOCK}/pid"
if [ -n "$held" ]; then
  # A process group of its own, as run_nextflow makes one.
  set -m; sleep 600 & group=$!; set +m
  echo "$group" > "${LOCK}/nextflow"
  chmod -R a+rwX "$DIR"
  lib 'lock_acquire "$LOCK"'
  check "the lock is not taken while the Nextflow of another user runs" exits 1
  check "a message says who runs" said "its Nextflow (process group ${group}) still runs"
  kill "$group"; wait "$group" 2>/dev/null || true
  lib 'lock_acquire "$LOCK"'
  check "it is taken after that Nextflow" exits 0
fi

# A lock has mode 700, so another user sees the folder and not what is in it. Taking the rights away does the same to
# this user, but not to root.
if [ "$(id -u)" -ne 0 ] || [ -n "$held" ]; then
  for mode in folder pid; do
    new "unreadable-$mode"
    mkdir "$LOCK"; echo 99999999 > "${LOCK}/pid"
    [ "$mode" = folder ] || chmod 000 "${LOCK}/pid"
    touch -t 202001010000 "$LOCK"
    [ "$mode" = pid ] || chmod 000 "$LOCK"
    chmod a+rwx "$DIR"
    lib 'lock_acquire "$LOCK"'
    check "a lock that cannot be read is not taken" exits 1
    check "a message says whose it is" said 'is held by a run of another user[.]'
    check "it says how to remove the lock" said "remove the lock with: rm -r"
    lib 'run_going_on "${LOCK%/*}"'
    check "its run is not called cut off" exits 0
    lib 'lock_release "$LOCK"'
    { chmod 700 "$LOCK" && chmod 600 "${LOCK}/pid"; } 2>/dev/null || true
    check "nobody else releases it" test "$(cat "${LOCK}/pid" 2>/dev/null)" = 99999999
  done
fi

# --- a lock that cannot be signed -------------------------------------------
AS=()
# A link to nowhere in the place of one file makes that write fail, and no other.
BLOCKED='eval "real_$(declare -f make_new_dir)"
make_new_dir() { real_make_new_dir "$1" || return; case "$1" in *.lock) ln -s /no/such/file "$1/$BLOCK" ;; esac; }
'
for block in host start pid; do
  export BLOCK=$block
  new "sign-$block"
  mkdir "$LOCK"; ln -s /no/such/file "${LOCK}/${block}"
  lib 'if lock_sign "$LOCK"; then exit 9; fi'
  check "the signature fails" exits 0
  check "it leaves nothing of a name" test -z "$(ls -A "$LOCK")"

  new "acquire-$block"
  # As every caller with "|| exit" has it: set -e does not count there.
  lib "$BLOCKED"'lock_acquire "$LOCK" || exit'
  check "the run stops" exits 2
  check "an error names the lock" said "^ERROR: Cannot write the name of this run into the lock ${LOCK}"
  check "no lock is left" empty
done
for block in host step; do
  export BLOCK=$block
  new "step-$block"
  mkdir "$LOCK"; echo 99999999 > "${LOCK}/pid"
  lib "$BLOCKED"'LOCK_KEEP=true lock_acquire "$LOCK" || exit'
  check "the step stops" exits 2
  check "the lock of the run that was cut off is back, alone" test "$(cat "${LOCK}/pid") $(ls -A "$DIR") $(ls -A "$LOCK")" = "99999999 .run-all.lock pid"
done
new no-start-time
lib 'process_start() { return 1; }; lock_acquire "$LOCK"; [ "$(cat "$LOCK/pid")" = $$ ]; [ -s "$LOCK/host" ]; lock_release "$LOCK"'
check "a system that gives no start time signs all the same" exits 0
check "the lock goes" empty

# --- a full disk --------------------------------------------------------------
# A file size limit of 0 lets a file be made and nothing be written to it, as a full disk does (lib writes through
# cat, which has no limit).
FULL='trap "" XFSZ; ulimit -f 0
'
new full-claim
lib "$FULL"'if make_new_dir "$LOCK"; then exit 9; fi'
check "no folder is made" exits 0
check "nothing is left" empty
echo 99999999 > "${LOCK}.claim"
lib "$FULL"'if make_new_dir "$LOCK"; then exit 9; fi'
check "the claim of another run stays" test "$(cat "${LOCK}.claim")" = 99999999
new full-lock
lib "$FULL"'sleep() { exit 9; }; lock_acquire "$LOCK"'
check "the run stops at once" exits 1
check "the error names the disk" said "^ERROR: Cannot create lock directory ${LOCK}. Is the disk full"
check "nothing is left" empty
new full-stale-lock
mkdir "$LOCK"; echo 99999999 > "${LOCK}/pid"
lib "$FULL"'sleep() { :; }; lock_acquire "$LOCK"'
check "the run stops" exits 1
check "the error names the disk" said "takeover cannot be made. Is the disk full"
check "only the stale lock is left" test "$(ls -A "$DIR")" = .run-all.lock
new full-aside
echo old > "${DIR}/a.txt"
lib "$FULL"'n=0; eval "real_$(declare -f make_new_dir)"; make_new_dir() { [ "$((n += 1))" -lt 5 ] || exit 9; real_make_new_dir "$1"; }; set_previous_aside "${LOCK%/*}/a.txt"'
check "it stops at the first folder" exits 1
check "the error names the disk" said "Is the disk full"
check "the file stays, and nothing is left beside it" test "$(cat "${DIR}/a.txt") $(ls -A "${DIR}/previous")" = "old "

# --- a claim that another run took over -------------------------------------
# A run that stalls for a minute loses its claim to another run. Here that happens while it writes its PID, which then
# fails, and while it makes the folder.
TAKEN='taken() { rm "${LOCK}.claim"; builtin echo 99999999 > "${LOCK}.claim"; }
'
new taken-in-write
lib "$TAKEN"'echo() { taken; return 1; }; if make_new_dir "$LOCK"; then exit 9; fi'
check "no folder is made" exits 0
check "the claim of the other run stays, alone" test "$(cat "${LOCK}.claim") $(ls -A "$DIR")" = "99999999 .run-all.lock.claim"
new taken-in-mkdir
lib "$TAKEN"'mkdir() { taken; command mkdir "$@"; }; make_new_dir "$LOCK"'
check "the folder is made" exits 0
check "the claim of the other run stays" test "$(cat "${LOCK}.claim")" = 99999999
# The same while a step puts the lock of a cut-off run back: at the first move, and with the lock taken too after it.
KEEP='LOCK_KEEP=true lock_acquire "$LOCK"; [ -n "$LOCK_KEPT" ]
'
new taken-in-hand-back
mkdir "$LOCK"; echo 88888888 > "${LOCK}/pid"
lib "$TAKEN$KEEP"'mv() { taken; command mv "$@"; }; lock_hand_back "$LOCK"'
check "the step ends well" exits 0
check "the claim of the other run stays" test "$(cat "${LOCK}.claim")" = 99999999
check "the kept lock is back, and nothing else is left" test "$(cat "${LOCK}/pid") $(cd "$DIR" && echo .[!.]*)" = "88888888 .run-all.lock .run-all.lock.claim"
new taken-between-moves
mkdir "$LOCK"; echo 88888888 > "${LOCK}/pid"
lib "$TAKEN$KEEP"'mv() { command mv "$@" || return 1; [ ! -d "$LOCK" ] || return 0; taken; mkdir "$LOCK"; builtin echo 77777777 > "$LOCK/pid"; }; lock_hand_back "$LOCK"'
check "the lock of the other run is as it was" test "$(cat "${LOCK}/pid") $(ls -A "$LOCK")" = "77777777 pid"
check "the claim of the other run stays" test "$(cat "${LOCK}.claim")" = 99999999
check "the kept lock stays beside it" test "$(cat "${LOCK}.before/pid")" = 88888888

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "A lock says whose it is, or nobody has it."
