#!/usr/bin/env bash
# atomic_out (scripts/lib/common.sh) writes a step's output beside the file and
# renames it only when it is whole. Every call used one name, FILE.tmp: with two
# steps at work on one FILE, the second removed the first one's, and the first
# then renamed the half-written file of the second. Cases:
#   two       a second call starts and is half done when the first one ends
#             -> FILE is the first one's whole output, then the second one's
#   fails     the command fails, or writes nothing -> FILE stays, the exit code
#             is the command's (1 for nothing)
#   stopped   TERM while the command runs -> FILE stays, nothing is left, and the
#             caller's own traps run
#   orphan    the calling step is killed with kill -9 -> its output never takes
#             the place of FILE, which the next run may have made by then
#   worker    the same for one background worker of a step that goes on, as
#             run_parallel starts them: $$ is the step there, not the worker
#   folder    FILE is a folder, a link to one, or becomes one while the command
#             runs -> exit 1, and nothing is written into that folder
#   late      it becomes one just before the rename, and holds a file with the
#             name of the new one: atomic_out, put_new and put_set
#             (keep-user-files.sh) exit 1, and that file is as it was
# No container runs. The helper before the fix fails "two", "stopped", "folder"
# and "late". One that asks for $$ alone fails "worker".
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" OUT_DIR="${CASE_WORK}/out" STEP_LIB="${SCRIPTS}/lib/common.sh"
export F="${OUT_DIR}/calls.vcf"
mkdir "$GENOME_DIR" "$OUT_DIR"
FAILED=0
check() {  # check WHAT COMMAND...
  local what=$1
  shift
  if "$@"; then echo "ok: ${what}"; else FAILED=1; echo "WRONG: ${what}"; find "$OUT_DIR" | sed 's/^/  | /'; fi
}
until_file() { local i; for ((i = 0; i < 300; i++)); do [ ! -e "$1" ] || return 0; sleep 0.1; done; fail "${1##*/} never came"; }
until_gone() { local i; for ((i = 0; i < 300; i++)); do kill -0 "$1" 2>/dev/null || return 0; sleep 0.1; done; fail "process $1 did not end"; }
is() { [ "$(cat "$F" 2>/dev/null)" = "$1" ]; }
only_file() { [ "$(ls -A "$OUT_DIR")" = calls.vcf ]; }

# step NAME: a step that writes FILE in two halves and waits for NAME.go between them
cat > "${CASE_WORK}/step" <<'STEP'
#!/usr/bin/env bash
set -euo pipefail
. "$STEP_LIB"
name=$1   # $1 is another word while a function runs, and the traps can run then
halves() {
  echo "$1 first"
  echo "$BASHPID" > "${CASE_WORK}/$1.half"
  while [ ! -e "${CASE_WORK}/$1.go" ]; do sleep 0.1; done
  echo "$1 second"
}
trap ': > "${CASE_WORK}/${name}.trap"' EXIT
trap 'exit 143' TERM
atomic_out "$F" halves "$name"
STEP
chmod +x "${CASE_WORK}/step"
whole() { printf '%s first\n%s second\n' "$1" "$1"; }

"${CASE_WORK}/step" one & one=$!
until_file "${CASE_WORK}/one.half"
"${CASE_WORK}/step" two & two=$!
until_file "${CASE_WORK}/two.half"
: > "${CASE_WORK}/one.go"
rc=0; wait "$one" || rc=$?
check "two: the first call ends well (exit ${rc})" test "$rc" -eq 0
check "two: the file is the first one's whole output" is "$(whole one)"
: > "${CASE_WORK}/two.go"
rc=0; wait "$two" || rc=$?
check "two: the second call ends well (exit ${rc})" test "$rc" -eq 0
check "two: the file is then the second one's whole output" is "$(whole two)"
check "two: nothing else is left" only_file

# The rest starts from a known file, whatever became of the one above.
whole before > "$F"
# shellcheck disable=SC2016  # the inner bash expands it
lib() { bash -c 'set -euo pipefail; . "$STEP_LIB"; atomic_out "$F" "$@"' _ "$@"; }
run_rc fails lib bash -c 'echo half; exit 7'
check "fails: the exit code is the command's (${RC})" test "$RC" -eq 7
run_rc nothing lib true
check "fails: a command that writes nothing fails (${RC})" test "$RC" -eq 1
output_has nothing 'true wrote nothing for .*calls\.vcf'
check "fails: the file is as it was" is "$(whole before)"

set -m
"${CASE_WORK}/step" stopped & pid=$!
set +m
until_file "${CASE_WORK}/stopped.half"
kill -TERM -- "-$pid"
rc=0; wait "$pid" 2>/dev/null || rc=$?
check "stopped: the step ends with 143 (${rc})" test "$rc" -eq 143
check "stopped: the step's own EXIT trap ran" test -e "${CASE_WORK}/stopped.trap"
check "stopped: the file is as it was" is "$(whole before)"
check "stopped: nothing else is left" only_file

"${CASE_WORK}/step" orphan & pid=$!
until_file "${CASE_WORK}/orphan.half"
kill -KILL "$pid"
wait "$pid" 2>/dev/null || true
writer=$(cat "${CASE_WORK}/orphan.half")
: > "${CASE_WORK}/orphan.go"
until_gone "$writer"
check "orphan: the output of a killed step does not replace the file" is "$(whole before)"

# shellcheck disable=SC2016  # the inner bash expands it
sed 's/^atomic_out .*/{ echo "$BASHPID" > "${CASE_WORK}\/worker"; atomic_out "$F" halves "$name"; } \& wait "$!" || :\nuntil [ -e "${CASE_WORK}\/step.go" ]; do sleep 0.1; done/' \
  "${CASE_WORK}/step" > "${CASE_WORK}/step-worker"
chmod +x "${CASE_WORK}/step-worker"
"${CASE_WORK}/step-worker" in-worker & pid=$!
until_file "${CASE_WORK}/in-worker.half"
worker=$(cat "${CASE_WORK}/worker")
kill -KILL "$worker"
until_gone "$worker"
writer=$(cat "${CASE_WORK}/in-worker.half")
: > "${CASE_WORK}/in-worker.go"
until_gone "$writer"
check "worker: the step that started it still runs" kill -0 "$pid"
: > "${CASE_WORK}/step.go"
wait "$pid" || true
check "worker: the output of a killed worker does not replace the file" is "$(whole before)"
check "worker: nothing else is left" only_file

# mv onto a folder puts the file inside it and says nothing.
D="${CASE_WORK}/other"
mkdir "$D" "${CASE_WORK}/late"
ln -s "$D" "${OUT_DIR}/link"
ln -s "${CASE_WORK}/nowhere" "${OUT_DIR}/dangling"
to() { bash -c 'set -euo pipefail; . "$STEP_LIB"; atomic_out "$@"' _ "$@"; }
run_rc folder-link to "${OUT_DIR}/link" printf new
check "folder: a link to a folder is refused (${RC})" test "$RC" -eq 1
output_has folder-link 'ERROR: .*/out/link is a folder, or a link to one, not a file'
run_rc folder-itself to "$D" printf new
check "folder: a folder is refused (${RC})" test "$RC" -eq 1
run_rc folder-late to "${CASE_WORK}/late/calls" sh -c "mkdir '${CASE_WORK}/late/calls'; echo new"
check "folder: a folder made while the command ran is refused (${RC})" test "$RC" -eq 1
check "folder: nothing was written into any of them" test -z "$(find "$D" "${CASE_WORK}/late" -type f)"
# Just before the rename, whatever does it: this stands for mv and for og. The folder holds files of the user's with the
# names that a new file has: its own, or the one it was made under.
mkdir "${CASE_WORK}/latebin"
cat > "${CASE_WORK}/latebin/mv" <<'LATE'
#!/usr/bin/env bash
to=${*: -1}
case "${0##*/} $* " in "mv "* | "og setup take-name "*) case "$to" in */last-*/file)
  if [ "${to%/file}" != "${to%-folder/file}" ]; then in=$to; mkdir "$in"; else in="${to%/*}/users"; mkdir "$in"; ln -s "$in" "$to"; fi
  for n in out file; do echo "the user's ${n}" > "${in}/${n}"; done ;;
esac ;; esac
if [ "${0##*/}" = og ]; then exec "$REAL_OG" "$@"; fi
exec /bin/mv "$@"
LATE
cp "${CASE_WORK}/latebin/mv" "${CASE_WORK}/latebin/og"
chmod +x "${CASE_WORK}/latebin/mv" "${CASE_WORK}/latebin/og"
export REAL_OG="${OG:-${REPO_ROOT}/bin/og}"
# writer NAME DIR: NAME writes DIR/file
writer() {
  # shellcheck disable=SC2016  # the inner bash expands them
  bash -c 'set -euo pipefail; . "$STEP_LIB"; . "${STEP_LIB%/*}/keep-user-files.sh"; f="$2/file"; mkdir "$2/.new"
    case "$1" in
      atomic_out) atomic_out "$f" echo new ;;
      put_new) echo new > "$2/.new/out"; put_new "$2/.new/out" "$f" ;;
      put_set) echo new > "$2/.new/file"; put_set "$2/.new" "$2" file ;;
    esac' _ "$@"
}
for name in atomic_out put_new put_set; do for kind in folder link; do
  last="${CASE_WORK}/last-${name}-${kind}"
  mkdir "$last"
  PATH="${CASE_WORK}/latebin:${PATH}" OG="${CASE_WORK}/latebin/og" run_rc "late-${name}-${kind}" writer "$name" "$last"
  check "late: ${name} refuses a ${kind} that came just before the rename (${RC})" test "$RC" -eq 1
  check "late: ${name} says why" grep -q "^ERROR: .*/file became a folder, or a link to one: not written" "${CASE_WORK}/late-${name}-${kind}.out"
  check "late: ${name} leaves the ${kind} and its files as they were" test "$(cd "${last}/file" && grep '' -- *)" = "file:the user's file"$'\n'"out:the user's out"
done; done
run_rc folder-dangling to "${OUT_DIR}/dangling" printf new
check "folder: a link to nothing is replaced by the file (${RC})" test "$(cat "${OUT_DIR}/dangling")" = new
[ "$FAILED" -eq 0 ] || fail "atomic_out let a call write, take or leave a file that is not its own (lines above)"
echo "atomic_out gives a file only its own writer's whole output."
