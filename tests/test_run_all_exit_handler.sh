#!/usr/bin/env bash
# run-all.sh's EXIT handler writes the end of the run status, deletes the
# status folder (logs/.run-status.*) and releases the sample's run lock. Bash
# 5.1 and 5.2 can run it in a child too: one that gets a signal right after the
# fork, as run_nextflow's watchdog does when Nextflow ends at once. The handler
# then deleted the folder and released the lock while the run went on.
#
# The race is rare, so the cases do not wait for it: a function put in front of
# a command run-all.sh calls runs the handler bash has registered, in a child.
# Cases:
#   child-nextflow   a child runs it inside run_nextflow   -> the folder and the
#                    lock stay, the run ends with exit 0 and its step ok
#   child-reports    the same after the last step's result -> the same, and the
#                    end is recorded only once, after the reports
#   child-space      child-nextflow under a folder with a space in its name
#                    -> no word of that path is run as a command
#   ok, failed, interrupt, term   a normal end, a failed pipeline, Ctrl-C, and
#                    TERM to the script alone -> exit 0, 3, 130 and 143, the end
#                    recorded, the folder and the lock gone
#   hangup, hangup-script   HUP to the process group and to the script alone
#   terminal, terminal-tee  a real terminal closes, so every later write to it
#                    fails; the second one with the output piped into tee
#                    -> Nextflow and what it started are gone before the lock
#                    is, exit 129, the outputs marked incomplete, the end
#                    recorded, the folder and the lock gone
#   nohup            the same closed terminal under nohup -> the run goes on
#                    and keeps its lock, exit 0
#   foreign, empty   the folder's variable holds another path, or none
#                    -> nothing is deleted, and a message says so
#   environment      the caller exports the script's own variable names, and
#                    the run stops before it makes the folder -> not used
#   killed           kill -9 of the script while Nextflow runs, then the same
#                    command -> exit 1, a message names Nextflow's process
#                    group, Nextflow and the lock stay
#   killed-task      then Nextflow alone is killed and its task still runs
#                    -> the same
#   killed-ended     then nothing of it runs -> the run takes the lock and
#                    starts without -resume, exit 0
#   killed-whole     kill -9 of the script alone, and Nextflow goes on to a good
#                    end -> the next run resumes, exit 0
#   restarted        the computer restarted, and a live process has the recorded
#                    process ID and start time now -> the run takes the lock and
#                    starts without -resume, though a table of a good end is there.
#                    Without a machine ID (an empty /etc/machine-id, as in many
#                    containers) nothing tells a restart from another computer:
#                    the run waits, as in other-box
#   other-box        the lock of a run on another computer, whose process ID is
#                    free here -> the run waits and names that computer
#   cut-*            the crash table: the script dies by kill -9 at one point,
#                    and the same command runs again -> exit 0, the same status
#                    rows as a run that nothing cut, a file of the user's as it
#                    was, and -resume, except after a cut while Nextflow ran
#   outdir-*         the same with --outdir: a reader of that folder sees the
#                    cut-off run too, whatever table is in the launch folder,
#                    until the next run clears it
#   two, gone, early two sample folders have a sample of one name and the same
#                    --outdir: only one run gets the folder, also when both look
#                    at it before either says that it is its own
#   mark-*           an explicit -resume after a run that was cut off with
#                    another --outdir -> exit 2
#   claim-*          a signal while the record is written -> no lock stays
#   reused-nextflow, reused-owner   a process that started at another time has
#                    the recorded process ID -> the run takes the lock, exit 0
#   group-record     what run_nextflow's launcher writes into the lock -> the ID
#                    and the start time are both those of Nextflow's process
#
#   bash tests/test_run_all_exit_handler.sh [CHECKOUT]
#       No Docker, no Nextflow, no og: small stand-ins, in a temporary folder.
#       script(1) gives the terminal: without it, or without a free terminal,
#       the terminal cases fail.
#       CHECKOUT defaults to this one. The scripts before the fix fail the
#       child, hangup, foreign, empty, killed, reused and group-record cases.
set -euo pipefail

# A script started with "&" ignores Ctrl-C, and one under nohup ignores HUP. Bash cannot change that for
# itself or for what it starts, so start again with both signals at their defaults.
if [ "$(trap ':' INT HUP; trap -p INT HUP | wc -l | tr -d ' ')" != 2 ] || [ -n "$(trap -p INT HUP)" ]; then
  exec perl -e '$SIG{INT} = $SIG{HUP} = "DEFAULT"; exec @ARGV or die "$ARGV[0]: $!"' "$BASH" "$0" "$@"
fi

FROM=$(cd "${1:-$(dirname "$0")/..}" && pwd)
WORK=$(mktemp -d)
RUN_PID="" OTHER_PID="" SECOND_PID=""
# shellcheck disable=SC2329  # the EXIT handler
cleanup() {
  [ -z "$RUN_PID" ] || kill -KILL -- "-$RUN_PID" 2>/dev/null || true
  [ -z "$OTHER_PID" ] || kill -KILL -- "-$OTHER_PID" 2>/dev/null || true
  [ -z "$SECOND_PID" ] || kill -KILL -- "-$SECOND_PID" 2>/dev/null || true
  rm -rf "$WORK"
}
trap cleanup EXIT
FAILS=0 OPTIONS=()
CO="${WORK}/checkout" BIN="${WORK}/bin"
mkdir -p "${CO}/scripts/lib" "${CO}/bin" "$BIN"
cp "${FROM}/scripts/run-all.sh" "${FROM}/scripts/cyrius-constraints.txt" "${CO}/scripts/"
cp "${FROM}"/scripts/lib/* "${CO}/scripts/lib/"
cp "${FROM}/versions.env" "$CO/"
ln -s "${FROM}/assets" "${CO}/assets"
: > "${CO}/bin/write_manifest.sh"

# The publisher's stand-in: progress copies the status beside the results.
cat > "${CO}/scripts/publish-run.sh" <<'SH'
if [ "$1" = progress ]; then cat "$4" > "$2/logs/run_status.tsv"; fi
if [ "$1" = start ]; then echo "$GENOME_DIR" >> "$2/published-by"; fi
SH
# The first report notes whether the run still has its folder and its lock.
cat > "${CO}/scripts/24-html-report.sh" <<'SH'
S="$GENOME_DIR/$1"
{ ls -d "$S"/logs/.run-status.*/run_status.tsv "$S/.run-all.lock"; grep finished_utc "$S/logs/run_status.tsv"; } > "$S/at-report" 2>/dev/null
exit 0
SH
: > "${CO}/scripts/generate-report.sh"
: > "${CO}/scripts/ownhealth-facts.sh"
printf '#!/bin/sh\nexit 0\n' > "${BIN}/docker"
cp "${FROM}/scripts/ci/fake-docker/java" "$BIN/"
cat > "${BIN}/nextflow" <<'SH'
#!/usr/bin/env bash
[ "${1:-}" != -version ] || { echo "nextflow version ${NXF_VER:-}"; exit 0; }
printf '%s\n' "$*" > ran-with
echo $$ > running
if [ -n "${NF_WAIT:-}" ]; then
  # Like Nextflow, end a moment after TERM. The sleep outlives it, as a task can.
  trap 'sleep 1; ls -d ../.run-all.lock > at-end; exit 143' TERM
  sleep "$NF_WAIT" &
  wait "$!"
fi
# As the pipeline does, the table comes last: one that was cut leaves none.
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nROH\t1\t0\t0\t0\t0\n' > process_status.tsv
exit "${NF_RC:-0}"
SH
chmod +x "${BIN}/docker" "${BIN}/nextflow"

# Read by every bash through BASH_ENV. Only run-all.sh calls the commands the cases look for.
cat > "${WORK}/hook.bash" <<'SH'
# The handler as bash has it registered, run in a child of this shell.
handler_in_child() {
  local handler
  handler=$(trap -p EXIT)
  eval "set -- $handler"
  : > "$GENOME_DIR/hook-ran"
  (eval "$3") || true
}
kill() {
  if [ "$HOOK" = nextflow ] && [ "${FUNCNAME[1]:-}" = run_nextflow ]; then handler_in_child; fi
  builtin kill "$@"
}
before_report() {
  case "$HOOK:$*" in
    reports:*24-html-report.sh*) handler_in_child ;;
    path:*ownhealth-facts.sh*) RUN_ALL_STATUS_DIR=$HOOK_PATH STATUS_STAGE=$HOOK_PATH; : > "$GENOME_DIR/hook-ran" ;;
  esac
}
env() { before_report "$@"; command env "$@"; }
bash() { before_report "$@"; command bash "$@"; }
# HOOK=die:PATTERN: kill -9 of run-all.sh just before the first command of its own that matches PATTERN. term: the same
# with TERM. gate: it waits there until GENOME_DIR/go is made
die_at() {
  # shellcheck disable=SC2053  # a pattern
  if [ "$BASHPID" = "$$" ] && [ ! -e "$GENOME_DIR/hook-ran" ] && [[ "$BASH_COMMAND" == ${HOOK#*:} ]]; then
    : > "$GENOME_DIR/hook-ran"
    case "$HOOK" in
      die:*) builtin kill -KILL "$$" ;;
      term:*) builtin kill -TERM "$$" ;;
      gate:*) while [ ! -e "$GENOME_DIR/go" ]; do sleep 0.1; done ;;
    esac
  fi
}
case "$HOOK:$0" in die:*/run-all.sh | term:*/run-all.sh | gate:*/run-all.sh) set -o functrace; trap die_at DEBUG ;; esac
# HOOK=in-handler: the same inside the EXIT handler, where BASH_COMMAND does not change
awk() {
  if [ "$HOOK" = in-handler ] && [ "${FUNCNAME[1]:-}" = finish_status ]; then : > "$GENOME_DIR/hook-ran"; builtin kill -KILL "$$"; fi
  command awk "$@"
}
SH

# terminal.sh FILE COMMAND...: run it in a terminal of its own, close that once FILE exists, end with its exit status
cat > "${WORK}/terminal.sh" <<'SH'
file=$1 status=${0%/*}/status.$$
shift
set -- "$BASH" "${0%/*}/inside.sh" "$status" "$@"
# util-linux's script takes a command line, macOS's the words.
version=$(script --version 2>/dev/null) || version=""
case "$version" in
  *util-linux*) script -q -c "$(printf '%q ' "$@")" /dev/null < /dev/null & ;;
  *) script -q /dev/null "$@" < /dev/null & ;;
esac
terminal=$!
for ((i = 0; i < 600; i++)); do [ ! -e "$file" ] && kill -0 "$terminal" 2>/dev/null || break; sleep 0.1; done
sleep 0.5
kill -KILL "$terminal"
for ((i = 0; i < 600; i++)); do [ ! -s "$status" ] || exit "$(cat "$status")"; sleep 0.1; done
echo "ERROR: the command did not end after its terminal closed"
exit 99
SH
# inside.sh STATUS COMMAND...: the terminal's own process. It passes HUP on, as a shell does to its jobs.
cat > "${WORK}/inside.sh" <<'SH'
status=$1 rc=0
shift
(exec "$@") <&0 &
job=$!
trap 'kill -HUP "$job"' HUP
# A signal ends wait early: wait again until the command is gone.
while kill -0 "$job" 2>/dev/null; do rc=0; wait "$job" || rc=$?; done
echo "$rc" > "$status"
SH

# start CASE [NAME=VALUE ...]: run-all.sh on one sample in its own process group; CASE.out has the output
start() {
  local name=$1
  shift
  G="${WORK}/${ROOT_NAME:-$name}/genome" S="${WORK}/${ROOT_NAME:-$name}/genome/s1" OUT="${WORK}/${name}.out"
  mkdir -p "${G}/reference" "${S}/vcf"
  : > "${G}/reference/GRCh38_no_alt_analysis_set.fasta"
  printf 'placeholder\n' | tee "${S}/vcf/s1.vcf.gz" > "${S}/vcf/s1.vcf.gz.tbi"
  set -m
  env -i PATH="${BIN}:${PATH}" HOME="$WORK" TMPDIR="$WORK" BASH_ENV="${WORK}/hook.bash" HOOK="" GENOME_DIR="$G" \
    SKIP_VALIDATION=true INPUT=vcf TOOLS=roh EH_CATALOG="${WORK}/no-catalog" "$@" \
    "$BASH" "${CO}/scripts/run-all.sh" s1 female ${OPTIONS[@]+"${OPTIONS[@]}"} > "$OUT" 2>&1 &
  RUN_PID=$!
  set +m
}
finish() { RC=0; wait "$RUN_PID" 2>/dev/null || RC=$?; RUN_PID=""; }
# within SECONDS: end a run that takes longer, as one that waits for a lock does
within() {
  local i
  for ((i = 0; i < $1 * 10; i++)); do kill -0 "$RUN_PID" 2>/dev/null || break; sleep 0.1; done
  if kill -0 "$RUN_PID" 2>/dev/null; then kill -KILL -- "-$RUN_PID" || true; fi
  finish
}
run() { start "$@"; finish; }
# stop SIGNAL [script]: send it once Nextflow runs, to the run's process group as a terminal does, or to the script alone
stop() {
  local i
  for ((i = 0; i < 600; i++)); do
    if [ -s "${S}/nextflow/running" ] || ! kill -0 "$RUN_PID" 2>/dev/null; then break; fi
    sleep 0.1
  done
  if [ "${2:-}" = script ]; then kill "-$1" "$RUN_PID" || true; else kill "-$1" -- "-$RUN_PID" || true; fi
  finish
}
check() {  # check CASE WHAT COMMAND...
  local name=$1 what=$2
  shift 2
  if "$@"; then echo "PASS ${name}: ${what}"
  else FAILS=$((FAILS + 1)); echo "FAIL ${name}: ${what}"; tail -n 12 "$OUT" | sed 's/^/  | /'; fi
}
status_dirs() { find "${S}/logs" -maxdepth 1 -name '.run-status.*' | wc -l | tr -d ' '; }
step() { [ "$(awk -F'\t' '$1 == "step" && $2 == 11 {print $3}' "${S}/logs/run_status.tsv")" = "$1" ]; }
ended() { [ "$(grep -c '^meta.finished_utc' "${S}/logs/run_status.tsv")" -eq 1 ]; }
released() { [ "$(status_dirs)" -eq 0 ] && [ ! -e "${S}/.run-all.lock" ]; }
kept() { [ "$(wc -l < "${S}/at-report")" -eq 2 ] && ! grep -q finished_utc "${S}/at-report"; }
quiet() { ! grep -qE 'Permission denied|No such file|command not found|WARNING: not deleting' "$OUT"; }
nextflow_gone() { ! kill -0 -- "-$(cat "${S}/nextflow/running")" 2>/dev/null; }
stopped() {  # stopped CASE [STATUS]: the run was cut short and cleaned up
  [ -z "${2:-}" ] || check "$1" "exit $2" exits "$2"
  check "$1" "Nextflow and what it started are gone" nextflow_gone
  check "$1" "the lock was held until Nextflow had ended" test -s "${S}/nextflow/at-end"
  check "$1" "the outputs are marked incomplete" test -e "${S}/.owngenome-incomplete"
  check "$1" "step 11 is not finished" step "not finished"
  check "$1" "the end is recorded" ended
  check "$1" "the folder and the lock are gone" released
  nextflow_gone || kill -KILL -- "-$(cat "${S}/nextflow/running")"
}
exits() { [ "$RC" -eq "$1" ]; }

# The hook must have run, or a child case would pass without testing anything.
for case in nextflow reports; do
  run "child-$case" HOOK="$case"
  check "child-$case" "the handler ran in a child" test -e "${G}/hook-ran"
  check "child-$case" "the run kept its status folder and its lock" kept
  check "child-$case" "exit 0" exits 0
  check "child-$case" "step 11 is ok" step ok
  check "child-$case" "the end is recorded once" ended
  check "child-$case" "no error message" quiet
  check "child-$case" "the folder and the lock are gone at the end" released
done

# "<WORK>/one two/genome/...": as separate words, the first is <WORK>/one
printf '#!/bin/sh\n: > "%s/word-was-run"\n' "$WORK" > "${WORK}/one"
chmod +x "${WORK}/one"
ROOT_NAME="one two" run child-space HOOK=nextflow
check child-space "the handler ran in a child" test -e "${G}/hook-ran"
check child-space "no word of the path was run" test ! -e "${WORK}/word-was-run"
check child-space "exit 0" exits 0
check child-space "the folder and the lock are gone at the end" released

for victim in foreign exported; do
  mkdir -p "${WORK}/${victim}-dir/.run-status.AAAAAAAA"
  : > "${WORK}/${victim}-dir/.run-status.AAAAAAAA/keep"
done
run foreign HOOK=path HOOK_PATH="${WORK}/foreign-dir/.run-status.AAAAAAAA"
check foreign "the variable was changed" test -e "${G}/hook-ran"
check foreign "another folder is not deleted" test -e "${WORK}/foreign-dir/.run-status.AAAAAAAA/keep"
check foreign "a message names it" grep -qF "WARNING: not deleting '${WORK}/foreign-dir/.run-status.AAAAAAAA'" "$OUT"
check foreign "the lock is gone" test ! -e "${S}/.run-all.lock"
run empty HOOK=path HOOK_PATH=
check empty "a message says so" grep -qF "WARNING: not deleting ''" "$OUT"
check empty "the lock is gone" test ! -e "${S}/.run-all.lock"

run environment INPUT=none RUN_ALL_STATUS_DIR="${WORK}/exported-dir/.run-status.AAAAAAAA" RUN_ALL_STARTED=true RUN_ALL_PID=1
check environment "exit 2" exits 2
check environment "an exported path is not deleted" test -e "${WORK}/exported-dir/.run-status.AAAAAAAA/keep"
check environment "the lock is gone" test ! -e "${S}/.run-all.lock"
check environment "no message" quiet

run ok
check ok "exit 0" exits 0
check ok "step 11 is ok" step ok
check ok "the end is recorded" ended
check ok "the folder and the lock are gone" released
run failed NF_RC=3
check failed "exit 3" exits 3
check failed "the end is recorded" ended
check failed "the folder and the lock are gone" released
start interrupt NF_WAIT=60
stop INT
stopped interrupt 130
start term NF_WAIT=60
stop TERM script
stopped term 143
start hangup NF_WAIT=60
stop HUP
stopped hangup 129
start hangup-script NF_WAIT=60
stop HUP script
stopped hangup-script 129
in_terminal() { local name=$1 wait=$2; shift 2; run "$name" NF_WAIT="$wait" "$BASH" "${WORK}/terminal.sh" "${WORK}/${name}/genome/s1/nextflow/running" "$@"; }
in_terminal terminal 60
stopped terminal 129
# shellcheck disable=SC2016  # the inner bash expands them
in_terminal terminal-tee 60 bash -c '"$@" 2>&1 | tee "$0"' "${WORK}/tee.log"
# The shell that ran the pipe is gone at once: wait for the run itself.
for ((i = 0; i < 300; i++)); do [ -e "${S}/.run-all.lock" ] || break; sleep 0.1; done
stopped terminal-tee
# shellcheck disable=SC2016
in_terminal nohup 4 bash -c 'exec nohup "$@" > "$0" 2>&1' "${WORK}/nohup.log"
check nohup "exit 0" exits 0
check nohup "step 11 is ok" step ok
check nohup "the run kept its status folder and its lock" kept
check nohup "the outputs are not marked incomplete" test ! -e "${S}/.owngenome-incomplete"
check nohup "the folder and the lock are gone" released

# The three runs share one sample, so the second and third find the first one's lock.
ROOT_NAME=killed start killed NF_WAIT=60
stop KILL script
group=$(cat "${S}/nextflow/running")
refused() {  # refused CASE: the lock stays with the killed run's Nextflow
  check "$1" "exit 1" exits 1
  check "$1" "a message names Nextflow's process group" grep -qF "kill -- -${group}" "$OUT"
  check "$1" "it still runs" kill -0 -- "-${group}"
  check "$1" "the lock still names it" grep -q "^${group} " "${S}/.run-all.lock/nextflow"
}
ROOT_NAME=killed start killed
within 30
refused killed
kill -KILL "$group"
ROOT_NAME=killed start killed-task
within 30
refused killed-task
kill -KILL -- "-${group}" 2>/dev/null || true
ROOT_NAME=killed start killed-ended
within 30
check killed-ended "exit 0" exits 0
check killed-ended "the folder and the lock are gone" test ! -e "${S}/.run-all.lock"
# Nobody marked the outputs of the killed run, so the next one has to find out by itself.
resumed() { grep -q -- ' -resume ' "${S}/nextflow/ran-with"; }
restarted() { ! resumed && grep -q 'Restarting s1 without -resume' "$OUT"; }
settled() { [ ! -e "${S}/nextflow/open-run" ] && [ ! -e "${S}/.owngenome-incomplete" ]; }
check killed-ended "it starts without -resume and says so" restarted
check killed-ended "nothing marks the outputs any more" settled

ROOT_NAME=whole start killed-whole NF_WAIT=3
stop KILL script
group=$(cat "${S}/nextflow/running")
for ((i = 0; i < 300; i++)); do kill -0 -- "-${group}" 2>/dev/null || break; sleep 0.1; done
check killed-whole "Nextflow went on to its end" test -s "${S}/nextflow/process_status.tsv"
ROOT_NAME=whole start killed-whole
within 30
check killed-whole "exit 0" exits 0
check killed-whole "it resumes" resumed
check killed-whole "nothing marks the outputs any more" settled

set -m
sleep 300 &
OTHER_PID=$!
set +m
for case in nextflow owner; do
  mkdir -p "${WORK}/reused-${case}/genome/s1/.run-all.lock"
  # No process has the first ID: Linux and macOS stop below it.
  owner=99999999
  [ "$case" = nextflow ] || owner=$OTHER_PID
  echo "$owner" > "${WORK}/reused-${case}/genome/s1/.run-all.lock/pid"
  echo 1 > "${WORK}/reused-${case}/genome/s1/.run-all.lock/start"
  [ "$case" = owner ] || echo "$OTHER_PID 1" > "${WORK}/reused-${case}/genome/s1/.run-all.lock/nextflow"
  start "reused-$case"
  within 30
  check "reused-$case" "exit 0" exits 0
  check "reused-$case" "the folder and the lock are gone" released
  check "reused-$case" "the other process still runs" kill -0 "$OTHER_PID"
done

# shellcheck disable=SC2016  # the inner bash expands them
here=$("$BASH" -c '. "$1/scripts/lib/common.sh"; lock_host' _ "$FROM" 2>/dev/null) || here=""
# shellcheck disable=SC2016
other_start=$("$BASH" -c '. "$1/scripts/lib/common.sh"; process_start "$2"' _ "$FROM" "$OTHER_PID")
# left_lock CASE HOST PID START: the lock of an earlier run
left_lock() {
  local lock="${WORK}/$1/genome/s1/.run-all.lock"
  mkdir -p "$lock" "${lock%/*}/nextflow"
  echo "$2" > "${lock}/host"
  echo "$4" > "${lock}/start"
  echo "$3" > "${lock}/pid"
}
left_lock restarted "an-earlier-boot ${here#* }" "$OTHER_PID" "$other_start"
printf 'run\tr1\nhost\t%s\noutdir\t%s\nend\n' "an-earlier-boot ${here#* }" "${WORK}/restarted/genome" > "${WORK}/restarted/genome/s1/nextflow/open-run"
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nROH\t1\t0\t0\t0\t0\n' > "${WORK}/restarted/genome/s1/nextflow/process_status.tsv"
# waits CASE PID NAME: the lock of PID on the computer NAME is not judged from here
waits() {
  check "$1" "the run waits and names the computer" grep -q "held by process $2 on $3" "$OUT"
  check "$1" "it says how to remove the lock" grep -qF "rm -r \"${S}/.run-all.lock\"" "$OUT"
  check "$1" "the lock is still that run's" grep -qx "$2" "${S}/.run-all.lock/pid"
  check "$1" "Nextflow did not start" test ! -e "${S}/nextflow/ran-with"
}
start restarted
# The file decides, not lock_host: the test must see it when that misses an ID.
if [ -e /proc/sys/kernel/random/boot_id ] && ! grep -qE '^[0-9a-f]{32}' /etc/machine-id 2>/dev/null; then
  echo "NOTE restarted: no machine ID here, so the lock must stay until the user removes it"
  within 8
  waits restarted "$OTHER_PID" "${here##* }"
else
  echo "NOTE restarted: this computer has a machine ID, so the run must clear the lock by itself"
  within 30
  check restarted "exit 0" exits 0
  check restarted "a message says why the lock is stale" grep -q 'this computer restarted since process' "$OUT"
  check restarted "it starts without -resume and says so" restarted
  check restarted "the folder and the lock are gone" released
  check restarted "nothing marks the outputs any more" settled
fi
left_lock other-box "a-boot none 0123456789ab other-box" 99999999 1
start other-box
within 8
waits other-box 99999999 other-box

# The crash table. A column of times is all that may differ from the run that nothing cut.
rows() { grep '^step' "${S}/logs/run_status.tsv" | sort; }
ROOT_NAME=ok start uncut
within 60
whole=$(rows)
# cut POINT PATTERN RESUME: die at POINT, run again, compare
cut() {
  local name="cut-$1"
  mkdir -p "${WORK}/${name}/genome/s1/roh"
  echo mine > "${WORK}/${name}/genome/s1/roh/mine.txt"
  ROOT_NAME=$name start "$name" HOOK="$2"
  within 60
  check "$name" "the script died there" test "$RC" -eq 137 -a -e "${G}/hook-ran"
  ROOT_NAME=$name start "${name}-again"
  within 60
  check "$name" "exit 0" exits 0
  check "$name" "the status is that of a whole run" test "$(rows)" = "$whole"
  check "$name" "the end is recorded once" ended
  check "$name" "the lock is gone" test ! -e "${S}/.run-all.lock"
  check "$name" "nothing marks the outputs any more" settled
  check "$name" "the user's file is as it was" grep -qx mine "${S}/roh/mine.txt"
  if [ "$3" = resume ]; then check "$name" "it resumes" resumed; else check "$name" "it starts without -resume and says so" restarted; fi
}
cut after-lock 'die:trap finish_status EXIT' resume
cut before-status 'die:STATUS=*' resume
cut before-pipeline 'die:open_run_begin *' resume
cut at-launch 'die:*run_nextflow *' fresh
# shellcheck disable=SC2016  # the command as run-all.sh has it
cut after-pipeline 'die:open_run_end "$S"' resume
cut at-report 'die:*24-html-report.sh*' resume
cut at-end in-handler resume

# With --outdir the results are elsewhere, and their readers look only there.
RESULTS="${WORK}/results"
OPTIONS=(--outdir "$RESULTS")
# readable: a step would read the results in --outdir
# shellcheck disable=SC2016  # the inner bash expands them
readable() { "$BASH" -c '. "$1/scripts/lib/common.sh"; require_complete_pipeline_outputs "$2" s1' _ "$CO" "$RESULTS" >> "$OUT" 2>&1; }
refuses() { ! readable && grep -q "Outputs may be incomplete: the last run was cut off .*See ${RESULTS}/s1/.owngenome-open-run" "$OUT"; }
ROOT_NAME=outdir start outdir-killed NF_WAIT=60
stop KILL script
check outdir-killed "a reader waits for nothing while Nextflow still writes" readable
kill -KILL -- "-$(cat "${S}/nextflow/running")"
check outdir-killed "a reader of --outdir refuses the results" refuses
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\n' > "${S}/nextflow/process_status.tsv"
check outdir-killed "a table with no task in it is no proof of a good end" refuses
printf 'ROH\t0\t0\t0\t0\t0\n' >> "${S}/nextflow/process_status.tsv"
check outdir-killed "nor is one whose processes had no task" refuses
printf 'ROH\t1\t0\t0\t0\t0\nMITO_VARIANTS\t1\t0\t0\t0\t0\n' > "${S}/nextflow/rows"
{ printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\n'; cat "${S}/nextflow/rows"; } > "${S}/nextflow/process_status.tsv"
check outdir-killed "nor is one without the last part of step 20" refuses
printf 'MITO_VARIANTS_ANNOTATE\t0\t1\t0\t0\t0\n' >> "${S}/nextflow/process_status.tsv"
check outdir-killed "one with every part of it is" readable
rm "${S}/nextflow/process_status.tsv" "${S}/nextflow/rows"
ROOT_NAME=outdir start outdir-again
within 60
check outdir-again "exit 0" exits 0
check outdir-again "it starts without -resume and says so" restarted
check outdir-again "a reader takes the results" readable
check outdir-again "nothing marks them any more" test -z "$(find "${RESULTS}/s1" "${S}/nextflow" -name '.owngenome-*' -o -name open-run)"

# A second sample folder with a sample of that name starts with the same --outdir. It looks at the folder before the
# first one says that it is its own, and goes on after that. Only one of the two may write there.
# second_at_gate NAME: start the second one and wait until it has looked
second_at_gate() {
  ROOT_NAME=$1-b start "$1-b" HOOK='gate:OWNGENOME_RUN_ID=*'
  B_S=$S B_G=$G B_OUT=$OUT SECOND_PID=$RUN_PID RUN_PID=""
  for ((i = 0; i < 600; i++)); do [ ! -e "${B_G}/hook-ran" ] || break; sleep 0.1; done
}
# second_goes_on [PID]: let it go on, and wait for its end. PID: the first one, which still runs
second_goes_on() {
  : > "${B_G}/go"
  RUN_PID=$SECOND_PID SECOND_PID=${1:-} OUT=$B_OUT S=$B_S G=$B_G
  within 30
}
# not_started CASE: what the second one leaves
not_started() {
  check "$1" "the second one stops, exit 1" exits 1
  check "$1" "its Nextflow did not start" test ! -e "${S}/nextflow/ran-with"
  check "$1" "it leaves no record and no lock of its own" test -z "$(find "$S" "${RESULTS}/s1" -name open-run -o -name '*.lock')"
  check "$1" "the published report is still the first one's" test "$(cat "${RESULTS}/s1/published-by")" = "${WORK}/$1-a/genome"
  check "$1" "so is the record" grep -q "^sample.*/$1-a/genome/s1$" "${RESULTS}/s1/.owngenome-open-run"
}
RESULTS="${WORK}/results-two"
OPTIONS=(--outdir "$RESULTS")
second_at_gate two
ROOT_NAME=two-a start two-a NF_WAIT=8
A_PID=$RUN_PID A_S=$S A_G=$G A_OUT=$OUT
for ((i = 0; i < 600; i++)); do [ ! -s "${S}/nextflow/running" ] || break; sleep 0.1; done
second_goes_on "$A_PID"
not_started two
check two "a message names the first one" grep -q "ERROR: The run of .*/two-a/genome/s1 writes to ${RESULTS}/s1 now" "$OUT"
RUN_PID=$A_PID SECOND_PID="" S=$A_S G=$A_G OUT=$A_OUT
within 60
check two "the first one ends well, exit 0" exits 0
check two "nothing marks the results" test -z "$(find "${RESULTS}/s1" -name '.owngenome-*')"
# The first one is cut off before the second one goes on: the record stays, and the next run starts from the beginning.
RESULTS="${WORK}/results-cut"
OPTIONS=(--outdir "$RESULTS")
second_at_gate gone
ROOT_NAME=gone-a start gone-a NF_WAIT=60
stop KILL script
kill -KILL -- "-$(cat "${S}/nextflow/running")"
second_goes_on
not_started gone
check gone "a message says that it was cut off" grep -q "ERROR: A run of .*/gone-a/genome/s1 .* was cut off" "$OUT"
ROOT_NAME=gone-b start gone-again
within 60
check gone "the next run ends well, exit 0" exits 0
check gone "it starts without -resume and says so" restarted
check gone "nothing marks the results" test -z "$(find "${RESULTS}/s1" "${S}/nextflow" -name '.owngenome-*' -o -name open-run)"
# A run that stops before its Nextflow starts gives the folder back.
RESULTS="${WORK}/results-early"
OPTIONS=(--outdir "$RESULTS")
start early HOOK='term:set_aside_steps *'
within 30
check early "it stopped there" test -e "${G}/hook-ran" -a ! -e "${S}/nextflow/ran-with"
check early "no record stays" test -z "$(find "${RESULTS}/s1" "$S" -name '.owngenome-*' -o -name open-run -o -name '*.lock')"

# The mark is in one --outdir and the next run has another one, or none: -resume would use the same cache.
RESULTS="${WORK}/results-mark"
OPTIONS=(--outdir "$RESULTS")
ROOT_NAME=mark start mark NF_WAIT=60
stop KILL script
kill -KILL -- "-$(cat "${S}/nextflow/running")"
rm "${S}/nextflow/ran-with"
for option in -resume -resume=an-id; do
  OPTIONS=("$option")
  ROOT_NAME=mark start "mark$option"
  within 60
  check "mark$option" "exit 2" exits 2
  check "mark$option" "Nextflow did not start" test ! -e "${S}/nextflow/ran-with"
  check "mark$option" "a message says why" grep -q '^ERROR: .*without -resume' "$OUT"
done
OPTIONS=()
ROOT_NAME=mark start mark-plain
within 60
check mark-plain "exit 0" exits 0
check mark-plain "it starts without -resume and says so" restarted

# The lock under which the record is looked at and written: a signal releases it, and one that a kill left is taken over.
# claim SIGNAL: stop a claim just before it writes
for signal in TERM INT HUP KILL; do
  name="claim-$signal" OUT="${WORK}/claim-${signal}.out"
  DIR="${WORK}/${name}"
  mkdir -p "${DIR}/a/s1" "${DIR}/b/s1"
  # shellcheck disable=SC2016  # the inner bash expands them
  CLAIM='. "$1/scripts/lib/common.sh"; [ -z "${AT:-}" ] || mv() { : > "$AT"; sleep 20; }; open_run_claim "$2" "$3" "$4"'
  set -m
  AT="${DIR}/at" "$BASH" -c "$CLAIM" _ "$CO" "${DIR}/a/s1" run-a "${DIR}/out" > "$OUT" 2>&1 &
  RUN_PID=$! CLAIM_PID=$!
  set +m
  for ((i = 0; i < 100; i++)); do [ ! -e "${DIR}/at" ] || break; sleep 0.1; done
  check "$name" "the claim has the lock" test -d "${DIR}/out/s1/.owngenome-open-run.lock"
  kill "-$signal" -- "-$RUN_PID"
  finish
  # The claim is a subshell, which can end after its parent.
  for ((i = 0; i < 100; i++)); do kill -0 -- "-$CLAIM_PID" 2>/dev/null || break; sleep 0.1; done
  if [ "$signal" = KILL ]; then check "$name" "the lock stays" test -d "${DIR}/out/s1/.owngenome-open-run.lock"
  else check "$name" "the lock is gone" test ! -e "${DIR}/out/s1/.owngenome-open-run.lock"; fi
  RC=0
  "$BASH" -c "$CLAIM" _ "$CO" "${DIR}/b/s1" run-b "${DIR}/out" >> "$OUT" 2>&1 || RC=$?
  check "$name" "the next claim gets the folder" exits 0
  check "$name" "the record is its own, and no lock stays" test "$(sed -n '1s/run.//p' "${DIR}/out/s1/.owngenome-open-run") $(find "${DIR}/out/s1" -name '*.lock' | wc -l | tr -d ' ')" = "run-b 0"
done
OPTIONS=()

# Only another start time says that the number of a process went to a new one. The first process of a killed run's
# Nextflow can end just when the lock is looked at, and ps can give no answer, now or when the run wrote its lock. A task
# of that Nextflow, or the run itself, still runs, so the lock stays.
kill -KILL -- "-$OTHER_PID"
wait "$OTHER_PID" 2>/dev/null || true
for case in first-ends no-answer not-recorded other-start owner-no-answer owner-other-start; do
  LOCK="${WORK}/${case}.lock" OUT="${WORK}/start-${case}.out"
  mkdir "$LOCK"
  set -m
  # shellcheck disable=SC2016  # the inner bash expands it
  "$BASH" -c 'sleep 300 & : > "$1"; wait' _ "${LOCK}.up" &
  OTHER_PID=$!
  set +m
  for ((i = 0; i < 100; i++)); do [ ! -e "${LOCK}.up" ] || break; sleep 0.1; done
  was=before
  case "$case" in not-recorded | *other-start) now=now ;; *) now="" ;; esac
  [ "$case" != not-recorded ] || was=""
  case "$case" in
    owner*) echo "$OTHER_PID" > "${LOCK}/pid"; echo "$was" > "${LOCK}/start" ;;
    *) echo 99999999 > "${LOCK}/pid"; echo "$OTHER_PID $was" > "${LOCK}/nextflow" ;;
  esac
  RC=0
  # shellcheck disable=SC2016  # the inner bash expands them
  CASE=$case NOW=$now LOCK_NOWAIT=true "$BASH" -c '. "$1/scripts/lib/common.sh"
    process_start() {
      if [ "$CASE" = first-ends ]; then kill -KILL "$1"; fi
      [ -z "$NOW" ] || echo "$NOW"
    }
    lock_acquire "$2"' _ "$FROM" "$LOCK" > "$OUT" 2>&1 || RC=$?
  case "$case" in
    *other-start)
      check "$case" "the lock is taken over" exits 0
      check "$case" "it is the new run's" grep -qvx -e 99999999 -e "$OTHER_PID" "${LOCK}/pid" ;;
    *)
      check "$case" "the lock is not taken" exits 1
      check "$case" "it is the run's as before" grep -qx -e 99999999 -e "$OTHER_PID" "${LOCK}/pid"
      case "$case" in owner*) said="is held by process ${OTHER_PID}[.]" ;; *) said="its Nextflow (process group ${OTHER_PID}) still runs" ;; esac
      check "$case" "a message says who runs" grep -q "$said" "$OUT" ;;
  esac
  check "$case" "the task still runs" kill -0 -- "-$OTHER_PID"
  kill -KILL -- "-$OTHER_PID"
  wait "$OTHER_PID" 2>/dev/null || true
done
OTHER_PID=""
# A run that gets no answer at its end still knows its own lock.
# shellcheck disable=SC2016  # the inner bash expands them
"$BASH" -c '. "$1/scripts/lib/common.sh"; lock_acquire "$2"; process_start() { :; }; lock_release "$2"' _ "$FROM" "${WORK}/own.lock" > "$OUT" 2>&1
check own-no-answer "the lock is gone" test ! -e "${WORK}/own.lock"

# A stand-in for process_start prints the ID it is asked for: the real start times of the launcher and of a child it just
# forked are often equal, so they do not show which process was read.
# launch_nextflow runs in a background subshell, as in run_nextflow, so that $$ is not Nextflow's ID either.
OUT="${WORK}/group-record.out"
mkdir "${WORK}/group-record"
# shellcheck disable=SC2016  # the inner bash expands them
(cd "${WORK}/group-record" && PATH="${BIN}:${PATH}" NEXTFLOW_GROUP_FILE="${WORK}/group-record/nextflow" "$BASH" -c '
  . "$1"
  process_start() { echo "start-of-$1"; }
  (launch_nextflow . run "") & wait "$!"' _ "${FROM}/scripts/lib/nextflow-watchdog.sh") > "$OUT" 2>&1 || true
launched=$(cat "${WORK}/group-record/running" 2>/dev/null) || launched=none
cat "${WORK}/group-record/nextflow" >> "$OUT" 2>/dev/null || true
check group-record "the ID and the start time are of Nextflow's process" \
  grep -qx "${launched} start-of-${launched}" "${WORK}/group-record/nextflow"

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "run-all.sh's EXIT handler acts once, in the script itself, on its own status folder."
