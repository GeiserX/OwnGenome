#!/usr/bin/env bash
# PRS (modules/local/prs/main.nf) and step 25 (scripts/25-prs.sh) tell a
# pgsc_calc task killed for memory from any other failure by pgsc_calc's log:
# PRS then exits 137, which Nextflow retries with twice the memory.
#
# With its trace on, Nextflow runs a memory watcher beside the program, and its
# wrapper stops the watcher in an ERR trap. When the kernel kills both, the kill
# in the trap fails and the task ends in 1, not 137 (#2138). A wrapper of that
# shape runs here for real, with SIGKILL sent to the program and the watcher.
# The awk line of each file, taken from the file, reads the logs.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
is() { if [ "$2" = "$3" ]; then echo "ok:   $1"; else echo "FAIL: ${1}: got '${2}', want '${3}'"; FAILS=$((FAILS + 1)); fi; }

# --- Nextflow's wrapper (nxf_trace_linux, 26.10): the watcher and the ERR trap -------------
cat > "${WORK}/.command.run" <<'SH'
set -e
watcher() { while true; do sleep 0.1; done; }
nxf_trace() {
    trap 'kill $mem_proc' ERR
    /bin/bash -euo pipefail .command.sh &
    local task=$!
    watcher &
    mem_proc=$!
    echo "$task $mem_proc" > pids.tmp; mv pids.tmp pids
    wait $task
    kill $mem_proc
}
nxf_trace
SH
# exec: a sleep left behind by the killed bash would hold the output until it ends.
printf 'exec sleep 20\n' > "${WORK}/.command.sh"
# wrapped KILL: the exit status of the wrapper after SIGKILL to the program
# (one), or to the watcher and then the program (both). Its error output is in err.KILL.
wrapped() {
  local rc=0 p task mem
  cd "$WORK"
  rm -f pids
  /bin/bash .command.run 2> "err.$1" &
  p=$!
  until [ -e pids ]; do sleep 0.05; done
  read -r task mem < pids
  if [ "$1" = both ]; then kill -9 "$mem"; sleep 0.3; fi
  kill -9 "$task"
  wait "$p" 2>/dev/null || rc=$?
  echo "$rc"
}
is "the program killed alone: the task ends in 137" "$(wrapped one)" 137
is "the program and the watcher killed: the task ends in 1" "$(wrapped both)" 1
cat "${WORK}/err.both"

# --- what pgsc_calc's log says -------------------------------------------------------------
# report FILE STATUS ERR: Nextflow's report of a failed task, with its error output.
report() {
  {
    echo "[ab/123456] Submitted process > PGSCATALOG_PGSCCALC:PGSCCALC:INPUT_CHECK:FORMAT_SCOREFILES (1)"
    echo "ERROR ~ Error executing process > 'PGSCATALOG_PGSCCALC:PGSCCALC:INPUT_CHECK:FORMAT_SCOREFILES (1)'"
    echo
    echo "Caused by:"
    echo "  Process \`PGSCATALOG_PGSCCALC:PGSCCALC:INPUT_CHECK:FORMAT_SCOREFILES (1)\` terminated with an error exit status ($2)"
    echo
    echo "Command exit status:"
    echo "  $2"
    echo
    echo "Command error:"
    sed 's/^/  /' "$3"
  } > "${WORK}/$1"
}
report both 1 "${WORK}/err.both"
report one 137 "${WORK}/err.one"
echo "concurrent.futures.process.BrokenProcessPool: A process in the process pool was terminated abruptly" > "${WORK}/e"
report pool 1 "${WORK}/e"
# The line of a Linux container, where the wrapper has its full path.
printf '%s\n' "/w/ab/123456/.command.run: line 171:    45 Killed                  /bin/bash -euo pipefail /w/ab/123456/.command.sh" \
  "/w/ab/123456/.command.run: line 1: kill: (46) - No such process" > "${WORK}/e"
report linux 1 "${WORK}/e"
printf '/w/ab/123456/.command.sh: line 9:    77 Killed                  pgscatalog-match --threads 2\n' > "${WORK}/e"
report script 1 "${WORK}/e"
printf '%s\n' "ValueError: Killed is not a chromosome name" "/w/ab/123456/.command.sh: line 9: pgscatalog-format: command not found" > "${WORK}/e"
report ordinary 1 "${WORK}/e"
{
  echo "[ab/123456] NOTE: Process \`FORMAT_SCOREFILES (1)\` terminated with an error exit status (137) -- Execution is retried (1)"
  cat "${WORK}/ordinary"
} > "${WORK}/retried"

# condition FILE: the awk program that decides, Groovy escapes undone in main.nf.
condition() { sed -n "s/^ *\(el\)\{0,1\}if awk '\(.*Execution is retried.*\)' .*; then\$/\2/p" "$1"; }
condition "${REPO}/scripts/25-prs.sh" > "${WORK}/step25.awk"
condition "${REPO}/modules/local/prs/main.nf" | sed 's/\\\\/\\/g' > "${WORK}/PRS.awk"
is "PRS and step 25 use the same condition" "$(cat "${WORK}/PRS.awk")" "$(cat "${WORK}/step25.awk")"
for who in PRS step25; do
  is "${who}: one condition found" "$(grep -c . "${WORK}/${who}.awk")" 1
  for c in one:yes both:yes pool:yes linux:yes script:yes ordinary:no retried:no; do
    got=no
    if awk -f "${WORK}/${who}.awk" "${WORK}/${c%:*}"; then got=yes; fi
    is "${who}: a kill for memory in the log '${c%:*}'" "$got" "${c#*:}"
  done
done

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "PASS: a pgsc_calc task killed for memory is known by its log, whatever its exit status"
