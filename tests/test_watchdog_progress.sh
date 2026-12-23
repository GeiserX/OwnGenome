#!/usr/bin/env bash
# The watchdog of run-all.sh reads Nextflow's log with awk, and stops a run
# that makes no progress. The awk of macOS refuses a comparison after print
# without brackets (print a == b ? c : d), so on a Mac the watchdog saw no
# progress at all. This runs nextflow_progress with every awk of this machine,
# on a Mac the system's own. Linux has no awk that refuses the form, so there
# the second part finds it in the text of the scripts.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# shellcheck source=../scripts/lib/nextflow-watchdog.sh
. "${REPO}/scripts/lib/nextflow-watchdog.sh"
fails=0
check() { if [ "$2" = "$3" ]; then echo "PASS $1"; else echo "FAIL $1: expected '$2', got '$3'"; fails=$((fails + 1)); fi; }

: > "${work}/empty.log"
cat > "${work}/run.log" <<'LOG'
Dec-01 10:00:00.000 [main] INFO  nextflow.Script - OwnGenome max_time milliseconds: 7200000
Dec-01 10:00:01.000 [Task submitter] INFO  nextflow.Session - [ab/123456] Submitted process > ALIGN (s1)
Dec-01 10:00:02.000 [Task submitter] INFO  nextflow.Session - [cd/654321] Submitted process > CALL (s1)
LOG
tried=0
for a in /usr/bin/awk awk gawk mawk original-awk; do
  bin=$(command -v "$a") || continue
  tried=$((tried + 1))
  awk() { "$bin" "$@"; }
  check "${bin}: an empty log" $'0\nnone recorded\n0' "$(nextflow_progress "${work}/empty.log" 2>&1)"
  # The two tasks come in any order.
  check "${bin}: two tasks started" $'3\n7200000\nab/123456\ncd/654321\nALIGN (s1), CALL (s1)' \
    "$(nextflow_progress "${work}/run.log" 2>&1 | awk '
      NR == 2 { names = $0 == "CALL (s1), ALIGN (s1)" ? "ALIGN (s1), CALL (s1)" : $0; next }
      NR == 4 { first = $0; next }
      NR == 5 { print (first < $0 ? first "\n" $0 : $0 "\n" first); next } { print } END { print names }')"
  unset -f awk
done
[ "$tried" -gt 0 ] || { echo "FAIL no awk found"; exit 1; }

# offenders FILE...: the lines with a comparison after print and no bracket before it.
offenders() { grep -nE '(^|[^[:alnum:]_.-])printf?[[:space:]]+[^](;}|]*(==|!=|<=|>=)' "$@" /dev/null || true; }
# shellcheck disable=SC2016  # the text of an awk program
printf '%s\n' 'print a == "" ? "x" : a' 'print (a == "" ? "x" : a)' 'print a; if (b == c) d++' > "${work}/planted"
check "the search finds the planted line only" 1 "$(offenders "${work}/planted" | wc -l | tr -d ' ')"
files=()
while IFS= read -r f; do files+=("${REPO}/${f}"); done < <(git -C "$REPO" ls-files 'scripts/*.sh' 'scripts/*.awk' 'modules/*.nf' 'workflows/*.nf' main.nf)
[ "${#files[@]}" -gt 50 ] || { echo "FAIL only ${#files[@]} files to search"; exit 1; }
check "no script has the form that macOS refuses" "" "$(offenders "${files[@]}")"
echo "${fails} failure(s)"
[ "$fails" -eq 0 ]
