#!/usr/bin/env bash
# scripts/ci/quarantine.sh and tests/quarantine.tsv: the real list passes
# today; a row past its expiry date is red (the control that the expiry
# check cannot fail silently), and so are a row that expires too far ahead,
# a malformed row, a kind no runner skips and a test file that does not
# exist, a test in a subfolder, a test listed twice and a day the calendar
# lacks; skip prints the unit test files the Guard loop leaves out, and
# refuses an expired list itself.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
Q="${REPO}/scripts/ci/quarantine.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
failed=0
H=$'test_id\towner\tissue\texpires\treason'
# expect DESC 0|1 TODAY ROW...: check on a list of the ROWs exits as said.
expect() {
  local desc=$1 want=$2 today=$3 rc=0
  shift 3
  { echo "$H"; for r in "$@"; do printf '%b\n' "$r"; done; } > "${T}/q.tsv"
  QUARANTINE_LIST="${T}/q.tsv" "$Q" check --today "$today" > "${T}/out" 2>&1 || rc=$?
  if { [ "$want" = 0 ] && [ "$rc" -eq 0 ]; } || { [ "$want" = 1 ] && [ "$rc" -ne 0 ]; }; then echo "PASS: ${desc}"
  else echo "FAIL: ${desc} (exit ${rc})"; cat "${T}/out"; failed=1; fi
}

if out=$("$Q" check 2>&1); then echo "PASS: tests/quarantine.tsv passes today: ${out}"; else echo "$out"; echo "FAIL: tests/quarantine.tsv passes today"; failed=1; fi

ROW='unit:tests/test_release.sh\tGeiserX\t#1\t2026-12-20\tflaky, https://github.com/GeiserX/OwnGenome/actions/runs/1'
expect "an empty list passes" 0 2026-12-10
expect "a row before its expiry passes" 0 2026-12-10 "$ROW"
expect "a row on its last day passes" 0 2026-12-20 "$ROW"
expect "a row past its expiry is red" 1 2026-12-21 "$ROW"
expect "a row that expires more than 30 days ahead is red" 1 2026-11-01 "$ROW"
expect "a rust: row is red (no runner skips it yet)" 1 2026-12-10 'rust:og_setup::child::reaped\tGeiserX\t#1\t2026-12-20\tflaky'
expect "a test file that does not exist is red" 1 2026-12-10 'unit:tests/test_no_such_file.sh\tGeiserX\t#1\t2026-12-20\tflaky'
expect "a row with four fields is red" 1 2026-12-10 'unit:tests/test_release.sh\tGeiserX\t#1\t2026-12-20'
expect "an issue that is neither #N nor a URL is red" 1 2026-12-10 'unit:tests/test_release.sh\tGeiserX\tsoon\t2026-12-20\tflaky'
expect "a date that is not a date is red" 1 2026-12-10 'unit:tests/test_release.sh\tGeiserX\t#1\t2026-13-40\tflaky'
expect "a chrome: row is red (no runner skips it yet)" 1 2026-12-10 'chrome:render-wait\tGeiserX\t#1\t2026-12-20\tflaky'
expect "a unit test in a subfolder is red (Guard's loop never runs it)" 1 2026-12-10 'unit:tests/test_sub/x.sh\tGeiserX\t#1\t2026-12-20\tflaky'
# No such file exists, so the row is red as missing too: the message must say why.
if grep -q 'not one in a subfolder' "${T}/out"; then echo "PASS: and it says the file is in a subfolder"; else echo "FAIL: a subfolder row is not refused as one: $(cat "${T}/out")"; failed=1; fi
expect "a test listed twice is red" 1 2026-12-10 "$ROW" "$ROW"
expect "an owner that is no GitHub login is red" 1 2026-12-10 'unit:tests/test_release.sh\t-bad owner\t#1\t2026-12-20\tflaky'
expect "a row with an empty field is red" 1 2026-12-10 'unit:tests/test_release.sh\t\t#1\t2026-12-20\tflaky'
expect "a day the calendar lacks (2026-02-30) is red" 1 2026-02-20 'unit:tests/test_release.sh\tGeiserX\t#1\t2026-02-30\tflaky'
expect "control: the last day of February (2026-02-28) passes" 0 2026-02-20 'unit:tests/test_release.sh\tGeiserX\t#1\t2026-02-28\tflaky'
expect "a --today the calendar lacks is red" 1 2026-02-30 "$ROW"
printf 'test_id\towner\tissue\texpiry\treason\n' > "${T}/q.tsv"
if QUARANTINE_LIST="${T}/q.tsv" "$Q" check --today 2026-12-10 > /dev/null 2>&1; then echo "FAIL: a wrong header passes"; failed=1; else echo "PASS: a wrong header is red"; fi

# skip checks the list itself, against the real today: a row that expires
# in 10 days is skipped, one that expired yesterday makes skip fail and
# print nothing, so no caller can skip on an expired row.
day() { date -u -d "$1 days" +%Y-%m-%d 2> /dev/null || date -u -v"$1"d +%Y-%m-%d; }
skip_row() { printf 'unit:tests/test_release.sh\tGeiserX\t#1\t%s\tflaky\n' "$1"; }
{ echo "$H"; skip_row "$(day +10)"; } > "${T}/q.tsv"
got=$(QUARANTINE_LIST="${T}/q.tsv" "$Q" skip unit)
if [ "$got" = tests/test_release.sh ]; then echo "PASS: skip unit prints the file the Guard loop leaves out"; else echo "FAIL: skip unit printed '${got}'"; failed=1; fi
{ echo "$H"; skip_row "$(day -1)"; } > "${T}/q.tsv"
rc=0; got=$(QUARANTINE_LIST="${T}/q.tsv" "$Q" skip unit 2> /dev/null) || rc=$?
if [ "$rc" -ne 0 ] && [ -z "$got" ]; then echo "PASS: skip on an expired row fails and skips nothing"; else echo "FAIL: skip on an expired row gave exit ${rc} and '${got}'"; failed=1; fi
exit "$failed"
