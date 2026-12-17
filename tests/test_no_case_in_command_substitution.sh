#!/usr/bin/env bash
# macOS's /bin/bash 3.2 cannot parse a case statement inside $(...) whose
# pattern has no opening parenthesis: `$(case "$X" in a | b) echo y ;; esac)`
# fails at run time with "syntax error near unexpected token `newline'",
# though `bash -n` and Linux's bash 5 accept it. scripts/03d-octopus.sh did
# that and failed every run on a Mac. This test finds such a line in every
# shell script of the repo, then checks a planted one is found.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
# $(case ... in PATTERN) with PATTERN not starting with "(".
PATTERN='\$\(case [^)]* in +[^ (][^)]*\)'
bad=$(cd "$REPO" && git ls-files '*.sh' 'bin/*' 'scripts/*' | sort -u |
  while read -r f; do
    # This file holds the pattern on purpose: its comments and the planted control.
    [ "$f" = tests/test_no_case_in_command_substitution.sh ] && continue
    [ -f "$f" ] && grep -HnE "$PATTERN" "$f" || true
  done)
if [ -n "$bad" ]; then
  echo "FAIL: a case statement inside \$(...) without '(' before its pattern (breaks bash 3.2):"
  echo "$bad"
  exit 1
fi
echo "PASS: no case statement inside \$(...) lacks '(' before its pattern"
# Control: the line 03d-octopus.sh had is found; the bash 3.2-safe form is not.
# shellcheck disable=SC2016 # the planted lines are text, never expanded
planted='RUN_DESC="x$(case "$SEX" in male | female) echo " sex=${SEX}" ;; esac) y"'
# shellcheck disable=SC2016 # the planted lines are text, never expanded
safe='RUN_DESC="x$(case "$SEX" in (male | female) echo " sex=${SEX}" ;; esac) y"'
if ! grep -qE "$PATTERN" <<< "$planted"; then echo "FAIL: control: the planted line was not found"; exit 1; fi
if grep -qE "$PATTERN" <<< "$safe"; then echo "FAIL: control: the parenthesised pattern was flagged"; exit 1; fi
echo "PASS: control: the planted line is found and the parenthesised form is not"
