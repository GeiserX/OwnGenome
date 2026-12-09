#!/usr/bin/env bash
# validate-setup.sh's free-space check (check_free in
# rust/crates/og-setup/src/check.rs) lets a resume of an earlier run off with
# a warning under the 200 GB minimum, but not on a full disk: free space that
# rounds to 0 GB fails on a resume too. Where docs/hardware-requirements.md
# says a resume only warns, it must name that exception, and so must the
# SAMPLE_MIN_FREE_GB comment in disk.rs.
#
# Checks:
#   1. check_free still has the resume guard that excludes 0 GB (if it is
#      gone, the docs and this test need a new look);
#   2. both passages that say a resume warns also say 0 GB fails;
#   3. a planted passage without the exception fails.
#
# Run: bash tests/test_disk_minimum_resume_doc.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

if grep -qF '!resume.is_empty() && gb > 0' "${REPO}/rust/crates/og-setup/src/check.rs"; then
  pass "check_free warns on a resume only above 0 GB"
else
  fail "check_free no longer has the resume guard '!resume.is_empty() && gb > 0': re-check the docs"
fi

# check TEXT: prints what TEXT lacks; returns 1 when a resume warning has no 0 GB exception.
check() {
  # A standalone 0: "200 GB" must not count as "0 GB".
  if [[ "$1" == *"resume"* && "$1" == *"warns"* ]] && ! grep -qE '(^|[^0-9])0 GB' <<< "$1"; then
    echo "says a resume warns without the 0 GB failure"
    return 1
  fi
}

DOC=$(grep -F 'validate-setup.sh` checks the free space' "${REPO}/docs/hardware-requirements.md" || true)
RS=$(sed -n '/^\/\/\/ The free space validate-setup.sh wants/,/^pub const SAMPLE_MIN_FREE_GB/p' \
  "${REPO}/rust/crates/og-setup/src/disk.rs" | tr '\n' ' ')
[ -n "$DOC" ] || fail "docs/hardware-requirements.md: no free-space paragraph"
[ -n "$RS" ] || fail "disk.rs: no SAMPLE_MIN_FREE_GB comment"

for pair in "docs/hardware-requirements.md:DOC" "disk.rs SAMPLE_MIN_FREE_GB comment:RS"; do
  name=${pair%:*} var=${pair##*:}
  if out=$(check "${!var}"); then
    pass "${name} names the 0 GB failure on a resume"
  else
    fail "${name}: ${out}"
  fi
done

if out=$(check 'under 200 GB it fails (on a resume of an earlier run it only warns), and under 500 GB it warns'); then
  fail "control: a passage without the 0 GB exception passed"
else
  pass "control: a passage without the 0 GB exception fails"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "RESULT: ${FAILS} FAILED"
  exit 1
fi
echo "RESULT: ALL PASS"
