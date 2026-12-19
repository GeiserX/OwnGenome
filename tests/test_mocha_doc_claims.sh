#!/usr/bin/env bash
# docs/51-mocha.md must state the germline-duplication filter the way
# og mocha report applies it (mocha_filter in rust/crates/og-reports/src/mocha.rs):
# a call with relative coverage 2.1 or more is dropped unless one of three
# exceptions holds. The page once said such a gain is never reported.
#
# Checks:
#   1. the code still has the three exceptions with these thresholds;
#   2. the page names each exception and drops the "never reported" wording;
#   3. a planted copy with the old wording fails.
#
# Run: bash tests/test_mocha_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
PAGE="${REPO}/docs/51-mocha.md"
CODE="${REPO}/rust/crates/og-reports/src/mocha.rs"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

for c in 'rel < 2.1' 'bdev < 0.05' 'length > 5e5 && bdev < 0.1 && rel < 2.5' 'length > 5e6 && bdev < 0.15'; do
  if grep -qF "$c" "$CODE"; then pass "code: $c"; else fail "code no longer has: $c"; fi
done

# check_page FILE: returns 1 when an exception is missing or the old wording is there.
check_page() {
  local f=$1 rc=0
  for want in 'relative coverage of 2.1 or more is dropped' \
              'BAF deviation under 0.05' \
              'length over 500 kb, BAF deviation under 0.1 and relative coverage under 2.5' \
              'length over 5 Mb and BAF deviation under 0.15'; do
    grep -qF "$want" "$f" || { echo "  missing: $want"; rc=1; }
  done
  if grep -qF 'a gain with relative coverage of 2.1 or more' "$f"; then
    echo "  old wording: a gain with relative coverage of 2.1 or more"; rc=1
  fi
  return $rc
}

if check_page "$PAGE"; then pass "docs/51-mocha.md states the filter as coded"; else fail "docs/51-mocha.md"; fi

sed 's/A call with relative coverage of 2.1 or more is dropped/a gain with relative coverage of 2.1 or more, never reported/' \
  "$PAGE" > "$WORK/planted.md"
if check_page "$WORK/planted.md" >/dev/null; then fail "a planted old wording passed"; else pass "a planted old wording fails"; fi

[ "$FAILS" -eq 0 ] || { echo "$FAILS failure(s)"; exit 1; }
echo "all ok"
