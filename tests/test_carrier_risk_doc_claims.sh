#!/usr/bin/env bash
# When both partners carry a pathogenic variant in the same recessive gene,
# each child has a 25% chance of inheriting both variants. Whether that child
# is affected depends on the variants (penetrance, how severe each allele is)
# and the condition, so the 25% is not the chance of disease.
# docs/multi-sample.md and docs/interpreting-results.md must say it that way.
#
# Checks:
#   1. both pages give the 25% as the chance of inheriting both, and neither
#      calls it the chance of being affected;
#   2. a planted "25% chance of being affected" fails;
#   3. a page without the inheritance wording fails.
#
# Run: bash tests/test_carrier_risk_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

DISEASE='25% (chance|risk) of (being affected|disease|developing|having the (disease|condition))'

# check_page FILE: prints each problem; returns 1 when there is one.
check_page() {
  local f=$1 rc=0
  if grep -niE "$DISEASE" "$f"; then rc=1; fi
  if ! grep -qE '25% chance of inheriting both' "$f"; then
    echo "${f}: no '25% chance of inheriting both'"
    rc=1
  fi
  return "$rc"
}

for page in docs/multi-sample.md docs/interpreting-results.md; do
  if out=$(check_page "${REPO}/${page}"); then
    pass "${page} gives the 25% as the chance of inheriting both variants"
  else
    fail "${page}: ${out}"
  fi
done

cp "${REPO}/docs/multi-sample.md" "${WORK}/page.md"
printf '\nIf so, each child has a 25%% chance of being affected.\n' >> "${WORK}/page.md"
if out=$(check_page "${WORK}/page.md"); then
  fail "control: a planted disease-risk claim passed"
else
  pass "control: a planted disease-risk claim fails: ${out}"
fi

sed 's/25% chance of inheriting both/25% chance/' "${REPO}/docs/interpreting-results.md" > "${WORK}/page.md"
if out=$(check_page "${WORK}/page.md"); then
  fail "control: a page without the inheritance wording passed"
else
  pass "control: a page without the inheritance wording fails: ${out}"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All carrier risk doc checks passed."
