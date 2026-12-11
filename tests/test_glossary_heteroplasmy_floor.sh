#!/usr/bin/env bash
# The glossary's Heteroplasmy entry names the reports' allele-fraction floor
# for the heteroplasmic count, and says that floor is not universal: the
# chrM summary (og-summary collect/group_c/chrm.rs) lists a variant ClinVar
# classes as pathogenic, likely pathogenic or anything other than benign at
# any fraction.
#
# Checks:
#   1. the entry gives the floor the code uses (HET_LOW), says it is the
#      floor of the heteroplasmic count, names the ClinVar exception, and
#      does not say a variant below the floor is not shown;
#   2. a planted copy that says a real variant below the floor is not shown
#      fails;
#   3. a planted copy without the ClinVar exception fails;
#   4. a planted code floor other than the entry's fails.
#
# Run: bash tests/test_glossary_heteroplasmy_floor.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
PAGE="${REPO}/docs/glossary.md"
CODE="${REPO}/rust/crates/og-summary/src/collect/group_c/chrm.rs"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# check PAGE CODE: prints what is wrong and returns 1, or returns 0.
check() {
  local page=$1 code=$2 entry floor bad=0
  entry=$(grep '^\*\*Heteroplasmy\*\*' "$page" || true)
  floor=$(sed -n 's/^const HET_LOW: f64 = \([0-9.]*\);$/\1/p' "$code")
  if [ -z "$entry" ] || [ -z "$floor" ]; then
    echo "no Heteroplasmy entry, or no HET_LOW in the code"
    return 1
  fi
  if ! grep -qF "heteroplasmic from an allele fraction of ${floor}." <<<"$entry"; then
    echo "the entry does not give the code's floor ${floor}"
    bad=1
  fi
  if ! grep -qF "floor for the heteroplasmic count" <<<"$entry"; then
    echo "the entry does not say the floor is the heteroplasmic count's"
    bad=1
  fi
  if ! grep -qE "pathogenic or likely pathogenic[^.]*is listed at any fraction" <<<"$entry"; then
    echo "the entry does not say a ClinVar pathogenic variant is listed at any fraction"
    bad=1
  fi
  if grep -qiE "not shown" <<<"$entry"; then
    echo "the entry says a variant below the floor is not shown"
    bad=1
  fi
  return "$bad"
}

if out=$(check "$PAGE" "$CODE"); then
  pass "the Heteroplasmy entry names the count's floor and its ClinVar exception"
else
  fail "docs/glossary.md: ${out}"
fi

sed 's/is not counted as heteroplasmic\. The floor does not apply to every variant: [^*]*any fraction\./is not shown./' "$PAGE" > "${WORK}/universal.md"
if cmp -s "$PAGE" "${WORK}/universal.md"; then
  fail "control: the universal-floor copy did not change the page"
elif out=$(check "${WORK}/universal.md" "$CODE"); then
  fail "control: a floor said to hide every variant passed"
else
  pass "control: a floor said to hide every variant fails: ${out//$'\n'/; }"
fi

sed 's/ The floor does not apply to every variant: [^*]*any fraction\.//' "$PAGE" > "${WORK}/noexception.md"
if cmp -s "$PAGE" "${WORK}/noexception.md"; then
  fail "control: the copy without the exception did not change the page"
elif out=$(check "${WORK}/noexception.md" "$CODE"); then
  fail "control: an entry without the ClinVar exception passed"
else
  pass "control: an entry without the ClinVar exception fails: ${out//$'\n'/; }"
fi

sed 's/^const HET_LOW: f64 = 0\.05;$/const HET_LOW: f64 = 0.03;/' "$CODE" > "${WORK}/chrm.rs"
if cmp -s "$CODE" "${WORK}/chrm.rs"; then
  fail "control: the planted code floor did not change the code"
elif out=$(check "$PAGE" "${WORK}/chrm.rs"); then
  fail "control: a code floor other than the entry's passed"
else
  pass "control: a code floor other than the entry's fails: ${out//$'\n'/; }"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "RESULT: ${FAILS} FAILED"
  exit 1
fi
echo "RESULT: ALL PASS"
