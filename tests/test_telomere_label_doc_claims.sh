#!/usr/bin/env bash
# Step 10 reports relative telomere content (telomeric reads per million
# GC-matched reads), not a telomere length. No page under docs/ and no nav
# entry in zensical.toml may label or title it "Telomere Length", or call it
# a telomere length estimation. Sentences that say another method measures
# length are fine; they do not use these labels.
#
# Checks:
#   1. docs/ and zensical.toml carry none of the labels;
#   2. a planted "## Telomere Length (Step 10)" heading fails;
#   3. a planted "Telomere length estimation" nav title fails.
#
# Run: bash tests/test_telomere_label_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# check DIR TOML: prints each labelled line; returns 1 when there is one.
check() {
  local docs=$1 toml=$2 rc=0
  if [ ! -f "${docs}/10-telomere-analysis.md" ] || [ ! -f "$toml" ]; then
    echo "${docs} or ${toml}: missing"
    return 1
  fi
  if grep -rnE 'Telomere Length' "$docs" "$toml"; then rc=1; fi
  if grep -rniE 'telomere length (estimation|\(step 10\))' "$docs" "$toml"; then rc=1; fi
  return "$rc"
}

if out=$(check "${REPO}/docs" "${REPO}/zensical.toml"); then
  pass "no page or nav entry labels step 10 as a telomere length"
else
  fail "$out"
fi

cp -R "${REPO}/docs" "${WORK}/docs"
cp "${REPO}/zensical.toml" "${WORK}/zensical.toml"
printf '\n## Telomere Length (Step 10)\n' >> "${WORK}/docs/results/traits-and-somatic.md"
if out=$(check "${WORK}/docs" "${WORK}/zensical.toml"); then
  fail "control: a planted Telomere Length heading passed"
else
  pass "control: a planted Telomere Length heading fails: ${out}"
fi

cp "${REPO}/docs/results/traits-and-somatic.md" "${WORK}/docs/results/traits-and-somatic.md"
sed 's/"Step 10: [^"]*"/"Step 10: Telomere length estimation"/' "${REPO}/zensical.toml" > "${WORK}/zensical.toml"
if out=$(check "${WORK}/docs" "${WORK}/zensical.toml"); then
  fail "control: a planted telomere length estimation nav title passed"
else
  pass "control: a planted telomere length estimation nav title fails: ${out}"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All telomere label checks passed."
