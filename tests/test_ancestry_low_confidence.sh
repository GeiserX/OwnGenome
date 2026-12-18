#!/usr/bin/env bash
# Step 26 prints the population most similar to the sample. When pgsc_calc
# flags that match low-confidence (top probability under 0.5), or the vote is
# split between two groups each at 0.2 or more, the step also prints a
# "Low-confidence match" line naming the two top groups, so the console line
# is never read as a settled ancestry (docs/26-ancestry.md). A clear match
# prints no such line.
#
# A fake step 25 beside a copy of the step writes the ancestry table, so the
# real step 26 runs without pgsc_calc.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

R="${WORK}/repo"
mkdir -p "${R}/scripts"
cp -R "${REPO}/scripts/lib" "${R}/scripts/lib"
cp "${REPO}/versions.env" "${R}/versions.env"
cp "${REPO}/scripts/26-ancestry.sh" "${R}/scripts/26-ancestry.sh"
cat > "${R}/scripts/25-prs.sh" <<'FAKE'
#!/usr/bin/env bash
mkdir -p "${GENOME_DIR}/$1/ancestry"
printf '%b' "$FAKE_ANCESTRY" > "${GENOME_DIR}/$1/ancestry/$1_ancestry.tsv"
FAKE
chmod +x "${R}/scripts/25-prs.sh" "${R}/scripts/26-ancestry.sh"

GD="${WORK}/genome"
mkdir -p "${GD}/S1"
: > "${WORK}/panel.tar.zst"

# run_case <ancestry table>; sets OUT
run_case() {
  OUT=$(GENOME_DIR="$GD" ANCESTRY_PANEL="${WORK}/panel.tar.zst" FAKE_ANCESTRY="$1" \
    bash "${R}/scripts/26-ancestry.sh" S1 2>&1) || fail "step 26 exited non-zero: ${OUT}"
}

head='key\tvalue\nsample\tS1\nreference_panel\tpanel\n'

# 1. pgsc_calc's flag: top probability under 0.5.
run_case "${head}population\tEUR\npopulation_low_confidence\tTrue\nprobability_AFR\t0.05\nprobability_EUR\t0.45\nprobability_SAS\t0.4\n"
if grep -qF 'Low-confidence match: EUR 0.45, SAS 0.4.' <<<"$OUT"; then
  pass "a flagged match names the two top groups"
else
  fail "a flagged match: ${OUT}"
fi

# 2. A split vote pgsc_calc does not flag: 0.55 and 0.45.
run_case "${head}population\tEUR\npopulation_low_confidence\tFalse\nprobability_EUR\t0.55\nprobability_SAS\t0.45\n"
if grep -qF 'Low-confidence match: EUR 0.55, SAS 0.45.' <<<"$OUT"; then
  pass "a split vote names both groups"
else
  fail "a split vote: ${OUT}"
fi

# 3. Control: a clear match prints the label alone.
run_case "${head}population\tEUR\npopulation_low_confidence\tFalse\nprobability_EUR\t0.99\nprobability_SAS\t0.01\n"
if grep -qF 'Population most similar to S1: EUR' <<<"$OUT" && ! grep -q 'Low-confidence' <<<"$OUT"; then
  pass "a clear match prints no low-confidence line"
else
  fail "a clear match: ${OUT}"
fi

# 4. Variant-only input with high top probability: warns about projection bias,
# does not claim a split between groups.
run_case "${head}population\tEUR\npopulation_low_confidence\tTrue\nvariants_only\tTrue\nprobability_EUR\t0.95\nprobability_AFR\t0.05\n"
if grep -qF "WARNING: the input lists variants only" <<<"$OUT" \
  && ! grep -q "Low-confidence match:" <<<"$OUT"; then
  pass "variants-only with clear probabilities warns without a split-match line"
else
  fail "variants-only with clear probabilities: ${OUT}"
fi

# 5. Variant-only input with a split vote: prints both the split-match line and
# the variants-only warning.
run_case "${head}population\tEUR\npopulation_low_confidence\tTrue\nvariants_only\tTrue\nprobability_EUR\t0.55\nprobability_SAS\t0.45\n"
if grep -qF "Low-confidence match: EUR 0.55, SAS 0.45." <<<"$OUT" \
  && grep -qF "WARNING: the input lists variants only" <<<"$OUT"; then
  pass "variants-only with split probabilities prints both lines"
else
  fail "variants-only with split probabilities: ${OUT}"
fi

# 6. Variant-only input with top probability under 0.5: prints both lines.
run_case "${head}population\tEUR\npopulation_low_confidence\tTrue\nvariants_only\tTrue\nprobability_AFR\t0.05\nprobability_EUR\t0.45\nprobability_SAS\t0.4\n"
if grep -qF "Low-confidence match: EUR 0.45, SAS 0.4." <<<"$OUT" \
  && grep -qF "WARNING: the input lists variants only" <<<"$OUT"; then
  pass "variants-only with low top probability prints both lines"
else
  fail "variants-only with low top probability: ${OUT}"
fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} failed"; exit 1; }
echo "PASS test_ancestry_low_confidence"
