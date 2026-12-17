#!/usr/bin/env bash
# What the masked reference recovers was measured once, on HG002 (CI case
# tests/e2e/fixitfelix-chr21-1.sh), and docs/realignment.md's table holds the
# genes it measured. A sentence in docs/00-reference-setup.md or
# docs/not-reported.md that says masking brings reads or variants back must
# name exactly those genes, name no other chr21 gene, and (when it gives the
# result) say it was HG002, so a reader does not take one run for every gene
# or every sample.
#
# Checks:
#   1. the table names at least one gene;
#   2. every recovery sentence of both pages names exactly the measured genes;
#   3. planted sentences fail: one that adds U2AF1, one that leaves a measured
#      gene out, and one that promises recovery for any sample.
#
# Run: bash tests/test_masked_reference_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# The measured genes: the rows of the table under "## The masked reference".
MEASURED=$(awk '/^## The masked reference/{f=1; next} /^## /{f=0} f && /^\| [A-Z0-9]+ \| [0-9]+ \|/{print $2}' \
  "${REPO}/docs/realignment.md" | sort -u | tr '\n' ' ')
OTHERS="U2AF1"
if [ -n "${MEASURED// /}" ]; then
  pass "measured genes: ${MEASURED}"
else
  fail "docs/realignment.md: no measured genes under '## The masked reference'"
fi

# check SENTENCE: prints what is wrong; returns 1 when anything is.
check() {
  local s=$1 g bad=()
  for g in $MEASURED; do [[ "$s" == *"$g"* ]] || bad+=("lacks $g"); done
  for g in $OTHERS; do [[ "$s" != *"$g"* ]] || bad+=("names $g, which was not measured"); done
  if [[ "$s" =~ [0-9]+% || "$s" == *"recovers"* || "$s" == *"found"* ]] && [[ "$s" != *"HG002"* ]]; then
    bad+=("gives a result without saying it was HG002")
  fi
  if [ "${#bad[@]}" -gt 0 ]; then echo "${bad[*]}"; return 1; fi
}

# recovery_sentences FILE: the sentences that say masking brings reads or variants back,
# or give what was found.
recovery_sentences() {
  sed -E 's/([.;]) /\1\n/g' "$1" | grep -iE 'mask' | grep -iE 'recover|brings .* back|found' || true
}

for page in docs/00-reference-setup.md docs/not-reported.md; do
  n=0
  while IFS= read -r s; do
    n=$((n + 1))
    if out=$(check "$s"); then pass "${page}: ${s:0:90}..."; else fail "${page}: ${out}: ${s:0:160}"; fi
  done < <(recovery_sentences "${REPO}/${page}")
  [ "$n" -gt 0 ] || fail "${page}: no sentence about what the masked reference recovers"
done

for planted in \
  "Masking the false copy brings most reads back in KCNE1, CBS, U2AF1 and CRYAA on HG002." \
  "Masking the false copy brings most reads back in KCNE1 and CBS on HG002." \
  "A sample aligned to the masked reference recovers most variants in KCNE1, CBS and CRYAA."; do
  if check "$planted" > /dev/null; then fail "control passed: ${planted}"; else pass "control fails: ${planted:0:70}..."; fi
done

if [ "$FAILS" -ne 0 ]; then
  echo "RESULT: ${FAILS} FAILED"
  exit 1
fi
echo "RESULT: ALL PASS"
