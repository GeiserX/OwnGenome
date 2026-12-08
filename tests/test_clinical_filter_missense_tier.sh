#!/usr/bin/env bash
# The rare missense tier of step 23 (scripts/23-clinical-filter.sh, step 8)
# and of CLINICAL_FILTER (modules/local/clinical_filter/main.nf, Filter 6)
# takes a variant when REVEL >= 0.644 or AlphaMissense >= 0.564. REVEL's cut
# is ClinGen's PP3 Supporting threshold; AlphaMissense's is the tool's own
# likely_pathogenic class boundary, and ClinGen's calibration of AlphaMissense
# (Bergquist et al., Genet Med 2025) rates 0.170-0.791 indeterminate. An OR of
# two predictors is a triage list, not PP3 evidence, so both substrates and
# the step page must name it so, and must select the same records.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${REPO}/scripts/23-clinical-filter.sh"
MODULE="${REPO}/modules/local/clinical_filter/main.nf"
DOC="${REPO}/docs/23-clinical-filter.md"

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

LABEL='predictor-prioritized missense'
CAVEAT='not ClinGen PP3 evidence'

# The same selection in both substrates: eligibility is not changed by the label.
for f in "$SCRIPT" "$MODULE"; do
  if grep -q 'MISSENSE_FILTER="INFO/REVEL>=0.644"' "$f" &&
     grep -q 'INFO/AM_pathogenicity>=0.564"' "$f"; then
    pass "${f#"${REPO}"/} selects REVEL >= 0.644 or AlphaMissense >= 0.564"
  else
    fail "${f#"${REPO}"/} does not select the documented missense thresholds"
  fi
done

# Neither substrate calls the tier deleterious or high-confidence.
for f in "$SCRIPT" "$MODULE"; do
  if grep -n -i -E 'high-confidence deleterious|deleterious missense' "$f"; then
    fail "${f#"${REPO}"/} still calls the predictor tier deleterious missense"
  else
    pass "${f#"${REPO}"/} does not call the predictor tier deleterious"
  fi
  if grep -q "$LABEL" "$f" && grep -q "$CAVEAT" "$f"; then
    pass "${f#"${REPO}"/} names the tier '${LABEL}', ${CAVEAT}"
  else
    fail "${f#"${REPO}"/} must name the tier '${LABEL}' and say it is ${CAVEAT}"
  fi
done

# What step 23 prints names the tier, the caveat and AlphaMissense's
# calibrated indeterminate range.
if grep -E '^ *echo "\[8\] ' "$SCRIPT" | grep -q "$LABEL" &&
   grep -E '^ *echo "\[8\] ' "$SCRIPT" | grep -q "$CAVEAT" &&
   grep -q 'MISSENSE_LABEL=.*0\.170-0\.791 indeterminate' "$SCRIPT"; then
  pass "step 23 prints the label, the caveat and AlphaMissense's indeterminate range"
else
  fail "step 23's [8] line must print '${LABEL}', '${CAVEAT}' and AlphaMissense 0.170-0.791 indeterminate"
fi

# The step page says the same.
if grep -q '^### Rare predictor-prioritized missense' "$DOC" &&
   grep -q "$CAVEAT" "$DOC" && grep -q '0\.170-0\.791' "$DOC"; then
  pass "docs/23-clinical-filter.md names the tier and its calibration"
else
  fail "docs/23-clinical-filter.md must name the tier '${LABEL}', say ${CAVEAT} and give 0.170-0.791"
fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all checks passed"
