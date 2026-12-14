#!/usr/bin/env bash
# The CADD evidence intervals and scope in the ClinVar guide follow
# Pejaver et al. (2022), Table 2, https://pmc.ncbi.nlm.nih.gov/articles/PMC9748256/.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
SECTION=$(sed -n '/^### CADD/,/^### REVEL/p' "${REPO}/docs/results/clinvar.md")

want='| ≤ 0.15 | BP4_Strong |
| > 0.15 to ≤ 17.3 | BP4_Moderate |
| > 17.3 to ≤ 22.7 | BP4_Supporting |
| > 22.7 to < 25.3 | No evidence |
| ≥ 25.3 to < 28.1 | PP3_Supporting |
| ≥ 28.1 | PP3_Moderate |'
got=$(awk '/^\|.*(BP4_|PP3_|No evidence)/' <<< "$SECTION")

failed=0
if [ "$got" = "$want" ]; then
    echo "ok: CADD evidence intervals match Pejaver Table 2"
else
    echo "FAIL: CADD evidence intervals must assign 22.7 to BP4_Supporting and scores ≤ 0.15 to BP4_Strong"
    failed=1
fi

if grep -Fq 'These thresholds apply to the missense calibration.' <<< "$SECTION" &&
    ! grep -iqE '(nothing calibrates|no calibration (exists|is available))' <<< "$SECTION"; then
    echo "ok: the scope is limited to the cited missense calibration"
else
    echo "FAIL: limit the scope statement to the cited missense calibration"
    failed=1
fi
[ "$failed" -eq 0 ]
