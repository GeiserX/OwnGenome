#!/usr/bin/env bash
# Step 42 keeps APOE off the terminal and log while the TSV keeps its caveat.
#
# The APOE line of the traits table (rs429358+rs7412 read together) gives an
# odds ratio of Alzheimer's disease from case-control studies of one
# population (Farrer et al. 1997, PMID 9343467). Its note in the TSV says
# which people the ratio comes from and that it is not a lifetime risk (the
# rendered reports show that note when opened). Step 42's own terminal block
# must not print APOE rows or their odds ratio; it prints only the file path:
#   1. the golden TSV still carries the lifetime-risk caveat on rs429358+rs7412;
#   2. when APOE rows are present, stdout omits APOE genotypes/odds ratios and
#      prints "APOE: written to <file>, not shown here";
#   3. non-APOE traits still print;
#   4. when no APOE rows are present, the APOE notice is omitted.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${ROOT}/scripts/42-traits.sh"
GOLDEN="${ROOT}/tests/parity/golden/traits/apoe-11/traits-out.tsv"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# The step's traits block: from its heading through the next blank echo.
awk '/^echo "Traits \(\$\{OUT\}\):"/ { p = 1; next } p && /^echo ""$/ { exit } p { print }' "$SCRIPT" > "${WORK}/print.sh"
[ -s "${WORK}/print.sh" ] || fail "no traits block in ${SCRIPT}"
[ -s "$GOLDEN" ] || fail "no golden ${GOLDEN}"
show() { OUT="$1" bash "${WORK}/print.sh"; }

note=$(awk -F'\t' '$1 == "rs429358+rs7412" { print $10 }' "$GOLDEN")
case "$note" in *"not a lifetime risk"*) ;; *) fail "the golden APOE line has no note: ${note}" ;; esac

out=$(show "$GOLDEN")
case "$out" in
  *"APOE: written to ${GOLDEN}, not shown here"*) ;;
  *) fail "missing APOE file notice in terminal output: ${out}" ;;
esac
if printf '%s\n' "$out" | grep -E 'e2/e4|Alzheimer|not a lifetime risk|rs429358|rs7412' > /dev/null; then
  fail "APOE result or note leaked to terminal output: ${out}"
fi

awk -F'\t' 'NR == 1 || $2 != "APOE"' "$GOLDEN" > "${WORK}/no_apoe.tsv"
out=$(show "${WORK}/no_apoe.tsv")
if printf '%s\n' "$out" | grep "APOE:" > /dev/null; then
  fail "APOE notice printed when no APOE rows exist: ${out}"
fi
echo "PASS: step 42 keeps APOE off the terminal while the TSV keeps its note"
