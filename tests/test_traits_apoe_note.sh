#!/usr/bin/env bash
# Step 42 prints the APOE line's note under its odds ratio.
#
# The APOE line of the traits table (rs429358+rs7412 read together) gives an
# odds ratio of Alzheimer's disease from case-control studies of one
# population (Farrer et al. 1997, PMID 9343467). Its note says which people
# the ratio comes from and that it is not a lifetime risk. The step's own
# printing of the traits table runs here on the parity goldens of
# `og traits table`:
#   1. a called APOE line prints its note right under it;
#   2. the two single-site APOE rows and the other traits print no note;
#   3. an APOE line whose note is empty prints none.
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
after=$(printf '%s\n' "$out" | awk '/e2\/e4: odds of Alzheimer/ { getline; print; exit }')
case "$after" in
  *"Note: ${note}") ;;
  *) fail "the APOE odds ratio printed without its note under it: ${after:-nothing}" ;;
esac
n=$(printf '%s\n' "$out" | grep -c "Note: " || true)
[ "$n" = 1 ] || fail "expected one note line, got ${n}: ${out}"

awk -F'\t' 'BEGIN { OFS = "\t" } $1 == "rs429358+rs7412" { $10 = "" } { print }' "$GOLDEN" > "${WORK}/empty.tsv"
out=$(show "${WORK}/empty.tsv")
if printf '%s\n' "$out" | grep -q "Note: "; then fail "an APOE line with no note printed one: ${out}"; fi
echo "PASS: step 42 prints the APOE line's note under its odds ratio"
