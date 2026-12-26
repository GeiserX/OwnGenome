#!/usr/bin/env bash
# The last column of step 31's two tables, MANE_Consequence, holds the ranked
# consequence only when the TRANSCRIPT column before it names a MANE
# transcript. Every other row gets '.', so the consequence of a canonical or
# other transcript never reads as the MANE one. Checked here: mane_col of
# scripts/31-slivar.sh and the awk program of modules/local/slivar/main.nf,
# each on the same rows.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
SH="${REPO}/scripts/31-slivar.sh"
MOD="${REPO}/modules/local/slivar/main.nf"

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# The one-line function of the script.
DEF=$(grep -E '^mane_col\(\) \{ .* \}$' "$SH") || { echo "FAIL: no one-line mane_col() in $SH"; exit 1; }
eval "$DEF"

# The module's awk program. In a Nextflow script block \\ is \ and \$ is $.
PROG=$(sed -n "s/^ *| awk -F'[\\\\]*t' '\(.*MANE_PLUS_CLINICAL.*\)'.*\$/\1/p" "$MOD" | sed 's/\\\\/\\/g; s/\\\$/$/g')
if [ -z "$PROG" ] || [ "$(printf '%s\n' "$PROG" | wc -l)" -ne 1 ]; then
  echo "FAIL: not exactly one MANE awk program in $MOD"; exit 1
fi
module_col() { awk -F'\t' "$PROG"; }

# Columns: SYMBOL, an empty field, FREQ_TIER, TRANSCRIPT, MANE_Consequence.
rows() {
  printf '%s\t\trare\t%s\t%s\n' \
    GENE1 MANE missense_variant \
    GENE2 MANE_PLUS_CLINICAL stop_gained \
    GENE3 CANONICAL frameshift_variant \
    GENE4 OTHER splice_donor_variant \
    GENE5 . . \
    GENE6 '' synonymous_variant \
    MANE NOT_MANE intron_variant
}
want() {
  printf '%s\t\trare\t%s\t%s\n' \
    GENE1 MANE missense_variant \
    GENE2 MANE_PLUS_CLINICAL stop_gained \
    GENE3 CANONICAL . \
    GENE4 OTHER . \
    GENE5 . . \
    GENE6 '' . \
    MANE NOT_MANE .
}

for f in mane_col module_col; do
  if out=$(diff <(want) <(rows | "$f")); then
    pass "$f keeps the consequence of a MANE transcript only, and every other column"
  else
    fail "$f: expected (<) and got (>):"$'\n'"$out"
  fi
done

[ "$FAILS" -eq 0 ] || { echo "$FAILS check(s) failed"; exit 1; }
echo "All checks passed."
