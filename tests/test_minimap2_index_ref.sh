#!/usr/bin/env bash
# The masked and the default GRCh38 have the same contig names and lengths,
# so a minimap2 index built from one and used with the other aligns reads
# against other bases, and no later check sees it. main.nf must stop a run
# whose --minimap2_index and --reference disagree on _maskedGRC, the name
# rule setup.sh, step 02 and validate-setup.sh share, in both directions.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# The check: from "if (params.minimap2_index) {" to its closing brace.
CHECK=$(awk '/^    if \(params\.minimap2_index\) \{/{on=1} on{print} on&&/^    \}$/{exit}' "${REPO}/main.nf")
if [ -z "$CHECK" ]; then
  fail "main.nf has no --minimap2_index check"
else
  if grep -qF 'file(params.reference).name.contains('"'"'_maskedGRC.'"'"')' <<<"$CHECK" &&
     grep -qF 'file(params.minimap2_index.toString()).name.contains('"'"'_maskedGRC'"'"')' <<<"$CHECK"; then
    pass "main.nf reads _maskedGRC from both names, as validate-setup.sh does"
  else
    fail "main.nf does not read _maskedGRC from both the reference and the index name"
  fi
  if grep -qF 'if (masked_ref != masked_mmi) {' <<<"$CHECK" && grep -q 'error "--minimap2_index' <<<"$CHECK"; then
    pass "main.nf stops when the two disagree, either way"
  else
    fail "main.nf does not stop on a masked/default disagreement in both directions"
  fi
  # The check sits with the other --reference checks, before any channel.
  ref_line=$(grep -n "is compressed. The tools here need a plain FASTA" "${REPO}/main.nf" | head -1 | cut -d: -f1)
  chk_line=$(grep -n '^    if (params.minimap2_index) {' "${REPO}/main.nf" | head -1 | cut -d: -f1)
  idx_line=$(grep -n 'params.minimap2_index ? file(params.minimap2_index' "${REPO}/workflows/upstream.nf" | head -1 | cut -d: -f1)
  if [ -n "$ref_line" ] && [ -n "$chk_line" ] && [ "$chk_line" -gt "$ref_line" ] && [ -n "$idx_line" ]; then
    pass "the check runs with the parameter checks, before UPSTREAM takes the index"
  else
    fail "the check is not with the parameter checks of main.nf"
  fi
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all checks passed"
