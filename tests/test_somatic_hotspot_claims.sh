#!/usr/bin/env bash
# A tumour-only call near 50% or 100% allele fraction at a known CHIP hotspot
# can be a large acquired clone: JAK2 V617F can reach a high allele fraction
# after loss of heterozygosity of 9p (doi:10.1056/NEJMoa051113). Step 29's own
# output and both guide entries must give that exception, and none may read
# a DeepVariant call near 50% as almost certainly germline, or a non-blood
# sample as the only way to tell (doi:10.1038/s41436-021-01138-5: testing a
# suitable specimen can help resolve the origin).
#
# Checks:
#   1. scripts/29-mutect2-somatic.sh, docs/29-mutect2-somatic.md and
#      docs/results/traits-and-somatic.md name the hotspot exception and
#      have none of the overclaims;
#   2. a planted copy without the exception fails;
#   3. a planted copy with an overclaim fails.
#
# Run: bash tests/test_somatic_hotspot_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

OVERCLAIMS='almost certainly germline|only a sample that is not blood or saliva can tell|is needed to tell'

# check FILE: 0 when FILE names the hotspot exception (JAK2 V617F, loss of
# heterozygosity) and has none of the overclaims.
check() {
  local f=$1 ok=0
  grep -q 'JAK2 V617F' "$f" 2>/dev/null || { echo "${f}: no JAK2 V617F hotspot exception"; ok=1; }
  grep -qi 'loss of heterozygosity' "$f" 2>/dev/null || { echo "${f}: no loss of heterozygosity"; ok=1; }
  if grep -niE "$OVERCLAIMS" "$f"; then ok=1; fi
  return "$ok"
}

for f in scripts/29-mutect2-somatic.sh docs/29-mutect2-somatic.md docs/results/traits-and-somatic.md; do
  if check "${REPO}/${f}"; then pass "$f gives the hotspot exception"; else fail "$f"; fi
done

grep -v 'JAK2 V617F' "${REPO}/docs/results/traits-and-somatic.md" > "${WORK}/no-exception.md"
if check "${WORK}/no-exception.md" > /dev/null; then fail "a copy without the exception passed"; else pass "a copy without the exception fails"; fi

{ cat "${REPO}/docs/29-mutect2-somatic.md"; echo "If DeepVariant calls it at ~50% AF, it is almost certainly germline."; } > "${WORK}/overclaim.md"
if check "${WORK}/overclaim.md" > /dev/null; then fail "a copy with an overclaim passed"; else pass "a copy with an overclaim fails"; fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "somatic hotspot claims: PASS"
