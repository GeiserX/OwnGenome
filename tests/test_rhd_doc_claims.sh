#!/usr/bin/env bash
# Step 41 reads RhD only from RHD read depth taken from the BAM: the common
# RhD-negative allele (RHD*01N.01) deletes the whole RHD gene, which a VCF
# does not show, and the RhD rule says "not determined" without a BAM
# (rust/crates/og-bloodtype/src/rules.rs). The results guide must not say
# RhD only "can" need read depth, as if a VCF-only run could sometimes read it.
#
#   1. Control: the check fails on a planted line with the old wording.
#   2. The real guide: no "RhD can require"; it says RhD always needs depth.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
DOC="docs/results/traits-and-somatic.md"
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# check FILE: exit 1 when FILE says RhD only can need depth or does not say
# it always needs it.
check() {
  local f=$1 rc=0
  if grep -Eiq 'RhD (can|may|sometimes) (require|need)' "$f"; then
    echo "says RhD only can need read depth: $f"; rc=1
  fi
  if ! grep -Eq 'RhD always needs RHD read depth from the BAM' "$f"; then
    echo "does not say RhD always needs read depth from the BAM: $f"; rc=1
  fi
  return $rc
}

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
printf 'RhD can require read depth.\n' > "$tmp/planted.md"
if check "$tmp/planted.md" >/dev/null; then
  bad "control: the check passed a planted 'RhD can require' line"
else
  ok "control: the check fails on a planted 'RhD can require' line"
fi

if [ ! -f "$REPO/$DOC" ]; then
  bad "missing: $DOC"
elif check "$REPO/$DOC"; then
  ok "$DOC says RhD always needs read depth from the BAM"
else
  bad "$DOC"
fi

[ "$fails" -eq 0 ] || exit 1
