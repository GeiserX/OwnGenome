#!/usr/bin/env bash
# scripts/51-mocha.sh: the sites table counts the phase sets (FORMAT/PS) of
# each chromosome's phased heterozygous sites, so og mocha report can tell a
# VCF phased in read-backed blocks from one phased along the chromosome.
#
# The step's own SITES_AWK runs on the rows `bcftools query` gives it:
# CHROM, POS, GT and, for an input VCF that has it, PS.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
FAILS=0
pass() { echo "ok:   $1"; }
fail() { echo "FAIL: $1"; FAILS=$((FAILS + 1)); }

eval "$(sed -n "/^SITES_AWK='/,/'\$/p" "${REPO}/scripts/51-mocha.sh")"
[ -n "${SITES_AWK:-}" ] || { echo "FAIL: no SITES_AWK in scripts/51-mocha.sh"; exit 1; }
sites() { printf '%b' "$1" | awk -F '\t' -v OFS='\t' "$SITES_AWK"; }

# Two read-backed blocks on chr1, the second one flipped: two phase sets.
got=$(sites 'chr1\t100\t0|1\t100\nchr1\t200\t1|0\t100\nchr1\t300\t1|0\t300\nchr1\t400\t0|1\t300\nchr1\t500\t0/1\t.\n')
want=$(printf 'chr1\t100\t500\t5\t5\t4\t2')
if [ "$got" = "$want" ]; then pass "two blocks give two phase sets"; else fail "two blocks: got '${got}', want '${want}'"; fi

# Phased along the chromosome: no PS field (Beagle, a panel) or PS ".": one set.
got=$(sites 'chr1\t100\t0|1\nchr1\t200\t1|0\nchr2\t50\t0|1\t.\nchr2\t60\t1|1\t.\n')
want=$(printf 'chr1\t100\t200\t2\t2\t2\t1\nchr2\t50\t60\t2\t1\t1\t1')
if [ "$got" = "$want" ]; then pass "no PS, or PS '.', is one phase set"; else fail "one set: got '${got}', want '${want}'"; fi

# No phased het: no phase set. Sets are counted per chromosome.
got=$(sites 'chr3\t10\t0/1\nchr3\t20\t1/1\nchr4\t10\t0|1\t7\nchr4\t20\t0|1\t7\n')
want=$(printf 'chr3\t10\t20\t2\t1\t0\t0\nchr4\t10\t20\t2\t2\t2\t1')
if [ "$got" = "$want" ]; then pass "sets are counted per chromosome, none without a phased het"; else fail "per chromosome: got '${got}', want '${want}'"; fi

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
