#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# `og lookup query` reads its genotype and annotated VCFs from stdin when
# given `-`. The lookup checks whose genotypes a file holds from its #CHROM
# line, and it must take that line from the same read as the records: a
# second open of stdin finds it already read, and the answer is "no call".
# Checks:
#   1. --gvcf - answers with the piped sample's genotype;
#   2. --annotated -, beside a genotype file on disk, gives the variant line;
#   3. a piped file with two samples is still refused;
#   4. two queries on one piped --gvcf - both answer (stdin is read once);
#   5. --gvcf - and --annotated - together are refused.
# Red control: the same file from disk gives the same genotype line, so
# check 1 compares against a real answer.
# Without og the test is skipped with a note; with OG_REQUIRED set, the skip
# is a failure (the og-musl job of guard.yml sets it).
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok() { echo "ok: $1"; }
bad() { echo "FAIL: $1"; fails=$((fails + 1)); }

OG=${OG:-${REPO}/bin/og}
if ! "$OG" version > /dev/null 2>&1; then
  if [ -n "${OG_REQUIRED:-}" ]; then
    echo "FAIL: og is not built (scripts/setup.sh --og), and OG_REQUIRED is set"
    exit 1
  fi
  echo "skip: og is not built for this machine (scripts/setup.sh --og)"
  exit 0
fi
in="${REPO}/tests/parity/inputs/lookup"
qs() { "$OG" lookup query --sites "$in/sites.tsv.gz" --genes "$in/gencode.v50.basic.genes.gtf" --table "$in/traits.tsv" "$@"; }
q() { qs "$@" -- chr20:100; }

vcf() {
  printf '##fileformat=VCFv4.2\n##contig=<ID=chr20>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\nchr20\t100\t.\tA\tT\t30\tPASS\t.\tGT:GQ\t%s\n' "$1" "$2"
}
vcf SYNTH_B 0/1:30 > "$T/one.vcf"
cp "$T/one.vcf" "$T/ann.vcf"
vcf "SYNTH_A	SYNTH_B" "0/0:30	0/1:30" > "$T/two.vcf"

# Control: the file on disk answers heterozygous.
q --gvcf "$T/one.vcf" > "$T/disk" 2> "$T/disk.err"
want=$(grep '^ *genotype: ' "$T/disk" | sed 's/^ *//')
case "$want" in
  'genotype: A/T (heterozygous'*) ok "control: the file on disk answers $want" ;;
  *) bad "control: the file on disk gave '$want'"; cat "$T/disk" "$T/disk.err" ;;
esac

# 1. --gvcf -
rc=0
q --gvcf - < "$T/one.vcf" > "$T/out1" 2> "$T/err1" || rc=$?
got=$(grep '^ *genotype: ' "$T/out1" | sed 's/^ *//')
if [ "$rc" -eq 0 ] && [ -n "$want" ] && [ "$got" = "$want" ]; then
  ok "--gvcf - answers $got"
else
  bad "--gvcf - (rc $rc) gave '$got', want '$want'"; cat "$T/out1" "$T/err1"
fi

# 2. --annotated -: the piped annotated VCF gives the variant line
rc=0
q --gvcf "$T/one.vcf" --annotated - < "$T/ann.vcf" > "$T/out2" 2> "$T/err2" || rc=$?
if [ "$rc" -eq 0 ] && grep -q '^ *variant: chr20:100 A>T A/T (heterozygous)' "$T/out2"; then
  ok "--annotated - gives the variant line"
else
  bad "--annotated - (rc $rc) gave no variant line"; cat "$T/out2" "$T/err2"
fi

# 3. a piped two-sample file is refused
rc=0
q --gvcf - < "$T/two.vcf" > "$T/out3" 2> "$T/err3" || rc=$?
if [ "$rc" -ne 0 ] && grep -q '2 samples (SYNTH_A, SYNTH_B)' "$T/err3" && ! grep -q '^ *genotype: ' "$T/out3"; then
  ok "a piped two-sample file is refused"
else
  bad "a piped two-sample file (rc $rc) was not refused"; cat "$T/out3" "$T/err3"
fi

# 4. two queries, one piped genotype file: both answer the same genotype
rc=0
qs --gvcf - -- chr20:100 chr20:100 < "$T/one.vcf" > "$T/out4" 2> "$T/err4" || rc=$?
n=$(grep -c "^ *${want}" "$T/out4")
if [ "$rc" -eq 0 ] && [ -n "$want" ] && [ "$n" -eq 2 ]; then
  ok "two queries on --gvcf - both answer"
else
  bad "two queries on --gvcf - (rc $rc) gave $n genotype line(s), want 2"; cat "$T/out4" "$T/err4"
fi

# 5. both files on stdin is refused
rc=0
q --gvcf - --annotated - < "$T/one.vcf" > "$T/out5" 2> "$T/err5" || rc=$?
if [ "$rc" -ne 0 ] && grep -q "cannot both read stdin" "$T/err5"; then
  ok "--gvcf - with --annotated - is refused"
else
  bad "--gvcf - with --annotated - (rc $rc) was not refused"; cat "$T/out5" "$T/err5"
fi

[ "$fails" -eq 0 ] || exit 1
