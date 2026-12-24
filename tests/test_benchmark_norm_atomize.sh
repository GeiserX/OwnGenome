#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# benchmark-variants.sh splits MNPs before its pairwise comparison.
#
# FreeBayes writes two neighbouring changes on one haplotype as one MNP
# (AC>GT); DeepVariant and GATK write two SNVs (A>G, C>T). bcftools norm
# -m-both splits multiallelic records only, so bcftools isec matched no
# record and counted one call as two disagreements. The pairwise
# normalisation now runs with -a (--atomize).
#
#   1. the command the script runs on each caller's VCF has -a;
#   2. with a bcftools on PATH (or in BCFTOOLS), that command, run as the
#      script runs it, makes the MNP and the two SNVs the same two records,
#      and bcftools isec counts them shared. Without one, this part is skipped;
#      the og-musl job of guard.yml runs it with the pinned bcftools.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${ROOT}/scripts/benchmark-variants.sh"
fail() { echo "FAIL: $*" >&2; exit 1; }

# The normalisation command, the single-quoted bash -c body.
CMD=$(grep -E "^[[:space:]]+'bcftools norm .*bcftools index" "$SCRIPT" | sed -e "s/^[[:space:]]*'//" -e "s/' \\\\\$//")
[ "$(grep -c . <<<"$CMD")" -eq 1 ] || fail "want one pairwise normalisation command in ${SCRIPT}, found: ${CMD}"
grep -qE '(^| )bcftools norm( [^&]*)? (-a|--atomize)( |$)' <<<"$CMD" \
  || fail "the pairwise normalisation does not split MNPs (no -a): ${CMD}"
echo "PASS 1: the pairwise normalisation splits MNPs: ${CMD}"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
# shellcheck source=pinned-bcftools.sh
. "${ROOT}/tests/pinned-bcftools.sh"
pinned_bcftools "$WORK"
BCF=${BCFTOOLS:-$(command -v bcftools || true)}
if [ -z "$BCF" ]; then
  echo "SKIP 2: no bcftools on PATH (the og-musl job of guard.yml runs this part)"
  exit 0
fi
BIN="${WORK}/bin"
mkdir -p "$BIN"
ln -s "$BCF" "${BIN}/bcftools"

# A 300-base made-up reference with AC at positions 100-101.
SEQ=$(awk 'BEGIN { b = "ACGT"; for (i = 1; i <= 300; i++) printf "%s", substr(b, (i * 7 + i * i) % 4 + 1, 1) }')
SEQ="${SEQ:0:99}AC${SEQ:101}"
printf '>chr1\n%s\n' "$SEQ" > "${WORK}/ref.fa"
printf 'chr1\t300\t6\t300\t301\n' > "${WORK}/ref.fa.fai"
HEADER='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=300>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
# shellcheck disable=SC2059  # the header holds the format
printf "${HEADER}chr1\t100\t.\tAC\tGT\t50\tPASS\t.\tGT\t0|1\n" > "${WORK}/mnp.vcf"
# shellcheck disable=SC2059
printf "${HEADER}chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0|1\nchr1\t101\t.\tC\tT\t50\tPASS\t.\tGT\t0|1\n" > "${WORK}/snv.vcf"

for v in mnp snv; do
  PATH="${BIN}:${PATH}" bash -euo pipefail -c "$CMD" _ "${WORK}/${v}.vcf" "${WORK}/${v}.norm.vcf.gz" "${WORK}/ref.fa" 'ALT!="." && GT~"[1-9]"' 2>/dev/null \
    || fail "the normalisation failed on ${v}.vcf"
done
"$BCF" isec -p "${WORK}/isec" -f .,PASS "${WORK}/mnp.norm.vcf.gz" "${WORK}/snv.norm.vcf.gz"
count() { grep -c '^[^#]' "${WORK}/isec/$1" || true; }
[ "$(count 0002.vcf)" -eq 2 ] && [ "$(count 0000.vcf)" -eq 0 ] && [ "$(count 0001.vcf)" -eq 0 ] \
  || fail "MNP vs two SNVs: shared $(count 0002.vcf), MNP only $(count 0000.vcf), SNVs only $(count 0001.vcf); want 2, 0, 0"
echo "PASS 2: an MNP and the same two SNVs count as shared"
