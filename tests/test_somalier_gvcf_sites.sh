#!/usr/bin/env bash
# Unit test for scripts/lib/somalier-gvcf-sites.awk (step 38, FAMILY_SOMALIER_GVCF).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
AWK="${ROOT}/scripts/lib/somalier-gvcf-sites.awk"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# Panel sites: chr1:100 A>C, chr1:200 G>T, chr1:300 C>A.
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tC\t.\t.\t.\nchr1\t200\t.\tG\tT\t.\t.\t.\nchr1\t300\t.\tC\tA\t.\t.\t.\n' > "${tmp}/sites.vcf"
H=$'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS'
{
  echo "$H"
  # Another ALT at the A>C site: its 30 reads are G reads, not C reads.
  printf 'chr1\t100\t.\tA\tG,<*>\t40\tPASS\t.\tGT:AD:DP\t1/1:0,30,0:30\n'
  # A reference block over the G>T site.
  printf 'chr1\t150\t.\tA\t<*>\t0\t.\tEND=250\tGT:MIN_DP\t0/0:28\n'
  # The site's own alleles at the C>A site.
  printf 'chr1\t300\t.\tC\tA,<*>\t40\tPASS\t.\tGT:AD:DP\t0/1:14,15,0:29\n'
  # A deletion with <*> over a site position it does not start at.
  printf 'chr1\t299\t.\tTC\tT,<*>\t40\tPASS\t.\tGT:AD:DP\t0/1:12,13,0:25\n'
  # A call away from every site.
  printf 'chr1\t500\t.\tG\tA,<*>\t40\tPASS\t.\tGT:AD:DP\t0/1:10,10,0:20\n'
} > "${tmp}/g.vcf"

awk -f "$AWK" "${tmp}/sites.vcf" "${tmp}/g.vcf" > "${tmp}/out.vcf"
body=$(grep -v '^#' "${tmp}/out.vcf" | cut -f 1,2,5)
want=$'chr1\t150\t<*>\nchr1\t300\tA,<*>'
[ "$body" = "$want" ] || fail "kept records differ: got
${body}
want
${want}"
[ "$(grep -c '^#' "${tmp}/out.vcf")" -eq 2 ] || fail "the header was not kept"
# From standard input too, as the steps pipe it.
[ "$(awk -f "$AWK" "${tmp}/sites.vcf" - < "${tmp}/g.vcf" | grep -vc '^#')" -eq 2 ] || fail "reading the gVCF from standard input differs"
echo "PASS: somalier-gvcf-sites.awk keeps reference blocks and site-allele records only"
