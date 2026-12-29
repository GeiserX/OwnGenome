#!/usr/bin/env bash
# Step 06's combined alleles through the real fill: og clinvar join-adjacent
# --mode prepare, the pinned bcftools +fill-from-fasta, then --mode finish,
# against --mode build on the same calls. A pair whose span ends at the last
# base of the sequence (A>T and AG>A at 30 of 31 bases, which are AG>T) asks
# the fill for no base past the end, so the plugin fills it; a request one
# base past the end makes the plugin stop. Both outputs index and hold the
# same records: AG>T at 30 and, as a control inside the sequence, AC>G at 16.
. "$(dirname "$0")/lib.sh"

T="$CASE_TMP"
OG="${REPO}/bin/og"
bt() { docker run --rm -u "$(id -u):$(id -g)" -v "${E2E_WORK}:${E2E_WORK}" "$BCFTOOLS_IMAGE" bcftools "$@"; }

# GRCh38 chr22 from 30000200, as contig t: 16 is A and 17 C, 30 A and 31 G.
SEQ=GCCTGTAATCCCAGCACTTTGGGAGGCTGAG
printf '>t\n%s\n' "$SEQ" > "${T}/ref.fa"
printf 't\t%s\t3\t%s\t%s\n' "${#SEQ}" "${#SEQ}" "$((${#SEQ} + 1))" > "${T}/ref.fa.fai"
{
  printf '##fileformat=VCFv4.2\n##contig=<ID=t,length=%s>\n' "${#SEQ}"
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  printf '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
  printf 't\t16\t.\tA\tG\t50\tPASS\t.\tGT:PS\t0|1:100\n'
  printf 't\t16\t.\tAC\tA\t50\tPASS\t.\tGT:PS\t0|1:100\n'
  printf 't\t30\t.\tA\tT\t50\tPASS\t.\tGT:PS\t0|1:100\n'
  printf 't\t30\t.\tAG\tA\t50\tPASS\t.\tGT:PS\t0|1:100\n'
} > "${T}/calls.vcf"

"$OG" clinvar join-adjacent --mode build --fasta "${T}/ref.fa" "${T}/calls.vcf" > "${T}/built.vcf"
"$OG" clinvar join-adjacent --mode prepare "${T}/calls.vcf" > "${T}/cand.vcf"
bt +fill-from-fasta "${T}/cand.vcf" -- -c INFO/PGP_JOIN_SEQ -f "${T}/ref.fa" > "${T}/filled.vcf" 2> "${T}/fill.err"
check_eq "bcftools +fill-from-fasta fills every candidate" "$?" 0
cat "${T}/fill.err"
"$OG" clinvar join-adjacent --mode finish "${T}/filled.vcf" > "${T}/finished.vcf"
for v in built finished; do
  bt view -Oz -o "${T}/${v}.vcf.gz" "${T}/${v}.vcf" && bt index -t "${T}/${v}.vcf.gz"
  check "the ${v} records index" test -s "${T}/${v}.vcf.gz.tbi"
done
records() { bt view -H "${T}/$1.vcf.gz" | cut -f1,2,4,5 | tr '\t\n' ' ;'; }
check_eq "build writes AC>G at 16 and AG>T at 30" "$(records built)" "t 16 AC G;t 30 AG T;"
check_eq "prepare, the fill and finish write the same records" "$(records finished)" "$(records built)"

finish
