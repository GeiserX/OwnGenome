#!/usr/bin/env bash
# Builds the identity-index fixtures into $1 (default: this folder), with
# samtools, bcftools, bgzip and tabix 1.25 on PATH. Made-up data:
# a 2,000-base chr1, five sites, one sample S with 20 reads over each site.
set -euo pipefail
# Use the checked-in synthetic reference so each rebuild uses the same
# bases, including when writing the derived files to a fresh directory.
here=$(cd "$(dirname "$0")" && pwd)
out=${1:-$here}
mkdir -p "$out"
cd "$out"
if [ ! ref.fa -ef "$here/ref.fa" ]; then cp "$here/ref.fa" ref.fa; fi
samtools faidx ref.fa
seq=$(awk 'NR > 1 { printf "%s", $0 }' ref.fa)
[ "${#seq}" = 2000 ] || { echo "unexpected synthetic reference length" >&2; exit 1; }
ref() { printf '%s' "${seq:$(($1-1)):1}"; }
alt() { case $1 in A) echo G;; C) echo T;; G) echo A;; T) echo C;; esac; }
{
  printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=2000>\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  for p in 200 600 1000 1400 1800; do r=$(ref $p); printf 'chr1\t%s\t.\t%s\t%s\t.\t.\t.\n' $p "$r" "$(alt "$r")"; done
} > sites.vcf
{
  printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=2000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depths">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
  for p in 200 600 1000 1400 1800; do r=$(ref $p); printf 'chr1\t%s\t.\t%s\t%s\t50\tPASS\t.\tGT:AD:DP\t0/1:10,10:20\n' $p "$r" "$(alt "$r")"; done
} > v.vcf
bgzip -c v.vcf > s.vcf.gz
tabix -p vcf -f s.vcf.gz
bcftools index -c -f s.vcf.gz -o s.vcf.gz.csi
# 20 reads of 100 bases over each site.
{
  printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:2000\n@RG\tID:rg\tSM:S\n'
  n=0
  quality=$(printf '%100s' '' | tr ' ' I)
  for p in 200 600 1000 1400 1800; do
    for ((k=1; k<=20; k++)); do
      s=$((p-50+k)); n=$((n+1))
      printf 'r%s\t0\tchr1\t%s\t60\t100M\t*\t0\t0\t%s\t%s\tRG:Z:rg\n' $n $s "${seq:$((s-1)):100}" "$quality"
    done
  done
} > a.sam
samtools sort -o s.bam a.sam 2>/dev/null
samtools index -b s.bam s.bam.bai
samtools index -c s.bam s.bam.csi
samtools view -C -T ref.fa -o s.cram s.bam
samtools index s.cram s.cram.crai
rm -f a.sam v.vcf
