#!/usr/bin/env bash
# Exercise the paired input path used by step 38. A valid, nonempty index
# from before chr2 was added passes the old header and provenance checks.
set -euo pipefail
PGP_ROOT=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "$PGP_ROOT/versions.env"
# shellcheck source=../scripts/lib/companion-input.sh
. "$PGP_ROOT/scripts/lib/companion-input.sh"
workdir=$(mktemp -d)
trap 'cleanup_input_validation; rm -rf "$workdir"' EXIT
cd "$workdir"
workdir=$PWD
REF_FASTA_C="$workdir/ref.fa"
printf 'chr1\t130000\t6\t60\t61\nchr2\t130000\t132179\t60\t61\n' > ref.fa.fai
validator="$PGP_ROOT/scripts/lib/input-validation.sh"
# Use native bcftools when available. Otherwise run the repo's pinned image.
if ! command -v bcftools >/dev/null; then
  mkdir bin
  # shellcheck disable=SC2016  # The wrapper expands its own arguments and working directory.
  printf '#!/bin/sh\nexec docker run --rm -i -u "$(id -u):$(id -g)" -v "%s:%s" -w "$PWD" "%s" bcftools "$@"\n' \
    "$workdir" "$workdir" "$BCFTOOLS_IMAGE" > bin/bcftools
  chmod +x bin/bcftools
  export PATH="$workdir/bin:$PATH"
fi
cpath() { printf '%s\n' "$1"; }
run_in() {
  while [ "$#" -gt 0 ] && [ "$1" != "$BCFTOOLS_IMAGE" ]; do shift; done
  shift
  if [ "$1" = bash ]; then
    shift 2
    bash "$PGP_ROOT/scripts/lib/input-validation.sh" "$@"
  else
    "$@"
  fi
}
awk 'BEGIN {
  OFS="\t"
  print "##fileformat=VCFv4.2"
  print "##contig=<ID=chr1,length=130000>"
  print "##contig=<ID=chr2,length=130000>"
  print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
  print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">"
  print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
  print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","S1"
  for (i=1;i<=1200;i++)
    print (i<=600 ? "chr1" : "chr2"),100*i,".","A","G",".","PASS",".","GT:AD:DP",(i%2 ? "0/0:30,0:30" : (i%10 ? "0/1:15,15:30" : "1/1:0,30:30"))
}' > calls.vcf
grep -v '^chr2' calls.vcf | bcftools view --no-version -Oz -o partial.vcf.gz
# Append chr2 as a second block so the old offsets on chr1 remain valid.
size=$(wc -c < partial.vcf.gz)
head -c "$((size - 28))" partial.vcf.gz > full.vcf.gz
bcftools view --no-version -H -Oz -t chr2 calls.vcf >> full.vcf.gz
failed=0
for kind in tbi csi; do
  mkdir "$kind"
  v="$workdir/$kind/in.vcf.gz"
  g="$workdir/$kind/in.g.vcf.gz"
  bcftools index "--$kind" partial.vcf.gz
  for file in "$v" "$g"; do
    cp full.vcf.gz "$file"
    cp "partial.vcf.gz.$kind" "$file.$kind"
  done
  bash "$validator" bind-pair ref.fa.fai DeepVariant test fixture "$v" "$v.$kind" "$g" "$g.$kind" > "$g.pair.tsv"
  prepare_variant_inputs "$v" "$g" required "$workdir"
  count=$(bcftools view -H -r chr1,chr2 "$CHECKED_GVCF" | wc -l)
  vcf_count=$(bcftools view -H -r chr1,chr2 "$CHECKED_VCF" | wc -l)
  if [ "$count" -ne 1200 ] || [ "$vcf_count" -ne 1200 ]; then
    echo "FAIL: $kind family input exposed $count of 1200 calls (VCF count $vcf_count)" >&2
    failed=1
  else
    echo "PASS: $kind family input exposes all 1200 calls"
  fi
  for file in "$v" "$g"; do
    cmp full.vcf.gz "$file"
    cmp "partial.vcf.gz.$kind" "$file.$kind"
  done
  # Pair evidence still binds the original index, even though a fresh one
  # is used for queries. A changed source must be rejected.
  bcftools index --force "--$kind" "$g"
  if prepare_variant_inputs "$v" "$g" required "$workdir" 2>"$kind.err"; then
    echo "FAIL: accepted a changed $kind index under the original receipt" >&2
    exit 1
  fi
  grep -q 'provenance does not bind' "$kind.err"
done
exit "$failed"
