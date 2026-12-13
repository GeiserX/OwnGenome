#!/usr/bin/env bash
set -euo pipefail
PGP_ROOT=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "$PGP_ROOT/versions.env"
# shellcheck source=../scripts/lib/companion-input.sh
. "$PGP_ROOT/scripts/lib/companion-input.sh"
# companion-input.sh tells bgzip from plain gzip with common.sh's check.
eval "$(sed -n '/^_bgzf_complete()/,/^}/p' "$PGP_ROOT/scripts/lib/common.sh")"
workdir=$(mktemp -d)
trap 'cleanup_input_validation; rm -rf "$workdir"' EXIT
cd "$workdir"
workdir=$PWD
REF_FASTA_C="$workdir/ref.fa"
printf 'chr1\t130000\t6\t60\t61\nchr2\t130000\t132179\t60\t61\n' > ref.fa.fai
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

# A valid index from before chr2 was appended. Keep the offsets on chr1
# correct, and give the index the same timestamp as the finished file.
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=130000>' '##contig=<ID=chr2,length=130000>' > calls
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t.\tPASS\t.\n' >> calls
bcftools view --no-version -Oz -o partial.gz calls
printf 'chr2\t200\t.\tA\tG\t.\tPASS\t.\n' >> calls
head -c "$(($(wc -c < partial.gz) - 28))" partial.gz > full.gz
bcftools view --no-version -H -Oz -t chr2 calls >> full.gz
failed=0
for kind in tbi csi; do
  bcftools index "--$kind" partial.gz
  for mode in optional lookup; do
    dir="$workdir/$kind-$mode"
    mkdir "$dir"
    v="$dir/in.vcf.gz"
    cp full.gz "$v"
    cp "partial.gz.$kind" "$v.$kind"
    touch -r "$v" "$v.$kind"
    [ -z "$(bcftools view -H -r chr2 "$v")" ]
    prepare_variant_inputs "$v" "" "$mode" "$workdir"
    # Step 06 chooses its targets from the index. Step 14 also seeks by region.
    contigs=$(bcftools index -s "$CHECKED_VCF" | cut -f1)
    hits=$(bcftools query -r chr2:200 -f '%CHROM:%POS %REF>%ALT\n' "$CHECKED_VCF")
    if [[ $contigs != $'chr1\nchr2' || $hits != 'chr2:200 A>G' ]]; then
      echo "FAIL: $kind $mode lost the chr2 call" >&2
      failed=1
    else
      echo "PASS: $kind $mode found the chr2 call"
    fi
    cmp full.gz "$v"
    cmp "partial.gz.$kind" "$v.$kind"
    [ "$(find "$dir" -type f | wc -l)" -eq 2 ]
  done
done
# A VCF in plain gzip cannot be indexed. In both modes it is read as
# supplied, as before, and preparing it must not stop the step.
gzip -dc full.gz | gzip -c > plain.gz
if _bgzf_complete plain.gz || ! _bgzf_complete full.gz; then
  echo "FAIL control: the BGZF check cannot tell plain gzip from bgzip" >&2
  exit 1
fi
for mode in optional lookup; do
  dir="$workdir/plain-$mode"
  mkdir "$dir"
  v="$dir/in.vcf.gz"
  cp plain.gz "$v"
  cp partial.gz.tbi "$v.tbi"
  touch -r "$v" "$v.tbi"
  if ! prepare_variant_inputs "$v" "" "$mode" "$workdir" 2> "$dir.err"; then
    echo "FAIL: plain gzip $mode with an older index stopped the step:" >&2
    cat "$dir.err" >&2
    failed=1
    continue
  fi
  hits=$(gzip -dc "$CHECKED_VCF" | awk -F '\t' '$1 == "chr2" {print $1 ":" $2}')
  if [ "$hits" != chr2:200 ] || ! grep -q '^NOTICE: .* is not bgzip-compressed' "$dir.err"; then
    echo "FAIL: plain gzip $mode was not read as supplied with a notice" >&2
    failed=1
  else
    echo "PASS: plain gzip $mode is read as supplied"
  fi
  cmp plain.gz "$v"
  cmp partial.gz.tbi "$v.tbi"
done
# Lookup still streams a VCF without an index.
prepare_variant_inputs "$workdir/full.gz" "" lookup "$workdir"
[ "$CHECKED_VCF" = "$workdir/full.gz" ]
exit "$failed"
