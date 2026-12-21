#!/usr/bin/env bash
# An unpaired VCF with an index beside it is never read through that index.
# prepare_variant_inputs writes a private bgzip copy with an index built from
# its own bytes, whatever the supplied file's compression, the index's age or
# its contents. Each case checks what step 06 derives its targets from
# (bcftools index -s) and a region query, as steps 14 and lookup make.
set -euo pipefail
PGP_ROOT=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "$PGP_ROOT/versions.env"
# shellcheck source=../scripts/lib/common.sh
. "$PGP_ROOT/scripts/lib/common.sh"
# shellcheck source=../scripts/lib/companion-input.sh
. "$PGP_ROOT/scripts/lib/companion-input.sh"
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

# A valid index from before chr2 was appended. Its offsets on chr1 are
# correct, so a reader that trusts it finds chr1 and silently misses chr2.
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=130000>' '##contig=<ID=chr2,length=130000>' > calls
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t.\tPASS\t.\n' >> calls
bcftools view --no-version -Oz -o partial.gz calls
printf 'chr2\t200\t.\tA\tG\t.\tPASS\t.\n' >> calls
head -c "$(($(wc -c < partial.gz) - 28))" partial.gz > full.gz
bcftools view --no-version -H -Oz -t chr2 calls >> full.gz
bcftools index -t partial.gz
bcftools index -c partial.gz
eof=$(tail -c 28 full.gz | od -An -v -tx1 | tr -d ' \n')
[ "$eof" = 1f8b08040000000000ff0600424302001b0003000000000000000000 ]
# The four ways the same records arrive: bgzip; plain gzip; bgzip without
# its end-of-file block; plain gzip with that block appended. The third
# must stop the preparation, the others must be read in full.
cp full.gz bgzf.gz
gzip -dc full.gz | gzip -c > plain.gz
head -c "$(($(wc -c < full.gz) - 28))" full.gz > noeof.gz
{ cat plain.gz; tail -c 28 full.gz; } > fakeeof.gz
# Controls: the poisoned index hides chr2, and every input holds it.
cp partial.gz.tbi probe.gz.tbi; cp full.gz probe.gz; touch -r probe.gz probe.gz.tbi
[ "$(bcftools index -s probe.gz | cut -f1)" = chr1 ]
for f in bgzf plain noeof fakeeof; do
  [ "$(gzip -dc "$f.gz" | grep -c '^chr')" -eq 2 ]
done

failed=0
pass() { echo "PASS: $*"; }
fail() { echo "FAIL: $*" >&2; failed=1; }
# check LABEL: CHECKED_VCF is private, holds chr1 and chr2 as step 06 and a
# region query see them, and records no bcftools command line.
check() {
  local label=$1 contigs hits
  if [ "$CHECKED_VCF" = "$v" ] || [[ $CHECKED_VCF != "$workdir"/.input-check.* ]]; then
    fail "$label: read the supplied file ($CHECKED_VCF)"
    return
  fi
  contigs=$(bcftools index -s "$CHECKED_VCF" | awk '$3 > 0 {print $1}' | sort -u)
  hits=$(bcftools query -r chr2:200 -f '%CHROM:%POS %REF>%ALT\n' "$CHECKED_VCF")
  if [[ $contigs != $'chr1\nchr2' || $hits != 'chr2:200 A>G' ]]; then
    fail "$label: lost the chr2 call (targets: ${contigs//$'\n'/ })"
  elif bcftools view --no-version -h "$CHECKED_VCF" | grep '^##bcftools_' > /dev/null; then
    fail "$label: the private copy records a bcftools command line"
  else
    pass "$label: targets chr1 chr2 and found the chr2 call"
  fi
}
n=0
for form in bgzf plain noeof fakeeof; do
  for kind in tbi csi; do
    for age in older equal; do
      for mode in optional lookup; do
        n=$((n + 1))
        dir="$workdir/case$n"
        mkdir "$dir"
        v="$dir/in.vcf.gz"
        cp "$form.gz" "$v"
        cp "partial.gz.$kind" "$v.$kind"
        if [ "$age" = older ]; then touch -t 202001010000 "$v.$kind"; else touch -r "$v" "$v.$kind"; fi
        label="$form $kind $age $mode"
        if [ "$form" = noeof ]; then
          # bcftools refuses bgzip without its end-of-file block, which is
          # how a cut-short file looks. The step stops and names the file.
          if prepare_variant_inputs "$v" "" "$mode" "$workdir" 2> "$dir.err"; then
            fail "$label: preparation finished"
          elif ! grep -q "^ERROR: could not read $v to build a private indexed copy" "$dir.err"; then
            fail "$label: stopped without the expected message: $(cat "$dir.err")"
          else
            pass "$label: stopped with a clear message"
          fi
        elif ! prepare_variant_inputs "$v" "" "$mode" "$workdir" 2> "$dir.err"; then
          fail "$label: preparation stopped: $(cat "$dir.err")"
          continue
        else
          check "$label"
        fi
        # The supplied files stay as they were, and nothing is added beside them.
        cmp "$form.gz" "$v"
        cmp "partial.gz.$kind" "$v.$kind"
        [ "$(find "$dir" -type f | wc -l)" -eq 2 ]
      done
    done
  done
done
# A sidecar that is not an index at all is ignored too.
for mode in optional lookup; do
  dir="$workdir/garbage-$mode"
  mkdir "$dir"
  v="$dir/in.vcf.gz"
  cp bgzf.gz "$v"
  head -c 100 /dev/urandom > "$v.tbi"
  if ! prepare_variant_inputs "$v" "" "$mode" "$workdir" 2> "$dir.err"; then
    fail "corrupt index $mode: preparation stopped: $(cat "$dir.err")"
  else
    check "corrupt index $mode"
  fi
done
# A truncated or corrupt VCF stops the preparation with a clear message.
head -c "$(($(wc -c < plain.gz) / 2))" plain.gz > cut.gz
{ head -c 40 /dev/zero | tr '\0' x; tail -c 28 full.gz; } > junk.gz
for bad in cut junk; do
  dir="$workdir/bad-$bad"
  mkdir "$dir"
  v="$dir/in.vcf.gz"
  cp "$bad.gz" "$v"
  cp partial.gz.tbi "$v.tbi"
  if prepare_variant_inputs "$v" "" optional "$workdir" 2> "$dir.err"; then
    fail "$bad input: preparation finished"
  elif ! grep -q "^ERROR: could not read $v to build a private indexed copy" "$dir.err"; then
    fail "$bad input: stopped without the expected message: $(cat "$dir.err")"
  else
    pass "$bad input: stopped with a clear message"
  fi
done
# Lookup still streams a VCF without an index.
prepare_variant_inputs "$workdir/full.gz" "" lookup "$workdir"
[ "$CHECKED_VCF" = "$workdir/full.gz" ]
exit "$failed"
