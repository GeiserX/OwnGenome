#!/usr/bin/env bash
# docs/vcf-first.md step 4 takes the name out of a VCF by keeping a list of
# header lines. Run its keep pattern, as written on the page, on a synthetic
# header: the lines the pipeline reads (array tags, the caller versions as
# DeepVariant and Clair3 write them) stay, and every line that can carry a
# name or a path goes, a caller version with anything after the number too.
# Step 1's preview must list exactly the lines step 4 drops.
set -euo pipefail
cd "$(dirname "$0")/.."
PAGE=docs/vcf-first.md
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# The single-quoted grep -E pattern of the first line in PAGE matching $1.
pattern_after() {
  grep -m1 -- "$1" "$PAGE" | sed -E "s/.*grep -v?E '([^']*)'.*/\1/"
}
keep=$(pattern_after "| grep -E '")
preview=$(pattern_after "grep -vE '")
[ -n "$keep" ] || { echo "FAIL: no step 4 keep pattern in $PAGE"; exit 1; }

header=$(cat <<'EOF'
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##ALT=<ID=NON_REF,Description="Any other allele">
##contig=<ID=chr1,length=248956422>
##source=OwnGenome-chip-to-vcf
##PGP_SOURCE=genotyping_array
##DeepVariant_version=1.6.1
##clair3_version=1.0.10
##DeepVariant_version=1.6.1 run for jexample
##clair3_version=1.0.10;/data/jexample/run
##Clair3_version=jexample
##source=OwnGenome-chip-to-vcf jexample
##GVCFBlock0-20=minGQ=0(inclusive),maxGQ=20(exclusive)
##bcftoolsCommand=mpileup -f ref.fa jexample.bam
##commandline="caller --sample jexample"
##cmdline=caller jexample
##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller -I jexample.bam">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	jexample
EOF
)

kept=$(grep -E "$keep" <<<"$header" || true)
for line in '##source=OwnGenome-chip-to-vcf' '##PGP_SOURCE=genotyping_array' \
  '##DeepVariant_version=1.6.1' '##clair3_version=1.0.10'; do
  if grep -qxF -- "$line" <<<"$kept"; then
    pass "step 4 keeps ${line}"
  else
    fail "step 4 drops ${line}, which the pipeline reads"
  fi
done
if grep -v '^#CHROM' <<<"$kept" | grep -q jexample; then
  fail "step 4 keeps a header line that names the sample or a path: $(grep -v '^#CHROM' <<<"$kept" | grep jexample)"
else
  pass "step 4 drops every line that names the sample or a path"
fi
if grep -q '^##GVCFBlock' <<<"$kept"; then
  fail "step 4 keeps a ##GVCFBlock line"
else
  pass "step 4 drops ##GVCFBlock"
fi

dropped=$(grep -vE "$keep" <<<"$header" || true)
shown=$(grep -vE "$preview" <<<"$header" || true)
if [ "$dropped" = "$shown" ]; then
  pass "step 1 lists exactly the lines step 4 drops"
else
  fail "step 1 lists other lines than step 4 drops: $(diff <(echo "$dropped") <(echo "$shown") | tr '\n' ' ')"
fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
