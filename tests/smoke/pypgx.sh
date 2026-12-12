# shellcheck shell=sh
# PYPGX_IMAGE row: the CYP2D6 path of step 32 (depth of coverage, VDR control
# statistics, run-ngs-pipeline) on the GIAB slice, with the pypgx-bundle tag
# PYPGX_BUNDLE_VERSION names. pypgx makes the input VCF itself.
set -e
export PYPGX_BUNDLE=/in/pypgx-bundle
ln -sfn /in/pypgx-bundle "${HOME}/pypgx-bundle"
BAM=/in/HG002_slice.bam
pypgx create-input-vcf input.vcf.gz /in/ref.fa "$BAM" --assembly GRCh38 --genes CYP2D6
pypgx prepare-depth-of-coverage depth.zip "$BAM" --assembly GRCh38 --genes CYP2D6
pypgx compute-control-statistics VDR control.zip "$BAM" --assembly GRCh38
pypgx run-ngs-pipeline CYP2D6 CYP2D6 --variants input.vcf.gz --depth-of-coverage depth.zip \
  --control-statistics control.zip --assembly GRCh38
# The Genotype of the first row of results.zip's data.tsv.
DATA=$(unzip -l CYP2D6/results.zip | awk '$NF ~ /data\.tsv$/ {print $NF; exit}')
[ -n "$DATA" ] || { echo "CYP2D6/results.zip holds no data.tsv"; exit 1; }
unzip -p CYP2D6/results.zip "$DATA" | awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) if ($i == "Genotype") c = i; next }
  c { print $c; found = 1; exit }
  END { if (!found) { print "no Genotype row in data.tsv" > "/dev/stderr"; exit 1 } }' > CYP2D6.genotype.txt
cat CYP2D6.genotype.txt

# Replay the same writer input across processes. Compare the full member,
# since ZIP timestamps and temporary directory names may change.
input=CYP2D6/consolidated-variants.zip
[ -f "$input" ] || input=CYP2D6/imported-variants.zip
unzip -p CYP2D6/alleles.zip '*/data.tsv' > original.tsv
# shellcheck source=../../scripts/lib/pypgx-writer.sh
. /pypgx-writer.sh
for seed in 0 1 12345; do
  PYTHONHASHSEED=$seed pypgx predict-alleles "$input" "replay-$seed.zip"
  unzip -p "replay-$seed.zip" '*/data.tsv' > "replay-$seed.tsv"
  cmp -s replay-0.tsv "replay-$seed.tsv" || { echo "Unstable VariantData" >&2; exit 1; }
done

# Check each original key with its original fraction, including multiplicity.
pairs() {
  awk -F '\t' '
    NR == 1 { for (i=1; i<=NF; i++) if ($i == "VariantData") col=i; if (!col) exit 1; next }
    {
      n=split($col, groups, ";")
      for (i=1; i<=n; i++) {
        if (!groups[i]) continue
        fields=split(groups[i], part, ":")
        if (fields == 2 && part[2] == "default") { print NR, i, groups[i]; continue }
        count=split(part[2], keys, ",")
        if (fields != 3 || count != split(part[3], values, ",")) exit 1
        for (j=1; j<=count; j++) print NR, i, part[1], keys[j], values[j]
      }
    }
    END { if (NR < 2) exit 1 }
  ' "$1" > pairs.txt
  LC_ALL=C sort pairs.txt
}
pairs original.tsv > original.pairs
pairs replay-0.tsv > replay.pairs
cmp -s original.pairs replay.pairs || { echo "Changed VariantData pairing" >&2; exit 1; }

# Exercise the actual installed serialization block even when the slice
# has only singleton groups. The fixture contains 21 opaque tokens with
# distinct, deliberately non-monotone values. No caller logic is replayed.
replay_writer() {
  block=$(sed -n '/^        af_list = \[\]$/,/^        results.append(.*af_list.*)$/p' "$1" | sed 's/^        //')
  [ -n "$block" ] || { echo "Missing VariantData serializer" >&2; exit 1; }
  PYTHONHASHSEED="$2" python3 -c "
from types import SimpleNamespace
pairs = {'token-%02d' % i: (i*43+9)%101 for i in range(21)}
sample, all_alleles, default_allele = 'row', ['group'], 'default'
star_alleles = {'group': set(pairs)}
consolidated_variants = SimpleNamespace(data=SimpleNamespace(get_af=lambda s, k: pairs[k]))
reformatted_variants, results = {}, []
$block
print(results[0])
"
}
# Compare the exact sorted result as well as the association multiset.
# Sorting keys and values independently would fail both checks.
check_writer() {
  awk 'BEGIN {
    printf "group:"
    for (i=0; i<21; i++) printf "%stoken-%02d", (i ? "," : ""), i
    printf ":"
    for (i=0; i<21; i++) printf "%s%d", (i ? "," : ""), (i*43+9)%101
    print ";"
  }' > expected.txt
  for seed in 0 1 12345; do
    replay_writer "$pkg/api/utils.py" "$seed" > before.txt
    replay_writer "$1" "$seed" > "synthetic-$seed.txt"
    { echo VariantData; cat before.txt; } > before.tsv
    { echo VariantData; cat "synthetic-$seed.txt"; } > after.tsv
    pairs before.tsv > before.pairs
    pairs after.tsv > after.pairs
    cmp -s before.pairs after.pairs || { echo "Changed synthetic VariantData pairing" >&2; exit 1; }
    cmp -s expected.txt "synthetic-$seed.txt" || { echo "Unstable or mispaired VariantData at seed $seed" >&2; exit 1; }
  done
}
check_writer "$pypgx_root/pypgx/api/utils.py"
