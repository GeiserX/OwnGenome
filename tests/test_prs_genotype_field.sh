#!/usr/bin/env bash
# Step 25 and the Nextflow PRS module choose GT or DS once before filtering
# (scripts/lib/prs-genotype-field.awk) and carry that choice through to
# pgsc_calc's samplesheet, GENOTYPE_FIELD, and the "(DS dosages)" label.
# Requires neither Docker nor Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
STEP=${1:-${REPO}/scripts/25-prs.sh}
MODULE=${2:-${REPO}/modules/local/prs/main.nf}
WORKFLOW=${3:-${REPO}/workflows/clinical.nf}
FIELD_AWK="${REPO}/scripts/lib/prs-genotype-field.awk"
FILTER_AWK="${REPO}/scripts/lib/prs-selected-genotype.awk"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

vcf() { # vcf NAME FORMAT_LINES [EXTRA_RECORD]: uncompressed synthetic VCF
  {
    printf '##fileformat=VCFv4.2\n%b' "$2"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
    printf 'chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DS\t0/1:0.65\n'
    if [ -n "${3:-}" ]; then printf '%b' "$3"; fi
  } > "${WORK}/$1.vcf"
}
vcf imputed '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n'
vcf imputed_multi '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n' 'chr1\t200\t.\tA\tG,T\t.\tPASS\t.\tGT:DS\t0/1:0.5,0.2\n'
vcf imputed_multi_missing_gt '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n' 'chr1\t200\t.\tA\tG,T\t.\tPASS\t.\tGT:DS\t./.:0.5,0.2\n'
vcf called '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DSX,Number=1,Type=Float,Description="Not a dosage">\n'
vcf dosage_values '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n' \
  'chr1\t200\t.\tA\tG\t.\tPASS\t.\tGT:DS\t./.:0.65\nchr1\t300\t.\tA\tG\t.\tPASS\t.\tGT:DS\t0/1:.\nchr1\t400\t.\tA\tG\t.\tPASS\t.\tDS\t0.65\n'

check() { # check NAME WANT GOT
  if [ "$2" = "$3" ]; then echo "ok:   $1"; else echo "FAIL: $1: want $2, got $3"; FAILS=$((FAILS + 1)); fi
}

pick_field() {
  awk -F '\t' -f "$FIELD_AWK" "${WORK}/$1.vcf"
}

check "imputed VCF with FORMAT/DS is scored on DS" DS "$(pick_field imputed)"
check "imputed VCF with a multiallelic record stays on GT" GT "$(pick_field imputed_multi)"
check "imputed VCF whose only multiallelic record has GT ./. stays on GT" GT "$(pick_field imputed_multi_missing_gt)"
check "VCF without FORMAT/DS is scored on GT" GT "$(pick_field called)"

filter_count() { # field VCF: count records retained by the score-site filter
  awk -v genotype_field="$1" -f "$FILTER_AWK" "${WORK}/$2.vcf" | grep -vc '^#'
}

check "DS filtering keeps usable dosage without a called GT" 3 "$(filter_count DS dosage_values)"
check "GT filtering keeps only fully called genotypes" 2 "$(filter_count GT dosage_values)"

# Single-selection invariant: neither step 25 nor the Nextflow module re-selects
# GT/DS after filtering.
check "step: uses prs-genotype-field.awk once" 1 \
  "$(grep -c 'prs-genotype-field\.awk' "$STEP")"
check "step: no second FORMAT/DS selection block" 0 \
  "$(grep -c '##FORMAT=<ID=DS,' "$STEP" || true)"
check "module: no second FORMAT/DS selection block" 0 \
  "$(grep -c '##FORMAT=<ID=DS,' "$MODULE" || true)"

# Both carry GENOTYPE_FIELD from the first choice to samplesheet.csv,
# GENOTYPE_FIELD file (Nextflow), and the "(DS dosages)" label.
check "step: sets GENOTYPE_FIELD=GT on the gVCF path" 1 \
  "$(grep -c '^  GENOTYPE_FIELD=GT$' "$STEP")"
check "step: the samplesheet has vcf_genotype_field" 1 \
  "$(grep -c 'sampleset,path_prefix,chrom,format,vcf_genotype_field' "$STEP")"
check "module: PRS_SCORE_SITES emits env('GENOTYPE_FIELD')" 1 \
  "$(grep -c "env('GENOTYPE_FIELD')" "$MODULE")"
check "module: PRS takes val(genotype_field)" 1 \
  "$(grep -c 'val(genotype_field)' "$MODULE")"
# shellcheck disable=SC2016  # literal Groovy-escaped variable searched in module
check "module: PRS writes GENOTYPE_FIELD from input" 1 \
  "$(grep -c 'echo "\\\$GENOTYPE_FIELD" > pgsc_calc/GENOTYPE_FIELD' "$MODULE")"
check "module: the samplesheet has vcf_genotype_field" 1 \
  "$(grep -c 'sampleset,path_prefix,chrom,format,vcf_genotype_field' "$MODULE")"
check "workflow: clinical.nf forwards genotype_field from PRS_SCORE_SITES to PRS" 1 \
  "$(grep -c 'map { _id, meta, vcf, kind, genotype_field, pgs -> \[meta, vcf, kind, genotype_field, pgs\] }' "$WORKFLOW")"

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed."
