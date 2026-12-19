#!/usr/bin/env bash
# Step 25 and the Nextflow PRS module tell pgsc_calc which VCF field to score:
# DS (imputed dosages) when a variant-only VCF declares FORMAT/DS, GT
# otherwise. Runs the "genotype field" block of each on synthetic VCFs.
# Requires neither Docker nor Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
STEP=${1:-${REPO}/scripts/25-prs.sh}
MODULE=${2:-${REPO}/modules/local/prs/main.nf}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# The block between the markers. In the module, Groovy turns \\ into \ and
# \$ into $; any other escape is refused, so it cannot be misread.
# shellcheck disable=SC2016  # the dollar signs are awk's
block() {
  awk -v groovy="$2" '
    { text = text $0 "\n" }
    END {
      begin = "# >>> genotype field"; end = "# <<< genotype field"
      b = index(text, begin)
      if (!b) { print "no genotype field block in " FILENAME > "/dev/stderr"; exit 1 }
      rest = substr(text, b + length(begin))
      e = index(rest, end)
      if (!e) { print "no genotype field block end in " FILENAME > "/dev/stderr"; exit 1 }
      block = substr(rest, 1, e - 1)
      nl = index(block, "\n")
      block = nl ? substr(block, nl + 1) : ""
      if (!groovy) { print block; exit }
      out = ""
      for (i = 1; i <= length(block); i++) {
        c = substr(block, i, 1)
        if (c == "\\") {
          nxt = substr(block, i + 1, 1)
          if (nxt != "\\" && nxt != "$") { print "unexpected Groovy escape \\" nxt > "/dev/stderr"; exit 1 }
          out = out nxt; i++
        } else out = out c
      }
      print out
    }' "$1"
}
block "$STEP" 0 > "${WORK}/step.sh"
block "$MODULE" 1 > "${WORK}/module.sh"

vcf() { # vcf NAME FORMAT_LINES [EXTRA_RECORD]: a bgzip-free gzip VCF
  {
    printf '##fileformat=VCFv4.2\n%b' "$2"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
    printf 'chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DS\t0/1:0.65\n'
    if [ -n "${3:-}" ]; then printf '%b' "$3"; fi
  } | gzip -c > "${WORK}/$1.vcf.gz"
}
vcf imputed '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n'
vcf imputed_multi '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n' 'chr1\t200\t.\tA\tG,T\t.\tPASS\t.\tGT:DS\t0/1:0.5,0.2\n'
vcf called '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DSX,Number=1,Type=Float,Description="Not a dosage">\n'
vcf dosage_values '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n' \
  'chr1\t200\t.\tA\tG\t.\tPASS\t.\tGT:DS\t./.:0.65\nchr1\t300\t.\tA\tG\t.\tPASS\t.\tGT:DS\t0/1:.\nchr1\t400\t.\tA\tG\t.\tPASS\t.\tDS\t0.65\n'

field() { # field step|module KIND VCF
  local f=$2 v="${WORK}/$3.vcf.gz"
  if [ "$1" = step ]; then
    INPUT_KIND=$f TARGET=$v bash -euo pipefail -c "source '${WORK}/step.sh'; echo \"\$GENOTYPE_FIELD\""
  else
    input_kind=$f VCF=$v bash -eu -c "source '${WORK}/module.sh'; echo \"\$GENOTYPE_FIELD\""
  fi
}

check() { # check NAME WANT GOT
  if [ "$2" = "$3" ]; then echo "ok:   $1"; else echo "FAIL: $1: want $2, got $3"; FAILS=$((FAILS + 1)); fi
}

for side in step module; do
  check "$side: an imputed VCF with FORMAT/DS is scored on DS" DS "$(field "$side" vcf imputed)"
  check "$side: an imputed VCF with a multiallelic record stays on GT" GT "$(field "$side" vcf imputed_multi)"
  check "$side: a VCF without FORMAT/DS is scored on GT" GT "$(field "$side" vcf called)"
  check "$side: genotypes from the gVCF are scored on GT" GT "$(field "$side" gvcf imputed)"
done

filter_count() { # field VCF: count records retained by the score-site filter
  gzip -dc "${WORK}/$2.vcf.gz" |
    awk -v genotype_field="$1" -f "$REPO/scripts/lib/prs-selected-genotype.awk" |
    grep -vc '^#'
}

check "DS filtering keeps usable dosage without a called GT" 3 "$(filter_count DS dosage_values)"
check "GT filtering keeps only fully called genotypes" 2 "$(filter_count GT dosage_values)"

# Both write the field into pgsc_calc's samplesheet.
check "step: the samplesheet has vcf_genotype_field" 1 \
  "$(grep -c 'sampleset,path_prefix,chrom,format,vcf_genotype_field' "$STEP")"
check "module: the samplesheet has vcf_genotype_field" 1 \
  "$(grep -c 'sampleset,path_prefix,chrom,format,vcf_genotype_field' "$MODULE")"

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed."
