#!/usr/bin/env bash
# The SpliceAI tier of step 23 counts only the SpliceAI entries of the
# record's own ALT. A multi-ALT score record (A>C,G) annotated onto a split
# A>C row carries the G entry too; its delta score must not put the A>C row in
# the tier. An entry with no ALLELE still counts, and the indel field follows
# the same rule. Both copies of the tier's awk run here on the same rows:
#   - scripts/23-clinical-filter.sh (inside a double-quoted bash -c string);
#   - modules/local/clinical_filter/main.nf (inside a Groovy string).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# program FILE: the awk program of the SpliceAI tier, quoting undone.
program() {
  awk 'index($0, "SpliceAI(_indel)?=/) continue") { seen = 1 }
    { lines[NR] = $0 }
    /awk -F/ && /BEGIN\{OFS=/ { start = NR }
    seen && /^ *\}'"'"' \|/ { for (i = start; i <= NR; i++) print lines[i]; exit }' "$1" \
    | sed -e "1s/^.*'BEGIN/BEGIN/" -e "\$s/}' |.*\$/}/" \
    | sed -e 's/\\"/"/g' -e 's/\\\$/$/g' -e 's/\\\\t/\\t/g'
}

{
  printf '##fileformat=VCFv4.2\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  # The G entry scores 0.80; the C row's own entry 0.01: out.
  printf 'chr1\t100\tc_row\tA\tC\t.\tPASS\tSpliceAI=C|G1|0.01|0.00|0.00|0.00|1|2|3|4,G|G1|0.80|0.00|0.00|0.00|1|2|3|4\n'
  # The G row, same annotation: in.
  printf 'chr1\t100\tg_row\tA\tG\t.\tPASS\tSpliceAI=C|G1|0.01|0.00|0.00|0.00|1|2|3|4,G|G1|0.80|0.00|0.00|0.00|1|2|3|4\n'
  # No ALLELE to compare: counted.
  printf 'chr1\t200\tno_allele\tA\tT\t.\tPASS\tSpliceAI=.|G2|0.00|0.50|0.00|0.00|1|2|3|4\n'
  # Indel field, own allele: in; another allele's: out.
  printf 'chr1\t300\tindel_own\tAT\tA\t.\tPASS\tSpliceAI_indel=A|G3|0.00|0.00|0.30|0.00|1|2|3|4\n'
  printf 'chr1\t400\tindel_other\tAT\tA\t.\tPASS\tSpliceAI_indel=ATT|G3|0.00|0.00|0.30|0.00|1|2|3|4\n'
  # Two genes for the own allele, the second one high: in.
  printf 'chr1\t500\ttwo_genes\tC\tT\t.\tPASS\tSpliceAI=T|G4|0.00|0.00|0.00|0.00|1|2|3|4,T|G5|0.00|0.00|0.00|0.90|1|2|3|4\n'
} > "${WORK}/rows.vcf"
want="g_row,no_allele,indel_own,two_genes"

for f in scripts/23-clinical-filter.sh modules/local/clinical_filter/main.nf; do
  prog=$(program "${REPO}/${f}")
  if [ -z "$prog" ]; then echo "FAIL: ${f}: cannot find the SpliceAI tier's awk"; FAILS=$((FAILS + 1)); continue; fi
  got=$(awk -F'\t' "$prog" "${WORK}/rows.vcf" | awk -F'\t' '!/^#/ { print $3 }' | paste -sd, -)
  if [ "$got" = "$want" ]; then
    echo "ok:   ${f}: the SpliceAI tier keeps ${got}"
  else
    echo "FAIL: ${f}: the SpliceAI tier keeps '${got}', want '${want}'"
    FAILS=$((FAILS + 1))
  fi
done
[ "$FAILS" -eq 0 ]
