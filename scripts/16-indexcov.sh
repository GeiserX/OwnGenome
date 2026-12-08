#!/usr/bin/env bash
# indexcov (goleft) — Rapid coverage QC and sex chromosome check from BAM index
# Input: sorted BAM with .bai index in ALIGN_DIR (default: aligned)
# Output: HTML report with per-chromosome coverage + sex check
# Instant (~5 seconds, reads only the BAM index)
#
# Usage: ./scripts/16-indexcov.sh <sample_name> [declared_sex: male|female]
# With a declared sex, the step exits non-zero when the sex inferred from X/Y
# coverage differs (a sample swap or a sex-chromosome aneuploidy). SEX_CHECK=warn
# prints the mismatch and exits 0.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [declared_sex: male|female]}
DECLARED_SEX=${2:-}
SEX_CHECK=${SEX_CHECK:-fail}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
OUTPUT_DIR="${SAMPLE_DIR}/indexcov"

echo "=== indexcov: ${SAMPLE} ==="
echo "Input BAM: ${BAM}"
echo "Output: ${OUTPUT_DIR}/"

# Validate inputs
for f in "$BAM" "${BAM}.bai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

case "$DECLARED_SEX" in
  ""|male|female) ;;
  *) echo "ERROR: declared sex must be 'male' or 'female', got '${DECLARED_SEX}'" >&2; exit 1 ;;
esac

mkdir -p "$OUTPUT_DIR"
PED="${OUTPUT_DIR}/indexcov-indexcov.ped"
# Never read a .ped left by an earlier run
rm -f "$PED"

run_in \
  --cpus 1 --memory 1g \
  "${GOLEFT_IMAGE}" \
  goleft indexcov \
    --directory "/genome/${SAMPLE}/indexcov" \
    "$(cpath "$BAM")"

echo "=== indexcov complete ==="
echo "Results: ${OUTPUT_DIR}/"
echo ""
echo "Key outputs:"
echo "  ${OUTPUT_DIR}/index.html              — interactive coverage plots"
echo "  ${OUTPUT_DIR}/indexcov-indexcov.ped   — sex chromosome inference"
echo "  ${OUTPUT_DIR}/indexcov-indexcov.roc   — coverage uniformity"
echo ""
if [ ! -f "$PED" ]; then
  echo "ERROR: goleft wrote no ${PED}" >&2
  exit 1
fi

# goleft's .ped columns: #family_id sample_id paternal_id maternal_id sex phenotype CNchrX CNchrY ...
# sex is PED coding (1 male, 2 female, anything else unknown); phenotype is always -9.
# Columns are found by header name, so a reordered file cannot be misread.
echo "Sex check (from X/Y coverage):"
echo "  .ped row: $(grep -v '^#' "$PED" | tail -1)"
read -r SEX_CODE CN_X CN_Y < <(awk '
  /^#/ { for(i=1;i<=NF;i++) { h=$i; sub(/^#/,"",h); col[h]=i } next }
  { split($0,f) }
  END {
    if(!("sex" in col)) { print "NOCOL NA NA"; exit }
    x=("CNchrX" in col) ? f[col["CNchrX"]] : "NA"
    y=("CNchrY" in col) ? f[col["CNchrY"]] : "NA"
    print f[col["sex"]], x, y
  }' "$PED")
if [ "$SEX_CODE" = "NOCOL" ]; then
  echo "ERROR: ${PED} has no 'sex' column in its header" >&2
  exit 1
fi
case "$SEX_CODE" in
  1) INFERRED_SEX=male ;;
  2) INFERRED_SEX=female ;;
  *) INFERRED_SEX=unknown ;;
esac
echo "  CNchrX: ${CN_X}  CNchrY: ${CN_Y}"
echo "  Predicted sex: ${INFERRED_SEX}"
# goleft's sex is round(CNchrX) alone, so a 47,XYY man reads as male. Both
# copy numbers are read here with og summary's karyotype rule (KARYOTYPES and
# KARYOTYPE_TOL in rust/crates/og-summary/src/collect/sections.rs): each
# within 0.3 of a whole number, and that pair a named aneuploidy. A named one
# is a warning only; the comparison below still decides the step.
KARYOTYPE=$(awk -v x="$CN_X" -v y="$CN_Y" 'BEGIN {
  num = "^-?[0-9]+([.][0-9]+)?$"
  if (x !~ num || y !~ num) exit
  x += 0; y += 0
  if (!(x > -1 && x < 10 && y > -1 && y < 10)) exit
  rx = int(x + 0.5); ry = int(y + 0.5)
  if (x - rx > 0.3 || rx - x > 0.3 || y - ry > 0.3 || ry - y > 0.3) exit
  k["1,0"] = "45,X"; k["2,1"] = "47,XXY"; k["1,2"] = "47,XYY"; k["3,0"] = "47,XXX"; k["2,2"] = "48,XXYY"
  k["3,1"] = "48,XXXY"; k["4,0"] = "48,XXXX"; k["4,1"] = "49,XXXXY"; k["5,0"] = "49,XXXXX"
  if ((rx "," ry) in k) print k[rx "," ry]
}')
if [ -n "$KARYOTYPE" ]; then
  echo "  Copy-number pattern: ${KARYOTYPE}, an atypical sex-chromosome dosage"
  echo "WARNING: CNchrX=${CN_X} and CNchrY=${CN_Y} read as ${KARYOTYPE}. The sex check compares only the sex goleft" >&2
  echo "  rounds from chrX, so it does not stop for this. Steps that take the declared sex use the usual chrX and" >&2
  echo "  chrY ploidy for it (DeepVariant, step 3; ExpansionHunter, step 9; Delly, step 19). Depth from the index" >&2
  echo "  is a screen, not a karyotype: a clinical test confirms or rules it out." >&2
fi

if [ -n "$DECLARED_SEX" ]; then
  echo "  Declared sex:  ${DECLARED_SEX}"
  if [ "$INFERRED_SEX" = "$DECLARED_SEX" ] && [ -n "$KARYOTYPE" ]; then
    echo "  Sex check: the chrX-based sex agrees, but the copy numbers read as ${KARYOTYPE} (see the warning)"
  elif [ "$INFERRED_SEX" = "$DECLARED_SEX" ]; then
    echo "  Sex check: OK"
  else
    echo "" >&2
    echo "!!! SEX CHECK MISMATCH: declared ${DECLARED_SEX}, inferred ${INFERRED_SEX} (CNchrX=${CN_X}, CNchrY=${CN_Y})" >&2
    echo "!!! Either the sample is not who you think it is, the declared sex is wrong, or the" >&2
    echo "!!! sample has a sex-chromosome aneuploidy. Steps that use the sex (ExpansionHunter) would get the wrong value." >&2
    if [ "$SEX_CHECK" = "warn" ]; then
      echo "!!! SEX_CHECK=warn: continuing." >&2
    else
      echo "!!! Set SEX_CHECK=warn to continue anyway." >&2
      exit 1
    fi
  fi
fi
