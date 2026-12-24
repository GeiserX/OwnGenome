#!/usr/bin/env bash
# indexcov (goleft) — Rapid coverage QC and sex chromosome check from BAM index
# Input: sorted BAM with .bai index in ALIGN_DIR (default: aligned)
# Output: HTML report with per-chromosome coverage + sex check
# Instant (~5 seconds, reads only the BAM index)
#
# Usage: ./scripts/16-indexcov.sh <sample_name> [declared_sex: male|female]
# With a declared sex, the step exits non-zero when the chrX and chrY copy numbers
# do not fit it (a sample swap or a sex-chromosome aneuploidy). SEX_CHECK=warn
# prints the mismatch and exits 0. A BAM that is not a whole genome (a slice, a
# panel) has no copy numbers to trust: the step warns that the sex is not checked.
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

# og qc infer-sex reads the sex from the chrX and chrY copy numbers. The .ped's
# own sex column is chrX's, rounded: it calls 45,X male and 47,XXY female.
echo "Sex check (from X/Y coverage):"
echo "  .ped row: $(grep -v '^#' "$PED" | tail -1)"
SEX_ROW=$(indexcov_sex "$PED" "$SAMPLE" "$GOLEFT_IMAGE") || exit 1
IFS=$'\t' read -r INFERRED_SEX CN_X CN_Y ASSESSED WHY <<<"$SEX_ROW"
echo "  CNchrX: ${CN_X}  CNchrY: ${CN_Y}"
echo "  Predicted sex: ${INFERRED_SEX} (${WHY})"

if [ -n "$DECLARED_SEX" ]; then
  echo "  Declared sex:  ${DECLARED_SEX}"
  if [ "$INFERRED_SEX" = "$DECLARED_SEX" ]; then
    echo "  Sex check: OK"
  elif [ "$ASSESSED" = no ]; then
    echo "WARNING: the declared sex (${DECLARED_SEX}) is not checked: ${WHY}" >&2
  else
    echo "" >&2
    echo "!!! SEX CHECK MISMATCH: declared ${DECLARED_SEX}, inferred ${INFERRED_SEX} (CNchrX=${CN_X}, CNchrY=${CN_Y}): ${WHY}" >&2
    echo "!!! Either the sample is not who you think it is, the declared sex is wrong, or the chromosomes" >&2
    echo "!!! really differ from the declared sex: a sex-chromosome aneuploidy, or a 46,XY or 46,XX difference" >&2
    echo "!!! of sex development. If the sample and the declared sex are right, discuss it with a clinician;" >&2
    echo "!!! a karyotype confirms it. Steps that use the sex (ExpansionHunter) would get the wrong value." >&2
    if [ "$SEX_CHECK" = "warn" ]; then
      echo "!!! SEX_CHECK=warn: continuing." >&2
    else
      echo "!!! Set SEX_CHECK=warn to continue anyway." >&2
      exit 1
    fi
  fi
fi
