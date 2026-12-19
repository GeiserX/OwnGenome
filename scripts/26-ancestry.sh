#!/usr/bin/env bash
# 26-ancestry.sh — Genetic ancestry: your place among a reference panel
# Usage: ./scripts/26-ancestry.sh <sample_name> [sex: male|female]
#
# One sample cannot be placed by a PCA of its own. This step projects it onto
# the principal components of a reference panel of known samples instead,
# with pgsc_calc's ancestry projection (the same run that gives step 25 its
# percentiles), and writes the principal components and the panel population
# the sample is most similar to: ancestry/<sample>_ancestry.tsv.
#
# The panel is pgsc_calc's 1000 Genomes database (${PGSC_PANEL} in
# versions.env, about 7 GB), installed by scripts/setup.sh --ancestry-panel.
# Without it the step says so in one line and exits 0.
#
# Requires: the VCF of step 3 (its gVCF too, for a projection that counts the
# sites where you match the reference), Java 17+ and Nextflow. Runs step 25,
# which uses the panel when it is installed. Env: ANCESTRY_PANEL as in step 25.
#
# Step 25 rewrites the PRS summary the report reads, so it gets the sex: the
# second argument, else the sex run-all.sh recorded, else the sex the
# existing summary was made with (read from a score built for one sex).
# Without the sex step 25 drops the chrX rows and the sex check. When step 25
# fails, the summary it had is put back.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [sex: male|female]}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
SEX=$(sample_sex "${2:-}")
SUMMARY="${GENOME_DIR}/${SAMPLE}/prs/${SAMPLE}_prs_summary.tsv"
# summary_sex FILE: the sex a PRS summary was made with, from the row of a
# score for one sex (Applies_To male or female): its Sex_Check reads
# "applies" for that sex and "not applicable to the declared sex" for the
# other. Nothing when no such row tells.
summary_sex() {
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    c["Applies_To"] && c["Sex_Check"] {
      a = $c["Applies_To"]; s = $c["Sex_Check"]
      if (a != "male" && a != "female") next
      if (s == "applies") { print a; exit }
      if (s == "not applicable to the declared sex") { print (a == "male" ? "female" : "male"); exit }
    }' "$1"
}
if [ -z "$SEX" ] && [ -f "$SUMMARY" ]; then
  SEX=$(summary_sex "$SUMMARY")
  [ -z "$SEX" ] || echo "NOTE: sex ${SEX}, as step 25's summary was made with it (${SUMMARY})" >&2
fi

PANEL=${ANCESTRY_PANEL:-${GENOME_DIR}/reference/pgsc_calc/${PGSC_PANEL}.tar.zst}
OUT="${GENOME_DIR}/${SAMPLE}/ancestry/${SAMPLE}_ancestry.tsv"

if [ "${ANCESTRY_PANEL:-}" = none ] || [ ! -f "$PANEL" ]; then
  echo "Step 26 skipped: no ancestry reference panel at ${PANEL}; install it with scripts/setup.sh --ancestry-panel ${GENOME_DIR}"
  exit 0
fi

echo "============================================"
echo "  Step 26: Ancestry (projection onto ${PANEL##*/})"
echo "  Tool: pgsc_calc ${PGSC_CALC_VERSION}, through step 25"
echo "  Sample: ${SAMPLE}"
echo "  Output: ${OUT}"
echo "============================================"
echo ""

rm -f "$OUT"
KEPT_SUMMARY=""
if [ -f "$SUMMARY" ]; then
  KEPT_SUMMARY=$(mktemp "${SUMMARY%/*}/.prs_summary.kept.XXXXXX")
  cp -p "$SUMMARY" "$KEPT_SUMMARY"
fi
if ! "$(dirname "$0")/25-prs.sh" "$SAMPLE" ${SEX:+"$SEX"}; then
  if [ -n "$KEPT_SUMMARY" ]; then
    mv -f "$KEPT_SUMMARY" "$SUMMARY"
    echo "ERROR: step 25 failed; the PRS summary it had is kept (${SUMMARY})" >&2
  fi
  exit 1
fi
[ -z "$KEPT_SUMMARY" ] || rm -f "$KEPT_SUMMARY"

if [ ! -s "$OUT" ]; then
  echo "ERROR: step 25 ran with the panel but wrote no ${OUT}; see ${GENOME_DIR}/${SAMPLE}/prs/pgsc_calc/pgsc_calc.log" >&2
  exit 1
fi
echo ""
echo "  Population most similar to ${SAMPLE}: $(awk -F'\t' '$1 == "population" {print $2}' "$OUT")"
# A low-confidence match (pgsc_calc's flag, a top probability under 0.5) or a
# vote split between two groups each at 0.2 or more (og summary collect's
# rule, docs/26-ancestry.md) is said here too, with the two top groups.
# When variants_only is True, population_low_confidence reflects input bias
# rather than a split vote, so only the probabilities trigger the split line.
SPLIT=$(awk -F'\t' '
  $1 == "population_low_confidence" {low = $2}
  $1 == "variants_only" {vonly = $2}
  $1 ~ /^probability_/ && $2 ~ /^[0-9.eE+-]+$/ {
    g = substr($1, 13); v = $2 + 0
    if (n == 0 || v > a || (v == a && g < an)) {b = a; bn = an; a = v; an = g}
    else if (bn == "" || v > b || (v == b && g < bn)) {b = v; bn = g}
    n++
  }
  END {
    if (n == 0) exit
    split_prob = (a < 0.5) || (n >= 2 && b >= 0.2)
    if (vonly == "True" ? !split_prob : (low != "True" && (n < 2 || b < 0.2))) exit
    printf "%s %s", an, a
    if (n >= 2) printf ", %s %s", bn, b
  }' "$OUT")
if [ -n "$SPLIT" ]; then
  echo "  Low-confidence match: ${SPLIT}. You sit between groups or far from all of them;"
  echo "  read the label as a split between groups, not one ancestry (docs/26-ancestry.md)."
fi
if awk -F'\t' '$1 == "variants_only" && $2 == "True" {f = 1} END {exit !f}' "$OUT"; then
  echo "  WARNING: the input lists variants only (no gVCF beside it), so the panel sites where ${SAMPLE} matches the reference are missing and the projection is biased: the label is low-confidence, and step 11 (ROH) does not pick an allele-frequency group from it."
fi
echo "  Principal components and the probability of each panel population: ${OUT}"
echo "  See docs/26-ancestry.md for what the label means and what it does not."
