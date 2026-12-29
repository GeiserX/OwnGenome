#!/usr/bin/env bash
# 21-cyrius.sh — [OPT-IN] CYP2D6 star allele calling using Cyrius
# Usage: ./scripts/21-cyrius.sh <sample_name>
#
# CYP2D6 is the hardest pharmacogene to call because of its pseudogene (CYP2D7)
# and complex structural variants (gene deletions, duplications, hybrids).
# Cyrius uses depth-based analysis specifically designed for CYP2D6.
#
# OPT-IN: a default run leaves this step out (run-all.sh runs it with
# TOOLS=...,cyrius). Cyrius 1.1.1 (no release since 2021) is under the
# PolyForm Strict licence 1.0.0: non-commercial use only. `setup.sh --cyrius`
# installs it once, from the hash-locked scripts/cyrius-constraints.txt; this
# step runs it with no network. It is the second CYP2D6 caller step 36 needs
# before a CYP2D6 call reaches PharmCAT.
#
# Before Cyrius runs, mosdepth measures the depth over CYP2D6 and its flanks
# and og judges it (og pgx cyp2d6-check, docs/rust.md). When the reads there are multi-mapped (a BAM
# aligned to a reference with ALT contigs), the call is marked: its Filter
# becomes CYP2D6_depth_unreliable and step 36 does not pass it on. First of
# all og reads the BAM's header: on long reads (PacBio or ONT)
# Cyrius, a short-read depth caller, does not run, and neither its install
# check nor the depth measurement does; the result is a no-call with the
# Filter not_run_long_reads.
#
# Requires: Sorted BAM with index
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
validate_sample "$SAMPLE"

BAM="${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"
BAI="${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam.bai"
OUTDIR="${GENOME_DIR}/${SAMPLE}/cyrius"
CYRIUS_DIR="${GENOME_DIR}/tools/cyrius-${CYRIUS_VERSION}"
mkdir -p "$OUTDIR"
RESULT_FILE="${OUTDIR}/${SAMPLE}_cyp2d6.tsv"
# The BAM is gone (people delete it to save disk space): the call of an earlier
# run stays with a note, and step 36's tables with it.
if KEPT_WHY="So the CYP2D6 call is that of the earlier run." keep_without_bam 21-cyrius.sh "" "" "$RESULT_FILE"; then exit 0; fi
# With the BAM, a run that stops anywhere below must not leave the last run's
# call behind.
rm -f "$RESULT_FILE"
# Cyrius writes into PARTIAL; its TSV moves to RESULT_FILE only after the depth
# check's verdict is applied, so a stop in between leaves no unchecked call.
PARTIAL="${OUTDIR}/partial"
rm -rf "$PARTIAL"
mkdir -p "$PARTIAL"

# This step feeds step 36's outside calls for PharmCAT. Remove the ones made
# from an earlier result, so step 07 never reads a call this run has not
# confirmed; step 36 writes them again.
rm -f "${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv" \
  "${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_pgx_consensus.tsv"

# Validate inputs
for FILE in "$BAM" "$BAI"; do
  if [ ! -f "$FILE" ]; then
    echo "ERROR: Required file not found: ${FILE}"
    exit 1
  fi
done
# The BAM's platform before anything short-read: og pgx cyp2d6-check with
# --bam alone reads the header and writes the check only for long reads
# (PacBio or ONT), as unsupported_platform. Cyrius reads short-read
# depth, so it does not run: the result is a no-call that says why, and
# step 36 passes no CYP2D6 call.
CHECK="${OUTDIR}/${SAMPLE}_cyp2d6_depth_check.tsv"
rm -f "$CHECK"
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTDIR")" "${OG_IMAGE}" \
  /pgp-bin/og pgx cyp2d6-check --bam "$(cpath "$BAM")" --out "${SAMPLE}_cyp2d6_depth_check.tsv"
if [ "$(awk -F'\t' '$1 == "status" {print $2}' "$CHECK" 2>/dev/null)" = unsupported_platform ]; then
  echo "NOTICE: $(awk -F'\t' '$1 == "message" {print $2}' "$CHECK")"
  printf 'Sample\tGenotype\tFilter\n%s\tNone\tnot_run_long_reads\n' "$SAMPLE" > "$RESULT_FILE"
  rm -rf "$PARTIAL"
  echo "  Cyrius did not run: the result is a no-call (not_run_long_reads)."
  exit 0
fi

# The install must be the one setup.sh makes from today's lock file and image.
# shellcheck source=lib/cyrius.sh
. "${PGP_ROOT}/scripts/lib/cyrius.sh"
if ! cyrius_installed "${CYRIUS_DIR}/INSTALLED" "$PYTHON_IMAGE" "$(_digest sha256 "${PGP_ROOT}/scripts/cyrius-constraints.txt")"; then
  cyrius_not_installed "$SAMPLE" "$RESULT_FILE"
  rm -rf "$PARTIAL"
  exit 0
fi

echo "============================================"
echo "  Step 21: CYP2D6 Star Allele Calling"
echo "  Tool: Cyrius ${CYRIUS_VERSION} (Illumina), opt-in"
echo "  Sample: ${SAMPLE}"
echo "  Input:  ${BAM}"
echo "  Output: ${OUTDIR}/"
echo "============================================"
echo ""

# [1/3] Depth over CYP2D6 and its flanks, all reads and MAPQ >= 1. The regions
# come from og pgx cyp2d6-bed, and og pgx cyp2d6-check judges them.
# Both use relative paths from OUTDIR inside OG_IMAGE.
echo "[1/3] CYP2D6 depth check..."
DEPTH_DIR="${OUTDIR}/cyp2d6_depth"
mkdir -p "$DEPTH_DIR"
rm -f "$CHECK"
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTDIR")" "${OG_IMAGE}" \
  /pgp-bin/og pgx cyp2d6-bed > "${DEPTH_DIR}/regions.bed"
for Q in 0 1; do
  run_in --cpus 2 --memory 2g "${MOSDEPTH_IMAGE}" \
    mosdepth -n -c chr22 -t 2 -Q "$Q" -b "$(cpath "${DEPTH_DIR}/regions.bed")" \
      "$(cpath "${DEPTH_DIR}/q${Q}")" "$(cpath "$BAM")"
done
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTDIR")" "${OG_IMAGE}" \
  /pgp-bin/og pgx cyp2d6-check \
    --all cyp2d6_depth/q0.regions.bed.gz \
    --mapq1 cyp2d6_depth/q1.regions.bed.gz \
    --bam "$(cpath "$BAM")" \
    --out "${SAMPLE}_cyp2d6_depth_check.tsv"
# A check that wrote nothing counts as failed: the call is then marked.
DEPTH_STATUS=$(awk -F'\t' '$1 == "status" {print $2}' "$CHECK" 2>/dev/null || true)

# [2/3] Cyrius, from the install setup.sh made, with no network. The manifest
# (the BAM path) is created inside the container. Its output goes to PARTIAL.
echo "[2/3] Running Cyrius CYP2D6 caller..."
# shellcheck disable=SC2016  # $1 to $4 belong to the inner bash
run_in --cpus 4 --memory 8g -w /tmp \
  "${PYTHON_IMAGE}" \
  bash -euo pipefail -c '
    echo "$2" > /tmp/manifest.txt
    PYTHONPATH="$1" python3 -m cyrius --manifest /tmp/manifest.txt --genome 38 --prefix "$3" --outDir "$4" --threads 4
  ' _ "$(cpath "$CYRIUS_DIR")" "$(cpath "$BAM")" "${SAMPLE}_cyp2d6" "$(cpath "$PARTIAL")/"

echo ""
echo "[3/3] Parsing results..."

PARTIAL_TSV="${PARTIAL}/${SAMPLE}_cyp2d6.tsv"
if [ ! -f "$PARTIAL_TSV" ]; then
  echo "ERROR: Cyrius finished but wrote no ${PARTIAL_TSV}. Check the messages above." >&2
  exit 1
fi
if [ "$DEPTH_STATUS" != ok ]; then
  # Keep Cyrius's genotype for the record; the Filter says it cannot be used.
  awk -F'\t' -v OFS='\t' 'NR > 1 {$3 = "CYP2D6_depth_unreliable"} {print}' "$PARTIAL_TSV" > "${PARTIAL_TSV}.tmp"
  mv "${PARTIAL_TSV}.tmp" "$PARTIAL_TSV"
  MSG=$(awk -F'\t' '$1 == "message" {print $2}' "$CHECK" 2>/dev/null || true)
  echo "WARNING: ${MSG:-the CYP2D6 depth check wrote no result}"
  echo "  The call below is marked CYP2D6_depth_unreliable and step 36 does not pass it to PharmCAT."
fi
# The JSON (Cyrius's details) first, the TSV step 36 reads last.
if [ -f "${PARTIAL}/${SAMPLE}_cyp2d6.json" ]; then
  mv "${PARTIAL}/${SAMPLE}_cyp2d6.json" "${OUTDIR}/${SAMPLE}_cyp2d6.json"
fi
mv "$PARTIAL_TSV" "$RESULT_FILE"
rm -rf "$PARTIAL"
echo ""
echo "  CYP2D6 Results:"
echo "  ─────────────────"
column -t "$RESULT_FILE" 2>/dev/null || cat "$RESULT_FILE"
echo ""
DIPLOTYPE=$(awk -F'\t' 'NR==2 {print $2}' "$RESULT_FILE" 2>/dev/null || echo "N/A")
echo "  Diplotype: ${DIPLOTYPE}"
echo ""
echo "  Step 36 compares it with pypgx (step 32); only an agreed call reaches PharmCAT."
echo "  Interpret this with PharmGKB: https://www.pharmgkb.org/gene/PA128"

echo ""
echo "============================================"
echo "  CYP2D6 calling complete: ${SAMPLE}"
echo "  Output: ${OUTDIR}/"
echo "============================================"
