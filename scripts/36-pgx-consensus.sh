#!/usr/bin/env bash
# 36-pgx-consensus.sh — What the BAM-based callers tell PharmCAT
# Usage: ./scripts/36-pgx-consensus.sh <sample_name>
#
# PharmCAT (step 07) reads a VCF, and from a VCF it types neither HLA nor
# CYP2D6. This step writes the outside-call file PharmCAT takes with -po:
#   HLA-A, HLA-B  T1K's types (step 08), cut to two fields (*57:01); after
#                 step 08 with HLA_QC=true, only when OptiType gives the same
#                 two alleles at two fields
#   CYP2D6        only when pypgx (step 32) and Cyrius (step 21, opt-in) give
#                 the same diplotype and the CYP2D6 depth check passed; one
#                 caller alone, a disagreement or multi-mapped depth leaves it
#                 'indeterminate', and nothing reaches PharmCAT
# and a consensus table that says, for each gene, what every caller said and
# what was passed on, the two written together or not at all (og pgx
# outside-calls, the same code as the PGX_CONSENSUS Nextflow module).
#
# Run it after steps 08, 32 and (opt-in) 21, then steps 07 and 27: step 07
# gives PharmCAT the file when it exists, and step 27 lists the outside calls
# in the CPIC recommendations.
#
# Output: ${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv
#         ${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_pgx_consensus.tsv
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"

S="${GENOME_DIR}/${SAMPLE}"
OUTDIR="${S}/pgx_consensus"
CALLS="${OUTDIR}/${SAMPLE}_outside_calls.tsv"
CONSENSUS="${OUTDIR}/${SAMPLE}_pgx_consensus.tsv"
BAM="${S}/aligned/${SAMPLE}_sorted.bam"
mkdir -p "$OUTDIR"
withdraw_results "$CALLS" "$CONSENSUS"

echo "=== PGx consensus (outside calls for PharmCAT): ${SAMPLE} ==="

# input LABEL OPTION FILE STEP: pass FILE to the script when it exists.
# One from before the reads were replaced stops the step. It is not left out:
# without one of the two CYP2D6 callers or the depth check, a call that has to be
# held back could pass.
ARGS=()
input() {
  if older_than_input ERROR "$1 result" "$3" "Run step $4 again, then steps 36, 07 and 27." "$BAM"; then
    exit 1
  elif [ -f "$3" ]; then
    echo "  ${1}: ${3}"
    ARGS+=("$2" "$(cpath "$3")")
  else
    echo "  ${1}: not found (${3})"
  fi
}
input "HLA types (step 08)" --hla "${S}/hla_t1k/${SAMPLE}_hla_genotype.tsv" 08
# OptiType's result exists only after step 08 with HLA_QC=true (which writes
# it, or a line saying why it could not); HLA_QC=true here too holds HLA-A
# and HLA-B back when it is missing.
input "OptiType HLA types (step 08, HLA_QC=true)" --optitype "${S}/hla_optitype/${SAMPLE}_optitype_result.tsv" 08
if [[ "${HLA_QC:-false}" =~ ^(true|1)$ ]]; then ARGS+=(--require-optitype); fi
input "pypgx (step 32)" --pypgx "${S}/pypgx/${SAMPLE}_pypgx_summary.tsv" 32
input "Cyrius (step 21)" --cyrius "${S}/cyrius/${SAMPLE}_cyp2d6.tsv" 21
# Both CYP2D6 steps write the same depth check; step 32's, else step 21's.
DEPTH="${S}/pypgx/${SAMPLE}_cyp2d6_depth_check.tsv" DEPTH_STEP=32
[ -f "$DEPTH" ] || DEPTH="${S}/cyrius/${SAMPLE}_cyp2d6_depth_check.tsv" DEPTH_STEP=21
input "CYP2D6 depth check" --depth-check "$DEPTH" "$DEPTH_STEP"

run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "${OG_IMAGE}" \
  /pgp-bin/og pgx outside-calls \
    --calls "$(cpath "$CALLS")" \
    --consensus "$(cpath "$CONSENSUS")" \
    ${ARGS[@]+"${ARGS[@]}"}

echo ""
echo "Outside calls for PharmCAT (${CALLS}):"
if [ -s "$CALLS" ]; then
  sed 's/^/  /' "$CALLS"
else
  echo "  none"
fi
echo ""
echo "=== PGx consensus complete ==="
echo "Table: ${CONSENSUS}"
echo "Next: steps 07 (PharmCAT reads the outside calls) and 27 (CPIC lookup)."
