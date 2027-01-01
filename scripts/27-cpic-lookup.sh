#!/usr/bin/env bash
# 27-cpic-lookup.sh — Look up CPIC drug-gene recommendations from PharmCAT results
# Usage: ./scripts/27-cpic-lookup.sh <sample_name>
#
# Reads PharmCAT's report.json (step 7) with og pgx (bin/og) and writes the
# gene phenotypes and the medications PharmCAT's own report matches to them,
# so a gene PharmCAT calls is never dropped for missing from a hand-kept
# table. With pypgx output (step 32) it also writes the PharmCAT/pypgx
# comparison and warns about genes only pypgx could call. With step 36's
# consensus table it lists the calls other tools gave PharmCAT (HLA from T1K,
# an agreed CYP2D6) and why a gene was held back. When PharmCAT has no single
# result for CYP4F2 or VKORC1, whose warfarin rule rests on one position, it
# adds the genotype PharmCAT read there, labelled as a single-position
# fallback, not a PharmCAT call.
#
# Opt-in: MEDICATIONS=FILE, a plain text list of the drugs taken (one per
# line, the generic name first; '#' starts a comment). A strong or moderate
# CYP2D6 inhibitor on it gives CYP2D6 a phenoconverted phenotype by CPIC's
# activity-score rule, beside the genotype one; a CYP2C19 inhibitor gets a
# note, as does a CYP2C9, CYP3A4 or CYP3A5 inhibitor. The inhibitors and
# their sources are in assets/pgx_inhibitors.tsv.
#
# Disease-variant contraindications: with step 06's ClinVar hits
# (clinvar/<sample>_clinvar_hits.vcf), a pathogenic or likely pathogenic hit
# in a gene of assets/pgx_contraindications.tsv (POLG and the urea-cycle
# genes with valproate, HPRT1 with mycophenolate) adds a line naming the
# drug. The table's genotype rule determines whether it is a WARNING or a
# NOTE. Without step 06 the report lists those genes as unchecked.
#
# Exome: with MODEL_TYPE=WES, step 03's setting, and no pypgx output (step 32
# is for whole genomes), the CYP2C19 marker rs4244285 is read from the VCF, so
# a PharmCAT result it contradicts is still held for review. The report says
# what it found, or that the check was not done.
#
# Requires: PharmCAT output from step 7. No internet connection needed.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"

# A fix changed what this step writes before receipts existed, so its
# CACHE_RECIPE started at 2 (docs/design/cache-keys.md, "Recorded instances");
# bumped to 3 when step 27 began reading the call source from PharmCAT's HTML.
# shellcheck disable=SC2034  # listed in assets/cache_recipes.tsv (og dev reuse check)
CACHE_RECIPE=3
validate_sample "$SAMPLE"
OUTDIR="${GENOME_DIR}/${SAMPLE}/cpic"
OUTPUT="${OUTDIR}/${SAMPLE}_cpic_recommendations.txt"
COMPARISON="${GENOME_DIR}/${SAMPLE}/pypgx/${SAMPLE}_pharmcat_comparison.tsv"
RUN_FILE="${OUTDIR}/${SAMPLE}_cpic.run"
withdraw_results "$OUTPUT" "${OUTDIR}/${SAMPLE}_phenotypes.tsv" "$COMPARISON" "$RUN_FILE"
withdraw_results "${OUTDIR}/${SAMPLE}_cpic.proof"

# Match the standalone summary: compare both output layouts. An older
# report cannot resolve a tie between different reports at the newest time.
# A report in vcf/ (step 07 by hand) made from other calls than the VCF there now
# is left out, however new it is; og pgx origin decides, as for the reports.
PHARMCAT_JSON=""
CONFLICT=""
OTHER_CALLS=""
PIPELINE_JSON=""
for FILE in "${GENOME_DIR}/${SAMPLE}/pharmcat/${SAMPLE}.report.json" "${GENOME_DIR}/${SAMPLE}/pharmcat"/*.report.json "${GENOME_DIR}/${SAMPLE}/pharmcat"/*_pharmcat.json; do
  if [ -f "$FILE" ]; then PIPELINE_JSON=$FILE; break; fi
done
for DIR in "${GENOME_DIR}/${SAMPLE}/pharmcat" "${GENOME_DIR}/${SAMPLE}/vcf"; do
  for FILE in "${DIR}/${SAMPLE}.report.json" "${DIR}"/*.report.json "${DIR}"/*_pharmcat.json; do
    [ -f "$FILE" ] || continue
    if [ "$DIR" = "${GENOME_DIR}/${SAMPLE}/vcf" ]; then
      ORIGIN=$(run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "${OG_IMAGE}" /pgp-bin/og pgx origin \
        --dir "/genome/${SAMPLE}" --sample "$SAMPLE" --report "$(cpath "$FILE")" \
        --pipeline "$([ -z "$PIPELINE_JSON" ] || cpath "$PIPELINE_JSON")") || exit 1
      case "$ORIGIN" in
        other) OTHER_CALLS=$FILE; continue ;;
        same) ;;
        *) echo "NOTE: origin not recorded: nothing says which calls ${FILE} was made from. If the calls in this folder were ever replaced, run steps 07 and 27 again." ;;
      esac
    fi
    if [[ -z "$PHARMCAT_JSON" || "$FILE" -nt "$PHARMCAT_JSON" ]]; then
      PHARMCAT_JSON="$FILE"
      CONFLICT=""
    elif [[ "$FILE" != "$PHARMCAT_JSON" && ! "$PHARMCAT_JSON" -nt "$FILE" ]] \
      && ! cmp -s "$FILE" "$PHARMCAT_JSON"; then
      CONFLICT="$FILE"
    fi
  done
done

if [ -n "$OTHER_CALLS" ]; then
  echo "NOTE: ${OTHER_CALLS} was made from other calls than the VCF there now, and is left out."
  if [ -z "$PHARMCAT_JSON" ]; then
    echo "ERROR: The PharmCAT report in vcf/ was made from other calls than the VCF there now. Run steps 07 and 27 again." >&2
    exit 1
  fi
fi
if [ -z "$PHARMCAT_JSON" ]; then
  echo "ERROR: PharmCAT output not found. Run step 7 first."
  echo "  Expected in: ${GENOME_DIR}/${SAMPLE}/pharmcat/ or ${GENOME_DIR}/${SAMPLE}/vcf/"
  exit 1
fi
if [ -n "$CONFLICT" ]; then
  echo "ERROR: Conflicting PharmCAT reports have the same newest modification time. Run step 7 again." >&2
  printf '  %s\n' "$PHARMCAT_JSON" "$CONFLICT" >&2
  exit 1
fi
VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
BAM="${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"
# Step 07 reads the companion gVCF in place of the VCF only when
# select_companion_gvcf selects it, so a usable gVCF (or its selected index)
# added or replaced since also makes the report stale.
GVCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz"
PHARMCAT_INPUTS=("$VCF")
if select_companion_gvcf "$GVCF"; then
  PHARMCAT_INPUTS+=("$SELECTED_GVCF" "$SELECTED_GVCF_INDEX")
fi
for INPUT in "${PHARMCAT_INPUTS[@]}"; do
  if [[ -f "$INPUT" && "$INPUT" -nt "$PHARMCAT_JSON" ]]; then
    echo "ERROR: the PharmCAT report ${PHARMCAT_JSON} is older than its input ${INPUT}." >&2
    echo "  Run step 07 again before step 27. If steps 32 or 36 need a refresh, run them first." >&2
    exit 1
  fi
done
mkdir -p "$OUTDIR"

echo "============================================"
echo "  Step 27: CPIC Drug-Gene Recommendations"
echo "  Sample: ${SAMPLE}"
echo "  Input:  ${PHARMCAT_JSON}"
echo "  Output: ${OUTPUT}"
echo "============================================"
echo ""

# Opt-in medication list: user input, never a default. The file may sit
# outside GENOME_DIR, so it is mounted on its own, read-only. Both files
# are checked here, before any container runs.
MED_ARGS=()
MED_MOUNT=()
if [ -n "${MEDICATIONS:-}" ]; then
  if [ ! -f "$MEDICATIONS" ] || [ ! -r "$MEDICATIONS" ]; then
    echo "ERROR: MEDICATIONS=${MEDICATIONS} is not a readable file." >&2
    exit 1
  fi
  MED_HOST="$(cd "$(dirname "$MEDICATIONS")" && pwd)/$(basename "$MEDICATIONS")"
  echo "Medication list: ${MED_HOST} (CYP2D6 phenoconversion; CYP2C19, CYP2C9, CYP3A4, CYP3A5 notes)"
  if [ ! -f "${PGP_ROOT}/assets/pgx_inhibitors.tsv" ]; then
    echo "ERROR: inhibitor table ${PGP_ROOT}/assets/pgx_inhibitors.tsv not found." >&2
    exit 1
  fi
  MED_MOUNT=(-v "${MED_HOST}:/pgp-med/medications.txt:ro")
  MED_ARGS=(--medications /pgp-med/medications.txt --inhibitors /pgp-assets/pgx_inhibitors.tsv)
fi

# The drugs a pathogenic variant in a disease gene PharmCAT does not call
# makes risky, checked against step 06's ClinVar hits when they exist.
if [ ! -f "${PGP_ROOT}/assets/pgx_contraindications.tsv" ]; then
  echo "ERROR: contraindication table ${PGP_ROOT}/assets/pgx_contraindications.tsv not found." >&2
  exit 1
fi
CONTRA_ARGS=(--contraindications /pgp-assets/pgx_contraindications.tsv)
# Step 07 recorded the source before publishing the pair in either layout.
# Companion selection can change between runs. An unverifiable pair leaves
# the source unknown, even if a VCF is available now.
PHARMCAT_HTML="${PHARMCAT_JSON%.json}.html"
CLINVAR_HITS="${GENOME_DIR}/${SAMPLE}/clinvar/${SAMPLE}_clinvar_hits.vcf"
if [ ! -f "$CLINVAR_HITS" ] && [ -f "${CLINVAR_HITS%.vcf}.tsv" ]; then
  CLINVAR_HITS="${CLINVAR_HITS%.vcf}.tsv"
fi
# Step 06 reads the VCF and, when there is one, the gVCF: a hits table
# older than either comes from another call set, so it is not used.
HITS_NEWER_INPUT=""
for f in "$VCF" "${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz"; do
  if [ -f "$CLINVAR_HITS" ] && [ -f "$f" ] && [ "$f" -nt "$CLINVAR_HITS" ]; then
    HITS_NEWER_INPUT="$f"
    break
  fi
done
if hits_of_other_calls "$SAMPLE" "$CLINVAR_HITS"; then
  echo "WARNING: ClinVar hits (step 06) ${CLINVAR_HITS} were made from other calls than those in the folder now: run step 06 again; the disease-gene contraindications are not checked." >&2
elif [ -n "$HITS_NEWER_INPUT" ]; then
  echo "WARNING: ClinVar hits (step 06) ${CLINVAR_HITS} are older than ${HITS_NEWER_INPUT}: run step 06 again; the disease-gene contraindications are not checked." >&2
elif [ -f "$CLINVAR_HITS" ]; then
  echo "ClinVar hits (step 06): ${CLINVAR_HITS} (drug contraindications of disease genes)"
  CONTRA_ARGS+=(--clinvar-hits "$(cpath "$CLINVAR_HITS")")
else
  echo "ClinVar hits not found (step 06 not run): the disease-gene contraindications are not checked."
fi

# pypgx (step 32) calls CYP2D6 from read depth, which PharmCAT cannot. Its
# summary is compared with PharmCAT here rather than in step 32: run-all.sh
# starts steps 07 and 32 side by side, so step 32 could read a missing or
# previous-run report, while this step runs after both.
#
# The summary is current when neither input step 32 read (the BAM, and the
# VCF step 07 reads too) changed after it was written. In the documented
# order (32, 36, 07, 27) it is older than the PharmCAT report and current.
# A stale summary stops the step instead of being left out: without it the
# CYP2C19 review hold it carries would not apply, and a normal CYP2C19
# result could get drug guidance it should not.
PYPGX_SUMMARY="${GENOME_DIR}/${SAMPLE}/pypgx/${SAMPLE}_pypgx_summary.tsv"
PYPGX_ARGS=()
if [ ! -f "$PYPGX_SUMMARY" ]; then
  echo "pypgx summary not found (step 32 not run): no PharmCAT/pypgx comparison."
  if [ "${MODEL_TYPE:-}" = WES ]; then
    echo "Exome: checking CYP2C19 against rs4244285 in ${VCF}."
    PYPGX_ARGS=(--marker-vcf "$(cpath "$VCF")")
  fi
elif older_than_input ERROR "PyPGx summary" "$PYPGX_SUMMARY" \
  "Run step 32 again, then step 27. If step 36 ran, run steps 36 and 07 again between them." "$BAM" "$VCF"; then
  exit 1
else
  echo "pypgx summary: ${PYPGX_SUMMARY} (comparison: ${COMPARISON})"
  PYPGX_ARGS=(--pypgx "$(cpath "$PYPGX_SUMMARY")" --comparison "$(cpath "$COMPARISON")")
fi

# Step 36: what the BAM-based callers gave PharmCAT, and what they held back.
CONSENSUS="${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_pgx_consensus.tsv"
if older_than_input ERROR "outside-call consensus (step 36)" "$CONSENSUS" "Run steps 36 and 07 again, then step 27." "$BAM"; then exit 1; fi
STEP36_OUTSIDE=""
if [ ! -f "$CONSENSUS" ]; then
  # The genes of step 36 (CYP2D6, HLA-A, HLA-B) PharmCAT called from an outside
  # call. Step 07's MT-RNR1 outside call comes from step 20, not step 36, so it
  # is not listed and never asks for step 36. A report it cannot read lists
  # nothing: the parser below then writes its PARSING FAILED report.
  STEP36_OUTSIDE=$(run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "${OG_IMAGE}" \
    /pgp-bin/og pgx step36-outside --report "$(cpath "$PHARMCAT_JSON")" | paste -sd' ' -) \
    || STEP36_OUTSIDE=""
fi
if [ -f "$CONSENSUS" ]; then
  echo "Outside-call consensus (step 36): ${CONSENSUS}"
  PYPGX_ARGS+=(--consensus "$(cpath "$CONSENSUS")")
elif [ -n "$STEP36_OUTSIDE" ]; then
  # PharmCAT read outside calls from step 36, but its table is gone (a caller
  # step ran again since): pass the missing table, so the parser confirms none
  # of them and gives them no drug guidance.
  echo "WARNING: PharmCAT's report has outside calls from step 36 (${STEP36_OUTSIDE}), but step 36's consensus is missing: run step 36, then step 07, again."
  PYPGX_ARGS+=(--consensus "$(cpath "$CONSENSUS")")
else
  echo "No outside-call consensus (step 36 not run): HLA and CYP2D6 from the BAM are not listed."
fi

# The parser, the drug lookup and the comparison live in og pgx cpic-report
# (rust/crates/og-pgx), the same code the CPIC_LOOKUP Nextflow module and the
# unit tests run. It exits 1 when the report yields no gene, after writing a
# report that says so.
# <sample>_cpic.run says which report the table is from. When a newer report in
# vcf/ is left out, the summary shows the table only if it is from the other one.
echo "Parsing PharmCAT results..."
REPORT_STAMP=$(input_stamp "$PHARMCAT_JSON")
RC=0
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets:/pgp-assets:ro" \
  ${MED_MOUNT[@]+"${MED_MOUNT[@]}"} "${OG_IMAGE}" \
  /pgp-bin/og pgx cpic-report \
    --sample "$SAMPLE" \
    --report "$(cpath "$PHARMCAT_JSON")" \
    --outdir "$(cpath "$OUTDIR")" \
    ${PYPGX_ARGS[@]+"${PYPGX_ARGS[@]}"} \
    ${MED_ARGS[@]+"${MED_ARGS[@]}"} \
    "${CONTRA_ARGS[@]}" \
    --pharmcat-html "$(cpath "$PHARMCAT_HTML")" || RC=$?

echo ""
echo "============================================"
echo "  CPIC recommendations: ${SAMPLE}"
echo "  Output: ${OUTPUT}"
echo "============================================"
echo ""
if [ -f "$OUTPUT" ]; then
  cat "$OUTPUT"
fi
if [ "$RC" -ne 0 ]; then
  echo "ERROR: the PharmCAT report ${PHARMCAT_JSON} could not be parsed into gene results (exit ${RC})." >&2
  exit "$RC"
fi
if [ -f "${OUTDIR}/${SAMPLE}_phenotypes.tsv" ]; then
  record_made "$RUN_FILE" "$REPORT_STAMP" "${OUTDIR}/${SAMPLE}_phenotypes.tsv"
fi
