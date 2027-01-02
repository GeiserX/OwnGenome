#!/usr/bin/env bash
# 31-slivar.sh — Variant prioritization and compound heterozygote detection
# Usage: ./scripts/31-slivar.sh <sample_name>
#
# Prioritizes clinically interesting variants using tiered filters and detects
# compound heterozygote candidates using slivar. Optionally annotates results
# with gnomAD gene constraint metrics (LOEUF, pLI).
#
# Rarity is the rule of step 23 (og vcf csq-rank, PGP_FREQ): a known MAX_AF
# (else gnomADe_AF and gnomADg_AF) below 1%. A HIGH or MODERATE variant with
# no frequency at all is not rare: it goes into its own freq_unknown tier,
# which the prioritized VCF and the compound-het search still include, and
# the TSVs say FREQ_TIER=unknown. The tiers take the worst consequence; the
# TSVs add the ranked MANE consequence (MANE_Consequence) and the gnomAD AF.
#
# Each compound-het pair is phased from the sample's BAM (og comphet phase,
# which reads the BAM itself): cis, trans or unknown with the reads that say so,
# in <sample>_compound_het_pairs.tsv and the PHASE column of the per-variant
# table. Without the BAM every pair is unknown.
#
# VEP reads each record alone. og comphet codons lists codons that hold two or
# more SNVs and calculates what applying only those substitutions to the
# reference codon would spell, beside raw genotypes, per-pair caller GT/PS
# phase, and fragment counts, in <sample>_same_codon.tsv. It reads the whole
# input VCF, not the tiers: the partner of a rare SNV can be common or
# synonymous.
#
# Input: vcfanno-enriched VCF (step 30) or VEP-annotated VCF (step 13), and
#   aligned/<sample>_sorted.bam (ALIGN_DIR) with its .bai for the phase
# Output: prioritized VCF, compound het TSV and pairs TSV, same-codon TSV, summary TSV
# Requires: VEP-annotated VCF. Step 30 (vcfanno) recommended for full filtering.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"


SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTDIR="${SAMPLE_DIR}/slivar"

# Input VCF: prefer vcfanno-enriched (step 30), fall back to VEP (step 13)
ANNOTATED_VCF="${SAMPLE_DIR}/vep/${SAMPLE}_annotated.vcf.gz"
VEP_VCF_GZ="${SAMPLE_DIR}/vep/${SAMPLE}_vep.vcf.gz"
VEP_VCF="${SAMPLE_DIR}/vep/${SAMPLE}_vep.vcf"

# Optional gene constraint data
CONSTRAINT_TSV="${GENOME_DIR}/annotations/gnomad_v4.1_constraint.tsv"

mkdir -p "$OUTDIR"

# shellcheck source=lib/clinical-input.sh
. "$(dirname "$0")/lib/clinical-input.sh"
if ! select_clinical_input filters; then
  # Required input missing or empty: withdraw the older summary so reports do
  # not read it as current (tests/test_clinical_input.sh).
  rm -f "${OUTDIR}/${SAMPLE}_slivar_summary.tsv"
  exit 1
fi
HAS_VCFANNO=0
if [ "$INPUT" = "$ANNOTATED_VCF" ]; then HAS_VCFANNO=1; fi

CONTAINER_INPUT="/genome/${SAMPLE}/vep/$(basename "$INPUT")"

echo "============================================"
echo "  Step 31: Variant Prioritization (slivar)"
echo "  Sample: ${SAMPLE}"
echo "  Input:  ${INPUT}"
echo "  vcfanno annotations: $([ "$HAS_VCFANNO" -eq 1 ] && echo 'yes (full filtering)' || echo 'no (VEP-only mode)')"
echo "  Output: ${OUTDIR}/"
echo "============================================"
echo ""

# ── Step 1: Ensure VCF is bgzipped and indexed ────────────────────────
echo "[1/5] Preparing input VCF..."
if [ "$INPUT" = "$VEP_VCF" ]; then
  echo "  Compressing VEP VCF..."
  rm -f "${VEP_VCF_GZ:?}" "${VEP_VCF_GZ:?}.tbi"
  run_in --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bash -c "bcftools view /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf -Oz \
      -o /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz.tmp && \
      mv /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz.tmp /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz && \
      bcftools index -f -t /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"
  INPUT="$VEP_VCF_GZ"
  CONTAINER_INPUT="/genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"
  echo "  Done."
elif [ ! -f "${INPUT}.tbi" ] || [ "$INPUT" -nt "${INPUT}.tbi" ]; then
  echo "  Indexing VCF..."
  run_in --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools index -f -t "$CONTAINER_INPUT"
  echo "  Done."
else
  echo "  VCF already compressed and indexed."
fi
select_call_filter "$INPUT" "${OUTDIR}/${SAMPLE}" || exit 1

# ── Step 2: Detect available annotation fields ────────────────────────
echo ""
echo "[2/5] Detecting annotation fields..."

VEP_FIELDS=$(run_in \
  --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bcftools +split-vep -l "$CONTAINER_INPUT" 2>/dev/null || echo "")

if [ -z "$VEP_FIELDS" ]; then
  echo "ERROR: No CSQ annotation found in VCF. Was VEP step 13 run correctly?"
  exit 1
fi

HAS_CLINVAR=0
printf '%s\n' "$VEP_FIELDS" | awk -F'\t' '$2 == "CLIN_SIG" {f = 1} END {exit !f}' && HAS_CLINVAR=1

# Rarity: VEP's MAX_AF (highest frequency in any 1000 Genomes or gnomAD
# exome/genome population), or gnomADe_AF and gnomADg_AF when MAX_AF is
# absent. Exome frequency alone would call a variant common in genomes but
# absent from exomes rare. og vcf csq-rank applies the rule, the same as
# step 23; this only names the fields.
has_csq() { printf '%s\n' "$VEP_FIELDS" | awk -F'\t' -v f="$1" '$2 == f {x = 1} END {exit !x}'; }
# ClinVar tier source, as step 23: step 6's hits (the current ClinVar file),
# else ClinVar_CLNSIG (step 13's --custom ClinVar file), else VEP's cached
# CLIN_SIG, which is frozen at the cache release.
CLINVAR_HITS="${SAMPLE_DIR}/clinvar/${SAMPLE}_clinvar_hits.vcf"
HAS_HITS=0
if hits_of_other_calls "$SAMPLE" "$CLINVAR_HITS"; then
  echo "WARNING: the ClinVar hits (step 06) ${CLINVAR_HITS} were made from other calls than those in ${SAMPLE}'s folder now, and are left out. Run step 06 again." >&2
elif [ -f "$CLINVAR_HITS" ]; then
  HAS_HITS=1
fi
HAS_CUSTOM=0; has_csq ClinVar_CLNSIG && HAS_CUSTOM=1
FREQ_NAME=""
if has_csq MAX_AF; then
  FREQ_NAME="MAX_AF"
else
  for f in gnomADe_AF gnomADg_AF; do
    if has_csq "$f"; then FREQ_NAME="${FREQ_NAME:+${FREQ_NAME} and }${f}"; fi
  done
fi

# Check for vcfanno INFO fields
HAS_CADD=0
HAS_CADD_INDEL=0
HAS_REVEL=0
HAS_AM=0
HAS_SPLICEAI=0
HAS_SPLICEAI_INDEL=0
if [ "$HAS_VCFANNO" -eq 1 ]; then
  # A header that cannot be read stops the step: read as empty it would turn
  # every predictor filter off and keep every rare MODERATE variant.
  VCF_HEADER=$(run_in \
    --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools view -h "$CONTAINER_INPUT") ||
    { echo "ERROR: cannot read the header of ${INPUT}" >&2; exit 1; }
  INFO_HEADER=$(grep '^##INFO' <<< "$VCF_HEADER" || true)
  grep -q 'ID=CADD_PHRED,' <<< "$INFO_HEADER" && HAS_CADD=1
  grep -q 'ID=CADD_PHRED_indel,' <<< "$INFO_HEADER" && HAS_CADD_INDEL=1
  grep -q 'ID=REVEL' <<< "$INFO_HEADER" && HAS_REVEL=1
  grep -q 'ID=AM_class' <<< "$INFO_HEADER" && HAS_AM=1
  grep -q 'ID=SpliceAI,' <<< "$INFO_HEADER" && HAS_SPLICEAI=1
  grep -q 'ID=SpliceAI_indel,' <<< "$INFO_HEADER" && HAS_SPLICEAI_INDEL=1
fi

if [ "$HAS_HITS" -eq 1 ]; then
  CLINVAR_PLAN="step 6 hits"
elif [ "$HAS_CUSTOM" -eq 1 ]; then
  CLINVAR_PLAN="ClinVar_CLNSIG from step 13's --custom ClinVar file"
elif [ "$HAS_CLINVAR" -eq 1 ]; then
  CLINVAR_PLAN="VEP's cached CLIN_SIG (run step 6 to use the current ClinVar file)"
else
  CLINVAR_PLAN="none (run step 6)"
fi
echo "  VEP CSQ fields: frequency=${FREQ_NAME:-none}; ClinVar tier: ${CLINVAR_PLAN}"
if [ -z "$FREQ_NAME" ]; then
  echo "  NOTICE: no MAX_AF, gnomADe_AF or gnomADg_AF in the VEP output: the rare tiers are not filtered by frequency."
fi
echo "  vcfanno INFO fields: CADD=$([ "$HAS_CADD" -eq 1 ] && echo 'yes' || echo 'no'), REVEL=$([ "$HAS_REVEL" -eq 1 ] && echo 'yes' || echo 'no'), AlphaMissense=$([ "$HAS_AM" -eq 1 ] && echo 'yes' || echo 'no'), SpliceAI=$([ "$HAS_SPLICEAI" -eq 1 ] && echo 'yes' || echo 'no')"
echo ""

# ── Step 3: Variant prioritization with bcftools ──────────────────────
# Uses bcftools +split-vep for CSQ fields and bcftools view -i for INFO fields.
# Three filter tiers: rare_high, rare_moderate_deleterious, clinvar_pathogenic.
echo "[3/5] Prioritizing variants..."

# rank KEEP: og vcf csq-rank on stdin, in the bcftools image (PGP_FREQ, the
# ranked consequence PGP_CSQ and transcript set PGP_TX); KEEP=noncommon drops the
# records with a known frequency of 1% or more.
rank() {
  run_in -i --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "${BCFTOOLS_IMAGE}" \
    /pgp-bin/og vcf csq-rank --keep "$1"
}
S="/genome/${SAMPLE}/slivar"
RANKED="${S}/${SAMPLE}_ranked.vcf.gz"
run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" bcftools view -f "$CALL_FILTER" "${CONTAINER_INPUT}" \
  | rank noncommon \
  | run_in -i --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" bcftools view -Oz -o "$RANKED"
run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" bcftools index -f -t "$RANKED"
# Rare: a known frequency below 1%, or any record when the VEP output has no
# frequency field at all.
RARE_FREQ='(INFO/PGP_FREQ="rare" || INFO/PGP_FREQ="none")'

# --- Filter 1: rare_high ---
# Step 23 ranks MANE Select and HIGH or MODERATE MANE Plus Clinical
# consequences together. The fallback is canonical, then any transcript.
echo "  [a] rare_high: PASS + HIGH impact on the ranked transcript + ${FREQ_NAME:-no frequency filter}..."
run_in --cpus 2 --memory 4g \
  "${BCFTOOLS_IMAGE}" \
  bash -o pipefail -c "bcftools view -i 'INFO/PGP_IMPACT=\"HIGH\" && ${RARE_FREQ}' ${RANKED} \
      -Oz -o /genome/${SAMPLE}/slivar/${SAMPLE}_rare_high.vcf.gz && \
    bcftools index -f -t /genome/${SAMPLE}/slivar/${SAMPLE}_rare_high.vcf.gz"

RARE_HIGH_COUNT=$(run_in \
  --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bcftools view -H "/genome/${SAMPLE}/slivar/${SAMPLE}_rare_high.vcf.gz" 2>/dev/null | wc -l || echo 0)
echo "      Found: ${RARE_HIGH_COUNT} variants"

# --- Filter 2: rare_moderate_deleterious ---
# PASS + MODERATE impact + gnomAD AF < 0.01 + at least one deleterious predictor
echo "  [b] rare_moderate_deleterious: PASS + MODERATE + rare + deleterious predictors..."

# The rare MODERATE records; the predictors below narrow them. MODERATE as the
# worst consequence, or on the MANE/canonical transcript: a missense there
# whose worst consequence is HIGH on another transcript is not rare_high.
MODERATE_SEL="bcftools +split-vep ${RANKED} -c IMPACT -s worst | bcftools view -i '(INFO/IMPACT=\"MODERATE\" || INFO/PGP_IMPACT=\"MODERATE\") && ${RARE_FREQ}'"

# If vcfanno annotations are available, add predictor thresholds as a second pass
if [ "$HAS_VCFANNO" -eq 1 ]; then
  # First pass: extract rare MODERATE via split-vep, then second pass: filter on INFO fields

  # Build INFO-level predictor filter — only reference tags that exist in the header
  PREDICTOR_PARTS=()
  if [ "$HAS_CADD" -eq 1 ] && [ "$HAS_CADD_INDEL" -eq 1 ]; then
    PREDICTOR_PARTS+=('INFO/CADD_PHRED>=20 || INFO/CADD_PHRED_indel>=20')
  elif [ "$HAS_CADD" -eq 1 ]; then
    PREDICTOR_PARTS+=('INFO/CADD_PHRED>=20')
  elif [ "$HAS_CADD_INDEL" -eq 1 ]; then
    PREDICTOR_PARTS+=('INFO/CADD_PHRED_indel>=20')
  fi
  [ "$HAS_REVEL" -eq 1 ] && PREDICTOR_PARTS+=('INFO/REVEL>=0.5')
  [ "$HAS_AM" -eq 1 ] && PREDICTOR_PARTS+=('INFO/AM_class="likely_pathogenic"')
  # SpliceAI is a string, ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL
  # per gene joined by ',', which bcftools cannot compare as numbers. Like
  # step 23, awk tests every gene's four delta scores: a record with one of
  # 0.2 or more gets the flag PGP_SPLICEAI, which the predictor expression
  # reads and which is removed again. A score of 0.00 is a prediction of no
  # splice change, so the presence of a value alone is no hit.
  SPLICEAI_MARK=""
  SPLICEAI_UNMARK=""
  if [ "$HAS_SPLICEAI" -eq 1 ] || [ "$HAS_SPLICEAI_INDEL" -eq 1 ]; then
    PREDICTOR_PARTS+=('INFO/PGP_SPLICEAI=1')
    SPLICEAI_MARK=" | awk -F'\t' \"\$1\""
    SPLICEAI_UNMARK=" | bcftools annotate -x INFO/PGP_SPLICEAI"
  fi
  # shellcheck disable=SC2016 # an awk program: awk expands its own $ fields
  SPLICEAI_AWK='BEGIN { OFS = "\t" }
    /^##/ { print; next }
    /^#CHROM/ {
      print "##INFO=<ID=PGP_SPLICEAI,Number=0,Type=Flag,Description=\"A SpliceAI delta score of 0.2 or more for some gene (step 31)\">"
      print; next
    }
    {
      hit = 0
      for (alt in alts) delete alts[alt]
      nalt = split($5, record_alts, ",")
      for (k = 1; k <= nalt; k++) alts[record_alts[k]] = 1
      n = split($8, kv, ";")
      for (i = 1; i <= n; i++) {
        if (kv[i] !~ /^SpliceAI(_indel)?=/) continue
        v = kv[i]; sub(/^[^=]*=/, "", v)
        na = split(v, genes, ",")
        for (a = 1; a <= na; a++) {
          split(genes[a], sp, "|")
          if (!(sp[1] in alts)) continue
          for (j = 3; j <= 6; j++) if (sp[j] != "" && sp[j] != "." && sp[j] + 0 >= 0.2) hit = 1
        }
      }
      if (hit) $8 = ($8 == "." ? "PGP_SPLICEAI" : $8 ";PGP_SPLICEAI")
      print
    }'

  if [ ${#PREDICTOR_PARTS[@]} -gt 0 ]; then
    PREDICTOR_EXPR=$(printf ' || %s' "${PREDICTOR_PARTS[@]}")
    PREDICTOR_EXPR="${PREDICTOR_EXPR:4}"  # strip leading ' || '

    run_in --cpus 2 --memory 4g \
      "${BCFTOOLS_IMAGE}" \
      bash -o pipefail -c "${MODERATE_SEL}${SPLICEAI_MARK} | \
        bcftools view -i '${PREDICTOR_EXPR}'${SPLICEAI_UNMARK} \
          -Oz -o /genome/${SAMPLE}/slivar/${SAMPLE}_rare_moderate_del.vcf.gz && \
        bcftools index -t /genome/${SAMPLE}/slivar/${SAMPLE}_rare_moderate_del.vcf.gz" _ "$SPLICEAI_AWK"
  else
    # No predictors available despite vcfanno — fall back to all rare MODERATE
    run_in --cpus 2 --memory 4g \
      "${BCFTOOLS_IMAGE}" \
      bash -o pipefail -c "${MODERATE_SEL} \
          -Oz -o /genome/${SAMPLE}/slivar/${SAMPLE}_rare_moderate_del.vcf.gz && \
        bcftools index -t /genome/${SAMPLE}/slivar/${SAMPLE}_rare_moderate_del.vcf.gz"
  fi
else
  # No vcfanno — include all rare MODERATE (same as step 23 behavior)
  echo "    WARNING: No vcfanno annotations — including all rare MODERATE variants."
  echo "    Run step 30 (vcfanno) for CADD/REVEL/AlphaMissense/SpliceAI filtering."

  run_in --cpus 2 --memory 4g \
    "${BCFTOOLS_IMAGE}" \
    bash -o pipefail -c "${MODERATE_SEL} \
        -Oz -o /genome/${SAMPLE}/slivar/${SAMPLE}_rare_moderate_del.vcf.gz && \
      bcftools index -t /genome/${SAMPLE}/slivar/${SAMPLE}_rare_moderate_del.vcf.gz"
fi

MODERATE_DEL_COUNT=$(run_in \
  --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bcftools view -H "/genome/${SAMPLE}/slivar/${SAMPLE}_rare_moderate_del.vcf.gz" 2>/dev/null | wc -l || echo 0)
echo "      Found: ${MODERATE_DEL_COUNT} variants"

# --- Filter 2b: freq_unknown ---
# PASS + HIGH or MODERATE + no known frequency: not rare (an indel VEP could
# not match to gnomAD may be common), kept for the compound-het search.
FREQ_UNKNOWN_COUNT=0
FREQ_UNKNOWN_FILE=""
if [ -n "$FREQ_NAME" ]; then
  echo "  [b2] freq_unknown: PASS + HIGH or MODERATE + no known frequency (not rare)..."
  run_in --cpus 2 --memory 4g \
    "${BCFTOOLS_IMAGE}" \
    bash -o pipefail -c "bcftools +split-vep ${RANKED} -c IMPACT -s worst \
        -i 'IMPACT=\"HIGH\" || IMPACT=\"MODERATE\"' | \
      bcftools view -i 'INFO/PGP_FREQ=\"unknown\"' \
        -Oz -o /genome/${SAMPLE}/slivar/${SAMPLE}_freq_unknown.vcf.gz && \
      bcftools index -f -t /genome/${SAMPLE}/slivar/${SAMPLE}_freq_unknown.vcf.gz"
  FREQ_UNKNOWN_COUNT=$(run_in \
    --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools view -H "/genome/${SAMPLE}/slivar/${SAMPLE}_freq_unknown.vcf.gz" 2>/dev/null | wc -l || echo 0)
  echo "      Found: ${FREQ_UNKNOWN_COUNT} variants"
  FREQ_UNKNOWN_FILE="/genome/${SAMPLE}/slivar/${SAMPLE}_freq_unknown.vcf.gz"
fi

# --- Filter 3: clinvar_pathogenic ---
# Source order as step 23: step 6's hits, else ClinVar_CLNSIG, else CLIN_SIG.
CLINVAR_COUNT=0
CLINVAR_FILE=""
CLINVAR_UNRANKED="${OUTDIR}/${SAMPLE}_clinvar_unranked.vcf"
rm -f "${CLINVAR_UNRANKED:?}"
if [ "$HAS_HITS" -eq 1 ]; then
  echo "  [c] clinvar_pathogenic: the step 6 ClinVar hits..."
  # A VEP record counts when its CHROM, POS, REF and ALT are a hit's, or the
  # parts of a combined hit (PGP_JOINED_FROM), as in step 23.
  ALLELES="${OUTDIR}/${SAMPLE}_clinvar_alleles.tsv"
  TARGETS="${OUTDIR}/${SAMPLE}_clinvar_targets.tsv"
  awk -F'\t' 'BEGIN {OFS = "\t"} !/^#/ {
      na = split($5, alt, ",")
      for (i = 1; i <= na; i++) print $1, $2, $4, alt[i]
      n = split($8, kv, ";")
      for (i = 1; i <= n; i++) {
        if (kv[i] !~ /^PGP_JOINED_FROM=/) continue
        np = split(substr(kv[i], 17), part, "|")
        for (j = 1; j <= np; j++) {
          # CHROM:POS:REF:ALT, read from the right (a contig name may hold ":")
          m = split(part[j], f, ":")
          if (m < 4) continue
          chrom = f[1]
          for (k = 2; k <= m - 3; k++) chrom = chrom ":" f[k]
          print chrom, f[m - 2], f[m - 1], f[m]
        }
      }
    }' "$CLINVAR_HITS" | sort -u > "$ALLELES"
  cut -f1,2 "$ALLELES" | sort -u > "$TARGETS"
  if [ -s "$TARGETS" ]; then
    run_in --cpus 2 --memory 4g "${BCFTOOLS_IMAGE}" \
      bcftools view -f "$CALL_FILTER" -T "${S}/${SAMPLE}_clinvar_targets.tsv" "${CONTAINER_INPUT}" \
      | awk -F'\t' 'NR == FNR {want[$0] = 1; next} /^#/ {print; next} {
          n = split($5, alt, ",")
          for (i = 1; i <= n; i++) if (($1 "\t" $2 "\t" $4 "\t" alt[i]) in want) {print; next}
        }' "$ALLELES" - > "$CLINVAR_UNRANKED"
  else
    echo "      Step 6 found no ClinVar hit."
  fi
  rm -f "${TARGETS:?}" "${ALLELES:?}"
elif [ "$HAS_CUSTOM" -eq 1 ]; then
  echo "  [c] clinvar_pathogenic: ClinVar_CLNSIG pathogenic/likely pathogenic (step 13's --custom ClinVar file)..."
  run_in --cpus 2 --memory 4g \
    "${BCFTOOLS_IMAGE}" \
    bash -o pipefail -c "bcftools view -f ${CALL_FILTER} ${CONTAINER_INPUT} | \
      bcftools +split-vep - -c ClinVar_CLNSIG \
        -i 'ClinVar_CLNSIG~\"athogenic\" && ClinVar_CLNSIG!~\"onflicting\"'" > "$CLINVAR_UNRANKED"
elif [ "$HAS_CLINVAR" -eq 1 ]; then
  echo "  [c] clinvar_pathogenic: VEP CLIN_SIG pathogenic/likely pathogenic (VEP's cached ClinVar; run step 6 for the current file)..."
  run_in --cpus 2 --memory 4g \
    "${BCFTOOLS_IMAGE}" \
    bash -o pipefail -c "bcftools view -f ${CALL_FILTER} ${CONTAINER_INPUT} | \
      bcftools +split-vep - -c CLIN_SIG \
        -i 'CLIN_SIG~\"pathogenic\" && CLIN_SIG!~\"conflicting\"'" > "$CLINVAR_UNRANKED"
else
  echo "  [c] clinvar_pathogenic: skipped (no step 6 hits, no ClinVar_CLNSIG and no CLIN_SIG in the VEP output)"
fi
if [ -s "$CLINVAR_UNRANKED" ]; then
  # Ranked too, so the TSVs show its frequency tier and MANE consequence.
  rank all < "$CLINVAR_UNRANKED" \
    | run_in -i --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" \
      bcftools view -Oz -o "/genome/${SAMPLE}/slivar/${SAMPLE}_clinvar_path.vcf.gz"
  run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" \
    bcftools index -f -t "/genome/${SAMPLE}/slivar/${SAMPLE}_clinvar_path.vcf.gz"

  CLINVAR_COUNT=$(run_in \
    --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools view -H "/genome/${SAMPLE}/slivar/${SAMPLE}_clinvar_path.vcf.gz" 2>/dev/null | wc -l || echo 0)
  echo "      Found: ${CLINVAR_COUNT} variants"
  CLINVAR_FILE="/genome/${SAMPLE}/slivar/${SAMPLE}_clinvar_path.vcf.gz"
else
  rm -f "${OUTDIR}/${SAMPLE}_clinvar_path.vcf.gz" "${OUTDIR}/${SAMPLE}_clinvar_path.vcf.gz.tbi"
fi
rm -f "${CLINVAR_UNRANKED:?}"

# Merge all tiers into a single prioritized VCF
echo ""
echo "  Merging filter tiers into prioritized VCF..."
# Stage all step-31 outputs as .part files first. On any failure before the
# final swap, remove only .part files so prior outputs and any recovery
# directory (<sample>_slivar.prev*) stay intact.
PRIORITIZED_VCF="${OUTDIR}/${SAMPLE}_prioritized.vcf.gz"
PRIORITIZED_PART="${OUTDIR}/${SAMPLE}_prioritized.part.vcf.gz"
COMPHET_VCF="${OUTDIR}/${SAMPLE}_compound_hets.vcf.gz"
COMPHET_VCF_PART="${OUTDIR}/${SAMPLE}_compound_hets.part.vcf.gz"
COMPHET_TSV="${OUTDIR}/${SAMPLE}_compound_hets.tsv"
COMPHET_PAIRS_TSV="${OUTDIR}/${SAMPLE}_compound_het_pairs.tsv"
CODON_TSV="${OUTDIR}/${SAMPLE}_same_codon.tsv"
SUMMARY_TSV="${OUTDIR}/${SAMPLE}_slivar_summary.tsv"
PREV_DIR="${OUTDIR}/${SAMPLE}_slivar.prev"
STEP31_OUTPUTS=(
  "$SUMMARY_TSV" "$PRIORITIZED_VCF" "${PRIORITIZED_VCF}.tbi"
  "$COMPHET_VCF" "$COMPHET_PAIRS_TSV" "$COMPHET_TSV" "$CODON_TSV"
)
COMPHET_PED="${OUTDIR}/${SAMPLE}.ped"

_cleanup_stage_parts() {
  rm -f \
    "$PRIORITIZED_PART" "${PRIORITIZED_PART}.tbi" \
    "$COMPHET_VCF_PART" \
    "${COMPHET_TSV}.part" "${COMPHET_PAIRS_TSV}.part" "${COMPHET_TSV}.unphased" \
    "${CODON_TSV}.part" \
    "${SUMMARY_TSV}.part" "${SUMMARY_TSV}.raw" "${SUMMARY_TSV}.tmp" \
    "${OUTDIR}/${SAMPLE}_variants_raw.tsv" "${OUTDIR}/${SAMPLE}_compound_hets_raw.tsv"
}
_cleanup_stage_parts

# bcftools concat can produce no stream when every input has only a header.
# The merge needs only tiers with records, or a header from the ranked VCF.
# shellcheck disable=SC2016 # The inner bash expands its own arguments.
if ! run_in --cpus 2 --memory 4g \
  "${BCFTOOLS_IMAGE}" \
  bash -e -o pipefail -c '
    ranked=$1
    prioritized=$2
    shift 2
    merge_files=()
    for tier in "$@"; do
      [ -s "$tier" ] || continue
      records=$(bcftools index -n "$tier")
      if [ "$records" -gt 0 ]; then merge_files+=("$tier"); fi
    done
    if [ "${#merge_files[@]}" -gt 0 ]; then
      bcftools concat -a -D "${merge_files[@]}" | bcftools sort -Oz -o "$prioritized"
    else
      bcftools view -h -Oz -o "$prioritized" "$ranked"
    fi
    bcftools index -f -t "$prioritized"
  ' _ "$RANKED" "${S}/${SAMPLE}_prioritized.part.vcf.gz" \
    "${S}/${SAMPLE}_rare_high.vcf.gz" "${S}/${SAMPLE}_rare_moderate_del.vcf.gz" \
    "$FREQ_UNKNOWN_FILE" "$CLINVAR_FILE"; then
  _cleanup_stage_parts
  exit 1
fi

PRIORITIZED_COUNT=$(run_in \
  --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bcftools view -H "/genome/${SAMPLE}/slivar/${SAMPLE}_prioritized.part.vcf.gz" 2>/dev/null | wc -l || echo 0)
echo "  Total prioritized variants: ${PRIORITIZED_COUNT}"

# Columns both TSVs end with: the frequency fields VEP wrote ('.' for a field
# it did not), the frequency tier, the transcript set step 23 ranks on and
# the ranked MANE consequence ('.' when the record has no MANE transcript).
EXTRA_HEAD=$'MAX_AF\tgnomADe_AF\tgnomADg_AF\tFREQ_TIER\tTRANSCRIPT\tMANE_Consequence'
EXTRA_FMT=""
for f in MAX_AF gnomADe_AF gnomADg_AF; do
  if has_csq "$f"; then EXTRA_FMT+="\\t%${f}"; else EXTRA_FMT+="\\t."; fi
done
EXTRA_FMT+='\t%INFO/PGP_FREQ\t%INFO/PGP_TX\t%INFO/PGP_CSQ'
# mane_col: the last column (PGP_CSQ) is the MANE consequence only when the
# column before it identifies a MANE transcript.
mane_col() { awk -F'\t' 'BEGIN {OFS = "\t"} $(NF - 1) != "MANE" && $(NF - 1) != "MANE_PLUS_CLINICAL" {$NF = "."} {print}'; }

# ── Step 4: Compound heterozygote detection with slivar ───────────────
echo ""
echo "[4/5] Detecting compound heterozygote candidates..."

# slivar compound-hets requires:
#   --vcf: input VCF with CSQ annotations
#   --ped: PED file describing sample relationships
#   --allow-non-trios: required for singleton/duo samples (no trio structure)
# It groups heterozygous variants by gene (from CSQ) and outputs VCF to stdout
# with pairs of variants per gene. From one sample's genotypes these are
# candidates: below, each pair is phased from the reads.
#   --skip: slivar's default also skips intron, splice_region, UTR, NMD and
#     non-coding consequences, which would drop a ClinVar pathogenic intronic
#     or splice-region allele the tiers above kept. The tiers already chose
#     what enters, so only consequences outside any gene are skipped.
#     Limitation: slivar 0.3.4 deduplicates pairs by variant keys and sample,
#     not by gene, so a pair in two overlapping genes (including an intronic
#     overlap) keeps only the first gene's slivar_comphet annotation.
# Generate minimal PED file for single sample (no parents, unaffected)
# Format: family_id sample_id father mother sex phenotype
# slivar looks the sample up by its name in the VCF, which can differ from the folder's.
VCF_SAMPLE=$(run_in --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bcftools query -l "/genome/${SAMPLE}/slivar/${SAMPLE}_prioritized.part.vcf.gz" | awk 'NR == 1')
printf '%s\t%s\t0\t0\t0\t-9\n' "$VCF_SAMPLE" "$VCF_SAMPLE" > "$COMPHET_PED"

COMPHET_LOG="${OUTDIR}/${SAMPLE}_compound_hets.log"

# A failure here (wrong image, slivar crash, broken input) stops the step with
# slivar's own error. It must never be reported as "no candidates found".
if ! run_in --cpus 2 --memory 4g \
  "${SLIVAR_IMAGE}" \
  slivar compound-hets \
    --allow-non-trios \
    --skip intergenic_region,upstream_gene,downstream_gene \
    --vcf "/genome/${SAMPLE}/slivar/${SAMPLE}_prioritized.part.vcf.gz" \
    --ped "/genome/${SAMPLE}/slivar/${SAMPLE}.ped" \
  2>"$COMPHET_LOG" | \
  run_in -i    --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools view -Oz -o "/genome/${SAMPLE}/slivar/${SAMPLE}_compound_hets.part.vcf.gz"; then
  echo "ERROR: slivar compound-hets failed (image: ${SLIVAR_IMAGE})." >&2
  echo "  Output of the failed command (also in ${COMPHET_LOG}):" >&2
  sed 's/^/    /' "$COMPHET_LOG" >&2 || true
  _cleanup_stage_parts
  exit 1
fi

# Count pairs from slivar_comphet INFO field (not VCF record count).
# slivar compound-hets outputs one record per unique VARIANT, with the
# slivar_comphet INFO field listing all partner variants. Format:
#   sample/GENE/PAIR_ID/chrom/pos/ref/alt  (comma-separated when multiple)
# A gene with N variants produces C(N,2) pairs but only N VCF records.
COMPHET_PAIRS=0
COMPHET_GENES=0
COMPHET_RECORDS=$(run_in \
  --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bcftools view -H "/genome/${SAMPLE}/slivar/${SAMPLE}_compound_hets.part.vcf.gz" | wc -l | tr -d ' ')
if [ "$COMPHET_RECORDS" -gt 0 ]; then
  COMPHET_STATS=$(run_in \
    --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bash -o pipefail -c "bcftools query -f '%INFO/slivar_comphet\n' \
      /genome/${SAMPLE}/slivar/${SAMPLE}_compound_hets.part.vcf.gz \
    | tr ',' '\n' \
    | awk -F'/' '{pairs[\$3]=1; genes[\$2]=1} END{print length(pairs), length(genes)}'")
  COMPHET_PAIRS=$(echo "$COMPHET_STATS" | awk '{print $1}')
  COMPHET_GENES=$(echo "$COMPHET_STATS" | awk '{print $2}')

  # Export to TSV sorted by gene for human review, with the population
  # frequency and the ranked MANE consequence (EXTRA_COLS below).
  run_in --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bash -o pipefail -c "bcftools +split-vep \
        /genome/${SAMPLE}/slivar/${SAMPLE}_compound_hets.part.vcf.gz \
        -f '%SYMBOL\t%CHROM\t%POS\t%REF\t%ALT\t%IMPACT\t%Consequence[\t%GT]${EXTRA_FMT}\n' \
        -s worst -d \
      | sort -t\$'\t' -k1,1 -k2,2V -k3,3n \
      > /genome/${SAMPLE}/slivar/${SAMPLE}_compound_hets_raw.tsv"
  {
    printf 'GENE\tCHROM\tPOS\tREF\tALT\tIMPACT\tConsequence\tGT\t%s\n' "$EXTRA_HEAD"
    mane_col < "${OUTDIR}/${SAMPLE}_compound_hets_raw.tsv"
  } > "${COMPHET_TSV}.unphased"
  rm -f "${OUTDIR}/${SAMPLE}_compound_hets_raw.tsv"
  echo "  Found: ${COMPHET_PAIRS} compound het candidate pairs across ${COMPHET_GENES} genes"
else
  echo "  slivar ran and returned no records: no compound heterozygote candidates found."
fi

if [ ! -s "${COMPHET_TSV}.unphased" ]; then
  printf 'GENE\tCHROM\tPOS\tREF\tALT\tIMPACT\tConsequence\tGT\t%s\n' "$EXTRA_HEAD" > "${COMPHET_TSV}.unphased"
fi

# Phase of each pair from the reads (og comphet phase): a read, or a read
# and its mate, that covers both positions shows the two alt alleles together
# (cis, one copy of the gene hit) or apart (trans, both copies hit). Pairs
# further apart than a read pair spans stay unknown. The pairs table holds the
# verdict and the read counts; the per-variant table gets a PHASE column after
# GT. og reads the BAM itself and writes relative paths from OUTDIR.
BAM="${SAMPLE_DIR}/${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam"
HAS_BAM=0
if [ -f "$BAM" ] && [ -f "${BAM}.bai" ]; then
  HAS_BAM=1
  PHASE_ARGS=(--bam "$(cpath "$BAM")")
else
  PHASE_ARGS=(--skip "no BAM (${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam with its .bai)")
fi
if ! run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTDIR")" "$PYPGX_IMAGE" \
  /pgp-bin/og comphet phase --vcf "$(cpath "$COMPHET_VCF_PART")" --out "${COMPHET_PAIRS_TSV##*/}.part" \
    --variants "$(cpath "${COMPHET_TSV}.unphased")" --variants-out "${COMPHET_TSV##*/}.part" \
    --evidence-sample "$SAMPLE" "${PHASE_ARGS[@]}"; then
  echo "ERROR: the phase of the compound-het pairs failed (og comphet phase)." >&2
  echo "  Input: ${COMPHET_VCF_PART} and ${PHASE_ARGS[*]}; would write ${COMPHET_PAIRS_TSV} and ${COMPHET_TSV}." >&2
  _cleanup_stage_parts
  exit 1
fi

# The SNVs that share a codon, read together (og comphet codons). A VCF whose
# CSQ has no Codons field gives a note and a file that says so.
if [ "$HAS_BAM" -eq 0 ]; then
  echo "NOTE: no BAM was given for step 31, so ${SAMPLE}_same_codon.tsv will contain no read counts and will replace any earlier codon table when published."
fi
echo "  Reading the SNVs that share a codon together..."
if ! run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTDIR")" "$PYPGX_IMAGE" \
  /pgp-bin/og comphet codons --vcf "$CONTAINER_INPUT" --out "${CODON_TSV##*/}.part" \
    --evidence-sample "$SAMPLE" "${PHASE_ARGS[@]}"; then
  echo "ERROR: the SNVs that share a codon could not be read together (og comphet codons)." >&2
  echo "  Input: ${INPUT} and ${PHASE_ARGS[*]}; would write ${CODON_TSV}." >&2
  _cleanup_stage_parts
  exit 1
fi

# ── Step 5: Generate summary TSV with gene constraint ─────────────────
echo ""
echo "[5/5] Generating summary with gene constraint annotations..."

# Extract variant info from staged prioritized VCF into a TSV
if ! run_in --cpus 2 --memory 4g \
  "${BCFTOOLS_IMAGE}" \
  bash -o pipefail -c "bcftools +split-vep \
    /genome/${SAMPLE}/slivar/${SAMPLE}_prioritized.part.vcf.gz \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%IMPACT\t%SYMBOL\t%Consequence\t%Existing_variation[\t%GT]${EXTRA_FMT}\n' \
    -s worst -d \
  > /genome/${SAMPLE}/slivar/${SAMPLE}_variants_raw.tsv"; then
  echo "ERROR: Summary extraction from ${PRIORITIZED_PART} failed." >&2
  _cleanup_stage_parts
  exit 1
fi

# Add header and optional gene constraint columns (og table constraint-join,
# the loader step 23 and the Nextflow slivar module use: canonical rows,
# mis.z_score, the Ensembl row over the RefSeq one; it exits non-zero when rows
# carry genes and not one matches the file).
{
  printf 'CHROM\tPOS\tREF\tALT\tIMPACT\tSYMBOL\tConsequence\tExisting_variation\tGT\t%s\n' "$EXTRA_HEAD"
  mane_col < "${OUTDIR}/${SAMPLE}_variants_raw.tsv"
} > "${SUMMARY_TSV}.raw"
if [ -f "$CONSTRAINT_TSV" ]; then
  echo "  Joining with gnomAD gene constraint metrics..."
  if ! run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "${BCFTOOLS_IMAGE}" /pgp-bin/og table constraint-join \
    --gene-col SYMBOL --constrained "$(cpath "$CONSTRAINT_TSV")" "$(cpath "${SUMMARY_TSV}.raw")" > "${SUMMARY_TSV}.part"; then
    _cleanup_stage_parts
    exit 1
  fi
  rm -f "${SUMMARY_TSV:?}.raw"
else
  echo "  Gene constraint file not found (optional): ${CONSTRAINT_TSV}"
  echo "  Generating summary without constraint annotations."
  mv "${SUMMARY_TSV}.raw" "${SUMMARY_TSV}.part"
fi

# Move every prior step-31 output out of reader view into a new recovery
# directory (<sample>_slivar.prev, or .prev.<n> when earlier copies exist) so
# no recovery copy is ever overwritten and old files never sit beside new ones.
_set_aside_outputs() {
  local any=0 f slot n rc
  for f in "${STEP31_OUTPUTS[@]}"; do
    if [ -d "$f" ]; then
      echo "ERROR: cannot publish step 31 output; path is a directory: ${f}" >&2
      return 1
    fi
    if [ -f "$f" ] || [ -L "$f" ]; then any=1; fi
  done
  [ "$any" -eq 1 ] || return 0
  slot="$PREV_DIR"
  n=1
  while ! mkdir "$slot" 2>/dev/null; do
    if [ ! -e "$slot" ] && [ ! -L "$slot" ]; then
      echo "ERROR: cannot create recovery directory ${slot}" >&2
      return 1
    fi
    slot="${PREV_DIR}.${n}"
    n=$((n + 1))
  done
  for f in "${STEP31_OUTPUTS[@]}"; do
    if [ -f "$f" ] || [ -L "$f" ]; then
      mv "$f" "${slot}/" || {
        rc=$?
        echo "ERROR: failed while moving prior outputs into ${slot}; prior files not yet moved are still in ${OUTDIR}." >&2
        return "$rc"
      }
    fi
  done
}

_cleanup_prev_dirs() {
  local d f base suffix
  for d in "$PREV_DIR" "${PREV_DIR}".*; do
    [ -d "$d" ] && [ ! -L "$d" ] || continue
    if [ "$d" != "$PREV_DIR" ]; then
      suffix="${d#"${PREV_DIR}."}"
      case "$suffix" in ""|*[!0-9]*) continue ;; esac
    fi
    for f in "${STEP31_OUTPUTS[@]}"; do
      base="${f##*/}"
      if [ -f "${d}/${base}" ] || [ -L "${d}/${base}" ]; then rm -f "${d}/${base}"; fi
    done
    rmdir "$d" 2>/dev/null || true
  done
}

# Publish staged outputs: withdraw all prior outputs first, then publish
# companion files before the summary so report readers never see a partial new
# set as complete, publish the prioritized VCF last, and remove recovery copies
# only after every rename succeeds.
_set_aside_outputs
mv "${PRIORITIZED_PART}.tbi" "${PRIORITIZED_VCF}.tbi"
mv "$COMPHET_VCF_PART" "$COMPHET_VCF"
mv "${COMPHET_TSV}.part" "$COMPHET_TSV"
rm -f "${COMPHET_TSV}.unphased"
mv "${CODON_TSV}.part" "$CODON_TSV"
mv "${COMPHET_PAIRS_TSV}.part" "$COMPHET_PAIRS_TSV"
mv "${SUMMARY_TSV}.part" "$SUMMARY_TSV"
mv "$PRIORITIZED_PART" "$PRIORITIZED_VCF"
_cleanup_prev_dirs

PHASE_TRANS=$(awk -F'\t' 'NR > 1 && $10 == "trans"' "$COMPHET_PAIRS_TSV" | wc -l | tr -d ' ')
PHASE_CIS=$(awk -F'\t' 'NR > 1 && $10 == "cis"' "$COMPHET_PAIRS_TSV" | wc -l | tr -d ' ')
PHASE_UNKNOWN=$(awk -F'\t' 'NR > 1 && $10 == "unknown"' "$COMPHET_PAIRS_TSV" | wc -l | tr -d ' ')

# Clean up intermediate files
rm -f "${OUTDIR}/${SAMPLE}_variants_raw.tsv" "${OUTDIR}/${SAMPLE}_ranked.vcf.gz" "${OUTDIR}/${SAMPLE}_ranked.vcf.gz.tbi"

# ── Summary ───────────────────────────────────────────────────────────
echo ""
echo "============================================"
echo "  Step 31 complete: ${SAMPLE}"
echo ""
echo "  Filter results:"
echo "    rare_high (HIGH, rare):            ${RARE_HIGH_COUNT}"
echo "    rare_moderate_deleterious:          ${MODERATE_DEL_COUNT}"
if [ -n "$FREQ_NAME" ]; then
echo "    freq_unknown (HIGH/MODERATE, not rare): ${FREQ_UNKNOWN_COUNT}"
fi
if [ "$HAS_HITS" -eq 1 ] || [ "$HAS_CUSTOM" -eq 1 ] || [ "$HAS_CLINVAR" -eq 1 ]; then
echo "    clinvar_pathogenic:                 ${CLINVAR_COUNT}"
fi
echo "    ────────────────────────────────────"
echo "    Total prioritized (deduplicated):   ${PRIORITIZED_COUNT}"
echo ""
echo "  Compound heterozygote candidates:     ${COMPHET_PAIRS} pairs (${COMPHET_GENES} genes)"
echo "    phase from the reads: ${PHASE_TRANS} trans, ${PHASE_CIS} cis, ${PHASE_UNKNOWN} unknown"
echo ""

# Highlight constrained genes if constraint data was used
if [ -f "$CONSTRAINT_TSV" ] && [ -f "$SUMMARY_TSV" ]; then
  CONSTRAINED_COUNT=$(tail -n +2 "$SUMMARY_TSV" 2>/dev/null | awk -F'\t' '$NF=="YES"' | wc -l | tr -d ' ')
  if [ "$CONSTRAINED_COUNT" -gt 0 ]; then
    echo "  Variants in constrained genes:        ${CONSTRAINED_COUNT}"
    echo "  (LOEUF < 0.6 or pLI >= 0.9, gnomAD v4.1 — loss-of-function intolerant)"
    echo ""
    echo "  Top constrained gene hits:"
    tail -n +2 "$SUMMARY_TSV" | awk -F'\t' '$NF=="YES" {print "    "$6" ("$5") "$7}' | sort -u | head -10
    echo ""
  fi
fi

echo "  Output files:"
echo "    ${OUTDIR}/${SAMPLE}_prioritized.vcf.gz         (all prioritized variants)"
echo "    ${OUTDIR}/${SAMPLE}_compound_hets.vcf.gz       (compound het VCF)"
echo "    ${OUTDIR}/${SAMPLE}_compound_hets.tsv           (compound het candidates, PHASE column)"
echo "    ${OUTDIR}/${SAMPLE}_compound_het_pairs.tsv      (each pair: cis, trans or unknown, with the reads)"
echo "    ${OUTDIR}/${SAMPLE}_same_codon.tsv              (SNVs that share a codon, read together)"
echo "    ${OUTDIR}/${SAMPLE}_slivar_summary.tsv          (summary + gene constraint)"
echo "    ${OUTDIR}/${SAMPLE}_rare_high.vcf.gz            (HIGH impact tier)"
echo "    ${OUTDIR}/${SAMPLE}_rare_moderate_del.vcf.gz    (MODERATE + deleterious)"
if [ -n "$FREQ_UNKNOWN_FILE" ]; then
echo "    ${OUTDIR}/${SAMPLE}_freq_unknown.vcf.gz         (HIGH/MODERATE, frequency unknown)"
fi
if [ -n "$CLINVAR_FILE" ]; then
echo "    ${OUTDIR}/${SAMPLE}_clinvar_path.vcf.gz         (ClinVar P/LP)"
fi
echo "============================================"
echo ""
echo "NOTE: A compound-het pair is two-hit (both copies of the gene) only when"
echo "  it is in trans. cis means one copy carries both variants. unknown means"
echo "  fewer than 2 reads or read pairs cover both positions, the reads disagree,"
echo "  or there is no BAM (PHASE_NOTE gives the reason): a parent's genome"
echo "  (step 38) or long reads can phase it."
echo ""
echo "Next: Review ${SAMPLE}_slivar_summary.tsv or load prioritized VCF in IGV/gene.iobio"
