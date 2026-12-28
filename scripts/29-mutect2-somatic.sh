#!/usr/bin/env bash
# [EXPERIMENTAL] Somatic variant calling — Mutect2 tumor-only mode
# Finds mutations acquired during life (not inherited), such as clonal hematopoiesis
# Input: Sorted BAM + GRCh38 reference
# Output: Filtered somatic VCF in $GENOME_DIR/<sample>/somatic/
# Runtime: minutes on the default CHIP genes, ~2-6 hours with INTERVALS=genome
#
# By default Mutect2 calls only the clonal hematopoiesis (CHIP) driver genes in
# assets/chip_genes_grch38.bed: gene bodies from GENCODE 50's basic annotation,
# 100 bp either side. INTERVALS=genome calls the whole genome, and any other
# INTERVALS value (a region such as chr22, or a BED under /genome) is passed
# to Mutect2 as it is. The read orientation model (LearnReadOrientationModel)
# always runs; the contamination estimate (GetPileupSummaries,
# CalculateContamination) uses common sites across the BAM when the
# common-sites VCF is in somatic/.
# INTERVALS=genome is scattered: Mutect2 runs once per unit (chr1-22, X, Y
# and M one each, the other contigs together), SCATTER_JOBS at a time
# (default THREADS/2, fewer when their 8 GB each do not fit in the container
# engine's memory; 2 CPUs and 8 GB each), and MergeVcfs and
# MergeMutectStats join the calls and their statistics; the orientation model
# learns from every unit's counts. SCATTER=false calls the genome in one process.
#
# WARNING: Tumor-only mode (no matched normal) has a HIGH false positive rate.
# Many germline variants will be called as somatic. Use gnomAD and PoN resources
# to reduce false positives, and treat results as exploratory only.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
THREADS=${THREADS:-4}   # common.sh defaults to 8
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare BAM COMMON_VCF FINAL_OUTPUT GNOMAD_VCF INTERVALS_BED PON_VCF REF
validate_sample "$SAMPLE"
INTERVALS=${INTERVALS:-chip}

SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/somatic"


# Optional resources (improve filtering if present)
cache_at GNOMAD_VCF "${GENOME_DIR}/somatic/af-only-gnomad.hg38.vcf.gz"
cache_at PON_VCF "${GENOME_DIR}/somatic/1000g_pon.hg38.vcf.gz"
cache_at COMMON_VCF "${GENOME_DIR}/somatic/small_exac_common_3.hg38.vcf.gz"

echo "=== [EXPERIMENTAL] Somatic Variant Calling (Mutect2 Tumor-Only): ${SAMPLE} ==="
echo "Input BAM: $(cache_path BAM)"
echo "Reference: ${REF_FASTA}"
echo "Threads: ${THREADS}"
case "$INTERVALS" in
  chip) echo "Intervals: CHIP driver genes (assets/chip_genes_grch38.bed; INTERVALS=genome for the whole genome)" ;;
  genome) echo "Intervals: whole genome" ;;
  *) echo "Intervals: ${INTERVALS}" ;;
esac
echo "Output: ${OUTPUT_DIR}/"
echo ""

cache_at FINAL_OUTPUT "${OUTPUT_DIR}/${SAMPLE}_somatic_filtered.vcf.gz"
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}_somatic_filtered.run"

# People delete the BAM to save disk space: a finished result then stays.
if BAM=$(cache_path BAM) keep_without_bam 29-mutect2-somatic.sh "" "$RUN_FILE" "$(cache_path FINAL_OUTPUT)"; then exit 0; fi

# A finished result is reused only when it was called the way this run would
# call it, by content (scripts/lib/cache.sh): the same BAM, reference, images,
# INTERVALS with its BED, and optional resources, each there or not. A CHIP
# result never stands in for a whole-genome request, a result filtered without
# the contamination estimate is made again once the common-sites VCF is
# installed, and a new panel or gnomAD file is used even at the same path, size
# and time.
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=alignment
# The BED that INTERVALS names: our own, or one the container finds in GENOME_DIR.
case "$INTERVALS" in
  chip) cache_at INTERVALS_BED "${PGP_ROOT}/assets/chip_genes_grch38.bed" ;;
  /genome/*) cache_at INTERVALS_BED "${GENOME_DIR}/${INTERVALS#/genome/}" ;;
  *) cache_at INTERVALS_BED "" ;;
esac
# describe GNOMAD PON COMMON: RUN_DESC and RUN_SCOPE for these resources, each
# yes or no. The scope makes older restricted calls again whose contamination
# was estimated only where their intervals and the common sites overlap.
describe() {
  RUN_DESC="INTERVALS=${INTERVALS} germline_resource=$1 panel_of_normals=$2 common_sites=$3"
  RUN_SCOPE=""
  if [ "$3" = yes ] && [ "$INTERVALS" != genome ]; then RUN_SCOPE=" pileup_scope=common-sites"; fi
}
# run_key: what the record of the run holds (scripts/lib/kept-result.sh): the
# settings, which optional resources were there, the paths and the image, then
# the BAM's input_stamp.
run_key() {
  printf '%s\n' "${RUN_DESC}${RUN_SCOPE}" "bam=$(cache_path BAM) reference=${REF_FASTA} image=${GATK_IMAGE}"
  input_stamp "$BAM"
}
# old_run: the check from before receipts (cache_old, cache_current). The record
# does not say which CHIP genes it was called on, so they must be those of 1.0.
old_run() {
  local key
  have_output "$FINAL_OUTPUT" && [ -f "$RUN_FILE" ] && [ -f "${BAM}.bai" ] && [ -f "${REF_FASTA}.fai" ] || return 1
  key=$(run_key) && [ "$(cat "$RUN_FILE")" = "$key" ] || return 1
  [ "$INTERVALS" = chip ] || return 0
  released_asset chip_genes_grch38.bed "$INTERVALS_BED" || { echo "Not kept: nothing says which CHIP genes ${FINAL_OUTPUT} was called on."; return 1; }
}
# has_vcf FILE: "yes" when FILE and its .tbi are present, else "no".
has_vcf() { if [ -f "$1" ] && [ -f "${1}.tbi" ]; then echo yes; else echo no; fi; }
describe "$(has_vcf "$(cache_path GNOMAD_VCF)")" "$(has_vcf "$(cache_path PON_VCF)")" "$(has_vcf "$(cache_path COMMON_VCF)")"
if cache_old BAM FINAL_OUTPUT old_run; then
  record_kept 29-mutect2-somatic.sh FINAL_OUTPUT ""
  exit 0
fi
cache_step 29 call
cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
  res/reference "$(cache_path REF)" 'res/reference#.fai' "$(cache_path REF).fai"
case "$INTERVALS" in chip | /genome/*) cache_need res/intervals_bed "$(cache_path INTERVALS_BED)" ;; esac
cache_image "$GATK_IMAGE"
cache_image "$BCFTOOLS_IMAGE"
cache_param intervals "$INTERVALS"
# have ROLE: "yes" when the token saw the resource and its .tbi, else "no". The
# run uses what the token saw, never the disk after it.
have() { if cache_has "res/$1" && cache_has "res/$1#.tbi"; then echo yes; else echo no; fi; }
HAVE_GNOMAD=$(have germline_resource) HAVE_PON=$(have panel_of_normals) HAVE_COMMON=$(have common_sites)
describe "$HAVE_GNOMAD" "$HAVE_PON" "$HAVE_COMMON"
if cache_current old_run; then
  echo "Output already exists: ${FINAL_OUTPUT} (${RUN_DESC})"
  echo "Skipping. Delete the file to re-run."
  record_kept 29-mutect2-somatic.sh FINAL_OUTPUT ""
  exit 0
fi
if [ -e "$(cache_path FINAL_OUTPUT)" ]; then
  echo "Calling again: $(cache_path FINAL_OUTPUT) is unfinished or was not called with ${RUN_DESC} on these files."
fi
record_start

# GATK needs .dict file
if ! cache_has 'res/reference#~.dict'; then
  echo "ERROR: Sequence dictionary not found: ${REF_DICT}" >&2
  echo "Generate it with: docker run --rm -v \"${GENOME_DIR}:/genome\" ${GATK_IMAGE} gatk CreateSequenceDictionary -R ${REF_FASTA_C}" >&2
  exit 1
fi

mkdir -p "$OUTPUT_DIR"
S="/genome/${SAMPLE}/somatic/${SAMPLE}"

# The CHIP BED is copied into the sample's directory: containers see only GENOME_DIR.
INTERVAL_ARGS=()
case "$INTERVALS" in
  chip)
    cp "$INTERVALS_BED" "${OUTPUT_DIR}/chip_genes_grch38.bed"
    INTERVAL_ARGS=(--intervals "/genome/${SAMPLE}/somatic/chip_genes_grch38.bed") ;;
  genome) ;;
  *) INTERVAL_ARGS=(--intervals "$INTERVALS") ;;
esac

# Build Mutect2 command. --f1r2-tar-gz collects the read orientation counts
# that LearnReadOrientationModel turns into priors for FilterMutectCalls.
MUTECT2_CMD=(
  gatk Mutect2
  -R "$(cpath "$REF")"
  -I "$(cpath "$BAM")"
  -O "${S}_somatic_unfiltered.vcf.gz"
  --f1r2-tar-gz "${S}_f1r2.tar.gz"
  --native-pair-hmm-threads "$THREADS"
  --max-mnp-distance 0
)

# Add gnomAD germline resource if available (reduces germline false positives)
if [ "$HAVE_GNOMAD" = yes ]; then
  echo "Using gnomAD germline resource: ${GNOMAD_VCF}"
  MUTECT2_CMD+=(--germline-resource "$(cpath "$GNOMAD_VCF")")
else
  echo "WARNING: gnomAD AF-only VCF not found at $(cache_path GNOMAD_VCF)"
  echo "  Without gnomAD, many common germline variants will appear as somatic calls."
  echo "  See docs/29-mutect2-somatic.md for download instructions."
  echo ""
fi

# Add Panel of Normals if available (reduces recurrent technical artifacts)
if [ "$HAVE_PON" = yes ]; then
  echo "Using Panel of Normals: ${PON_VCF}"
  MUTECT2_CMD+=(-pon "$(cpath "$PON_VCF")")
else
  echo "INFO: Panel of Normals not found at $(cache_path PON_VCF) (optional, reduces artifacts)."
  echo ""
fi

MUTECT2_CMD+=(${INTERVAL_ARGS[@]+"${INTERVAL_ARGS[@]}"})

UNITS=()
if [ "$INTERVALS" = genome ]; then
  mapfile -t UNITS < <(scatter_beds "${OUTPUT_DIR}/scatter")
  [ "${#UNITS[@]}" -gt 0 ] || { echo "ERROR: no calling units for INTERVALS=genome" >&2; exit 1; }
fi
F1R2=(-I "${S}_f1r2.tar.gz")

echo "=== [1/4] Running Mutect2 in tumor-only mode ==="
echo "  The slowest step: minutes on the CHIP genes, ~2-6 hours with INTERVALS=genome."
echo ""
if [ "${#UNITS[@]}" -le 1 ]; then
  run_in --cpus "$THREADS" --memory 8g -e JAVA_TOOL_OPTIONS="$(jvm_opts 8g)" \
    "$GATK_IMAGE" \
    "${MUTECT2_CMD[@]}"
else
  SCATTER_JOBS=$(scatter_jobs 8)
  echo "  Scattered: ${#UNITS[@]} units, ${SCATTER_JOBS} at a time"
  # call_unit BED: the same command over one unit, into scatter/<unit>.*
  call_unit() {
    local bed=$1 u
    u=$(cpath "${1%.bed}")
    local -a cmd=()
    local i
    for ((i = 0; i < ${#MUTECT2_CMD[@]}; i++)); do
      case "${MUTECT2_CMD[$i]}" in
        -O) cmd+=(-O "${u}.vcf.gz"); i=$((i + 1)) ;;
        --f1r2-tar-gz) cmd+=(--f1r2-tar-gz "${u}_f1r2.tar.gz"); i=$((i + 1)) ;;
        --native-pair-hmm-threads) cmd+=(--native-pair-hmm-threads 2); i=$((i + 1)) ;;
        *) cmd+=("${MUTECT2_CMD[$i]}") ;;
      esac
    done
    run_in --cpus 2 --memory 8g -e JAVA_TOOL_OPTIONS="$(jvm_opts 8g)" "$GATK_IMAGE" "${cmd[@]}" -L "$(cpath "$bed")" > "${bed%.bed}.log" 2>&1 \
      || { echo "ERROR: Mutect2 failed on ${bed##*/}; its log:" >&2; tail -n 20 "${bed%.bed}.log" >&2; return 1; }
  }
  run_parallel "$SCATTER_JOBS" call_unit "${UNITS[@]}"
  MERGE=() STATS=() F1R2=()
  for b in "${UNITS[@]}"; do
    u=$(cpath "${b%.bed}")
    MERGE+=(-I "${u}.vcf.gz") STATS+=(--stats "${u}.vcf.gz.stats") F1R2+=(-I "${u}_f1r2.tar.gz")
  done
  echo "  Joining the units (MergeVcfs, MergeMutectStats)..."
  run_in --cpus 2 --memory 4g -e JAVA_TOOL_OPTIONS="$(jvm_opts 4g)" "$GATK_IMAGE" gatk MergeVcfs "${MERGE[@]}" -O "${S}_somatic_unfiltered.vcf.gz"
  run_in --cpus 2 --memory 4g -e JAVA_TOOL_OPTIONS="$(jvm_opts 4g)" "$GATK_IMAGE" gatk MergeMutectStats "${STATS[@]}" -O "${S}_somatic_unfiltered.vcf.gz.stats"
fi

echo ""
echo "=== [2/4] Read orientation model (LearnReadOrientationModel) ==="
run_in --cpus 2 --memory 4g -e JAVA_TOOL_OPTIONS="$(jvm_opts 4g)" \
  "$GATK_IMAGE" \
  gatk LearnReadOrientationModel \
    "${F1R2[@]}" \
    -O "${S}_read-orientation-model.tar.gz"

FILTER_CMD=(
  gatk FilterMutectCalls
  -R "$(cpath "$REF")"
  -V "${S}_somatic_unfiltered.vcf.gz"
  --ob-priors "${S}_read-orientation-model.tar.gz"
  -O "$(cpath "$FINAL_OUTPUT")"
)

echo ""
echo "=== [3/4] Contamination (GetPileupSummaries, CalculateContamination) ==="
if [ "$HAVE_COMMON" = yes ]; then
  # Estimate contamination from common sites across the BAM, even when
  # Mutect2 was confined to the CHIP genes or a single small interval.
  COMMON_VCF_C=$(cpath "$COMMON_VCF")
  run_in --cpus 2 --memory 4g -e JAVA_TOOL_OPTIONS="$(jvm_opts 4g)" \
    "$GATK_IMAGE" \
    gatk GetPileupSummaries \
      -I "$(cpath "$BAM")" \
      -V "$COMMON_VCF_C" -L "$COMMON_VCF_C" \
      -O "${S}_pileups.table"
  run_in --cpus 2 --memory 4g -e JAVA_TOOL_OPTIONS="$(jvm_opts 4g)" \
    "$GATK_IMAGE" \
    gatk CalculateContamination \
      -I "${S}_pileups.table" \
      --tumor-segmentation "${S}_segments.table" \
      -O "${S}_contamination.table"
  FILTER_CMD+=(--contamination-table "${S}_contamination.table" --tumor-segmentation "${S}_segments.table")
else
  echo "  Skipped: no common-sites VCF at $(cache_path COMMON_VCF) (see docs/29-mutect2-somatic.md)."
fi

echo ""
echo "=== [4/4] Filtering somatic calls (FilterMutectCalls) ==="
run_in --cpus 2 --memory 4g -e JAVA_TOOL_OPTIONS="$(jvm_opts 4g)" \
  "$GATK_IMAGE" \
  "${FILTER_CMD[@]}"
cache_seal
record_done
rm -rf "${OUTPUT_DIR}/scatter"

echo ""
echo "=== Somatic variant statistics ==="

# Count PASS variants
PASS_COUNT=$(run_in \
  "$BCFTOOLS_IMAGE" \
  bcftools view -f PASS "$(cpath "$FINAL_OUTPUT")" \
  2>/dev/null | grep -c "^[^#]" || true)

TOTAL_COUNT=$(run_in \
  "$BCFTOOLS_IMAGE" \
  bcftools view "$(cpath "$FINAL_OUTPUT")" \
  2>/dev/null | grep -c "^[^#]" || true)

echo "  Total calls: ${TOTAL_COUNT}"
echo "  PASS calls:  ${PASS_COUNT}"
echo ""

echo "=== [EXPERIMENTAL] Somatic variant calling complete ==="
echo ""
echo "Output files:"
echo "  Unfiltered: ${OUTPUT_DIR}/${SAMPLE}_somatic_unfiltered.vcf.gz"
echo "  Filtered:   ${OUTPUT_DIR}/${SAMPLE}_somatic_filtered.vcf.gz"
echo "  Stats:      ${OUTPUT_DIR}/${SAMPLE}_somatic_unfiltered.vcf.gz.stats"
echo ""
echo "IMPORTANT: Tumor-only mode produces many false positives."
echo "  - Most PASS variants in a healthy individual are germline, not somatic."
echo "  - Read each AF with its depth: at 30x a call under about 10% AF rests on one to three reads and"
echo "    is mostly noise, and most clonal hematopoiesis is smaller than that, so it goes unseen."
echo "  - Step 49 (CHIP) reads the CHIP genes with its own rules and states its limits (docs/49-chip.md)."
echo "  - Exception: at a known CHIP hotspot (JAK2 V617F, CALR exon 9, MPL W515, DNMT3A R882)"
echo "    a PASS call near 0.5 or higher can be a large acquired clone; loss of heterozygosity"
echo "    can push JAK2 V617F towards 1.0. Do not read such a call as germline from its AF or"
echo "    from DeepVariant (it reads the same sample). Testing a suitable specimen that is not"
echo "    blood or saliva can help resolve its origin; ask a doctor."
echo "  - Cross-reference with ClinVar and gnomAD before interpreting any variant."
echo ""
echo "View the PASS variants with their AF and depth:"
printf '%s\n' "  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AF]\t[%DP]\n' -i 'FILTER=\"PASS\"' \\"
echo "    ${OUTPUT_DIR}/${SAMPLE}_somatic_filtered.vcf.gz"
