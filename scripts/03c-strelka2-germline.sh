#!/usr/bin/env bash
# Strelka2 — Alternative germline small variant caller (SNVs + indels)
# Alternative to step 03 (DeepVariant). Outputs to vcf_strelka2/ to avoid conflicts.
# Strelka2 is a SMALL VARIANT caller (SNVs + indels up to ~49 bp), NOT a structural
# variant caller. It complements Manta, which handles SVs (>50 bp).
# Input: sorted BAM + GRCh38 reference
# Output: germline variants VCF in $GENOME_DIR/<sample>/vcf_strelka2/
# Runtime: ~1-2 hours per 30X genome
# Usage: ./scripts/03c-strelka2-germline.sh <sample_name> [male|female]
# Sex: with `male`, chrX and chrY are called with ploidy 1 outside the
# pseudoautosomal regions (assets/par_grch38.bed), as step 03 does, so a male
# sample gets no impossible heterozygous call there. Strelka2 takes the
# ploidy as a VCF (--ploidy): <sample>.ploidy.vcf.gz in the output directory,
# one CN=1 record per haploid stretch of chrX and chrY, its column named
# after the BAM's read group sample (@RG SM). `female` calls every contig
# diploid. With no sex, the sex run-all.sh recorded for the sample in
# logs/run_status.tsv counts; with none there either, every contig is called
# diploid and a note says so.
#
# NOTE: Strelka2's scoring model is optimized for BWA-MEM alignments.
# When used with minimap2-aligned BAMs, SNP precision may be reduced due to:
#   - Missing XS (suboptimal alignment score) tags that BWA-MEM produces
#   - Different AS (alignment score) scaling between minimap2 and BWA-MEM
# For best results, use BWA-MEM2 alignments (scripts/02a-alignment-bwamem2.sh).
#
# Reference: Kim et al. Strelka2: fast and accurate calling of germline and
# somatic variants. Nature Methods (2018). https://doi.org/10.1038/s41592-018-0051-x
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [male|female]}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# cache_step assigns these names after taking the token.
declare BAM REF VARIANTS WORKFLOW
validate_sample "$SAMPLE"
SEX=$(sample_sex "${2:-}")
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
OUTPUT_DIR="${SAMPLE_DIR}/vcf_strelka2"
# The files assets/cache_inputs.tsv names; each variable is set by
# cache_step from what its token saw (scripts/lib/cache.sh).
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"

echo "=== Strelka2 Germline Calling: ${SAMPLE} ==="
echo "Input BAM: $(cache_path BAM)"
echo "Reference: ${REF_FASTA}"
echo "Output: ${OUTPUT_DIR}"
echo "Threads: ${THREADS}"
ploidy_line "$SEX"


# A run is reused only when it was configured on this BAM, by content
# (scripts/lib/cache.sh): the same BAM, reference and images, and for a male
# sample the PAR cut. The configure script's runWorkflow.py and the final VCF
# each carry a receipt. With them a finished run is not repeated (the
# configure script refuses a runDir that already holds a workflow, so a second
# run used to fail) and an interrupted one is resumed. With another BAM
# (realigned or replaced, even under the same name, size and time), the old
# run is removed and the BAM is called again; so is a run of the other
# ploidy. A female sample and one of no sex are called the same way, so they
# share a result.
cache_at VARIANTS "${OUTPUT_DIR}/results/variants/variants.vcf.gz"
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1
# The PAR cut a male sample is called with, and the configured workspace
# (assets/cache_inputs.tsv).
if [ "$SEX" = male ]; then cache_at MALE_PAR "$PAR_BED"; else cache_at MALE_PAR ""; fi
cache_at WORKFLOW "${OUTPUT_DIR}/runWorkflow.py"
# strelka_run RUN: start RUN (call, configure), take its token and check the
# inputs as it saw them.
strelka_run() {
  cache_step 03c "$1"
  cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
    res/reference "$REF_FASTA" 'res/reference#.fai' "${REF_FASTA}.fai"
  [ "$SEX" != male ] || cache_need res/par "$PAR_BED"
  cache_image "$STRELKA_IMAGE"
  cache_image "$BCFTOOLS_IMAGE"
  if [ "$SEX" = male ]; then
    cache_image "$SAMTOOLS_IMAGE"
    cache_param ploidy male
  fi
}
# old_run_matches: the check from before receipts, which adopts a finished or
# configured run it would have reused once (docs/design/cache-keys.md).
# RUN_FILE, written right after the configure script, held sex=male for a male
# sample, the BAM's path, the reference and the image, then the BAM's
# input_stamp.
old_run_matches() {
  local run_file="${OUTPUT_DIR}/${SAMPLE}.run"
  [ -f "$run_file" ] && [ "$(cat "$run_file")" = "$([ "$SEX" != male ] || echo 'sex=male ')bam=${BAM} reference=${REF_FASTA} image=${STRELKA_IMAGE}
$(input_stamp "$BAM")" ]
}
old_run_finished() { old_run_matches && [ -f "$VARIANTS" ] && [ -f "${VARIANTS}.tbi" ]; }
# A run with its VCF is finished: resuming it would keep that VCF whatever the
# inputs are now.
old_run_configured() { old_run_matches && [ -f "$WORKFLOW" ] && [ ! -f "$(cache_path VARIANTS)" ]; }
# Staging the first output can create the workspace and its parents.
# Remember whether a previous run left a directory, even an empty one.
had_workspace=no
if [ -d "$OUTPUT_DIR" ]; then had_workspace=yes; fi
strelka_run call
if cache_current old_run_finished; then
  # The receipts carry the run from here, so the record from before them
  # cannot vouch for the workspace once an input changes.
  rm -f "${OUTPUT_DIR}/${SAMPLE}.run"
  echo "Strelka2 already done: ${VARIANTS}"
  cache_kept
  echo "To run it again, delete ${OUTPUT_DIR}/ first."
  exit 0
fi

# Step 1: Configure Strelka2 germline workflow (skipped when an interrupted
# run of this BAM can be resumed)
strelka_run configure
if cache_current old_run_configured; then
  echo "[1/2] Found an unfinished Strelka2 run in ${OUTPUT_DIR}/; resuming it."
  cache_kept
else
  if [ "$had_workspace" = yes ]; then
    # --root: a directory left by an earlier version of this script belongs to root.
    echo "Removing ${OUTPUT_DIR}/: it holds no run configured on this BAM with these settings..."
    run_in --root "$STRELKA_IMAGE" \
      rm -rf "/genome/${SAMPLE}/vcf_strelka2"
  fi
  mkdir -p "$OUTPUT_DIR"
  PLOIDY_ARGS=()
  if [ "$SEX" = male ]; then
    # The haploid stretches: chrX and chrY of the reference, cut at the PARs.
    awk -F'\t' -v OFS='\t' '$1 == "chrX" || $1 == "chrY" { print $1, 0, $2 }' "${REF}.fai" > "${OUTPUT_DIR}/xy.bed"
    # A failed cut stops the step: an empty list must mean "no haploid
    # stretch", never "the cut failed", or a male would be called diploid.
    SPLIT=$(ploidy_units male "${OUTPUT_DIR}/xy.bed") || { echo "ERROR: could not cut chrX and chrY at ${PAR_BED}." >&2; exit 1; }
    HAP=$(printf '%s\n' "$SPLIT" | grep '\.hap\.bed$' || true)
    if [ -z "$HAP" ]; then
      echo "NOTE: the reference has no chrX or chrY outside the PARs; every contig is called diploid."
    else
      # Strelka2 matches the ploidy VCF's sample column to the BAM's read
      # group sample, so the column takes that name.
      SM=$(run_in --cpus 1 --memory 1g "$SAMTOOLS_IMAGE" \
        samtools view -H "$(cpath "$BAM")" \
        | awk -F'\t' '$1 == "@RG" { for (i = 2; i <= NF; i++) if ($i ~ /^SM:/) print substr($i, 4) }' | sort -u)
      if [ -z "$SM" ] || [ "$(printf '%s\n' "$SM" | wc -l | tr -d ' ')" -ne 1 ]; then
        echo "ERROR: the BAM's read groups name $(printf '%s\n' "$SM" | grep -c . || true) samples (@RG SM), not one: Strelka2's ploidy VCF needs that one name." >&2
        exit 1
      fi
      PLOIDY="${OUTPUT_DIR}/${SAMPLE}.ploidy.vcf"
      # A record spans POS+1 to END (Strelka2's rule), so a BED row s-e is
      # POS s; a row from base 1 starts at POS 1 instead, leaving base 1
      # diploid (it is in the N run at the start of GRCh38's chrX and chrY).
      awk -F'\t' -v OFS='\t' -v sm="$SM" '
        FNR == NR { if ($1 == "chrX" || $1 == "chrY") len[$1] = $2; next }
        FNR == 1 {
          print "##fileformat=VCFv4.2"
          if ("chrX" in len) print "##contig=<ID=chrX,length=" len["chrX"] ">"
          if ("chrY" in len) print "##contig=<ID=chrY,length=" len["chrY"] ">"
          print "##ALT=<ID=CNV,Description=\"Copy number variable region\">"
          print "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the region\">"
          print "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">"
          print "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sm }
        { print $1, ($2 > 0 ? $2 : 1), ".", "N", "<CNV>", ".", "PASS", "END=" $3, "CN", 1 }' \
        "${REF}.fai" "$HAP" > "$PLOIDY"
      run_in --cpus 1 --memory 1g "$BCFTOOLS_IMAGE" \
        bcftools sort -Oz -o "$(cpath "${PLOIDY}.gz")" "$(cpath "$PLOIDY")"
      run_in --cpus 1 --memory 1g "$BCFTOOLS_IMAGE" \
        bcftools index -f -t "$(cpath "${PLOIDY}.gz")"
      PLOIDY_ARGS=(--ploidy "$(cpath "${PLOIDY}.gz")")
      echo "Ploidy VCF: ${PLOIDY}.gz ($(grep -vc '^#' "$PLOIDY") haploid stretches, sample ${SM})"
    fi
    rm -f "${OUTPUT_DIR}/xy.bed" "${OUTPUT_DIR}/xy.hap.bed"
  fi
  echo "[1/2] Configuring Strelka2 germline workflow..."
  run_in --cpus "$THREADS" --memory 16g \
    "$STRELKA_IMAGE" \
    configureStrelkaGermlineWorkflow.py \
      --bam "$(cpath "$BAM")" \
      --referenceFasta "${REF_FASTA_C}" \
      ${PLOIDY_ARGS[@]+"${PLOIDY_ARGS[@]}"} \
      --runDir "/genome/${SAMPLE}/vcf_strelka2"
  # The workflow lives in its run folder (its paths are fixed there), so the
  # configure script writes runWorkflow.py in place; the folder was just made
  # empty, so the one there is this run's.
  cache_take WORKFLOW
  cache_seal
fi
# The receipts carry the run from here: a record from before them must not
# adopt the results of an interrupted run.
rm -f "${OUTPUT_DIR}/${SAMPLE}.run"

# Step 2: Run the workflow, as the run of the results from here. Its token
# reads the configured workspace with the inputs: the step stops unless the
# workspace was configured from these inputs (the BAM, the reference and the
# ploidy cut), and og cache seals the results legacy when the workspace's
# receipt is (docs/design/cache-keys.md, "Operating assumptions", rule 2).
# The workflow writes its results in its run folder: an earlier VCF there is
# removed first, so the one cache_take moves into staging is this run's.
strelka_run call
cache_continue "$WORKFLOW"
cache_clear VARIANTS .tbi
echo "[2/2] Running Strelka2 (this takes 1-2 hours for 30X WGS)..."
run_in --cpus "$THREADS" --memory 16g \
  "$STRELKA_IMAGE" \
  "/genome/${SAMPLE}/vcf_strelka2/runWorkflow.py" \
    -m local \
    -j "$THREADS"

cache_take VARIANTS .tbi
if [ ! -f "$VARIANTS" ] || [ ! -f "${VARIANTS}.tbi" ]; then
  echo "ERROR: Strelka2 finished without ${OUTPUT_DIR}/results/variants/variants.vcf.gz(.tbi)." >&2
  echo "  Delete ${OUTPUT_DIR}/ and run this step again." >&2
  cache_clear VARIANTS .tbi
  exit 1
fi
cache_seal

VARIANT_COUNT=$(run_in \
  "$BCFTOOLS_IMAGE" \
  bcftools stats "/genome/${SAMPLE}/vcf_strelka2/results/variants/variants.vcf.gz" \
  | grep '^SN' | grep 'number of records' | awk '{print $NF}')
VARIANT_COUNT=${VARIANT_COUNT:-unknown}

echo "=== Strelka2 complete ==="
echo "Total variants called: ${VARIANT_COUNT}"
echo "Results: ${OUTPUT_DIR}/results/variants/variants.vcf.gz"
echo ""
echo "View PASS variants only:"
echo "  bcftools view -f PASS ${OUTPUT_DIR}/results/variants/variants.vcf.gz"
echo ""
echo "Count variant types:"
echo "  bcftools stats ${OUTPUT_DIR}/results/variants/variants.vcf.gz | grep 'number of records'"
