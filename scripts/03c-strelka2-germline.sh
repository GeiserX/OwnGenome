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
# Exome: with MODEL_TYPE=WES (run-all.sh passes it with --model_type WES),
# Strelka2 runs in its exome mode (--exome, which turns off the depth filter
# made for an even whole-genome depth) on the regions of CAPTURE_BED
# (--callRegions, a sorted, bgzipped and indexed copy in the output
# directory). Without CAPTURE_BED it stops. Any other MODEL_TYPE calls the
# whole genome.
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
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare BAM KIT_BED OUT REF WORKFLOW
validate_sample "$SAMPLE"
SEX=$(sample_sex "${2:-}")
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/vcf_strelka2"
EXOME=false
if [ "${MODEL_TYPE:-}" = WES ]; then
  EXOME=true
  [ -n "${CAPTURE_BED:-}" ] || { echo "ERROR: MODEL_TYPE=WES needs CAPTURE_BED, the capture kit's target regions (docs/wes-guide.md): Strelka2's exome mode calls those regions." >&2; exit 1; }
fi

echo "=== Strelka2 Germline Calling: ${SAMPLE} ==="
echo "Input BAM: $(cache_path BAM)"
echo "Reference: ${REF_FASTA}"
echo "Output: ${OUTPUT_DIR}"
echo "Threads: ${THREADS}"
ploidy_line "$SEX"
if $EXOME; then echo "Exome mode: --exome, calling the regions of ${CAPTURE_BED}"; fi

cache_at OUT "${OUTPUT_DIR}/results/variants/variants.vcf.gz"
# The launcher the configure script writes, in the run folder.
cache_at WORKFLOW "${OUTPUT_DIR}/runWorkflow.py"
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}.run"

# People delete the BAM to save disk space: a finished result then stays.
KEPT_WHY=""
if $EXOME && [ -f "$RUN_FILE" ] && [[ "$(head -n 1 "$RUN_FILE")" != *"exome capture="* ]]; then
  KEPT_WHY="This result was made with a method that this release has replaced: the exome was called like a whole genome. Strelka2 then filters out good calls where the depth is high, and it also calls outside the capture regions."
fi
if BAM=$(cache_path BAM) keep_without_bam 03c-strelka2-germline.sh "$SEX" "$RUN_FILE" "$(cache_path OUT)" "$(cache_path OUT).tbi"; then exit 0; fi

# A finished VCF is reused only when it was called the way this run would call
# it, by content (scripts/lib/cache.sh): the same BAM, reference (with .fai),
# images, sex (male, or not) and, for an exome, capture regions. An interrupted
# run is resumed only when its workspace was configured from the same, at the same
# paths in the container. Else the old run is removed and the BAM is called again. A female sample and one of no
# sex are called the same way, so they share a result.
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=alignment
# The regions a male sample's chrX and chrY are cut at.
if [ "$SEX" = male ]; then cache_at MALE_PAR "$PAR_BED"; else cache_at MALE_PAR ""; fi
if $EXOME; then cache_at KIT_BED "$CAPTURE_BED"; else cache_at KIT_BED ""; fi
RUN_DESC="$([ "$SEX" != male ] || echo 'sex=male ')$(! $EXOME || echo "exome capture=${CAPTURE_BED} ")bam=$(cache_path BAM) reference=${REF_FASTA} image=${STRELKA_IMAGE}"
# run_key: the record (scripts/lib/kept-result.sh), with the capture BED's
# input_stamp last for an exome.
run_key() {
  printf '%s\n' "$RUN_DESC"
  input_stamp "$BAM" && input_stamp "$REF_FASTA" "${REF_FASTA}.fai" || return 1
  ! $EXOME || input_stamp "$CAPTURE_BED"
}
# strelka_run RUN: start RUN (call or configure) and check its inputs.
strelka_run() {
  cache_step 03c "$1"
  cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
    res/reference "$REF_FASTA" 'res/reference#.fai' "${REF_FASTA}.fai"
  [ "$SEX" != male ] || cache_need res/par "$PAR_BED"
  ! $EXOME || cache_need res/capture "$CAPTURE_BED"
  cache_image "$STRELKA_IMAGE"
  cache_image "$BCFTOOLS_IMAGE"
  if [ "$SEX" = male ]; then
    cache_image "$SAMTOOLS_IMAGE"
    cache_param ploidy male
  fi
}
if cache_old BAM OUT old_caller all; then
  record_kept 03c-strelka2-germline.sh OUT "$SEX"
  exit 0
fi
# cache_step makes its staging folder in the run folder, so look before it.
OLD_RUN=false
[ ! -d "$OUTPUT_DIR" ] || OLD_RUN=true
strelka_run call
if cache_current old_caller all; then
  echo "Strelka2 already done for ${SAMPLE}: ${OUT}"
  echo "To run it again, delete ${OUTPUT_DIR}/ first."
  record_kept 03c-strelka2-germline.sh OUT "$SEX"
  exit 0
fi
# A BED on another build would run to the end and call other regions than the kit read (as steps 03 and 16b check).
if $EXOME; then og_setup capture-bed "$KIT_BED" "${PGP_ROOT}/assets/callability_exons.tsv" || exit 1; fi

# Step 1: Configure Strelka2 germline workflow (skipped when an interrupted
# run of these inputs can be resumed). The workflow keeps a list of its finished
# tasks, so a finished one writes nothing again: FINISHED says that it ended.
FINISHED="${OUTPUT_DIR}/workflow.finished"
# The workflow opens its files at the paths it was configured with, and the
# receipt of the workspace knows only their content. READS_FILE holds those paths,
# so with the same BAM in another ALIGN_DIR the workflow is configured again.
READS_FILE="${OUTPUT_DIR}/workflow.reads"
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=   # Strelka2 runs from here, so the BAM is read whole
strelka_run configure
READS="bam=$(cpath "$BAM") reference=${REF_FASTA_C}"
if [ ! -e "$FINISHED" ] && [ "$(cat "$READS_FILE" 2> /dev/null)" = "$READS" ] && cache_hit; then
  record_start
  echo "[1/2] Found an unfinished Strelka2 run in ${OUTPUT_DIR}/; resuming it."
else
  cache_drop
  if $OLD_RUN; then
    # --root: a directory left by an earlier version of this script belongs to root.
    echo "Removing ${OUTPUT_DIR}/: it holds no unfinished run of ${RUN_DESC} on these files..."
    run_in --root "$STRELKA_IMAGE" \
      rm -rf "/genome/${SAMPLE}/vcf_strelka2"
  fi
  mkdir -p "$OUTPUT_DIR"
  strelka_run configure
  record_start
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
  EXOME_ARGS=()
  if $EXOME; then
    # Strelka2 reads call regions only as a bgzipped, tabix-indexed BED: a
    # copy of the capture BED (plain or gzipped) with its header lines left
    # out, kept to the reference's contigs and sorted, compressed and indexed
    # with the bgzip and tabix Strelka2 ships.
    CAPTURE="${OUTPUT_DIR}/capture.bed"
    { case "$KIT_BED" in *.gz) gzip -dc "$KIT_BED" ;; *) cat "$KIT_BED" ;; esac; } \
      | awk -v OFS='\t' 'FNR == NR { split($0, f, "\t"); ref[f[1]] = 1; next }
          { sub(/\r$/, "") } NF >= 3 && ($1 in ref) { print $1, $2, $3 }' "${REF}.fai" - \
      | LC_ALL=C sort -k1,1 -k2,2n > "$CAPTURE"
    if [ ! -s "$CAPTURE" ]; then
      echo "ERROR: ${CAPTURE_BED} has no region on a contig of the reference (${REF}.fai)." >&2
      exit 1
    fi
    # shellcheck disable=SC2016  # expands inside the container
    run_in --cpus 1 --memory 1g "$STRELKA_IMAGE" bash -c '
      set -euo pipefail
      libexec="$(dirname "$(readlink -f "$(command -v configureStrelkaGermlineWorkflow.py)")")/../libexec"
      "${libexec}/bgzip" -f "$1"
      "${libexec}/tabix" -f -p bed "$1.gz"
    ' _ "/genome/${SAMPLE}/vcf_strelka2/capture.bed"
    if [ ! -s "${CAPTURE}.gz" ] || [ ! -s "${CAPTURE}.gz.tbi" ]; then
      echo "ERROR: could not bgzip and index ${CAPTURE}." >&2
      exit 1
    fi
    EXOME_ARGS=(--exome --callRegions "/genome/${SAMPLE}/vcf_strelka2/capture.bed.gz")
    echo "Capture regions: ${CAPTURE}.gz ($(gzip -dc "${CAPTURE}.gz" | wc -l | tr -d ' ') regions)"
  fi
  echo "[1/2] Configuring Strelka2 germline workflow..."
  run_in --cpus "$THREADS" --memory 16g \
    "$STRELKA_IMAGE" \
    configureStrelkaGermlineWorkflow.py \
      --bam "$(cpath "$BAM")" \
      --referenceFasta "${REF_FASTA_C}" \
      ${PLOIDY_ARGS[@]+"${PLOIDY_ARGS[@]}"} \
      ${EXOME_ARGS[@]+"${EXOME_ARGS[@]}"} \
      --runDir "/genome/${SAMPLE}/vcf_strelka2"
  printf '%s\n' "$READS" > "$READS_FILE"
  cache_take WORKFLOW
  cache_seal
fi

# Step 2: Run the workflow. It writes its results in the run folder, and
# cache_take moves them into staging for cache_seal.
strelka_run call
cache_continue "$WORKFLOW"
echo "[2/2] Running Strelka2 (this takes 1-2 hours for 30X WGS)..."
run_in --cpus "$THREADS" --memory 16g \
  "$STRELKA_IMAGE" \
  "/genome/${SAMPLE}/vcf_strelka2/runWorkflow.py" \
    -m local \
    -j "$THREADS"

: > "$FINISHED"
cache_take OUT .tbi
if [ ! -f "$OUT" ] || [ ! -f "${OUT}.tbi" ]; then
  echo "ERROR: Strelka2 finished without ${OUTPUT_DIR}/results/variants/variants.vcf.gz(.tbi)." >&2
  echo "  Run this step again: it starts from the beginning." >&2
  exit 1
fi
cache_seal
record_done

VARIANT_COUNT=$(run_in \
  "$BCFTOOLS_IMAGE" \
  bcftools stats "/genome/${SAMPLE}/vcf_strelka2/results/variants/variants.vcf.gz" \
  | grep '^SN' | grep 'number of records' | awk '{print $NF}')
VARIANT_COUNT=${VARIANT_COUNT:-unknown}

echo "=== Strelka2 complete ==="
echo "VCF records (PASS and filtered): ${VARIANT_COUNT}"
echo "Results: ${OUTPUT_DIR}/results/variants/variants.vcf.gz"
echo ""
echo "View PASS variants only:"
echo "  bcftools view -f PASS ${OUTPUT_DIR}/results/variants/variants.vcf.gz"
echo ""
echo "Count variant types:"
echo "  bcftools stats ${OUTPUT_DIR}/results/variants/variants.vcf.gz | grep 'number of records'"
