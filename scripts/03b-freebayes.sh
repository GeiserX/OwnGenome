#!/usr/bin/env bash
# FreeBayes — Alternative variant caller (SNPs + indels)
# Alternative to step 03 (DeepVariant). Outputs to vcf_freebayes/ to avoid conflicts.
# Input: sorted BAM + GRCh38 reference (.fasta + .fai)
# Output: VCF.gz in $GENOME_DIR/<sample>/vcf_freebayes/
# Usage: ./scripts/03b-freebayes.sh <sample_name> [male|female]
# Sex: with `male`, chrX and chrY are called with ploidy 1 (--ploidy 1)
# outside the pseudoautosomal regions (assets/par_grch38.bed), as step 03
# does, so a male sample gets no impossible heterozygous call there: their
# units are cut at the PARs and the parts outside are called on their own.
# `female` calls every contig diploid. With no sex, the sex run-all.sh
# recorded for the sample in logs/run_status.tsv counts; with none there
# either, every contig is called diploid and a note says so.
# Runtime: ~9 hours single-threaded for 30X WGS in one process; scattered
#   (below) about that divided by SCATTER_JOBS
# Memory: peaks at ~13 GB for full genome; needs 32 GB allocation for safety margin
#
# Scatter: FreeBayes runs on one thread, so the genome is split into units
# (chr1-22, X, Y and M one each, the other contigs together; or each region of
# INTERVALS="chr20 chr22") and SCATTER_JOBS of them (default THREADS/2, fewer
# when their 8 GB each do not fit in the container engine's memory) run at
# once, 1 CPU and 8 GB each. Their records are joined into the raw VCF and
# sorted as before. SCATTER=false runs one process over everything (for a
# male sample, two in turn: the haploid parts of chrX and chrY, and the
# rest). A region
# off its contig, or two regions that overlap, stop the step before FreeBayes
# starts.
#
# Rerun: a finished VCF called with the same INTERVALS, SCATTER, sex (male,
# or not), BAM (the same file content), reference (the same FASTA and .fai
# content) and image is kept (run-all.sh runs this step
# on every invocation with EXTRA_CALLERS=freebayes); delete it to call again.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [male|female]}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare BAM OUT REF
validate_sample "$SAMPLE"
SEX=$(sample_sex "${2:-}")
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/vcf_freebayes"
INTERVALS=${INTERVALS:-""}

echo "=== FreeBayes: ${SAMPLE} ==="
echo "Input BAM: $(cache_path BAM)"
echo "Reference: ${REF_FASTA}"
echo "Output: ${OUTPUT_DIR}/${SAMPLE}.vcf.gz"
if [ -n "$INTERVALS" ]; then
  echo "Region: ${INTERVALS}"
fi
ploidy_line "$SEX"

cache_at OUT "${OUTPUT_DIR}/${SAMPLE}.vcf.gz"
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}.run"

# People delete the BAM to save disk space: a finished result then stays.
if BAM=$(cache_path BAM) keep_without_bam 03b-freebayes.sh "$SEX" "$RUN_FILE" "$(cache_path OUT)" "$(cache_path OUT).tbi"; then exit 0; fi
mkdir -p "$OUTPUT_DIR"

# A finished VCF is reused only when it was called the way this run would call
# it, by content (scripts/lib/cache.sh): the same BAM, reference (with .fai),
# images, INTERVALS, SCATTER and sex (male, or not). A subset VCF never stands in for a whole-genome request, and
# SCATTER=false after a scattered run calls again in one process. A female sample
# and one of no sex are called the same way, so they share a result.
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=alignment
# The regions a male sample's chrX and chrY are cut at.
if [ "$SEX" = male ]; then cache_at MALE_PAR "$PAR_BED"; else cache_at MALE_PAR ""; fi
RUN_DESC="INTERVALS=${INTERVALS} scatter=${SCATTER:-true}$([ "$SEX" != male ] || echo ' sex=male') bam=$(cache_path BAM) reference=${REF_FASTA} image=${FREEBAYES_IMAGE}"
if cache_old BAM OUT old_caller all; then
  record_kept 03b-freebayes.sh OUT "$SEX"
  exit 0
fi
cache_step 03b call
cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
  res/reference "$(cache_path REF)" 'res/reference#.fai' "$(cache_path REF).fai"
[ "$SEX" != male ] || cache_need res/par "$PAR_BED"
cache_image "$FREEBAYES_IMAGE"
cache_image "$BCFTOOLS_IMAGE"
cache_param intervals "${INTERVALS:-}"
cache_param scatter "${SCATTER:-true}"
[ "$SEX" != male ] || cache_param ploidy male
if cache_current old_caller all; then
  echo "Output already exists: ${OUT} (${RUN_DESC})"
  echo "Skipping. Delete the file to re-run."
  record_kept 03b-freebayes.sh OUT "$SEX"
  exit 0
fi
if [ -e "$(cache_path OUT)" ]; then
  echo "Calling again: $(cache_path OUT) is unfinished or was not called with ${RUN_DESC} on these files."
fi
record_start

# Step 1: Run FreeBayes over each unit (one thread each, unsorted VCF)
UNITS_DIR="${OUTPUT_DIR}/scatter"
mapfile -t UNITS < <(scatter_beds "$UNITS_DIR" "$INTERVALS")
[ "${#UNITS[@]}" -gt 0 ] || { echo "ERROR: no calling units (INTERVALS='${INTERVALS}')" >&2; exit 1; }
# One unit (SCATTER=false, or one region) runs as one process with 32 GB,
# also when a male sample's ploidy split makes it two: they run in turn.
ONE=false
[ "${#UNITS[@]}" -gt 1 ] || ONE=true
# The cut is kept only when it succeeds: one that fails part way must not
# leave the units before the failure to be called and cached as the result.
SPLIT=$(ploidy_units "$SEX" "${UNITS[@]}") || { echo "ERROR: could not cut the calling units at ${PAR_BED}." >&2; exit 1; }
[ -n "$SPLIT" ] || { echo "ERROR: no calling units after the ploidy split" >&2; exit 1; }
mapfile -t UNITS <<< "$SPLIT"
if [ "$ONE" = false ]; then
  SCATTER_JOBS=$(scatter_jobs 8)
else
  SCATTER_JOBS=1
fi
echo "Running FreeBayes: ${#UNITS[@]} unit(s), ${SCATTER_JOBS} at a time (this may take several hours for 30X WGS)..."

# call_unit BED: FreeBayes over one unit, into scatter/<unit>.vcf. Through a
# temporary name: a FreeBayes that fails leaves no partial VCF behind. A
# haploid unit (*.hap.bed, see ploidy_units) runs with --ploidy 1: every row
# of it is haploid, so the one ploidy holds for the whole run (a --cnv-map
# would say the same per region, but its rows must name the read group's
# sample).
call_unit() {
  local bed=$1 mem=8g
  local -a ploidy=()
  [ "$ONE" = false ] || mem=32g
  [[ "$bed" != *.hap.bed ]] || ploidy=(--ploidy 1)
  atomic_out "${bed%.bed}.vcf" run_in \
    --cpus 1 --memory "$mem" \
    "${FREEBAYES_IMAGE}" \
    freebayes -f "$(cpath "$REF")" --targets "$(cpath "$bed")" ${ploidy[@]+"${ploidy[@]}"} \
      "$(cpath "$BAM")"
}
run_parallel "$SCATTER_JOBS" call_unit "${UNITS[@]}"
# The raw VCF: the first unit's header, then every unit's records.
{
  grep '^#' "${UNITS[0]%.bed}.vcf"
  for u in "${UNITS[@]}"; do grep -v '^#' "${u%.bed}.vcf" || true; done
} > "${OUTPUT_DIR}/${SAMPLE}_raw.vcf.tmp"
mv -f "${OUTPUT_DIR}/${SAMPLE}_raw.vcf.tmp" "${OUTPUT_DIR}/${SAMPLE}_raw.vcf"
rm -rf "$UNITS_DIR"

# Step 2: Sort and compress in one bcftools call (no pipe whose first half can
# fail unseen), with its temporary files in the output directory, then index.
# OUT is in this run's staging folder until cache_seal publishes it, so a sort
# that dies half way leaves no truncated ${SAMPLE}.vcf.gz.
# The raw VCF is removed only after both succeeded.
echo "Sorting and compressing VCF..."
if ! run_in \
  --cpus 4 --memory 4g \
  "${BCFTOOLS_IMAGE}" \
  bcftools sort -Oz -o "$(cpath "$OUT")" \
    -T "/genome/${SAMPLE}/vcf_freebayes/sort-tmp" \
    "/genome/${SAMPLE}/vcf_freebayes/${SAMPLE}_raw.vcf"; then
  echo "ERROR: bcftools sort failed; the raw VCF is kept: ${OUTPUT_DIR}/${SAMPLE}_raw.vcf" >&2
  exit 1
fi

echo "Indexing VCF..."
run_in \
  --cpus 1 --memory 1g \
  "${BCFTOOLS_IMAGE}" \
  bcftools index -f -t "$(cpath "$OUT")"

cache_seal
record_done
# Clean up raw unsorted VCF
rm -f "${OUTPUT_DIR}/${SAMPLE}_raw.vcf"

echo "=== FreeBayes complete ==="
echo "VCF: ${OUTPUT_DIR}/${SAMPLE}.vcf.gz"
echo ""
echo "Quick stats:"
echo "  VCF records (PASS and filtered): $(run_in "${BCFTOOLS_IMAGE}" bcftools stats "/genome/${SAMPLE}/vcf_freebayes/${SAMPLE}.vcf.gz" | grep '^SN' | grep 'number of records' | awk '{print $NF}' 2>/dev/null || echo 'run bcftools stats manually')"
echo ""
echo "NOTE: FreeBayes tends to call more variants than DeepVariant (higher sensitivity, more false positives)."
echo "Consider running bcftools filter or vcffilter for quality filtering."
