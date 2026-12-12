#!/usr/bin/env bash
# fastp QC + adapter trimming — pre-alignment quality control
# Input: paired-end FASTQ files from $GENOME_DIR/<sample>/fastq/
# Output: trimmed FASTQs + QC reports in $GENOME_DIR/<sample>/fastq_trimmed/
#
# Performs: adapter auto-detection (Illumina + BGI/MGI built-in), quality
# trimming (Q20 sliding window), polyG tail removal, length filtering (>=36bp),
# and per-read overlap-based PE adapter detection.
#
# Skip with: SKIP_TRIM=true
# The alignment step (02-alignment.sh) auto-detects trimmed FASTQs.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# cache_step assigns these names after taking the token.
declare R1 R2 STAMP TRIMMED
validate_sample "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT_DIR="${SAMPLE_DIR}/fastq_trimmed"
# The files assets/cache_inputs.tsv names; each variable is set by
# cache_step from what its token saw (scripts/lib/cache.sh).
cache_at R1 "${SAMPLE_DIR}/fastq/${SAMPLE}_R1.fastq.gz"
cache_at R2 "${SAMPLE_DIR}/fastq/${SAMPLE}_R2.fastq.gz"
cache_at STAMP "${OUTPUT_DIR}/${SAMPLE}_fastp_inputs.tsv"
cache_at TRIMMED "${OUTPUT_DIR}/${SAMPLE}"

# Skip if requested
if [ "${SKIP_TRIM:-false}" = "true" ]; then
  echo "=== fastp QC: SKIPPED (SKIP_TRIM=true) ==="
  echo "Alignment will use raw FASTQs."
  exit 0
fi

echo "=== fastp QC: ${SAMPLE} ==="
echo "R1: $(cache_path R1)"
echo "R2: $(cache_path R2)"

# Skip if the trimmed pair already exists and was trimmed from the raw reads
# that are in fastq/ now, with this fastp image, by content
# (scripts/lib/cache.sh). A replaced raw FASTQ is trimmed again, even under the
# same name, size and time. <sample>_fastp_inputs.tsv still records the
# input_stamp of R1 and R2 as fastp read them, for step 02's check
# (scripts/lib/common.sh). It is an output too, so a pair whose record is
# gone is trimmed again and step 02 gets the record back. fastp writes into
# the run's staging folder, which cache_seal publishes only when it finished,
# so a run that was killed leaves no half-written FASTQ for step 02 to align.
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1
cache_step 01b trim
cache_image "$FASTP_IMAGE"
# Validate inputs, as the token saw them.
for role in reads_1 reads_2; do
  if ! cache_has "$role"; then
    case "$role" in reads_1) f=$(cache_path R1) ;; *) f=$(cache_path R2) ;; esac
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done
# old_trim_matches: the check from before receipts, which adopts a trimmed
# pair it would have skipped once (docs/design/cache-keys.md).
old_trim_matches() {
  [ -s "${OUTPUT_DIR}/${SAMPLE}_R1.fastq.gz" ] && [ -s "${OUTPUT_DIR}/${SAMPLE}_R2.fastq.gz" ] \
    && [ -s "${OUTPUT_DIR}/${SAMPLE}_fastp.json" ] && [ -s "${OUTPUT_DIR}/${SAMPLE}_fastp.html" ] \
    && trimmed_reads_current "$SAMPLE_DIR" "$SAMPLE"
}
if cache_current old_trim_matches; then
  echo "Trimmed FASTQs already exist in ${OUTPUT_DIR}/, skipping."
  cache_kept
  echo "Delete them to re-run: rm -rf ${OUTPUT_DIR}"
  exit 0
fi
if [ -e "${OUTPUT_DIR}/${SAMPLE}_R1.fastq.gz" ]; then
  if [ ! -s "$(cache_path STAMP)" ]; then
    echo "${OUTPUT_DIR}/ has no record of the raw reads it was trimmed from (${STAMP##*/}): trimming again."
  elif ! trimmed_reads_current "$SAMPLE_DIR" "$SAMPLE"; then
    echo "The raw reads changed since ${OUTPUT_DIR}/ was trimmed from them: trimming again."
  else
    echo "${OUTPUT_DIR}/ was not trimmed with this fastp: trimming again."
  fi
fi

# The stamp is taken before fastp reads the files: a file replaced while fastp
# runs then differs from it, and the next run trims again.
input_stamp "$R1" "$R2" > "$STAMP"

# fastp: adapter trimming + QC
# Flags:
#   --detect_adapter_for_pe  Enable PE overlap-based adapter detection (off by default for PE)
#   --qualified_quality_phred 20  Mark bases below Q20 as unqualified
#   --cut_front / --cut_tail  Sliding window quality trimming from both ends
#   --cut_mean_quality 20    Window mean quality threshold
#   --length_required 36     Discard reads shorter than 36bp after trimming
#   -g / --trim_poly_g       Enable polyG tail trimming (NovaSeq/NextSeq two-color chemistry)
#   -R                       Report title (used by MultiQC for sample naming)
#   -w                       Worker threads (default 3, max 16 effective for I/O-bound work)
echo "Running fastp (adapter trimming + quality filtering)..."
run_in --cpus "${THREADS}" --memory 4g \
  "${FASTP_IMAGE}" \
  fastp \
    -i "$(cpath "$R1")" \
    -I "$(cpath "$R2")" \
    -o "$(cpath "${TRIMMED}_R1.fastq.gz")" \
    -O "$(cpath "${TRIMMED}_R2.fastq.gz")" \
    --detect_adapter_for_pe \
    --qualified_quality_phred 20 \
    --cut_front \
    --cut_tail \
    --cut_mean_quality 20 \
    --length_required 36 \
    -g \
    -R "${SAMPLE}" \
    -j "$(cpath "${TRIMMED}_fastp.json")" \
    -h "$(cpath "${TRIMMED}_fastp.html")" \
    -w "${THREADS}"

cache_seal

echo "=== fastp QC complete ==="
echo "Trimmed R1:   ${OUTPUT_DIR}/${SAMPLE}_R1.fastq.gz"
echo "Trimmed R2:   ${OUTPUT_DIR}/${SAMPLE}_R2.fastq.gz"
echo "JSON report:  ${OUTPUT_DIR}/${SAMPLE}_fastp.json"
echo "HTML report:  ${OUTPUT_DIR}/${SAMPLE}_fastp.html"
echo "Inputs:       ${STAMP}"
ls -lh "${OUTPUT_DIR}/${SAMPLE}_R1.fastq.gz" 2>/dev/null || true
