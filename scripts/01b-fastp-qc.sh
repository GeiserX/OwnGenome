#!/usr/bin/env bash
# fastp QC + adapter trimming — pre-alignment quality control
# Input: paired-end FASTQ files from $GENOME_DIR/<sample>/fastq/
# Output: trimmed FASTQs + QC reports in $GENOME_DIR/<sample>/fastq_trimmed/
#
# Performs: adapter auto-detection (Illumina + BGI/MGI built-in), quality
# trimming (Q20 sliding window), polyG tail removal, length filtering (>=36bp),
# and PE adapter trimming by per-read overlap analysis (on by default) and by
# the adapter sequence fastp auto-detects (--detect_adapter_for_pe).
#
# Skip with: SKIP_TRIM=true
# The alignment step (02-alignment.sh) auto-detects trimmed FASTQs.
# R1 and R2 must hold the same number of records, or the step stops and keeps
# no trimmed pair (READ_COUNT_CHECK=warn goes on with a warning). A pair kept
# that way is judged again, by the setting of the run that reads it.
trim_pair() {
  run_in --cpus "${THREADS}" --memory 4g \
  "${FASTP_IMAGE}" \
  fastp \
    -i "$1" \
    -I "$2" \
    -o "$3" \
    -O "$4" \
    --detect_adapter_for_pe \
    --qualified_quality_phred 20 \
    --cut_tail \
    --cut_mean_quality 20 \
    --length_required 36 \
    -g \
    -R "${SAMPLE}" \
    -j "$5" \
    -h "$6" \
    -w "${THREADS}"
}
[[ ${BASH_SOURCE[0]} == "$0" ]] || return 0

set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
R1="${SAMPLE_DIR}/fastq/${SAMPLE}_R1.fastq.gz"
R2="${SAMPLE_DIR}/fastq/${SAMPLE}_R2.fastq.gz"
OUTPUT_DIR="${SAMPLE_DIR}/fastq_trimmed"

# Skip if requested
if [ "${SKIP_TRIM:-false}" = "true" ]; then
  echo "=== fastp QC: SKIPPED (SKIP_TRIM=true) ==="
  echo "Alignment will use raw FASTQs."
  exit 0
fi

echo "=== fastp QC: ${SAMPLE} ==="
echo "R1: ${R1}"
echo "R2: ${R2}"

# Validate inputs
for f in "$R1" "$R2"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

# Skip if the trimmed pair already exists and was trimmed from the raw reads
# that are in fastq/ now: <sample>_fastp_inputs.tsv holds the input_stamp of
# R1 and R2 as fastp read them (scripts/lib/common.sh). A replaced raw FASTQ,
# or a pair trimmed before that record existed, is trimmed again. fastp writes
# into fastq_trimmed.part/, renamed to fastq_trimmed/ only when it finished,
# so a run that was killed leaves no half-written FASTQ for step 02 to align.
# The records of the raw R1 and R2 are kept beside the stamp, and a pair kept
# under READ_COUNT_CHECK=warn is reused only under it (trimmed_mates_check).
STAMP="${OUTPUT_DIR}/${SAMPLE}_fastp_inputs.tsv"
if [ -s "${OUTPUT_DIR}/${SAMPLE}_R1.fastq.gz" ] && [ -s "${OUTPUT_DIR}/${SAMPLE}_R2.fastq.gz" ] \
   && [ -s "${OUTPUT_DIR}/${SAMPLE}_fastp.json" ]; then
  if trimmed_reads_current "$SAMPLE_DIR" "$SAMPLE"; then
    trimmed_mates_check "$SAMPLE_DIR" "$SAMPLE" || exit 1
    echo "Trimmed FASTQs of these raw reads already exist in ${OUTPUT_DIR}/, skipping."
    echo "Delete them to re-run: rm -rf ${OUTPUT_DIR}"
    exit 0
  fi
  if [ -s "$STAMP" ]; then
    echo "The raw reads changed since ${OUTPUT_DIR}/ was trimmed from them: trimming again."
  else
    echo "${OUTPUT_DIR}/ has no record of the raw reads it was trimmed from (${STAMP##*/}): trimming again."
  fi
fi

read_count_mode > /dev/null || exit 1

PART_DIR="${OUTPUT_DIR}.part"
COUNT_PIDS=()
# A read counter still running is stopped when the step exits, and a trimmed
# pair that was not kept goes (after the rename PART_DIR no longer exists).
cleanup() {
  local p
  for p in ${COUNT_PIDS[@]+"${COUNT_PIDS[@]}"}; do kill "$p" 2>/dev/null || true; done
  rm -rf "$PART_DIR"
}
trap cleanup EXIT
rm -rf "$PART_DIR"
mkdir -p "$PART_DIR"
# The stamp is taken before fastp reads the files: a file replaced while fastp
# runs then differs from it, and the next run trims again.
input_stamp "$R1" "$R2" > "${PART_DIR}/${STAMP##*/}"

# fastp: adapter trimming + QC
# Flags:
#   --detect_adapter_for_pe  Also auto-detect the adapter sequence (off by default for PE;
#                            overlap-based PE adapter trimming is on without it)
#   --qualified_quality_phred 20  Mark bases below Q20 as unqualified
#   --cut_tail               Sliding window quality trimming from the 3' end. No
#                            --cut_front: trimming the 5' end moves where a read
#                            starts, so copies of one fragment can escape step 02's
#                            duplicate marking, which groups reads by start.
#   --cut_mean_quality 20    Window mean quality threshold
#   --length_required 36     Discard reads shorter than 36bp after trimming
#   -g / --trim_poly_g       Force polyG tail trimming on every read, whatever the instrument.
#                            fastp turns it on by itself only for reads named with a NovaSeq or
#                            NextSeq instrument ID (two-colour chemistry calls a dark cycle G),
#                            and many FASTQs carry no instrument ID. It cuts a 3' run of 10 or
#                            more G (a few mismatches allowed) without reading base quality, so a
#                            read that ends inside a real G run loses that tail too.
#   -R                       Report title (used by MultiQC for sample naming)
#   -w                       Worker threads (default 3, max 16 effective for I/O-bound work)
# The records of the raw R1 and R2, counted on the host while fastp reads the
# same files: fastp stops at the end of the shorter file with only a warning
# and writes two trimmed files of the same length, so a cut R1 or R2 would
# lose reads that the alignment read count of step 02 cannot see.
gzip -cdf "$R1" | awk "$FASTQ_RECORDS_AWK" > "${PART_DIR}/.R1.count" &
COUNT_PIDS+=("$!")
gzip -cdf "$R2" | awk "$FASTQ_RECORDS_AWK" > "${PART_DIR}/.R2.count" &
COUNT_PIDS+=("$!")
echo "Running fastp (adapter trimming + quality filtering)..."
trim_pair \
  "/genome/${SAMPLE}/fastq/${SAMPLE}_R1.fastq.gz" \
  "/genome/${SAMPLE}/fastq/${SAMPLE}_R2.fastq.gz" \
  "/genome/${SAMPLE}/fastq_trimmed.part/${SAMPLE}_R1.fastq.gz" \
  "/genome/${SAMPLE}/fastq_trimmed.part/${SAMPLE}_R2.fastq.gz" \
  "/genome/${SAMPLE}/fastq_trimmed.part/${SAMPLE}_fastp.json" \
  "/genome/${SAMPLE}/fastq_trimmed.part/${SAMPLE}_fastp.html"

for p in "${COUNT_PIDS[@]}"; do
  wait "$p" || { echo "ERROR: could not count the records of ${R1} and ${R2} (see the message above)" >&2; exit 1; }
done
COUNT_PIDS=()
N1=$(cat "${PART_DIR}/.R1.count")
N2=$(cat "${PART_DIR}/.R2.count")
rm -f "${PART_DIR}/.R1.count" "${PART_DIR}/.R2.count"
rc=0
mate_count_check "$N1" "$N2" "fastq/${SAMPLE}_R1.fastq.gz" "fastq/${SAMPLE}_R2.fastq.gz" || rc=$?
case "$rc" in
  0) echo "Raw pair: R1 and R2 hold ${N1} records each." ;;
  3) ;;
  *) echo "ERROR: the trimmed pair was not kept." >&2
     [ ! -d "$OUTPUT_DIR" ] || echo "  The earlier ${OUTPUT_DIR}/ is left as it was." >&2
     exit 1 ;;
esac
printf '%s\t%s\n' "${R1##*/}" "$N1" "${R2##*/}" "$N2" > "${PART_DIR}/${SAMPLE}_raw_records.tsv"

rm -rf "$OUTPUT_DIR"
mv "$PART_DIR" "$OUTPUT_DIR"

echo "=== fastp QC complete ==="
echo "Trimmed R1:   ${OUTPUT_DIR}/${SAMPLE}_R1.fastq.gz"
echo "Trimmed R2:   ${OUTPUT_DIR}/${SAMPLE}_R2.fastq.gz"
echo "JSON report:  ${OUTPUT_DIR}/${SAMPLE}_fastp.json"
echo "HTML report:  ${OUTPUT_DIR}/${SAMPLE}_fastp.html"
echo "Inputs:       ${STAMP}"
ls -lh "${OUTPUT_DIR}/${SAMPLE}_R1.fastq.gz" 2>/dev/null || true
