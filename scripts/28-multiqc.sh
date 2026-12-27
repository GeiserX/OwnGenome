#!/usr/bin/env bash
# MultiQC — aggregate QC reports into a single HTML dashboard
# Input: all QC outputs from previous steps (fastp, mosdepth, samtools, etc.)
# Output: single HTML report in $GENOME_DIR/<sample>/multiqc/
#
# MultiQC auto-discovers supported tool outputs by scanning the sample directory.
# Supported tools in this pipeline: fastp (JSON), mosdepth, samtools flagstat/stats.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT_DIR="${SAMPLE_DIR}/multiqc"

echo "=== MultiQC: ${SAMPLE} ==="
echo "Scanning: ${SAMPLE_DIR}/"

if [ ! -d "$SAMPLE_DIR" ]; then
  echo "ERROR: Sample directory not found: ${SAMPLE_DIR}" >&2
  exit 1
fi

# No skip: the report takes seconds and reads every QC file, so it is rebuilt
# on every run and never shows an older state of the sample.
mkdir -p "$OUTPUT_DIR"

# Generate samtools flagstat if BAM exists and no flagstat is known to be of it
BAM="${SAMPLE_DIR}/aligned/${SAMPLE}_sorted.bam"
FLAGSTAT="${SAMPLE_DIR}/aligned/${SAMPLE}_flagstat.txt"
FLAGSTAT_RUN="${SAMPLE_DIR}/aligned/${SAMPLE}_flagstat.run"
# Kept only when the record beside it says that it is of the BAM there is now
# (record_made, lib/common.sh); one of an older version has none and is made again.
# Written through a temporary name: a failed flagstat leaves no empty file
# that every later run would take as done, and does not stop the report. The
# counts of an earlier BAM go first, so the report never shows them for this one.
if [ -f "$BAM" ]; then
  FLAGSTAT_KEY=$(input_stamp "$BAM") || FLAGSTAT_KEY=""
  if [ -z "$FLAGSTAT_KEY" ]; then
    withdraw_results "$FLAGSTAT" "$FLAGSTAT_RUN"
    echo "WARNING: ${BAM} cannot be read; the report has no flagstat section."
  elif FLAGSTAT_KEY="image=${SAMTOOLS_IMAGE}"$'\n'"$FLAGSTAT_KEY" && ! made_from "$FLAGSTAT_RUN" "$FLAGSTAT_KEY" "$FLAGSTAT"; then
    echo "Generating samtools flagstat for MultiQC..."
    withdraw_results "$FLAGSTAT" "$FLAGSTAT_RUN"
    if atomic_out "$FLAGSTAT" run_in --cpus 2 --memory 2g \
        "${SAMTOOLS_IMAGE}" \
        samtools flagstat "/genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"; then
      record_made "$FLAGSTAT_RUN" "$FLAGSTAT_KEY" "$FLAGSTAT" || echo "WARNING: could not write ${FLAGSTAT_RUN}; the next run counts the reads again."
    else
      echo "WARNING: samtools flagstat failed; the report has no flagstat section."
    fi
  fi
fi

# Run MultiQC
# Flags:
#   -f            Force overwrite existing reports
#   -o            Output directory
#   -n            Report filename
#   --title       Report title shown in HTML
#   --no-version-check  Do not ask the MultiQC server for a newer release
#   --no-ai       No AI summary (it would send report data to an outside service)
#   --ignore      The results of an earlier run in previous/, which are not this sample's current ones. The full path,
#                 because MultiQC also tests the start folder: "previous" alone empties the report of a sample named so
echo "Running MultiQC..."
run_in --cpus 2 --memory 2g \
  "${MULTIQC_IMAGE}" \
  multiqc \
    "/genome/${SAMPLE}" \
    -f \
    --no-version-check \
    --no-ai \
    --ignore "/genome/${SAMPLE}/previous" \
    --ignore "/genome/${SAMPLE}/*/previous" \
    -o "/genome/${SAMPLE}/multiqc" \
    -n "multiqc_report.html" \
    --title "${SAMPLE} — OwnGenome QC"

echo "=== MultiQC complete ==="
echo "Report: ${OUTPUT_DIR}/multiqc_report.html"
echo "Open in browser to view aggregated QC dashboard."
