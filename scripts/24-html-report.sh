#!/usr/bin/env bash
# 24-html-report.sh — Generate a self-contained HTML report of all pipeline results
# Usage: ./scripts/24-html-report.sh <sample_name>
#
# og report render reads every step's output once into ${SAMPLE}/summary.json
# (og summary collect) and renders the HTML report from it. A text report that
# is there already is written again from the same summary, so the two reports
# show the same values (write_reports in lib/common.sh). A result from an earlier
# run whose step was skipped or failed in the latest run-all.sh run is marked
# stale with its date. A section og cannot write says so in its place, and
# the rest of the report is still written. No internet connection is needed
# to view it. ${SAMPLE}_search_index.json lists every gene and rsID the
# results mention (og report index), for the report's closing list and the
# live search.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
require_complete_pipeline_outputs "$GENOME_DIR" "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT="${SAMPLE_DIR}/${SAMPLE}_report.html"

if [ ! -d "$SAMPLE_DIR" ]; then
  echo "ERROR: Sample directory not found: ${SAMPLE_DIR}" >&2
  exit 1
fi

echo "============================================"
echo "  Step 24: HTML Report Generator"
echo "  Sample: ${SAMPLE}"
echo "  Output: ${OUTPUT}"
echo "============================================"
echo ""

# What produced these outputs: run-all.sh writes the manifest when a run
# starts; a sample without one gets it now.
if [ ! -f "${SAMPLE_DIR}/run_manifest.tsv" ]; then
  GENOME_DIR="$GENOME_DIR" bash "${PGP_ROOT}/bin/write_manifest.sh" "$SAMPLE" 24-html-report.sh
fi

echo "Reading pipeline outputs and writing the report..."
write_reports "$SAMPLE" html

if [ ! -f "$OUTPUT" ]; then
  echo "ERROR: the report was not written: ${OUTPUT}" >&2
  exit 1
fi
REPORT_KB=$(( $(wc -c < "$OUTPUT") / 1024 ))

echo ""
echo "============================================"
echo "  HTML report generated: ${OUTPUT}"
echo "  Summary: ${SAMPLE_DIR}/summary.json"
echo "  Search index: ${SAMPLE_DIR}/${SAMPLE}_search_index.json"
echo "  Charts:  ${SAMPLE_DIR}/${SAMPLE}_charts.json"
echo "  Size: ${REPORT_KB} KB"
echo "============================================"
echo ""
echo "Open in your browser:"
# Quoted for the shell, so a path with a space or a quote pastes as it is.
OUTPUT_Q=$(printf '%q' "$OUTPUT")
echo "  open ${OUTPUT_Q}          # macOS"
echo "  xdg-open ${OUTPUT_Q}     # Linux with a desktop"
echo "  explorer.exe \"\$(wslpath -w ${OUTPUT_Q})\"   # Windows (WSL)"
echo "On a server with no desktop, copy the file to your computer (scp) and open it there."
