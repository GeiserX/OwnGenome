#!/usr/bin/env bash
# mosdepth — fast per-base and per-region coverage statistics from BAM
# Input: sorted BAM + BAI from $GENOME_DIR/<sample>/aligned/
# Output: coverage distributions, thresholds, summary in $GENOME_DIR/<sample>/mosdepth/
#
# Complements indexcov (step 16): indexcov reads only the BAM index for a quick
# estimate; mosdepth reads actual alignments for precise per-base depth.
#
# A second pass measures how well each gene of assets/callability_genes.tsv
# (CALLABILITY_GENES names another table) could be read: for each gene on
# chr1-22, X and Y, the bases with 10 or more reads of mapping quality 20 or
# more, in <sample>_callability.bed.gz, and the same for each coding exon of
# those genes in assets/callability_exons.tsv (CALLABILITY_EXONS names another
# table), in <sample>_callability_exons.bed.gz. The report lists the genes
# where fewer than 90% of the bases, or of the bases of one coding exon, reach
# that (docs/16b-mosdepth.md).
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
THREADS=${THREADS:-4}   # common.sh defaults to 8
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare BAM CALLABLE CALLABLE_EXONS EXONS_TSV GENES_TSV KIT_BED MOSDEPTH_PREFIX SUMMARY
validate_sample "$SAMPLE"
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
OUTPUT_DIR="${SAMPLE_DIR}/mosdepth"
cache_at MOSDEPTH_PREFIX "${OUTPUT_DIR}/${SAMPLE}"
cache_at SUMMARY "${OUTPUT_DIR}/${SAMPLE}.mosdepth.summary.txt"
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}.mosdepth.run"
CALLABILITY_GENES=${CALLABILITY_GENES:-${PGP_ROOT}/assets/callability_genes.tsv}
CALLABILITY_EXONS=${CALLABILITY_EXONS:-${PGP_ROOT}/assets/callability_exons.tsv}
cache_at KIT_BED "${CAPTURE_BED:-}"
cache_at GENES_TSV "$CALLABILITY_GENES"
cache_at EXONS_TSV "$CALLABILITY_EXONS"
cache_at CALLABLE "${OUTPUT_DIR}/${SAMPLE}_callability.bed.gz"
cache_at CALLABLE_EXONS "${OUTPUT_DIR}/${SAMPLE}_callability_exons.bed.gz"

echo "=== mosdepth Coverage: ${SAMPLE} ==="
echo "BAM: $(cache_path BAM)"

# People delete the BAM to save disk space: a finished result then stays.
KEPT_TIME="it takes a few minutes"
if BAM=$(cache_path BAM) keep_without_bam 16b-mosdepth.sh "" "$RUN_FILE" "$(cache_path SUMMARY)"; then exit 0; fi
# Validate inputs
if [ ! -f "$(cache_path BAM)" ]; then
  echo "ERROR: BAM not found: $(cache_path BAM)" >&2
  exit 1
fi
if [ ! -f "$(cache_path BAM).bai" ]; then
  echo "ERROR: BAM index not found: $(cache_path BAM).bai" >&2
  echo "Create it with: samtools index $(cache_path BAM)" >&2
  exit 1
fi

if [ ! -s "$CALLABILITY_GENES" ]; then
  echo "ERROR: gene table not found or empty: ${CALLABILITY_GENES}" >&2
  exit 1
fi

mkdir -p "$OUTPUT_DIR"

# gene_bed and exon_bed print the BED rows (chrom, start, end, name) of the genes
# of the gene table with a position on chr1-22, X or Y (not the ALT-only ones;
# the report reads them from the table), and of the coding exons of those genes
# in the exon table (none when it is missing or names none of them). Both read the
# tables as the token of the gene pass saw them.
gene_bed() {
  awk -F'\t' -v OFS='\t' '!/^#/ && $1 != "gene" && $4 ~ /^[0-9]+$/ {print $3, $4, $5, $1}' "$GENES_TSV"
}
exon_bed() {
  [ -n "$EXONS_TSV" ] && [ -s "$EXONS_TSV" ] || return 0
  gene_bed | awk -F'\t' -v OFS='\t' 'NR == FNR {g[$4] = 1; next}
    !/^#/ && $1 != "exon" && ($2 in g) {print $4, $5, $6, $1}' - "$EXONS_TSV"
}

# callability_pass: mosdepth over the genes of the table, reads of MAPQ 20 or
# more only, the bases at 10x or more per gene (the same command as the
# MOSDEPTH module). The coding exons of those genes ride in the same pass, so
# the BAM is read once: each row is measured on its own, and the rows named
# GENE:exonN go to the exon table, the others to the gene table. An exon row
# in the gene table would read as a gene, so the two stay apart.
# No --fast-mode here: without it mosdepth counts the bases where the two mates
# of a pair overlap once, not twice, and does not count the bases of a deletion
# in the CIGAR. With it, a short-insert pair or a deletion lifts bases to 10x
# that fewer than 10 fragments read, and a gene reads as read when it was not.
# Supplementary records (0x800) still count, as mosdepth's default flag mask
# keeps them and its overlap rule leaves them out: where a split read's
# supplementary piece overlaps its own primary piece or its mate, that
# fragment counts twice. This is rare and adds one read over a few bases.
# The tables go into the staging folder of this run. cache_seal publishes them,
# and withdraws an exon table of an earlier pass when this one wrote none.
callability_pass() {
  local work
  work="$(dirname -- "$CALLABLE")/callability.part"
  mkdir -p "$work"
  gene_bed > "${work}/genes.bed"
  exon_bed > "${work}/exons.bed"
  echo "Gene callability (MAPQ >= 20, 10x) over $(grep -c . "${work}/genes.bed") genes of ${CALLABILITY_GENES}" \
    "and $(grep -c . "${work}/exons.bed") of their coding exons..."
  cat "${work}/genes.bed" "${work}/exons.bed" > "${work}/regions.bed"
  run_in --cpus "${THREADS}" --memory 4g \
    "${MOSDEPTH_IMAGE}" \
    mosdepth \
      --by "$(cpath "$work")/regions.bed" \
      --mapq 20 \
      --no-per-base \
      --threads "${THREADS}" \
      --thresholds 10 \
      "$(cpath "$work")/c" \
      "$(cpath "$BAM")"
  local t="${work}/c.thresholds.bed.gz"
  if [ ! -f "$t" ]; then
    echo "WARNING: mosdepth wrote no gene table; the report says the gene callability was not measured." >&2
    cache_drop
    remove_result "$(cache_path CALLABLE)" "$(cache_path CALLABLE_EXONS)"
    return 0
  elif [ -s "${work}/exons.bed" ]; then
    # The header goes to both tables.
    gzip -dc "$t" | awk -F'\t' -v g="${work}/g" -v e="${work}/e" \
      'NR == 1 {print > g; print > e; next} $4 ~ /:exon[0-9]+$/ {print > e; next} {print > g}'
    gzip -nc "${work}/g" > "$CALLABLE"
    gzip -nc "${work}/e" > "$CALLABLE_EXONS"
  else
    mv "$t" "$CALLABLE"
  fi
  rm -rf "$work"
  cache_seal
}
# remove_result FILE...: remove these results of an earlier run and their receipts.
remove_result() {
  local f
  for f in "$@"; do rm -f "$f" "${f}.ogkey"; done
}

# The merged capture regions are a temporary file; the trap removes them on
# any exit, so it goes in before mktemp.
CAPTURE_MERGED=
trap '[ -z "${CAPTURE_MERGED:-}" ] || rm -f "$CAPTURE_MERGED"; cache_end' EXIT

# Use capture BED for WES on-target coverage, or 500bp bins for WGS
if [ -n "${CAPTURE_BED:-}" ]; then
  if [ ! -f "${CAPTURE_BED}" ]; then
    echo "ERROR: CAPTURE_BED not found: ${CAPTURE_BED}" >&2
    exit 1
  fi
  # Measured over a GRCh37 BED's regions, the coverage would look healthy.
  og_setup capture-bed "$CAPTURE_BED" "${PGP_ROOT}/assets/callability_exons.tsv" || exit 1
  # mosdepth counts a base once per BED row in its total_region line, so a
  # base two overlapping kit rows share would count twice in the on-target
  # mean: it measures the merged regions (bin/merge-bed), written beside its
  # output so the container sees them.
  CAPTURE_MERGED=$(mktemp "${OUTPUT_DIR}/${SAMPLE}.capture_merged.XXXXXX")
  "${PGP_ROOT}/bin/merge-bed" "$CAPTURE_BED" > "$CAPTURE_MERGED"
  if [ ! -s "$CAPTURE_MERGED" ]; then
    rm -f "$CAPTURE_MERGED"
    echo "ERROR: CAPTURE_BED holds no region: ${CAPTURE_BED}" >&2
    exit 1
  fi
  BY_FLAG="/genome/${SAMPLE}/mosdepth/${CAPTURE_MERGED##*/}"
  echo "Using capture BED for WES on-target coverage: ${CAPTURE_BED} ($(wc -l < "$CAPTURE_MERGED" | tr -d ' ') merged regions)"
else
  BY_FLAG="500"
fi

# Each pass is reused only when it was made the way this run would make it, by
# content (scripts/lib/cache.sh): the coverage from this BAM, image and capture
# BED, the gene tables from this BAM, image, gene table and exon table. So a BAM
# rewritten under the same name, size and time measures again, and another or
# edited gene or exon table redoes the gene pass alone.
#
# A coverage without a receipt (the pipeline's, or one of an earlier release)
# rests on its record. RUN_FILE, written after the genome-wide pass, holds the
# BAM's path, the --by regions (500, or merged: and the capture BED, so coverage
# measured on the unmerged BED is measured again) and the image, then the
# input_stamp of the BAM and of the capture BED (size, modification time and
# the sha256 of the first and last MiB) and last the stamp of the summary
# (record_made in lib/common.sh): the pipeline writes the same file. Without a
# record it is measured again once. No release and no pipeline run left a record
# of the gene tables, so without receipts they are measured again once too.
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=alignment
RUN_DESC="bam=$(cache_path BAM) by=${CAPTURE_BED:+merged:}${CAPTURE_BED:-500} image=${MOSDEPTH_IMAGE}"
run_key() {
  printf '%s\n' "$RUN_DESC"
  input_stamp "$(cache_path BAM)" || return 1
  [ -z "${CAPTURE_BED:-}" ] || input_stamp "$CAPTURE_BED"
}
# old_coverage: the check from before receipts (cache_old, cache_current). mosdepth
# writes the summary last, so a non-empty summary means the run finished.
old_coverage() { have_output "$SUMMARY" && made_from "$RUN_FILE" "$(run_key)" "$SUMMARY"; }
# start_run mosdepth|callability: the run and its token.
start_run() {
  cache_step 16b "$1"
  cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai"
  cache_image "$MOSDEPTH_IMAGE"
}
# coverage_kept: the coverage stays. The gene pass runs on its own when its
# tables are missing or were made from other gene or exon tables.
coverage_kept() {
  echo "mosdepth output already exists in ${OUTPUT_DIR}/ (${RUN_DESC}, the same BAM), skipping."
  cache_kept kept_note 16b-mosdepth.sh "$(cache_path SUMMARY)" "$RUN_FILE" ""
  start_run callability
  cache_hit || callability_pass
  echo "Delete to re-run: rm -rf ${OUTPUT_DIR}"
  exit 0
}
if cache_old BAM SUMMARY old_coverage; then coverage_kept; fi
start_run mosdepth
# The regions were merged before the token: the BED must still be that one.
[ -z "$CAPTURE_MERGED" ] || "${PGP_ROOT}/bin/merge-bed" "$KIT_BED" | cmp -s - "$CAPTURE_MERGED" \
  || { echo "ERROR: ${CAPTURE_BED} changed while this step read it. Run the step again." >&2; exit 2; }
if cache_current old_coverage; then coverage_kept; fi
if [ -e "$(cache_path SUMMARY)" ] && [ ! -e "$RUN_FILE" ]; then
  echo "Measuring again (a few minutes): the coverage in ${OUTPUT_DIR}/ has no record of its BAM. OwnGenome 1.0 wrote none, and its gene tables were other ones."
elif [ -e "$(cache_path SUMMARY)" ]; then
  echo "Measuring again: the coverage in ${OUTPUT_DIR}/ is unfinished or was not made with ${RUN_DESC} from this BAM."
fi
# Every file of the earlier passes goes first, so no old number stays if mosdepth fails (step 28 reads the .dist.txt files).
remove_result "$(cache_path SUMMARY)" "${OUTPUT_DIR}/${SAMPLE}.mosdepth."{global,region}.dist.txt "${OUTPUT_DIR}/${SAMPLE}."{regions,thresholds}.bed.gz{,.csi} \
  "$(cache_path CALLABLE)" "$(cache_path CALLABLE_EXONS)"
rm -f "$RUN_FILE" "${OUTPUT_DIR}/${SAMPLE}_callability.run"
RUN_KEY=$(run_key)

# mosdepth flags:
#   --by 500        Window size for per-region coverage (500bp bins; WGS default)
#   --by <BED>      Capture BED for on-target coverage (WES; set CAPTURE_BED env var)
#   --fast-mode     Skip the CIGAR and the mate-overlap correction: faster, and fine
#                   for these depth summaries (the gene pass above runs without it)
#   --no-per-base   Omit the large per-base BED (saves ~3-5 GB per WGS sample)
#   --threads       Decompression threads (mosdepth uses 1 main + N decompression)
#   --thresholds    Report fraction of bases at these coverage thresholds

echo "Computing coverage statistics..."
run_in --cpus "${THREADS}" --memory 4g \
  "${MOSDEPTH_IMAGE}" \
  mosdepth \
    --by "${BY_FLAG}" \
    --fast-mode \
    --no-per-base \
    --threads "${THREADS}" \
    --thresholds 1,5,10,15,20,30,50 \
    "$(cpath "$MOSDEPTH_PREFIX")" \
    "$(cpath "$BAM")"
cache_seal
record_made "$RUN_FILE" "$RUN_KEY" "$SUMMARY"

[ -z "${CAPTURE_MERGED:-}" ] || rm -f "$CAPTURE_MERGED"
start_run callability
callability_pass

echo "=== mosdepth complete ==="
echo "Summary:        ${SUMMARY}"
echo "Distribution:   ${OUTPUT_DIR}/${SAMPLE}.mosdepth.global.dist.txt"
echo "Region coverage: ${OUTPUT_DIR}/${SAMPLE}.regions.bed.gz"
echo "Thresholds:     ${OUTPUT_DIR}/${SAMPLE}.thresholds.bed.gz"
echo "Gene callability: $(cache_path CALLABLE)"
[ ! -f "$(cache_path CALLABLE_EXONS)" ] || echo "Exon callability: $(cache_path CALLABLE_EXONS)"

# Print summary
if [ -f "$SUMMARY" ]; then
  echo ""
  echo "Coverage summary:"
  head -5 "$SUMMARY"
fi
