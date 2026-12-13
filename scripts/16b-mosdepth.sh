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
# cache_step assigns these names after taking the token.
declare BAM CACHE_LEGACY CALLABILITY_EXONS CALLABILITY_GENES CALLABLE CALLABLE_EXONS CAPTURE_BED MOSDEPTH_PREFIX
validate_sample "$SAMPLE"
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT_DIR="${SAMPLE_DIR}/mosdepth"
# The files assets/cache_inputs.tsv names; each variable is set by
# cache_step from what its token saw (scripts/lib/cache.sh).
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_default CAPTURE_BED ""
cache_default CALLABILITY_GENES "${PGP_ROOT}/assets/callability_genes.tsv"
cache_default CALLABILITY_EXONS "${PGP_ROOT}/assets/callability_exons.tsv"
cache_at MOSDEPTH_PREFIX "${OUTPUT_DIR}/${SAMPLE}"
cache_at CALLABLE "${OUTPUT_DIR}/${SAMPLE}_callability.bed.gz"
cache_at CALLABLE_EXONS "${OUTPUT_DIR}/${SAMPLE}_callability_exons.bed.gz"

echo "=== mosdepth Coverage ==="

mkdir -p "$OUTPUT_DIR"

# have_bam: the BAM and its index, as the run's token saw them.
have_bam() {
  if ! cache_has alignment; then
    echo "ERROR: BAM not found." >&2
    exit 1
  fi
  if ! cache_has 'alignment#.bai'; then
    echo "ERROR: BAM index not found." >&2
    echo "Run samtools index on the sorted BAM." >&2
    exit 1
  fi
}

# gene_bed and exon_bed print the BED rows (chrom, start, end, name) of the genes
# of the gene table with a position on chr1-22, X or Y (not the ALT-only ones;
# the report reads them from the table), and of the coding exons of those genes
# in the exon table (none when the callability run's token saw no exon table,
# or it names none of them). Both read the tables the callability run's token
# saw.
gene_bed() {
  awk -F'\t' -v OFS='\t' '!/^#/ && $1 != "gene" && $4 ~ /^[0-9]+$/ {print $3, $4, $5, $1}' "$CALLABILITY_GENES"
}
exon_bed() {
  cache_has res/exons || return 0
  gene_bed | awk -F'\t' -v OFS='\t' 'NR == FNR {g[$4] = 1; next}
    !/^#/ && $1 != "exon" && ($2 in g) {print $4, $5, $6, $1}' - "$CALLABILITY_EXONS"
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
# The tables go to the run's staging folder (CALLABLE and CALLABLE_EXONS name
# them there), and cache_seal publishes the ones written: a table this pass
# did not write is withdrawn with its receipt, so no table of an earlier pass
# reads as this one's.
callability_pass() {
  local work
  work="$(dirname "$CALLABLE")/callability.part"
  rm -rf "$work"
  mkdir -p "$work"
  gene_bed > "${work}/genes.bed"
  exon_bed > "${work}/exons.bed"
  echo "Gene callability (MAPQ >= 20, 10x) over $(grep -c . "${work}/genes.bed") genes" \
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
}

# Each pass is reused only while it was made from these inputs, by content
# (scripts/lib/cache.sh): the coverage summary from this BAM, image and
# CAPTURE_BED, the callability tables from this BAM, image and gene and exon
# tables. A realigned or replaced BAM, even under the same name, size and
# time, is read again. The gene pass runs on its own when only its tables are
# out of date.
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1
mosdepth_run() {
  cache_step 16b mosdepth
  cache_image "$MOSDEPTH_IMAGE"
  have_bam
}
callability_run() {
  # The token, before exon_bed reads the two tables: a table changed from
  # now on stops the step at the next check (docs/design/cache-keys.md,
  # rule 2).
  cache_step 16b callability
  cache_image "$MOSDEPTH_IMAGE"
  have_bam
  if ! cache_nonempty res/genes; then
    echo "ERROR: gene table not found or empty." >&2
    exit 1
  fi
}
# The checks from before receipts, which adopt what they would have skipped
# once (docs/design/cache-keys.md). mosdepth writes the summary last, so a
# non-empty summary means the run finished.
old_mosdepth_done() {
  have_output "${MOSDEPTH_PREFIX}.mosdepth.summary.txt" &&
    [ -f "${MOSDEPTH_PREFIX}.mosdepth.global.dist.txt" ] &&
    [ -f "${MOSDEPTH_PREFIX}.regions.bed.gz" ] && [ -f "${MOSDEPTH_PREFIX}.thresholds.bed.gz" ]
}
old_callability_done() {
  have_output "$CALLABLE" && { have_output "$CALLABLE_EXONS" || [ -z "$(exon_bed | head -1)" ]; }
}
# callability: the gene pass, unless its tables are current. A pass that
# wrote no gene table seals none: the earlier tables are withdrawn, and the
# next run tries again.
callability() {
  callability_run
  # The old launcher only skipped the gene pass together with coverage.
  # Once coverage has a fresh receipt, even a restart after its seal must
  # require a verified table for this BAM. An adopted table is not proof.
  if [ "$1" = legacy ]; then
    if cache_current old_callability_done; then cache_kept; return 0; fi
  elif [ "$1" = verified ] && cache_hit; then
    if [ "$CACHE_LEGACY" = no ]; then cache_kept; return 0; fi
    # A hit released staging. Take a fresh token and stage before rebuilding.
    callability_run
  fi
  callability_pass
  cache_seal
}
mosdepth_run
if cache_current old_mosdepth_done; then
  echo "mosdepth output already exists, skipping."
  cache_kept
  if [ "$CACHE_LEGACY" = yes ]; then callability legacy; else callability verified; fi
  echo "Delete the mosdepth output directory to re-run."
  exit 0
fi

# mosdepth flags:
#   --by 500        Window size for per-region coverage (500bp bins; WGS default)
#   --by <BED>      Capture BED for on-target coverage (WES; set CAPTURE_BED env var)
#   --fast-mode     Skip the CIGAR and the mate-overlap correction: faster, and fine
#                   for these depth summaries (the gene pass above runs without it)
#   --no-per-base   Omit the large per-base BED (saves ~3-5 GB per WGS sample)
#   --threads       Decompression threads (mosdepth uses 1 main + N decompression)
#   --thresholds    Report fraction of bases at these coverage thresholds

# Use capture BED for WES on-target coverage, or 500bp bins for WGS
if [ -n "$(cache_path CAPTURE_BED)" ]; then
  if ! cache_has capture_bed; then
    echo "ERROR: CAPTURE_BED not found." >&2
    exit 1
  fi
  BY_FLAG=$(cpath "$CAPTURE_BED")
  echo "Using capture BED for WES on-target coverage."
else
  BY_FLAG="500"
fi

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

callability rebuild

echo "=== mosdepth complete ==="
[ ! -f "$CALLABLE" ] || echo "Gene callability table available."
[ ! -f "$CALLABLE_EXONS" ] || echo "Exon callability table available."

# Print summary
if [ -f "${OUTPUT_DIR}/${SAMPLE}.mosdepth.summary.txt" ]; then
  echo ""
  echo "Coverage summary:"
  head -5 "${OUTPUT_DIR}/${SAMPLE}.mosdepth.summary.txt"
fi
