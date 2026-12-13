#!/usr/bin/env bash
# Octopus — Haplotype-aware Bayesian variant caller
# Input: sorted BAM + GRCh38 reference FASTA
# Output: VCF in $GENOME_DIR/<sample>/vcf_octopus/
#
# Octopus uses a haplotype-aware, reference-panel-free Bayesian genotype model.
# Designed as a 5th caller for benchmarking alongside DeepVariant, GATK, FreeBayes,
# and Strelka2, or as a potential FreeBayes replacement (faster, lower memory).
#
# Usage: ./scripts/03d-octopus.sh <sample_name> [male|female]
# Sex: with `male`, chrX and chrY are called with ploidy 1 outside the
# pseudoautosomal regions (assets/par_grch38.bed), as step 03 does, so a male
# sample gets no impossible heterozygous call there. Octopus sets ploidy per
# contig (--contig-ploidies), not per region, so those parts are called in a
# run of their own and joined with the rest. `female` calls every contig as
# Octopus does by default: diploid, except chrY and chrM, which it calls
# haploid. With no sex, the sex run-all.sh recorded for the sample in
# logs/run_status.tsv counts; with none there either, Octopus' default holds
# and a note says so.
#
# Rerun: a finished VCF with its index, called with the same INTERVALS, sex
# (male, or not), BAM (the same file content), reference and image, is kept
# (run-all.sh runs this step on every invocation with EXTRA_CALLERS=octopus);
# delete it to call again.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [male|female]}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# cache_step assigns these names after taking the token.
declare BAM OUT
validate_sample "$SAMPLE"
SEX=$(sample_sex "${2:-}")
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
# The files assets/cache_inputs.tsv names; each variable is set by
# cache_step from what its token saw (scripts/lib/cache.sh).
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/vcf_octopus"

echo "=== Octopus: ${SAMPLE} ==="
echo "BAM: $(cache_path BAM)"
case "$SEX" in
  male) ploidy_line male ;;
  female) echo "Ploidy: female, every contig diploid but chrY and chrM (Octopus' default)" ;;
  *) echo "Ploidy: no sex given, chrX is called diploid (chrY and chrM haploid, Octopus' default). Pass male or female as the second argument." ;;
esac


# A finished VCF is reused only when it was called the way this run would
# call it, by content (scripts/lib/cache.sh): the same BAM, reference and
# images, INTERVALS, and for a male sample the PAR cut. A VCF of other
# INTERVALS, one cut short by a killed run or without its .tbi, and one
# called from another BAM, even under the same name, size and time, are called
# again. A female sample and one of no sex are called the same way, so they
# share a result.
cache_at OUT "${OUTPUT_DIR}/${SAMPLE}.vcf.gz"
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1
# The PAR cut a male sample is called with (assets/cache_inputs.tsv).
if [ "$SEX" = male ]; then cache_at MALE_PAR "$PAR_BED"; else cache_at MALE_PAR ""; fi
cache_step 03d call
# Validate inputs, as the token saw them.
cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
  res/reference "$REF_FASTA" 'res/reference#.fai' "${REF_FASTA}.fai"
[ "$SEX" != male ] || cache_need res/par "$PAR_BED"
cache_image "$OCTOPUS_IMAGE"
cache_image "$BCFTOOLS_IMAGE"
cache_param intervals "${INTERVALS:-}"
[ "$SEX" != male ] || cache_param ploidy male
# old_run_matches: the check from before receipts, which adopts a VCF it
# would have skipped once (docs/design/cache-keys.md). RUN_FILE held the
# settings, the BAM's path, the reference and the image, then the BAM's
# input_stamp.
old_run_matches() {
  local run_file="${OUTPUT_DIR}/${SAMPLE}.run" desc
  have_output "$OUT" "${OUT}.tbi" && [ -f "$run_file" ] || return 1
  desc="INTERVALS=${INTERVALS:-}$([ "$SEX" != male ] || echo ' sex=male') bam=${BAM} reference=${REF_FASTA} image=${OCTOPUS_IMAGE}"
  if [[ "$SEX" != male && "${INTERVALS:-}" == *:* ]]; then desc+=" interval_coordinates=1-based-inclusive"; fi
  [ "$(cat "$run_file")" = "${desc}
$(input_stamp "$BAM")" ]
}
if cache_current old_run_matches; then
  echo "Octopus output already exists: ${OUT}, skipping."
  cache_kept
  echo "Delete to re-run: rm -rf ${OUTPUT_DIR}"
  exit 0
fi
if [ -e "$(cache_path OUT)" ]; then
  echo "Calling again: ${OUT} is unfinished, has no index or was not called from this BAM with these settings."
fi
mkdir -p "$OUTPUT_DIR"
rm -f "${OUTPUT_DIR}/${SAMPLE}.run"

# run_octopus OUT_C BED ARG...: call the BAM in germline mode and write OUT_C.
# An empty BED uses Octopus' default regions. Otherwise write the BED's
# zero-based half-open bounds in the region-file syntax Octopus reads.
# -w: Octopus makes its octopus-temp directory in the working directory, and
# the image sets none, so it would try / as an unprivileged user.
run_octopus() {
  local out=$1 bed=$2
  shift 2
  if [ -n "$bed" ]; then
    local regions="${bed%.bed}.regions"
    awk -F'\t' '{ print $1 ":" $2 "-" $3 }' "$bed" > "$regions"
    set -- --regions-file "$(cpath "$regions")" "$@"
  fi
  run_in -w "/genome/${SAMPLE}/vcf_octopus" --cpus "${THREADS}" --memory 16g \
    "${OCTOPUS_IMAGE}" \
    octopus \
      -R "${REF_FASTA_C}" \
      -I "$(cpath "$BAM")" \
      -o "$out" \
      --threads "${THREADS}" \
      "$@"
}

# Both paths interpret INTERVALS as 1-based inclusive. Male calls also need
# the BED for a whole-genome run, so ploidy_units can split at the PARs.
UNITS_DIR="${OUTPUT_DIR}/ploidy"
CALL_BED=
if [ "$SEX" = male ] || [ -n "${INTERVALS:-}" ]; then
  CALL_BED=$(SCATTER=false scatter_beds "$UNITS_DIR" "${INTERVALS:-}") || exit 1
fi

echo "Running Octopus (this takes 2-4 hours for 30X WGS)..."
if [ "$SEX" != male ]; then
  run_octopus "$(cpath "$OUT")" "$CALL_BED"
else
  # Run haploid non-PAR regions with chrX=1 chrY=1. For the other regions,
  # set MT=1 chrM=1 so both X and Y PARs are diploid, as in step 03.
  SPLIT=$(ploidy_units male "$CALL_BED") || { echo "ERROR: could not cut the calling regions at ${PAR_BED}." >&2; exit 1; }
  [ -n "$SPLIT" ] || { echo "ERROR: no calling regions after the ploidy split" >&2; exit 1; }
  mapfile -t UNITS <<< "$SPLIT"
  PARTS=()
  for u in "${UNITS[@]}"; do
    if [[ "$u" == *.hap.bed ]]; then
      echo "  haploid run: $(wc -l < "$u" | tr -d ' ') region(s) of chrX and chrY outside the PARs"
      PLOIDIES=(--contig-ploidies chrX=1 chrY=1)
    else
      echo "  diploid run: $(wc -l < "$u" | tr -d ' ') region(s)"
      PLOIDIES=(--contig-ploidies MT=1 chrM=1)
    fi
    run_octopus "$(cpath "${u%.bed}.vcf.gz")" "$u" "${PLOIDIES[@]}"
    if ! have_output "${u%.bed}.vcf.gz"; then
      echo "ERROR: Octopus finished without a complete ${u%.bed}.vcf.gz." >&2
      cache_clear OUT .tbi
      exit 1
    fi
    [ -s "${u%.bed}.vcf.gz.tbi" ] || run_in --cpus 1 --memory 1g "$BCFTOOLS_IMAGE" \
      bcftools index -f -t "$(cpath "${u%.bed}.vcf.gz")"
    PARTS+=("$(cpath "${u%.bed}.vcf.gz")")
  done
  if [ "${#PARTS[@]}" -eq 1 ]; then
    mv -f "${UNITS[0]%.bed}.vcf.gz" "$OUT"
  else
    echo "  Joining the two runs (bcftools concat)..."
    run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
      bcftools concat -a -D -Oz -o "$(cpath "$OUT")" "${PARTS[@]}"
  fi
fi
if [ -n "$CALL_BED" ]; then
  rm -rf "$UNITS_DIR"
fi

# Octopus indexes a .vcf.gz it writes; index it here when it did not.
if have_output "$OUT" && [ ! -s "${OUT}.tbi" ]; then
  run_in --cpus 1 --memory 1g "$BCFTOOLS_IMAGE" \
    bcftools index -f -t "$(cpath "$OUT")"
fi
if ! have_output "$OUT" "${OUT}.tbi"; then
  echo "ERROR: Octopus finished without a complete ${OUT} and its .tbi." >&2
  cache_clear OUT .tbi
  exit 1
fi
cache_seal

echo "=== Octopus complete ==="
echo "VCF: $(cache_path OUT)"
ls -lh "${OUTPUT_DIR}/${SAMPLE}.vcf.gz" 2>/dev/null || true
