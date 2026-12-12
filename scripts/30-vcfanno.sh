#!/usr/bin/env bash
# vcfanno — Annotate VEP output with CADD, SpliceAI, REVEL, and AlphaMissense scores
# Input: VEP-annotated VCF from step 13
# Output: Fully annotated VCF with additional pathogenicity scores in INFO field
# Runtime: ~5-15 minutes depending on variant count
#
# Handles chromosome naming mismatch: CADD files use bare names (1, 2, 3)
# while the VCF and other databases use chr-prefixed names (chr1, chr2, chr3).
# Solved via two-pass annotation with chromosome renaming between passes.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# cache_step assigns these names after taking the token.
declare OUTPUT_FILE TRACK_ALPHAMISSENSE TRACK_CADD_INDEL TRACK_CADD_SNV TRACK_REVEL TRACK_SPLICEAI_INDEL_MASKED TRACK_SPLICEAI_SNV_MASKED VEP_TBI VEP_VCF VEP_VCF_PLAIN
validate_sample "$SAMPLE"


SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
VEP_DIR="${SAMPLE_DIR}/vep"
ANNOT_DIR="${GENOME_DIR}/annotations"

echo "=== vcfanno Annotation ==="

# The bcftools image ships bcftools only (no bgzip, no tabix), so every
# compression below is `bcftools view -Oz` and every index `bcftools index -t`.

# The files assets/cache_inputs.tsv names; each variable is set by
# cache_step from what its token saw (scripts/lib/cache.sh), and the step
# chooses among them from cache_has, never from the disk.
cache_at VEP_VCF_PLAIN "${VEP_DIR}/${SAMPLE}_vep.vcf"
cache_at VEP_VCF "${VEP_DIR}/${SAMPLE}_vep.vcf.gz"
cache_at VEP_TBI "${VEP_DIR}/${SAMPLE}_vep.vcf.gz.tbi"
cache_at OUTPUT_FILE "${VEP_DIR}/${SAMPLE}_annotated.vcf.gz"
# CADD (no chr prefix)
cache_at TRACK_CADD_SNV "${ANNOT_DIR}/whole_genome_SNVs.tsv.gz"
cache_at TRACK_CADD_INDEL "${ANNOT_DIR}/gnomad.genomes.r4.0.indel.tsv.gz"
# SpliceAI (chr prefix). Illumina publishes raw and masked score files; either
# set works. Raw is used when the token saw it and its index, masked
# otherwise; both are declared, so a set that comes, goes or changes is in
# the key either way.
for kind in snv indel; do
  for set in raw masked; do
    cache_at "TRACK_SPLICEAI_$(printf '%s' "${kind}_${set}" | tr '[:lower:]' '[:upper:]')" \
      "${ANNOT_DIR}/spliceai_scores.${set}.${kind}.hg38.vcf.gz"
  done
done
# REVEL (chr prefix)
cache_at TRACK_REVEL "${ANNOT_DIR}/revel_grch38.tsv.gz"
# AlphaMissense (chr prefix)
cache_at TRACK_ALPHAMISSENSE "${ANNOT_DIR}/AlphaMissense_hg38.tsv.gz"

# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1

# --- Find VEP input (compressed or uncompressed) ---
# The file step 13's run wrote is the input, whatever the times say
# (docs/design/cache-keys.md, "Operating assumptions", rule 1). Step 13 writes
# _vep.vcf.gz and removes _vep.vcf, so a _vep.vcf the token sees was written
# after its last run (by an earlier version of step 13, or put there): it is
# the input, and this step makes _vep.vcf.gz from it (below). An empty
# _vep.vcf.gz is no input. Observe the plain candidate first. Only the
# index run can observe the compressed candidate without also consuming
# the old index that it is responsible for replacing.
cache_step 30 pick
VEP_SRC=$VEP_VCF_PLAIN

# Skip only if a previous run left a complete output made from this VEP output
# with these images and these annotation tracks, by content
# (scripts/lib/cache.sh): a re-run of step 13, a track added, removed or
# replaced (even under the same name, size and time) rebuilds it.
# vcfanno_run: start the annotation run and take its token.
vcfanno_run() {
  cache_step 30 annotate
  cache_image "$VCFANNO_IMAGE"
  cache_image "$BCFTOOLS_IMAGE"
}
# old_vcfanno_done: the check from before receipts, which adopts an output it
# would have skipped once (docs/design/cache-keys.md): complete, indexed,
# newer than its input and readable by bcftools.
old_vcfanno_done() {
  [ -s "$OUTPUT_FILE" ] && [ -f "${OUTPUT_FILE}.tbi" ] && [ "$OUTPUT_FILE" -nt "$VEP_SRC" ] &&
    run_in "${BCFTOOLS_IMAGE}" bcftools view -h "$(cpath "$OUTPUT_FILE")" > /dev/null 2>&1
}
# A plain VEP output is compressed once, keyed on it by content: the
# compressed copy is remade only when the plain file changed, whatever the
# times say. Its check from before receipts (the copy is there and not older
# than the plain file) adopts a copy made by an earlier version once.
old_vep_compressed() { [ -s "$VEP_VCF" ] && [ ! "$VEP_VCF_PLAIN" -nt "$VEP_VCF" ]; }
if [ -n "$VEP_SRC" ]; then
  cache_step 30 compress
  cache_image "$BCFTOOLS_IMAGE"
  echo "Input VCF: uncompressed VEP output"
  if cache_current old_vep_compressed; then
    echo "Compressed copy kept."
    cache_kept
  else
    echo "Compressing VEP output..."
    run_in --cpus 2 --memory 2g \
      "${BCFTOOLS_IMAGE}" \
      bcftools view -Oz -o "$(cpath "$VEP_VCF")" "$(cpath "$VEP_VCF_PLAIN")"
    cache_seal
  fi
fi
# The run reads the compressed copy, through its index, so both are made
# before the check takes the key (which covers the index beside each input).
# The index is keyed on the VCF by content: it is made again when the VCF
# changed, whatever the times say. Its check from before receipts (an index
# there and not older than the VCF) adopts an index made earlier once.
old_vep_indexed() { [ -f "$VEP_TBI" ] && [ ! "$VEP_VCF" -nt "$VEP_TBI" ]; }
cache_step 30 index
if ! cache_nonempty vep; then
  echo "ERROR: VEP-annotated VCF not found." >&2
  echo "  Run step 13 (VEP annotation) first." >&2
  exit 1
fi
VEP_SRC=${VEP_SRC:-$VEP_VCF}
cache_image "$BCFTOOLS_IMAGE"
if ! cache_current old_vep_indexed; then
  echo "Indexing VEP VCF..."
  run_in --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools index -f -t -o "$(cpath "$VEP_TBI")" "$(cpath "$VEP_VCF")"
  cache_seal
fi
vcfanno_run
if cache_current old_vcfanno_done; then
  echo "Output already exists: annotated VCF."
  cache_kept
  echo "Skipping. Delete the file to re-run."
  exit 0
fi

echo "Input VCF: indexed VEP output"


NOCHR_TRACKS=()   # Tracks that use bare chromosome names (1, 2, 3)
CHR_TRACKS=()     # Tracks that use chr-prefixed names (chr1, chr2, chr3)
APPLIED_NAMES=()  # Human-readable names for summary

# The tracks are the ones the token saw with their index, never looked at
# again: a track or index that appears after the token is not used, and the
# seal refuses when one came or went, so the output holds exactly the tracks
# its receipt names (docs/design/cache-keys.md, rule 2).
# has_track ROLE: the token saw the track of ROLE and its index.
has_track() { cache_has "res/$1" && cache_has "res/$1#.tbi"; }
# The SpliceAI set of each kind: raw when the token saw it indexed, masked
# otherwise.
SPLICEAI_SNV=$(cache_path TRACK_SPLICEAI_SNV_RAW)
SPLICEAI_INDEL=$(cache_path TRACK_SPLICEAI_INDEL_RAW)
SPLICEAI_SNV_ROLE=spliceai_snv_raw
SPLICEAI_INDEL_ROLE=spliceai_indel_raw
if ! has_track spliceai_snv_raw && has_track spliceai_snv_masked; then
  SPLICEAI_SNV=$TRACK_SPLICEAI_SNV_MASKED SPLICEAI_SNV_ROLE=spliceai_snv_masked
fi
if ! has_track spliceai_indel_raw && has_track spliceai_indel_masked; then
  SPLICEAI_INDEL=$TRACK_SPLICEAI_INDEL_MASKED SPLICEAI_INDEL_ROLE=spliceai_indel_masked
fi
for role in cadd_snv cadd_indel "$SPLICEAI_SNV_ROLE" "$SPLICEAI_INDEL_ROLE" revel alphamissense; do
  case "$role" in
    cadd_snv) track=cadd_snv label="CADD SNVs" found="CADD SNVs (whole_genome_SNVs.tsv.gz)" ;;
    cadd_indel) track=cadd_indel label="CADD indels" found="CADD indels (gnomad.genomes.r4.0.indel.tsv.gz)" ;;
    spliceai_snv_*) track=spliceai_snv label="SpliceAI SNVs ($(basename "$SPLICEAI_SNV"))" found=$label ;;
    spliceai_indel_*) track=spliceai_indel label="SpliceAI indels ($(basename "$SPLICEAI_INDEL"))" found=$label ;;
    revel) track=revel label="REVEL" found=$label ;;
    alphamissense) track=alphamissense label="AlphaMissense" found=$label ;;
  esac
  if ! has_track "$role"; then
    echo "  Skipping: ${label%% (*} (track or index missing)"
    continue
  fi
  [ "$role" != revel ] || "${PGP_ROOT}/bin/check_revel_header.sh" "$TRACK_REVEL"
  case "$role" in
    cadd_*) NOCHR_TRACKS+=("$track") ;;
    *) CHR_TRACKS+=("$track") ;;
  esac
  APPLIED_NAMES+=("$label")
  echo "  Found: ${found}"
done

# Exit gracefully if nothing to annotate
if [ ${#NOCHR_TRACKS[@]} -eq 0 ] && [ ${#CHR_TRACKS[@]} -eq 0 ]; then
  echo ""
  echo "No indexed annotation databases found."
  echo "Download them as described in docs/00-reference-setup.md and docs/30-vcfanno.md."
  echo "Copying VEP output as-is."
  # Into the run's staging folder; cache_seal publishes both.
  cp "${VEP_VCF}" "${OUTPUT_FILE}"
  cp "${VEP_VCF}.tbi" "${OUTPUT_FILE}.tbi"
  cache_seal
  exit 0
fi

echo ""

# --- Helper: Generate TOML config ---
# vcfanno uses TOML config to define annotation sources.
# We generate it dynamically based on which files are present.
# Numeric scores from tab-separated files use op "max": vcfanno declares a
# column taken with "self" as Type=String, and bcftools then refuses
# `INFO/CADD_PHRED>=20` in steps 23 and 31 ("cannot use arithmetic operators
# to compare strings and numbers"). With "max" the field is Type=Float.

generate_nochr_toml() {
  local toml=""
  for track in "${NOCHR_TRACKS[@]}"; do
    case "$track" in
      cadd_snv)
        toml+='[[annotation]]
file="'"$(cpath "$TRACK_CADD_SNV")"'"
columns=[6]
names=["CADD_PHRED"]
ops=["max"]

'
        ;;
      cadd_indel)
        toml+='[[annotation]]
file="'"$(cpath "$TRACK_CADD_INDEL")"'"
columns=[6]
names=["CADD_PHRED_indel"]
ops=["max"]

'
        ;;
    esac
  done
  echo "$toml"
}

generate_chr_toml() {
  local toml=""
  for track in "${CHR_TRACKS[@]}"; do
    case "$track" in
      spliceai_snv)
        toml+='[[annotation]]
file="'"$(cpath "$SPLICEAI_SNV")"'"
fields=["SpliceAI"]
names=["SpliceAI"]
ops=["self"]

'
        ;;
      spliceai_indel)
        toml+='[[annotation]]
file="'"$(cpath "$SPLICEAI_INDEL")"'"
fields=["SpliceAI"]
names=["SpliceAI_indel"]
ops=["self"]

'
        ;;
      revel)
        toml+='[[annotation]]
file="'"$(cpath "$TRACK_REVEL")"'"
columns=[5]
names=["REVEL"]
ops=["max"]

'
        ;;
      alphamissense)
        toml+='[[annotation]]
file="'"$(cpath "$TRACK_ALPHAMISSENSE")"'"
columns=[9,10]
names=["AM_pathogenicity","AM_class"]
ops=["max","self"]

'
        ;;
    esac
  done
  echo "$toml"
}

# --- Create working directory for TOML configs and temp files ---
WORK_DIR="${VEP_DIR}/vcfanno_tmp"
mkdir -p "$WORK_DIR"
trap 'rm -rf "$WORK_DIR"' EXIT

# --- Pass 1: CADD annotation (no-chr tracks) ---
# CADD files use bare chromosome names (1, 2, 3).
# Strategy: strip chr prefix from VCF -> annotate -> re-add chr prefix.
CURRENT_VCF=$(cpath "$VEP_VCF")

if [ ${#NOCHR_TRACKS[@]} -gt 0 ]; then
  echo "=== Pass 1/2: Annotating with CADD (bare chromosome names) ==="

  # Generate chromosome rename files
  # strip_chr.txt: chr1 1, chr2 2, ... (for bcftools annotate --rename-chrs)
  # add_chr.txt:   1 chr1, 2 chr2, ... (reverse)
  for i in $(seq 1 22) X Y M; do
    echo "chr${i} ${i}" >> "${WORK_DIR}/strip_chr.txt"
    echo "${i} chr${i}" >> "${WORK_DIR}/add_chr.txt"
  done

  # Write TOML for CADD tracks
  generate_nochr_toml > "${WORK_DIR}/nochr.toml"

  # Run: strip chr -> vcfanno -> add chr back
  # All within a single Docker invocation using bcftools + vcfanno
  # Step 1a: Strip chr prefix
  echo "  Stripping chr prefix from VCF..."
  run_in --cpus 2 --memory 4g \
    "${BCFTOOLS_IMAGE}" \
    bash -c "
      bcftools annotate --rename-chrs /genome/${SAMPLE}/vep/vcfanno_tmp/strip_chr.txt \
        ${CURRENT_VCF} \
        -Oz -o /genome/${SAMPLE}/vep/vcfanno_tmp/nochr_input.vcf.gz && \
      bcftools index -t /genome/${SAMPLE}/vep/vcfanno_tmp/nochr_input.vcf.gz
    "

  # Step 1b: Run vcfanno with CADD
  echo "  Running vcfanno with CADD tracks..."
  run_in --cpus 4 --memory 8g \
    "${VCFANNO_IMAGE}" \
    vcfanno -p 4 \
      "/genome/${SAMPLE}/vep/vcfanno_tmp/nochr.toml" \
      "/genome/${SAMPLE}/vep/vcfanno_tmp/nochr_input.vcf.gz" \
    > "${WORK_DIR}/nochr_annotated.vcf"

  # Step 1c: Re-add chr prefix and compress
  echo "  Re-adding chr prefix..."
  run_in --cpus 2 --memory 4g \
    "${BCFTOOLS_IMAGE}" \
    bash -c "
      bcftools annotate --rename-chrs /genome/${SAMPLE}/vep/vcfanno_tmp/add_chr.txt \
        /genome/${SAMPLE}/vep/vcfanno_tmp/nochr_annotated.vcf \
        -Oz -o /genome/${SAMPLE}/vep/vcfanno_tmp/pass1_output.vcf.gz && \
      bcftools index -t /genome/${SAMPLE}/vep/vcfanno_tmp/pass1_output.vcf.gz
    "

  CURRENT_VCF="/genome/${SAMPLE}/vep/vcfanno_tmp/pass1_output.vcf.gz"
  echo "  CADD annotation complete."
  echo ""
fi

# --- Pass 2: chr-prefixed tracks (SpliceAI, REVEL, AlphaMissense) ---
if [ ${#CHR_TRACKS[@]} -gt 0 ]; then
  PASS_LABEL="2/2"
  if [ ${#NOCHR_TRACKS[@]} -eq 0 ]; then
    PASS_LABEL="1/1"
  fi
  echo "=== Pass ${PASS_LABEL}: Annotating with SpliceAI, REVEL, AlphaMissense ==="

  # Write TOML for chr-prefixed tracks
  generate_chr_toml > "${WORK_DIR}/chr.toml"

  # Run vcfanno
  echo "  Running vcfanno with chr-prefixed tracks..."
  run_in --cpus 4 --memory 8g \
    "${VCFANNO_IMAGE}" \
    vcfanno -p 4 \
      "/genome/${SAMPLE}/vep/vcfanno_tmp/chr.toml" \
      "${CURRENT_VCF}" \
    > "${WORK_DIR}/pass2_output.vcf"

  CURRENT_VCF="/genome/${SAMPLE}/vep/vcfanno_tmp/pass2_output.vcf"
  echo "  Annotation complete."
  echo ""
elif [ ${#NOCHR_TRACKS[@]} -gt 0 ]; then
  # Only CADD was annotated, pass1 output is the final
  # Need plain VCF for the final compression step below
  run_in --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools view "${CURRENT_VCF}" \
    > "${WORK_DIR}/pass2_output.vcf"
  CURRENT_VCF="/genome/${SAMPLE}/vep/vcfanno_tmp/pass2_output.vcf"
fi

# --- Compress and index final output ---
# Built inside vcfanno_tmp/ and moved into place only when complete, so an
# interrupted run never leaves a partial _annotated.vcf.gz behind.
echo "=== Compressing and indexing output ==="
run_in --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bash -c "
    bcftools view -Oz -o /genome/${SAMPLE}/vep/vcfanno_tmp/final.vcf.gz \
      /genome/${SAMPLE}/vep/vcfanno_tmp/pass2_output.vcf && \
    bcftools index -t /genome/${SAMPLE}/vep/vcfanno_tmp/final.vcf.gz
  "

# --- REVEL check: a site the REVEL table lists must come back with INFO/REVEL ---
# bcftools reads the same table independently (by CHROM, POS, REF, ALT) on the
# biallelic SNVs of the output, restricted to missense consequences when the
# VCF carries VEP's CSQ. Any site the table holds that vcfanno left without a
# REVEL value means the table and the vcfanno configuration disagree.
if [[ " ${CHR_TRACKS[*]} " == *" revel "* ]]; then
  echo "=== Checking the REVEL annotation ==="
  MISSENSE_ONLY=""
  FINAL_HEADER=$(run_in "${BCFTOOLS_IMAGE}" bcftools view -h "/genome/${SAMPLE}/vep/vcfanno_tmp/final.vcf.gz")
  if grep -q '^##INFO=<ID=CSQ,' <<< "$FINAL_HEADER"; then
    MISSENSE_ONLY="-i 'INFO/CSQ~\"missense_variant\"'"
  fi
  REVEL_CHECK=$(run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" \
    bash -o pipefail -c "printf '##INFO=<ID=REVEL_TABLE,Number=1,Type=String,Description=\"REVEL table value (step 30 check)\">\n' > /tmp/revel_check.hdr
      bcftools view -m2 -M2 -v snps ${MISSENSE_ONLY} /genome/${SAMPLE}/vep/vcfanno_tmp/final.vcf.gz -Ou \
      | bcftools annotate -a $(cpath "$TRACK_REVEL") -c CHROM,POS,REF,ALT,REVEL_TABLE -h /tmp/revel_check.hdr -Ou \
      | bcftools query -i 'INFO/REVEL_TABLE!=\".\"' -f '%INFO/REVEL\n'" \
    | awk '{n++} $1 == "." {m++} END {printf "%d %d\n", n, m}')
  read -r REVEL_KNOWN REVEL_MISSING <<< "$REVEL_CHECK"
  echo "  Sites the REVEL table lists: ${REVEL_KNOWN}; without INFO/REVEL after vcfanno: ${REVEL_MISSING}"
  if [ "${REVEL_MISSING:-0}" -gt 0 ]; then
    echo "ERROR: ${REVEL_MISSING} of ${REVEL_KNOWN} sites in the REVEL table came back without INFO/REVEL." >&2
    echo "  The table's header or columns do not match what vcfanno expects; rebuild it as docs/00-reference-setup.md (REVEL v1.3) shows." >&2
    exit 1
  fi
fi

# Into the run's staging folder; cache_seal publishes both.
mv "${WORK_DIR}/final.vcf.gz.tbi" "${OUTPUT_FILE}.tbi"
mv "${WORK_DIR}/final.vcf.gz" "${OUTPUT_FILE}"
cache_seal

# --- Summary ---
echo ""
echo "=== vcfanno annotation complete ==="
echo "Output: indexed annotated VCF"
echo ""
echo "Annotation tracks applied:"
for name in "${APPLIED_NAMES[@]}"; do
  echo "  - ${name}"
done

# Count variants in output
VARIANT_COUNT=$(run_in \
  "${BCFTOOLS_IMAGE}" \
  bcftools view -H "$(cpath "$OUTPUT_FILE")" \
  2>/dev/null | wc -l || echo "0")
echo ""
echo "Total variants in output: ${VARIANT_COUNT}"
echo ""
echo "Query examples (replace annotated.vcf.gz with the output VCF):"
echo "  # Variants with CADD PHRED >= 20 (top 1% most deleterious):"
echo "  bcftools view -i 'INFO/CADD_PHRED>=20' annotated.vcf.gz | head"
echo ""
echo "  # Variants with high SpliceAI score (>= 0.5):"
printf '%s\n' "  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SpliceAI\n' -i 'INFO/SpliceAI!=\".\"' annotated.vcf.gz | head"
echo ""
echo "  # AlphaMissense likely pathogenic variants:"
printf '%s\n' "  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AM_pathogenicity\t%INFO/AM_class\n' -i 'INFO/AM_class=\"likely_pathogenic\"' annotated.vcf.gz | head"
