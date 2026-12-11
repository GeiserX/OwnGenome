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
validate_sample "$SAMPLE"


SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
VEP_DIR="${SAMPLE_DIR}/vep"
ANNOT_DIR="${GENOME_DIR}/annotations"
OUTPUT_FILE="${VEP_DIR}/${SAMPLE}_annotated.vcf.gz"

echo "=== vcfanno Annotation: ${SAMPLE} ==="

# The bcftools image ships bcftools only (no bgzip, no tabix), so every
# compression below is `bcftools view -Oz` and every index `bcftools index -t`.

# --- Find VEP input (compressed or uncompressed) ---
# The file step 13's run wrote is the input, whatever the times say
# (docs/design/cache-keys.md, "Operating assumptions", rule 1). Step 13 writes
# _vep.vcf.gz and removes _vep.vcf, so a _vep.vcf on disk was written after
# its last run (by an earlier version of step 13, or put there): it is the
# input, and this step makes _vep.vcf.gz from it (below). An empty
# _vep.vcf.gz (left by an older version of this step) is no input.
VEP_VCF_PLAIN="${VEP_DIR}/${SAMPLE}_vep.vcf"
VEP_VCF_GZ="${VEP_DIR}/${SAMPLE}_vep.vcf.gz"
if [ -f "$VEP_VCF_PLAIN" ]; then
  VEP_SRC="$VEP_VCF_PLAIN"
elif [ -s "$VEP_VCF_GZ" ]; then
  VEP_SRC="$VEP_VCF_GZ"
else
  echo "ERROR: VEP-annotated VCF not found." >&2
  echo "  Expected: ${VEP_DIR}/${SAMPLE}_vep.vcf[.gz]" >&2
  echo "  Run step 13 (VEP annotation) first." >&2
  exit 1
fi

# --- Discover available annotation tracks ---
# CADD (no chr prefix)
CADD_SNV="${ANNOT_DIR}/whole_genome_SNVs.tsv.gz"
CADD_INDEL="${ANNOT_DIR}/gnomad.genomes.r4.0.indel.tsv.gz"
# SpliceAI (chr prefix). Illumina publishes raw and masked score files; either
# set works. Raw is used when present and indexed, masked otherwise.
_spliceai_file() {
  local kind="$1" set
  for set in raw masked; do
    if [ -f "${ANNOT_DIR}/spliceai_scores.${set}.${kind}.hg38.vcf.gz" ] && \
       [ -f "${ANNOT_DIR}/spliceai_scores.${set}.${kind}.hg38.vcf.gz.tbi" ]; then
      echo "${ANNOT_DIR}/spliceai_scores.${set}.${kind}.hg38.vcf.gz"
      return
    fi
  done
  echo "${ANNOT_DIR}/spliceai_scores.raw.${kind}.hg38.vcf.gz"
}
SPLICEAI_SNV=$(_spliceai_file snv)
SPLICEAI_INDEL=$(_spliceai_file indel)
# REVEL (chr prefix)
REVEL="${ANNOT_DIR}/revel_grch38.tsv.gz"
# AlphaMissense (chr prefix)
ALPHAMISSENSE="${ANNOT_DIR}/AlphaMissense_hg38.tsv.gz"

# Skip only if a previous run left a complete output made from this VEP output
# with these images and these annotation tracks, by content
# (scripts/lib/cache.sh): a re-run of step 13, a track added, removed or
# replaced (even under the same name, size and time) rebuilds it.
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1
# The tracks used below, ROLE=FILE: each one whose file and index are there
# (the test each track passes below), ROLE= for one that is not.
TRACKS=()
for track in "cadd_snv=${CADD_SNV}" "cadd_indel=${CADD_INDEL}" "spliceai_snv=${SPLICEAI_SNV}" \
  "spliceai_indel=${SPLICEAI_INDEL}" "revel=${REVEL}" "alphamissense=${ALPHAMISSENSE}"; do
  if [ -f "${track#*=}" ] && [ -f "${track#*=}.tbi" ]; then TRACKS+=("$track"); else TRACKS+=("${track%%=*}="); fi
done
# vcfanno_run VEP_VCF: declare this run, from that VEP output.
vcfanno_run() {
  cache_step 30
  cache_image "$VCFANNO_IMAGE"
  cache_image "$BCFTOOLS_IMAGE"
  cache_in vep "$1"
  local track
  for track in "${TRACKS[@]}"; do cache_res_opt "${track%%=*}" "${track#*=}"; done
  cache_out vcf "$OUTPUT_FILE"
  cache_out vcf_index "${OUTPUT_FILE}.tbi"
}
# old_vcfanno_done: the check from before receipts, which adopts an output it
# would have skipped once (docs/design/cache-keys.md): complete, indexed,
# newer than its input and readable by bcftools.
old_vcfanno_done() {
  [ -s "$OUTPUT_FILE" ] && [ -f "${OUTPUT_FILE}.tbi" ] && [ "$OUTPUT_FILE" -nt "$VEP_SRC" ] &&
    run_in "${BCFTOOLS_IMAGE}" bcftools view -h "/genome/${SAMPLE}/vep/${SAMPLE}_annotated.vcf.gz" > /dev/null 2>&1
}
# A plain VEP output is compressed once, keyed on it by content: the
# compressed copy is remade only when the plain file changed, whatever the
# times say. Its check from before receipts (the copy is there and not older
# than the plain file) adopts a copy made by an earlier version once.
old_vep_compressed() { [ -s "$VEP_VCF_GZ" ] && [ ! "$VEP_VCF_PLAIN" -nt "$VEP_VCF_GZ" ]; }
if [ "$VEP_SRC" = "$VEP_VCF_PLAIN" ]; then
  cache_step 30
  cache_image "$BCFTOOLS_IMAGE"
  cache_in vep_plain "$VEP_VCF_PLAIN"
  cache_out vep_gz "$VEP_VCF_GZ"
  echo "Input VCF: ${VEP_VCF_PLAIN}"
  if cache_current old_vep_compressed; then
    echo "Compressed copy already made from it: ${VEP_VCF_GZ}"
  else
    echo "Compressing VEP output..."
    rm -f "$VEP_VCF_GZ" "${VEP_VCF_GZ}.tbi"
    run_in --cpus 2 --memory 2g \
      "${BCFTOOLS_IMAGE}" \
      bash -c "bcftools view -Oz -o /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz.tmp \
          /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf && \
        mv /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz.tmp /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"
    cache_seal
  fi
fi
# The run reads the compressed copy, through its index, so both are made
# before the check takes the key (which covers the index beside each input).
VEP_VCF="$VEP_VCF_GZ"
if [ ! -f "${VEP_VCF}.tbi" ] || [ "$VEP_VCF" -nt "${VEP_VCF}.tbi" ]; then
  echo "Indexing VEP VCF..."
  run_in --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools index -f -t "/genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"
fi
vcfanno_run "$VEP_VCF"
if cache_current old_vcfanno_done; then
  echo "Output already exists, made from ${VEP_SRC} with these tracks: ${OUTPUT_FILE}"
  cache_kept
  echo "Skipping. Delete the file to re-run."
  exit 0
fi
rm -f "$OUTPUT_FILE" "${OUTPUT_FILE}.tbi"

echo "Input VCF (indexed): ${VEP_VCF}"


NOCHR_TRACKS=()   # Tracks that use bare chromosome names (1, 2, 3)
CHR_TRACKS=()     # Tracks that use chr-prefixed names (chr1, chr2, chr3)
APPLIED_NAMES=()  # Human-readable names for summary

# Check CADD SNVs
if [ -f "$CADD_SNV" ] && [ -f "${CADD_SNV}.tbi" ]; then
  NOCHR_TRACKS+=("cadd_snv")
  APPLIED_NAMES+=("CADD SNVs")
  echo "  Found: CADD SNVs (whole_genome_SNVs.tsv.gz)"
else
  echo "  Skipping: CADD SNVs (not found at ${CADD_SNV})"
fi

# Check CADD indels
if [ -f "$CADD_INDEL" ] && [ -f "${CADD_INDEL}.tbi" ]; then
  NOCHR_TRACKS+=("cadd_indel")
  APPLIED_NAMES+=("CADD indels")
  echo "  Found: CADD indels (gnomad.genomes.r4.0.indel.tsv.gz)"
else
  echo "  Skipping: CADD indels (not found at ${CADD_INDEL})"
fi

# Check SpliceAI SNVs
if [ -f "$SPLICEAI_SNV" ] && [ -f "${SPLICEAI_SNV}.tbi" ]; then
  CHR_TRACKS+=("spliceai_snv")
  APPLIED_NAMES+=("SpliceAI SNVs ($(basename "$SPLICEAI_SNV"))")
  echo "  Found: SpliceAI SNVs ($(basename "$SPLICEAI_SNV"))"
else
  echo "  Skipping: SpliceAI SNVs (not found at ${SPLICEAI_SNV})"
fi

# Check SpliceAI indels
if [ -f "$SPLICEAI_INDEL" ] && [ -f "${SPLICEAI_INDEL}.tbi" ]; then
  CHR_TRACKS+=("spliceai_indel")
  APPLIED_NAMES+=("SpliceAI indels ($(basename "$SPLICEAI_INDEL"))")
  echo "  Found: SpliceAI indels ($(basename "$SPLICEAI_INDEL"))"
else
  echo "  Skipping: SpliceAI indels (not found at ${SPLICEAI_INDEL})"
fi

if [ -f "$REVEL" ] && [ -f "${REVEL}.tbi" ]; then
  "${PGP_ROOT}/bin/check_revel_header.sh" "$REVEL"
  CHR_TRACKS+=("revel")
  APPLIED_NAMES+=("REVEL")
  echo "  Found: REVEL"
else
  echo "  Skipping: REVEL (not found at ${REVEL})"
fi

# Check AlphaMissense
if [ -f "$ALPHAMISSENSE" ] && [ -f "${ALPHAMISSENSE}.tbi" ]; then
  CHR_TRACKS+=("alphamissense")
  APPLIED_NAMES+=("AlphaMissense")
  echo "  Found: AlphaMissense"
else
  echo "  Skipping: AlphaMissense (not found at ${ALPHAMISSENSE})"
fi

# Exit gracefully if nothing to annotate
if [ ${#NOCHR_TRACKS[@]} -eq 0 ] && [ ${#CHR_TRACKS[@]} -eq 0 ]; then
  echo ""
  echo "No annotation databases found in ${ANNOT_DIR}/."
  echo "Download them as described in docs/00-reference-setup.md and docs/30-vcfanno.md."
  echo "Copying VEP output as-is."
  # Data first, index second, so the index is never older than the VCF.
  cp "${VEP_VCF}" "${OUTPUT_FILE}.tmp"
  cp "${VEP_VCF}.tbi" "${OUTPUT_FILE}.tbi.tmp"
  mv "${OUTPUT_FILE}.tmp" "${OUTPUT_FILE}"
  mv "${OUTPUT_FILE}.tbi.tmp" "${OUTPUT_FILE}.tbi"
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
file="/genome/annotations/whole_genome_SNVs.tsv.gz"
columns=[6]
names=["CADD_PHRED"]
ops=["max"]

'
        ;;
      cadd_indel)
        toml+='[[annotation]]
file="/genome/annotations/gnomad.genomes.r4.0.indel.tsv.gz"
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
file="/genome/annotations/'"$(basename "$SPLICEAI_SNV")"'"
fields=["SpliceAI"]
names=["SpliceAI"]
ops=["self"]

'
        ;;
      spliceai_indel)
        toml+='[[annotation]]
file="/genome/annotations/'"$(basename "$SPLICEAI_INDEL")"'"
fields=["SpliceAI"]
names=["SpliceAI_indel"]
ops=["self"]

'
        ;;
      revel)
        toml+='[[annotation]]
file="/genome/annotations/revel_grch38.tsv.gz"
columns=[5]
names=["REVEL"]
ops=["max"]

'
        ;;
      alphamissense)
        toml+='[[annotation]]
file="/genome/annotations/AlphaMissense_hg38.tsv.gz"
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
CURRENT_VCF="/genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"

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
      | bcftools annotate -a /genome/annotations/revel_grch38.tsv.gz -c CHROM,POS,REF,ALT,REVEL_TABLE -h /tmp/revel_check.hdr -Ou \
      | bcftools query -i 'INFO/REVEL_TABLE!=\".\"' -f '%CHROM:%POS:%REF:%ALT\t%INFO/REVEL\n'" \
    | awk -F'\t' '{n++} $2 == "." {m++; if (!ex) ex = $1} END {printf "%d %d %s\n", n, m, ex}')
  read -r REVEL_KNOWN REVEL_MISSING REVEL_EXAMPLE <<< "$REVEL_CHECK"
  echo "  Sites the REVEL table lists: ${REVEL_KNOWN}; without INFO/REVEL after vcfanno: ${REVEL_MISSING}"
  if [ "${REVEL_MISSING:-0}" -gt 0 ]; then
    echo "ERROR: ${REVEL_MISSING} of ${REVEL_KNOWN} sites listed in ${REVEL} came back without INFO/REVEL (first: ${REVEL_EXAMPLE})." >&2
    echo "  The table's header or columns do not match what vcfanno expects; rebuild it as docs/00-reference-setup.md (REVEL v1.3) shows." >&2
    exit 1
  fi
fi

mv "${WORK_DIR}/final.vcf.gz.tbi" "${OUTPUT_FILE}.tbi.tmp"
mv "${WORK_DIR}/final.vcf.gz" "${OUTPUT_FILE}"
mv "${OUTPUT_FILE}.tbi.tmp" "${OUTPUT_FILE}.tbi"
cache_seal

# --- Summary ---
echo ""
echo "=== vcfanno annotation complete ==="
echo "Output: ${OUTPUT_FILE}"
echo ""
echo "Annotation tracks applied:"
for name in "${APPLIED_NAMES[@]}"; do
  echo "  - ${name}"
done

# Count variants in output
VARIANT_COUNT=$(run_in \
  "${BCFTOOLS_IMAGE}" \
  bcftools view -H "/genome/${SAMPLE}/vep/${SAMPLE}_annotated.vcf.gz" \
  2>/dev/null | wc -l || echo "0")
echo ""
echo "Total variants in output: ${VARIANT_COUNT}"
echo ""
echo "Query examples:"
echo "  # Variants with CADD PHRED >= 20 (top 1% most deleterious):"
echo "  bcftools view -i 'INFO/CADD_PHRED>=20' ${OUTPUT_FILE} | head"
echo ""
echo "  # Variants with high SpliceAI score (>= 0.5):"
echo "  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SpliceAI\n' -i 'INFO/SpliceAI!=\".\"' ${OUTPUT_FILE} | head"
echo ""
echo "  # AlphaMissense likely pathogenic variants:"
echo "  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AM_pathogenicity\t%INFO/AM_class\n' -i 'INFO/AM_class=\"likely_pathogenic\"' ${OUTPUT_FILE} | head"
