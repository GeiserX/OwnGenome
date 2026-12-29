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
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare OUTPUT_FILE VEP_IN CADD_SNV CADD_INDEL SPLICEAI_SNV SPLICEAI_INDEL REVEL ALPHAMISSENSE
validate_sample "$SAMPLE"

SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
VEP_DIR="${SAMPLE_DIR}/vep"
ANNOT_DIR="${GENOME_DIR}/annotations"
RESULT="${VEP_DIR}/${SAMPLE}_annotated.vcf.gz"
RUN_FILE="${VEP_DIR}/${SAMPLE}_annotated.run"
cache_at OUTPUT_FILE "$RESULT"

echo "=== vcfanno Annotation: ${SAMPLE} ==="

# The bcftools image ships bcftools only (no bgzip, no tabix), so every
# compression below is `bcftools view -Oz` and every index `bcftools index -t`.

# Files of this run only, removed however it ends.
NEW_TBI="" WORK_DIR=""
cleanup() {
  rm -f ${NEW_TBI:+"$NEW_TBI"} "${VEP_VCF}.tmp"
  [ -z "$WORK_DIR" ] || rm -rf "$WORK_DIR"
  cache_end
}

# --- Find VEP input (compressed or uncompressed) ---
# Step 13 writes _vep.vcf.gz. A _vep.vcf is from an earlier version of step 13 or
# was put there. Alone it is the input, and this step makes _vep.vcf.gz from it.
# With both, no time says which one counts: a restored file or a cached pipeline
# run can have any. So they must hold the same.
VEP_VCF_PLAIN="${VEP_DIR}/${SAMPLE}_vep.vcf"
VEP_VCF="${VEP_DIR}/${SAMPLE}_vep.vcf.gz"
trap cleanup EXIT
# pack: write the compressed copy of _vep.vcf to _vep.vcf.gz.tmp.
pack() {
  run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    bcftools view -Oz -o "/genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz.tmp" "/genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf" \
    && gzip -t "${VEP_VCF}.tmp" && return 0
  echo "ERROR: ${VEP_VCF_PLAIN} was not compressed." >&2
  exit 1
}
# body FILE: every record whole, the column names, and the CSQ line, which gives
# the order of the fields in CSQ. The other ## lines name the runs that wrote the
# file. A file that cannot be read to its end is never the same as another one.
body() { gzip -cdf "$1" | LC_ALL=C awk '!/^##/ || /^##INFO=<ID=CSQ,/' || echo "cannot read $1"; }
# same_vep: both files hold the same. bcftools can write a number in another way
# (0.50 as 0.5), so when the text differs, the copy this step would make of
# _vep.vcf is compared.
same_vep() {
  ! cmp -s <(body "$VEP_VCF_PLAIN") <(body "$VEP_VCF") || return 0
  pack
  cmp -s <(body "${VEP_VCF}.tmp") <(body "$VEP_VCF")
}
if [ -s "$VEP_VCF" ]; then
  if [ -s "$VEP_VCF_PLAIN" ]; then
    if ! gzip -t "$VEP_VCF"; then
      echo "ERROR: ${VEP_VCF} is damaged: gzip cannot read it to its end." >&2
      echo "  Run step 13 again. Or, if ${VEP_VCF_PLAIN} is the right annotation, delete the damaged file and run this step again." >&2
      exit 1
    fi
    if ! same_vep; then
      echo "ERROR: ${VEP_VCF_PLAIN} and ${VEP_VCF} do not hold the same records and annotation." >&2
      echo "  Step 13 writes the .vcf.gz; the .vcf is from an earlier version of it, or was put there." >&2
      echo "  Nothing says which one to annotate. Move the other one away and run this step again." >&2
      exit 1
    fi
  fi
  echo "Input VCF: ${VEP_VCF}"
elif [ -s "$VEP_VCF_PLAIN" ]; then
  echo "Input VCF: ${VEP_VCF_PLAIN}"
  echo "Compressing VEP output..."
  pack
  mv -f "${VEP_VCF}.tmp" "$VEP_VCF"
else
  echo "ERROR: VEP-annotated VCF not found." >&2
  echo "  Expected: ${VEP_DIR}/${SAMPLE}_vep.vcf[.gz]" >&2
  echo "  Run step 13 (VEP annotation) first." >&2
  exit 1
fi

# An index does not say which file it is of, so each run makes it (seconds) and
# keeps the one there when that is whole and the same. The right one keeps its
# time, which og compares for a result from before receipts.
NEW_TBI=$(mktemp)
if ! run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    bash -c "bcftools index -f -t -o /tmp/vep.tbi /genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz && cat /tmp/vep.tbi" > "$NEW_TBI" \
  || [ ! -s "$NEW_TBI" ] || ! gzip -t "$NEW_TBI"; then
  echo "ERROR: ${VEP_VCF} was not indexed." >&2
  exit 1
fi
if ! gzip -t "${VEP_VCF}.tbi" 2> /dev/null || ! cmp -s <(gzip -cd "$NEW_TBI") <(gzip -cd "${VEP_VCF}.tbi"); then
  echo "Indexing VEP VCF..."
  run_in --cpus 2 --memory 2g \
    "${BCFTOOLS_IMAGE}" \
    bcftools index -f -t "/genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"
fi

echo "Input VCF (indexed): ${VEP_VCF}"
cache_at VEP_IN "$VEP_VCF"

# --- Discover available annotation tracks ---
# table VAR FILE: FILE is the score table of VAR, when it is there with its index.
TABLES=()
table() {
  if [ -f "$2" ] && [ -f "${2}.tbi" ]; then cache_at "$1" "$2"; TABLES+=("$2"); else cache_at "$1" ""; fi
}
# CADD (no chr prefix)
table CADD_SNV "${ANNOT_DIR}/whole_genome_SNVs.tsv.gz"
table CADD_INDEL "${ANNOT_DIR}/gnomad.genomes.r4.0.indel.tsv.gz"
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
table SPLICEAI_SNV "$(_spliceai_file snv)"
table SPLICEAI_INDEL "$(_spliceai_file indel)"
# REVEL (chr prefix)
table REVEL "${ANNOT_DIR}/revel_grch38.tsv.gz"
# AlphaMissense (chr prefix)
table ALPHAMISSENSE "${ANNOT_DIR}/AlphaMissense_hg38.tsv.gz"

# --- Skip a finished result of this VEP output and these score tables ---
# Where og keeps the digest of every table from run to run, the receipt decides
# (scripts/lib/cache.sh). Elsewhere (a network disk) each run would read up to
# 175 GB of tables only to skip, so <sample>_annotated.run does: it names the tables
# there were, with the size, the time and the first and last MiB of each and of its
# index. A table changed only between its ends is then not seen.
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
BY_CONTENT=1
for f in ${TABLES[@]+"${TABLES[@]}"}; do "$(og_bin)" cache memo "$f" || BY_CONTENT=""; done
run_key() {
  printf 'recipe=%s vcfanno=%s bcftools=%s\n' "$CACHE_RECIPE" "$VCFANNO_IMAGE" "$BCFTOOLS_IMAGE"
  for f in ${TABLES[@]+"${TABLES[@]}"}; do input_stamp "$f" "${f}.tbi" || return 1; done
}
RUN_KEY=$(run_key) || exit 1
# old_result: a finished file with the calls and the VEP annotation of the input,
# whatever its time says (a cached pipeline run puts back an earlier VEP file with
# its old time), and the record names these tables when there is one.
old_result() {
  [ -s "$OUTPUT_FILE" ] && [ -f "${OUTPUT_FILE}.tbi" ] \
    && run_in "$BCFTOOLS_IMAGE" bcftools view -h "$(cpath "$OUTPUT_FILE")" > /dev/null 2>&1 \
    && same_calls "$VEP_IN" "$OUTPUT_FILE" || return 1
  [ ! -e "$RUN_FILE" ] || made_from "$RUN_FILE" "$RUN_KEY" "$OUTPUT_FILE"
}
SKIP=""
if [ -n "$BY_CONTENT" ]; then
  if [ ${#TABLES[@]} -gt 0 ] && [ ! -e "${RESULT}.ogkey" ]; then
    echo "The score tables are checked by content. og reads each one whole the first time ($(du -chL "${TABLES[@]}" | tail -n 1 | cut -f 1) together), which can take long; later runs do not."
  fi
  cache_step 30 annotate
  cache_need vep "$VEP_VCF" 'vep#.tbi' "${VEP_VCF}.tbi"
  cache_image "$VCFANNO_IMAGE"
  cache_image "$BCFTOOLS_IMAGE"
  if cache_current old_result; then SKIP=1; fi
else
  for v in OUTPUT_FILE VEP_IN CADD_SNV CADD_INDEL SPLICEAI_SNV SPLICEAI_INDEL REVEL ALPHAMISSENSE; do printf -v "$v" '%s' "$(cache_path "$v")"; done
  if old_result; then
    SKIP=1
    if [ -e "$RUN_FILE" ]; then echo "Score tables not read again: each has the same size, time, first and last MiB as when this result was made."
    else CACHE_KEPT=unknown; fi
  fi
fi
if [ -n "$SKIP" ]; then
  echo "Output already exists and holds the calls of ${VEP_VCF}: ${RESULT}"
  KEPT_TIME="it can take an hour"
  [ -e "$RUN_FILE" ] || KEPT_FITS="${RESULT} holds the calls of this VEP file, but nothing says which score tables it was made with."
  cache_kept kept_note 30-vcfanno.sh "$RESULT" "$RESULT" ""
  echo "Skipping. Delete the file to re-run."
  exit 0
fi
[ ! -s "$RESULT" ] || echo "The existing ${RESULT} is not known to come from ${VEP_VCF} and these score tables: annotating again."
rm -f "$RESULT" "${RESULT}.tbi" "${RESULT}.ogkey" "${RESULT}.tbi.ogkey" "$RUN_FILE"
# finished: publish the result with its receipt, and write its record.
finished() {
  [ -z "$BY_CONTENT" ] || cache_seal
  record_made "$RUN_FILE" "$RUN_KEY" "$RESULT"
}

NOCHR_TRACKS=()   # Tracks that use bare chromosome names (1, 2, 3)
CHR_TRACKS=()     # Tracks that use chr-prefixed names (chr1, chr2, chr3)
APPLIED_NAMES=()  # Human-readable names for summary

# Check CADD SNVs
if [ -n "$CADD_SNV" ]; then
  NOCHR_TRACKS+=("cadd_snv")
  APPLIED_NAMES+=("CADD SNVs")
  echo "  Found: CADD SNVs (whole_genome_SNVs.tsv.gz)"
else
  echo "  Skipping: CADD SNVs (not found at ${ANNOT_DIR}/whole_genome_SNVs.tsv.gz)"
fi

# Check CADD indels
if [ -n "$CADD_INDEL" ]; then
  NOCHR_TRACKS+=("cadd_indel")
  APPLIED_NAMES+=("CADD indels")
  echo "  Found: CADD indels (gnomad.genomes.r4.0.indel.tsv.gz)"
else
  echo "  Skipping: CADD indels (not found at ${ANNOT_DIR}/gnomad.genomes.r4.0.indel.tsv.gz)"
fi

# Check SpliceAI SNVs
if [ -n "$SPLICEAI_SNV" ]; then
  CHR_TRACKS+=("spliceai_snv")
  APPLIED_NAMES+=("SpliceAI SNVs ($(basename "$SPLICEAI_SNV"))")
  echo "  Found: SpliceAI SNVs ($(basename "$SPLICEAI_SNV"))"
else
  echo "  Skipping: SpliceAI SNVs (not found at ${ANNOT_DIR}/spliceai_scores.raw.snv.hg38.vcf.gz)"
fi

# Check SpliceAI indels
if [ -n "$SPLICEAI_INDEL" ]; then
  CHR_TRACKS+=("spliceai_indel")
  APPLIED_NAMES+=("SpliceAI indels ($(basename "$SPLICEAI_INDEL"))")
  echo "  Found: SpliceAI indels ($(basename "$SPLICEAI_INDEL"))"
else
  echo "  Skipping: SpliceAI indels (not found at ${ANNOT_DIR}/spliceai_scores.raw.indel.hg38.vcf.gz)"
fi

if [ -n "$REVEL" ]; then
  "${PGP_ROOT}/bin/check_revel_header.sh" "$REVEL"
  CHR_TRACKS+=("revel")
  APPLIED_NAMES+=("REVEL")
  echo "  Found: REVEL"
else
  echo "  Skipping: REVEL (not found at ${ANNOT_DIR}/revel_grch38.tsv.gz)"
fi

# Check AlphaMissense
if [ -n "$ALPHAMISSENSE" ]; then
  CHR_TRACKS+=("alphamissense")
  APPLIED_NAMES+=("AlphaMissense")
  echo "  Found: AlphaMissense"
else
  echo "  Skipping: AlphaMissense (not found at ${ANNOT_DIR}/AlphaMissense_hg38.tsv.gz)"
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
  finished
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
        # The table has one row per amino-acid change, with no transcript
        # column, so INFO/REVEL is the highest score over every transcript in
        # which the variant is missense, not the ranked transcript's score.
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
finished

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
