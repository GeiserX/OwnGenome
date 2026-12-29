#!/usr/bin/env bash
# Mitochondrial Haplogroup — Determine maternal lineage from mtDNA variants,
# and check the mtDNA for a second person's reads (contamination)
# Input: step 20's Mutect2 chrM calls (mito/<sample>_chrM_filtered.vcf.gz)
#        when they exist, else the chrM records of the step 03 VCF
# Output: mito/<sample>_haplogroup.txt (haplogrep3), and with the Mutect2
#         calls mito/<sample>_haplocheck.txt and _haplocheck.raw.txt
#         (haplocheck); mito/<sample>_chrM.fasta,
#         the sample's mtDNA sequence, the file YFull's mtDNA analysis reads
#         (docs/12-mito-haplogroup.md lists the routes; nothing is uploaded)
#
# Mutect2 in mitochondrial mode is the caller made for chrM: it reports each
# allele's fraction. haplogrep3 keeps heterozygous calls with FORMAT/AF >= 0.9;
# haplocheck uses the heteroplasmies to look for two haplogroups mixed in one
# sample. DeepVariant calls chrM as a diploid nuclear contig, so its calls are
# the fallback, without the contamination check.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
require_image HAPLOGREP3_IMAGE HAPLOCHECK_IMAGE BCFTOOLS_IMAGE
VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
MUTECT2="${GENOME_DIR}/${SAMPLE}/mito/${SAMPLE}_chrM_filtered.vcf.gz"
OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/mito"
CHRM="${OUTPUT_DIR}/${SAMPLE}_chrM_for_haplogroup.vcf.gz"
CHECK="${OUTPUT_DIR}/${SAMPLE}_haplocheck.txt"
FASTA="${OUTPUT_DIR}/${SAMPLE}_chrM.fasta"
BAM="${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"

echo "=== Mitochondrial Haplogroup: ${SAMPLE} ==="
mkdir -p "$OUTPUT_DIR"
rm -f "$CHECK" "${CHECK%.txt}.html" "${CHECK%.txt}.raw.txt" "$FASTA" "${OUTPUT_DIR}/${SAMPLE}_haplogroup.txt"

# Step 1: the chrM calls haplogrep3 reads
if [ -f "$MUTECT2" ]; then
  SOURCE=Mutect2
  echo "Input: Mutect2 chrM calls of step 20 (${MUTECT2})"
  # Split only after recovering the per-ALT filter mask from the raw VCF.
  # shellcheck disable=SC2016  # The container bash expands $1 and $2.
  run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/scripts/lib/mito-pass-alleles.awk:/mito-pass-alleles.awk:ro" \
    "${BCFTOOLS_IMAGE}" bash -euo pipefail -c \
    'gzip -dc "$1" | awk -f /mito-pass-alleles.awk | bcftools norm --no-version -m-any -Ou \
       | bcftools view --no-version -i "INFO/OG_MITO_PASS=1" -Ou \
       | bcftools annotate --no-version -x INFO/OG_MITO_PASS -Oz -o "$2" && bcftools index -f -t "$2"' \
    _ "$(cpath "$MUTECT2")" "$(cpath "$CHRM")"
elif [ -f "$VCF" ]; then
  # A chip (array) export from chip-to-vcf.sh types too few chrM positions
  # for a haplogroup or a sequence (docs/chip-data-guide.md): skip the step.
  CHIP=$( { gzip -dc "$VCF" 2>/dev/null || true; } \
    | awk '!/^##/ { exit } $0 == "##source=OwnGenome-chip-to-vcf" { f = 1 } END { print f + 0 }')
  if [ "$CHIP" != 0 ]; then
    echo "Skipped: ${VCF} is a chip (array) export, which types too few chrM positions for a haplogroup."
    echo "For a haplogroup from chip data, see docs/chip-data-guide.md."
    exit 0
  fi
  SOURCE=DeepVariant
  # shellcheck source=lib/companion-input.sh
  . "$(dirname "$0")/lib/companion-input.sh"
  trap cleanup_input_validation EXIT
  prepare_region_vcf "$VCF" "$OUTPUT_DIR"
  echo "Input: chrM of the step 03 VCF (${VCF}); run scripts/20-mtoolbox.sh first for Mutect2's chrM calls and the contamination check"
  # shellcheck disable=SC2016  # The container bash expands $1 and $2.
  run_in --cpus 1 --memory 1g "${BCFTOOLS_IMAGE}" bash -euo pipefail -c \
    'bcftools view --no-version -r chrM "$1" -Oz -o "$2" && bcftools index -f -t "$2"' \
    _ "$(cpath "$CHECKED_VCF")" "$(cpath "$CHRM")"
else
  echo "ERROR: no chrM calls: neither ${MUTECT2} (step 20) nor ${VCF} (step 03)" >&2
  exit 1
fi

# Step 2: Run haplogrep3
# The image has no entrypoint; haplogrep3 is on PATH.
# Its wrapper starts Java with -Xmx10G whatever the container's memory, and
# only _JAVA_OPTIONS, which the JVM reads after the command line, overrides it.
# haplocheck's wrapper sets no heap, so JAVA_TOOL_OPTIONS gives it one.
echo "Classifying haplogroup..."
run_in \
  --cpus 2 --memory 2g -e _JAVA_OPTIONS="$(jvm_opts 2g)" \
  "${HAPLOGREP3_IMAGE}" \
  haplogrep3 classify \
    --tree phylotree-fu-rcrs@1.2 \
    --hetLevel 0.9 \
    --input "$(cpath "$CHRM")" \
    --output "/genome/${SAMPLE}/mito/${SAMPLE}_haplogroup.txt" \
    --extend-report

# Step 3: contamination, from the allele fractions Mutect2 reports
if [ "$SOURCE" = Mutect2 ]; then
  echo "Checking for contamination (haplocheck)..."
  run_in --cpus 1 --memory 2g -e JAVA_TOOL_OPTIONS="$(jvm_opts 2g)" "${HAPLOCHECK_IMAGE}" \
    haplocheck --raw --out "$(cpath "$CHECK")" "$(cpath "$CHRM")"
  [ -s "$CHECK" ] || { echo "ERROR: haplocheck wrote no report (${CHECK})" >&2; exit 1; }
fi

# Step 4: the mtDNA sequence as FASTA: the reference chrM (the rCRS in GRCh38)
# with the sample's majority alleles: Mutect2 calls at an allele fraction of
# 0.5 or more, or the haploid or homozygous ALT calls of the step 03 VCF (-H A:
# the ALT of a kept call, never an IUPAC code). chrM is cut out of the
# reference through its .fai. A position without a call reads as the
# reference only where the BAM has 10 or more reads over it: every other
# position is N (bcftools mpileup's depth, mito-depth-mask.awk), so an
# uncovered base is not written as an observed rCRS base. Without the BAM the
# depth is not known, and a position without a call reads as the reference
# whether it was read or not: the record itself says so, named
# <sample>_chrM_reference_filled, so the label travels with the file. With
# no call to apply (no record, only
# no-calls, or no majority allele) there is no FASTA.
read -r MLEN MOFF MLB MLW < <(awk -F'\t' '$1 == "chrM" { print $2, $3, $4, $5 }' "${REF_FASTA}.fai" 2>/dev/null) || true
if [ -n "${MLEN:-}" ] && [ -f "$REF_FASTA" ]; then
  echo "Writing the mtDNA sequence (FASTA)..."
  if [ "$SOURCE" = Mutect2 ]; then KEEP='FMT/AF>=0.5'; else KEEP='GT="A" || GT="AA"'; fi
  BAM_C=""
  FASTA_ID="${SAMPLE}_chrM"
  if [ -f "$BAM" ]; then
    BAM_C=$(cpath "$BAM")
    echo "  positions with fewer than 10 reads in ${BAM} are written as N"
  else
    FASTA_ID="${SAMPLE}_chrM_reference_filled read depth unknown (no BAM): a position without a call is the reference base, whether reads covered it or not"
    echo "  WARNING: no BAM (${BAM}): positions without a call read as the reference, whether the reads covered them or not; the record is named ${SAMPLE}_chrM_reference_filled"
  fi
  run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/scripts/lib/mito-depth-mask.awk:/mito-depth-mask.awk:ro" \
    "${BCFTOOLS_IMAGE}" bash -euo pipefail -c \
    '{ echo ">chrM"; dd if="$1" bs=1 skip="$2" count="$3" status=none; } > "$4.ref.fa"
     if [ "$(bcftools view -H -i "$5" "$6" | wc -l)" -eq 0 ]; then
       echo "mtDNA FASTA: not written (no chrM call to apply in $6: no record, only no-calls, or no majority allele)"; rm -f "$4.ref.fa"; exit 0
     fi
     mask=()
     if [ -n "$8" ]; then
       bcftools mpileup --no-version -f "$1" -r chrM -q 20 -Q 10 -B -a FORMAT/DP -Ou "$8" \
         | bcftools query -f "%POS\t[%DP]\n" \
         | awk -v len="$9" -v min=10 -v chrom=chrM -f /mito-depth-mask.awk > "$4.mask.bed"
       mask=(--mask "$4.mask.bed")
     fi
     bcftools consensus -f "$4.ref.fa" ${mask[@]+"${mask[@]}"} -H A -i "$5" "$6" | awk -v n="$7" "NR == 1 { print \">\" n; next } 1" > "$4"
     rm -f "$4.ref.fa" "$4.mask.bed"' \
    _ "$REF_FASTA_C" "$MOFF" "$((MLEN + (MLEN + MLB - 1) / MLB * (MLW - MLB)))" "$(cpath "$FASTA")" "$KEEP" \
    "$(cpath "$CHRM")" "$FASTA_ID" "$BAM_C" "$MLEN"
else
  echo "mtDNA FASTA: not written (no chrM in ${REF_FASTA}.fai)"
fi

echo "=== Haplogrep3 complete ==="
echo "Results: ${OUTPUT_DIR}/${SAMPLE}_haplogroup.txt (from ${SOURCE} calls)"
if [ -f "${OUTPUT_DIR}/${SAMPLE}_haplogroup.txt" ]; then
  echo ""
  # The called haplogroup and the report's note under it, or "not called"
  # and no note (bin/haplogrep3-call, as the Nextflow task prints them).
  awk -f "${PGP_ROOT}/bin/haplogrep3-call" "${OUTPUT_DIR}/${SAMPLE}_haplogroup.txt"
fi
if [ -s "$CHECK" ]; then
  # Columns by header name; haplocheck quotes its values.
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) { h = $i; gsub(/"/, "", h); c[h] = i }; next }
    NR == 2 { s = $c["Contamination Status"]; l = $c["Contamination Level"]; gsub(/"/, "", s); gsub(/"/, "", l)
              print "Contamination (haplocheck): " s " (level " l ")"
              if (s == "YES") print "Haplocheck found evidence of mixed mitochondrial lineages. The origin of disease-associated variants is unresolved."
              # What a NO does not rule out, as the report says it (og-render notes.rs HAPLOCHECK_NOTE), word for word.
              if (s == "NO") print "haplocheck looks for a second mtDNA haplogroup in the reads. Another person of the same maternal lineage, or a mixture below its detection limit, can go undetected, so a no here does not rule out contamination; step 33 (VerifyBamID2 FREEMIX) checks nuclear DNA for it." }' "$CHECK"
  echo "  Report: ${CHECK}"
else
  echo "Contamination (haplocheck): not checked (needs step 20's Mutect2 calls)"
fi
[ -s "$FASTA" ] && echo "mtDNA sequence for YFull's mtDNA analysis: ${FASTA} (nothing is uploaded; docs/12-mito-haplogroup.md lists the routes)"
echo ""
echo "Quality: how well the variants fit the branch, not a probability (does not rule out a second branch that fits as well). Over 0.90 fine; 0.80 to 0.90 moderate and 0.80 or less low: the haplogroup is tentative."
