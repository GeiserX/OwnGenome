#!/usr/bin/env bash
# DeepVariant — Variant calling (BAM to VCF and gVCF)
# Usage: ./scripts/03-deepvariant.sh <sample_name> [male|female]
# Input: sorted BAM + GRCh38 reference
# Output: <sample>.vcf.gz with SNPs and small indels (~5.5M variants per 30X
#   WGS) and <sample>.g.vcf.gz, which also records the stretches where the
#   sample matches the reference (steps 07, 14 and 25 read hom-ref genotypes
#   from it), both with a .tbi index, in $GENOME_DIR/<sample>/<VCF_OUT_DIR>/.
#
# Sex: with `male`, chrX and chrY are called haploid outside the
#   pseudoautosomal regions (assets/par_grch38.bed), so a male sample gets no
#   impossible heterozygous call there. `female` and no sex call every contig
#   diploid. The alternative callers 03a to 03d take the same sex
#   argument and use the same pseudoautosomal regions.
# Optional environment:
#   INTERVALS="chr20:10000001-10500000 chr22:1-50818468" calls only those
#     regions (space-separated region literals, passed to --regions). Unset
#     means the whole genome.
#   ALIGN_DIR    directory of the BAM inside the sample directory (default aligned)
#   VCF_OUT_DIR  output directory inside the sample directory (default vcf).
#     Use another name for a second BAM, or its VCF replaces the primary one.
#   MODEL_TYPE   WGS (default), WES, PACBIO or ONT_R104
#   CAPTURE_BED  with MODEL_TYPE=WES, the BED of the capture kit's target
#     regions (.bed or .bed.gz): DeepVariant calls only those, as the Nextflow
#     route does with --capture_bed. Reads outside the capture are off-target
#     strays, and the exome model is trained on the targets. Not with
#     INTERVALS (cut the BED to your regions instead). Required with WES:
#     unset, the step stops before DeepVariant runs, as the Nextflow route
#     does. Read only with WES. A BED of another build than the reference
#     stops the step (an interval past its contig's end, or a header naming
#     hg19); one with few bases on GENCODE's exons gets a WARNING.
#   CAPTURE_BED_PANEL  1 for a GRCh38 panel of non-coding regions: no
#     warning on its share of bases on exons
#   THREADS      CPUs and DeepVariant shards (default 8)
#   DV_MEM       container memory (default 32g)
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [male|female]}
SEX=${2:-}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
case "$SEX" in
  ''|male|female) ;;
  *) echo "ERROR: sex must be 'male' or 'female' (or left out), got '${SEX}'." >&2; exit 2 ;;
esac
ALIGN_DIR=${ALIGN_DIR:-aligned}
VCF_OUT_DIR=${VCF_OUT_DIR:-vcf}
if [[ ! "$VCF_OUT_DIR" =~ ^[A-Za-z0-9._-]+$ ]] || [ "$VCF_OUT_DIR" = . ] || [ "$VCF_OUT_DIR" = .. ]; then
  echo "ERROR: VCF_OUT_DIR must be a directory name inside the sample directory, got '${VCF_OUT_DIR}'." >&2
  exit 2
fi
INTERVALS=${INTERVALS:-}
DV_MEM=${DV_MEM:-32g}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
REF="$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/${VCF_OUT_DIR}"
VCF="${OUTPUT_DIR}/${SAMPLE}.vcf.gz"
GVCF="${OUTPUT_DIR}/${SAMPLE}.g.vcf.gz"
PAR_BED="${PGP_ROOT}/assets/par_grch38.bed"
# DeepVariant writes under these names; they are renamed once both files and
# their indexes are complete, so a killed run leaves no VCF that looks finished.
PART="${OUTPUT_DIR}/${SAMPLE}.part"
TMP_DIR="${OUTPUT_DIR}/deepvariant_tmp"

# Select DeepVariant model type: WGS (default), WES, or PACBIO/ONT_R104
# WES uses a model trained on exome depth profiles and capture boundaries.
MODEL_TYPE=${MODEL_TYPE:-WGS}
case "$MODEL_TYPE" in
  WGS|WES|PACBIO|ONT_R104) ;;
  *) echo "ERROR: MODEL_TYPE must be WGS, WES, PACBIO, or ONT_R104, got '${MODEL_TYPE}'" >&2; exit 1 ;;
esac

# An exome is called on its capture regions, mounted read-only under a name
# that keeps the .bed or .bed.gz DeepVariant reads a BED file by.
CAPTURE_BED=${CAPTURE_BED:-}
CAPTURE_MOUNT=()
CAPTURE_C=""
# Without it the whole BAM would be called, and weak off-target calls would
# reach ClinVar, PharmCAT, VEP and CPSR with nothing to mark them.
if [ "$MODEL_TYPE" = WES ] && [ -z "$CAPTURE_BED" ]; then
  echo "ERROR: MODEL_TYPE=WES needs CAPTURE_BED, the BED of the capture kit's target regions: outside them the reads are off-target strays and their calls are weak, and the exome model is trained on the targets. Your sequencing provider can give you the BED (docs/wes-guide.md). To call some regions only, cut the capture BED to them (bedtools intersect) and give that as CAPTURE_BED." >&2
  exit 2
fi
if [ "$MODEL_TYPE" = WES ]; then
  if [ -n "$INTERVALS" ]; then
    echo "ERROR: INTERVALS and CAPTURE_BED both set DeepVariant's regions. Give one BED: the capture regions cut to the regions you want (bedtools intersect), as CAPTURE_BED." >&2
    exit 2
  fi
  if [ ! -f "$CAPTURE_BED" ]; then
    echo "ERROR: CAPTURE_BED not found: ${CAPTURE_BED}" >&2
    exit 1
  fi
  # A GRCh37/hg19 kit BED has chr names too: stop one whose intervals run past
  # the reference's contig ends or whose header names an older build before
  # DeepVariant calls its regions, and warn when few of its bases lie on
  # GENCODE's exons (common.sh; step 16b and main.nf run the same checks).
  check_capture_bed "$CAPTURE_BED" || exit 1
  # docker run -v takes a source without a slash as a named volume, so a
  # relative path (targets.bed) is made absolute first.
  case "$CAPTURE_BED" in
    /*) ;;
    *) CAPTURE_BED="${PWD}/${CAPTURE_BED}" ;;
  esac
  case "$CAPTURE_BED" in
    *.bed.gz) CAPTURE_C=/pgp/capture.bed.gz ;;
    *) CAPTURE_C=/pgp/capture.bed ;;
  esac
  CAPTURE_MOUNT=(-v "${CAPTURE_BED}:${CAPTURE_C}:ro")
fi

echo "=== DeepVariant: ${SAMPLE} ==="
echo "Input BAM: ${BAM}"
echo "Model type: ${MODEL_TYPE}"
echo "Reference: ${REF}"
echo "Threads: ${THREADS}, memory: ${DV_MEM}"
if [ -n "$INTERVALS" ]; then
  echo "Regions: ${INTERVALS}"
fi
if [ -n "$CAPTURE_C" ]; then
  echo "Regions: the capture BED ${CAPTURE_BED}"
fi
case "$SEX" in
  male) echo "Ploidy: male, chrX and chrY haploid outside the PARs (${PAR_BED#"${PGP_ROOT}"/})" ;;
  female) echo "Ploidy: female, every contig diploid" ;;
  *) echo "Ploidy: no sex given, chrX and chrY are called diploid. Pass male or female as the second argument." ;;
esac
echo "Output: ${VCF} and ${GVCF}"

# Validate inputs
for f in "$BAM" "${BAM}.bai" "$REF" "$PAR_BED"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

dict_c=""
if [ -s "$REF_DICT" ]; then dict_c=$(cpath "$REF_DICT"); fi
run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/scripts/lib/input-validation.sh:/pgp-input-validation.sh:ro" \
  "$SAMTOOLS_IMAGE" bash /pgp-input-validation.sh alignment "$(cpath "$BAM")" \
  "$REF_FASTA_C" "${REF_FASTA_C}.fai" "$dict_c"

mkdir -p "$OUTPUT_DIR"
cleanup() { rm -rf "$TMP_DIR" "${PART}".*; }
cleanup
trap cleanup EXIT
mkdir -p "$TMP_DIR"

OUT_C=$(cpath "$OUTPUT_DIR")
DV_ARGS=(
  --model_type="${MODEL_TYPE}"
  --ref="${REF_FASTA_C}"
  --reads="/genome/${SAMPLE}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
  --output_vcf="${OUT_C}/${SAMPLE}.part.vcf.gz"
  --output_gvcf="${OUT_C}/${SAMPLE}.part.g.vcf.gz"
  --intermediate_results_dir="${OUT_C}/deepvariant_tmp"
  --sample_name="${SAMPLE}"
  --num_shards="${THREADS}"
)
if [ "$SEX" = male ]; then
  DV_ARGS+=("--haploid_contigs=chrX,chrY" --par_regions_bed=/pgp/par_grch38.bed)
fi
if [ -n "$CAPTURE_C" ]; then
  DV_ARGS+=(--regions "$CAPTURE_C")
elif [ -n "$INTERVALS" ]; then
  DV_ARGS+=(--regions "$INTERVALS")
fi

run_in \
  --cpus "${THREADS}" --memory "${DV_MEM}" \
  -v "${PAR_BED}:/pgp/par_grch38.bed:ro" ${CAPTURE_MOUNT[@]+"${CAPTURE_MOUNT[@]}"} \
  "${DEEPVARIANT_IMAGE}" \
  /opt/deepvariant/bin/run_deepvariant "${DV_ARGS[@]}"

for f in "${PART}.vcf.gz" "${PART}.g.vcf.gz"; do
  if ! have_output "$f" || [ ! -s "${f}.tbi" ]; then
    echo "ERROR: DeepVariant exited 0 but left no complete ${f} with its .tbi index." >&2
    exit 1
  fi
done
bash "${PGP_ROOT}/scripts/lib/input-validation.sh" record-pair DeepVariant \
  "step03-$(date -u +%Y%m%dT%H%M%SZ)-$$" "Both outputs from this step 03 invocation ($MODEL_TYPE)" \
  "${PART}.vcf.gz" "${PART}.vcf.gz.tbi" "${PART}.g.vcf.gz" "${PART}.g.vcf.gz.tbi" \
  > "${PART}.g.vcf.gz.pair.tsv"

# The old indexes go first, so an index never sits next to a file it was not
# built from. The gVCF goes before the VCF: run-all.sh takes a VCF with its
# index as a finished call, so the VCF pair is the last thing to appear.
rm -f "${VCF}.tbi" "${GVCF}.tbi" "${GVCF}.pair.tsv"
mv -f "${PART}.g.vcf.gz" "$GVCF"
mv -f "${PART}.g.vcf.gz.tbi" "${GVCF}.tbi"
mv -f "${PART}.vcf.gz" "$VCF"
mv -f "${PART}.g.vcf.gz.pair.tsv" "${GVCF}.pair.tsv"
mv -f "${PART}.vcf.gz.tbi" "${VCF}.tbi"

echo "=== DeepVariant complete ==="
echo "VCF:  ${VCF}"
echo "gVCF: ${GVCF}"
echo ""
echo "Quick stats:"
echo "  Total variants: $(run_in "${BCFTOOLS_IMAGE}" bcftools stats "${OUT_C}/${SAMPLE}.vcf.gz" | grep '^SN' | grep 'number of records' | awk '{print $NF}' 2>/dev/null || echo 'run bcftools stats manually')"
