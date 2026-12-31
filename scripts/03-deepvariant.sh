#!/usr/bin/env bash
# DeepVariant — Variant calling (BAM to VCF and gVCF)
# Usage: ./scripts/03-deepvariant.sh <sample_name> [male|female]
# Input: <sample>_sorted.bam[.bai] or <sample>_sorted.cram[.crai] and the target FASTA.
# INPUT=bam|cram selects a source. CRAM_REF names its original indexed FASTA.
# CRAM_REFGET=true permits digest-only downloads. REALIGN_ALIGNER=minimap2
# or bwamem2 and REALIGN_TRIM=true apply only to mismatched short reads.
# Output: <sample>.vcf.gz with SNPs and small indels (~5.5M variants per 30X
#   WGS) and <sample>.g.vcf.gz, which also records the stretches where the
#   sample matches the reference (steps 07, 14 and 25 read hom-ref genotypes
#   from it), both with a .tbi index, in $GENOME_DIR/<sample>/<VCF_OUT_DIR>/.
#
# Sex: with `male`, chrX and chrY are called haploid outside the
#   pseudoautosomal regions (assets/par_grch38.bed), so a male sample gets no
#   impossible heterozygous call there. `female` calls every contig diploid.
#   With no sex, the sex run-all.sh recorded for the sample in
#   logs/run_status.tsv counts; with none there either, every contig is called
#   diploid and a note says so. The alternative callers 03a to 03d take the
#   same sex argument and use the same pseudoautosomal regions.
# Optional environment:
#   INTERVALS="chr20:10000001-10500000 chr22:1-50818468" calls only those
#     regions (space-separated region literals, passed to --regions). Unset
#     means the whole genome.
#   ALIGN_DIR    directory of the BAM inside the sample directory (default aligned)
#   VCF_OUT_DIR  output directory inside the sample directory (default vcf).
#     Use another name for a second BAM, or to keep a VCF that is already in
#     vcf/: the step stops when a VCF, a gVCF or an index that it did not write
#     is in the output directory.
#   MODEL_TYPE   WGS (default), WES, PACBIO or ONT_R104. ONT_R104 is trained
#     on R10.4 reads: a BAM whose @RG DS names an R9 basecaller model
#     (basecall_model=dna_r9.4.1_...) stops with exit 1, because DeepVariant
#     has no model for that chemistry; a BAM that names none gets a warning.
#   CAPTURE_BED  with MODEL_TYPE=WES, the BED of the capture kit's target
#     regions (.bed or .bed.gz): DeepVariant calls only those, as the Nextflow
#     route does with --capture_bed. Reads outside the capture are off-target
#     strays, and the exome model is trained on the targets. Not with
#     INTERVALS (cut the BED to your regions instead). Required with WES:
#     unset, the step stops before DeepVariant runs, as the Nextflow route
#     does. Read only with WES.

#   THREADS      CPUs and DeepVariant shards (default 8)
#   DV_MEM       container memory (default 32g)
#   DV_GPU       1 or true: run DEEPVARIANT_GPU_IMAGE, the GPU build of the
#     same DeepVariant release, with Docker's --gpus all; call_variants then
#     runs on the NVIDIA GPU. Needs the NVIDIA Container Toolkit and a driver
#     for CUDA 12.3 or newer; the step checks both before it starts and stops
#     (exit 2) when Docker cannot give the image a GPU. Unset: the CPU image.
#     CUDA_VISIBLE_DEVICES, when set, is passed on and picks the GPUs.
set -euo pipefail
CACHE_RECIPE=1

SAMPLE=${1:?Usage: $0 <sample_name> [male|female]}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/keep-user-files.sh
. "$(dirname "$0")/lib/keep-user-files.sh"
# shellcheck source=lib/realign.sh
. "$PGP_ROOT/scripts/lib/realign.sh"
validate_sample "$SAMPLE"
SEX=$(sample_sex "${2:-}")
ALIGN_DIR=${ALIGN_DIR:-aligned}
VCF_OUT_DIR=${VCF_OUT_DIR:-vcf}
if [[ ! "$VCF_OUT_DIR" =~ ^[A-Za-z0-9._-]+$ ]] || [ "$VCF_OUT_DIR" = . ] || [ "$VCF_OUT_DIR" = .. ]; then
  echo "ERROR: VCF_OUT_DIR must be a directory name inside the sample directory, got '${VCF_OUT_DIR}'." >&2
  exit 2
fi
INTERVALS=$(region_list "${INTERVALS:-}") || exit 2
DV_MEM=${DV_MEM:-32g}
case "${DV_GPU:-}" in
  ''|0|false) DV_GPU=false ;;
  1|true) DV_GPU=true ;;
  *) echo "ERROR: DV_GPU must be 1 or true (or unset), got '${DV_GPU}'." >&2; exit 2 ;;
esac
if $DV_GPU; then require_docker_for_gpu; fi
DV_IMAGE=$DEEPVARIANT_IMAGE
GPU_ARGS=()
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
CRAM="${BAM%.bam}.cram"
case "${INPUT:-auto}" in
  auto)
    for pair in "$BAM" "$CRAM"; do
      case $pair in *.bam) idx=$pair.bai ;; *) idx=$pair.crai ;; esac
      if [[ ! -f $pair && ( -e $idx || -L $idx ) ]]; then realign_fail "Found an index without its alignment."; fi
    done
    if [[ ! -f $BAM || ( ! -f $BAM.bai && -f $CRAM && -f $CRAM.crai ) ]]; then
      if [ -f "$CRAM" ]; then BAM=$CRAM; fi
    fi ;;
  cram) BAM=$CRAM ;;
  bam) ;;
  *) realign_fail "Step 03 accepts INPUT=auto, bam or cram." ;;
esac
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
  # A GRCh37 BED with chr names would run to the end on the wrong regions.
  og_setup capture-bed "$CAPTURE_BED" "${PGP_ROOT}/assets/callability_exons.tsv" || exit 1
  # docker run -v takes a source without a slash as a named volume, so a
  # relative path (targets.bed) is made absolute first.
  case "$CAPTURE_BED" in
    /*) ;;
    *) CAPTURE_BED="${PWD}/${CAPTURE_BED}" ;;
  esac
  case "$CAPTURE_BED" in
    *.[Bb][Ee][Dd].[Gg][Zz]) CAPTURE_C=/pgp/capture.bed.gz ;;
    *) CAPTURE_C=/pgp/capture.bed ;;
  esac
  CAPTURE_MOUNT=(-v "${CAPTURE_BED}:${CAPTURE_C}:ro")
fi

echo "=== DeepVariant: ${SAMPLE} ==="
echo "Input alignment: ${BAM}"
echo "Model type: ${MODEL_TYPE}"
echo "Reference: ${REF}"
echo "Threads: ${THREADS}, memory: ${DV_MEM}"
if $DV_GPU; then
  echo "GPU: DeepVariant's GPU image, call_variants on the GPU (DV_GPU=1)"
fi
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
for f in "$BAM" "$REF" "$PAR_BED"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

refuse_unknown "To keep both, write this step's VCF to a folder of its own: VCF_OUT_DIR=vcf_deepvariant ./scripts/03-deepvariant.sh ${SAMPLE}. Or move the files away." \
  "$VCF" "${VCF}.tbi" "${VCF}.csi" "$GVCF" "${GVCF}.tbi" "${GVCF}.csi" || exit 1

dict_c=""
if [ -s "$REF_DICT" ]; then dict_c=$(cpath "$REF_DICT"); fi
# The WGS and WES models are trained on short reads: named to the check, it
# refuses a long-read BAM. PACBIO and ONT_R104 are the models for one.
SHORT_READ_MODEL=""
case "$MODEL_TYPE" in WGS|WES) SHORT_READ_MODEL=$MODEL_TYPE ;; esac
[ ! -L "$OUTPUT_DIR" ] || realign_fail "VCF_OUT_DIR cannot be a symlink."
verdict=$(run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/scripts/lib/input-validation.sh:/pgp-input-validation.sh:ro" \
  "$SAMTOOLS_IMAGE" bash /pgp-input-validation.sh classify "$(cpath "$BAM")" \
  "$REF_FASTA_C" "${REF_FASTA_C}.fai" "$dict_c" "$SHORT_READ_MODEL" "$MODEL_TYPE")
recovered=false
case "$verdict" in
  match)
    if [[ $BAM == *.cram || ! -f $BAM.bai ]]; then realign_start match; fi ;;
  $'recover\tFirst difference: '?*)
    [[ $verdict != *$'\n'* && ${verdict#*$'\t'} != *$'\t'* ]] || realign_fail "Malformed alignment verdict."
    [ -n "$SHORT_READ_MODEL" ] || realign_fail "Cannot recover long reads."
    realign_calls_empty
    echo "${verdict#*$'\t'}"
    realign_start recover
    recovered=true ;;
  *) realign_fail "Missing or malformed alignment verdict." ;;
esac
echo "Calling from $BAM"

# DeepVariant's ONT model is trained on R10.4 reads, and DeepVariant has no
# model for older nanopore chemistry (R9.4.1): it would still write a VCF,
# with worse indel calls and nothing in it to say so. So read the basecaller
# model the read group records (step 02b writes it) and stop on an R9 one.
if [ "$MODEL_TYPE" = ONT_R104 ]; then
  DV_RC=0
  DV_BASECALLERS=$(run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$SAMTOOLS_IMAGE" \
    /pgp-bin/og longread clair3-model --all-basecallers --bam "$(cpath "$BAM")") || DV_RC=$?
  if [ "$DV_RC" -eq 2 ] || [ "$DV_RC" -eq 126 ] || [ "$DV_RC" -eq 127 ]; then
    echo "ERROR: ${PGP_ROOT}/bin/og could not run 'longread clair3-model --all-basecallers' (exit ${DV_RC}). Rebuild or update bin/og (scripts/setup.sh --og) before running MODEL_TYPE=ONT_R104 so R9 reads are not passed to DeepVariant." >&2
    exit 1
  elif [ "$DV_RC" -ne 0 ]; then
    echo "WARNING: the basecaller model in the BAM header could not be read (see above)." >&2
  elif [ -z "$DV_BASECALLERS" ]; then
    echo "WARNING: the BAM names no basecaller model (no basecall_model= in an @RG DS field). MODEL_TYPE=ONT_R104 is trained on R10.4 reads; on older chemistry such as R9.4.1 its calls, indels above all, are less accurate and nothing in the VCF says so. Go on only if the reads are R10.4.1." >&2
  else
    DV_ALL_R104=1
    DV_FIRST_OTHER=""
    DV_UNNAMED=0
    DV_NAMED_LIST=""
    while IFS= read -r DV_BASECALLER; do
      [ -n "$DV_BASECALLER" ] || continue
      case "$DV_BASECALLER" in
        "unnamed "*)
          DV_UNNAMED="${DV_BASECALLER#unnamed }" ;;
        *r9.[0-9]*|*r9[0-9][0-9]*)
          echo "ERROR: the BAM's reads were basecalled with ${DV_BASECALLER}, an R9 nanopore model. DeepVariant has no model for R9 reads: ONT_R104 is trained on R10.4 reads, and on R9.4.1 reads it writes a VCF whose calls, indels above all, are less accurate, with nothing in it to say so. DeepVariant's authors point R9.4.1 data to PEPPER-Margin-DeepVariant. Clair3 (step 03e) has R9.4.1 models, but the pinned image holds none: set CLAIR3_MODEL to one (docs/long-read-guide.md). DeepVariant did not run." >&2
          exit 1 ;;
        *r10.4*)
          DV_NAMED_LIST="${DV_NAMED_LIST:+${DV_NAMED_LIST}, }${DV_BASECALLER}" ;;
        *)
          DV_ALL_R104=0
          DV_NAMED_LIST="${DV_NAMED_LIST:+${DV_NAMED_LIST}, }${DV_BASECALLER}"
          [ -n "$DV_FIRST_OTHER" ] || DV_FIRST_OTHER="$DV_BASECALLER" ;;
      esac
    done <<< "$DV_BASECALLERS"
    if [ "$DV_ALL_R104" -eq 1 ]; then
      echo "Basecaller model: ${DV_NAMED_LIST}"
    else
      echo "WARNING: the BAM's basecaller model ${DV_FIRST_OTHER} is not an R10.4 one. MODEL_TYPE=ONT_R104 is trained on R10.4 reads; on other chemistry its calls are less accurate and nothing in the VCF says so." >&2
    fi
    if [ "$DV_UNNAMED" -gt 0 ]; then
      echo "WARNING: ${DV_UNNAMED} read group(s) in the BAM name no basecaller model (no basecall_model= in an @RG DS field). MODEL_TYPE=ONT_R104 is trained on R10.4 reads; on older chemistry such as R9.4.1 its calls, indels above all, are less accurate and nothing in the VCF says so. Go on only if all reads are R10.4.1." >&2
    fi
  fi
fi

# The GPU check pulls the GPU image and runs nvidia-smi in it, before any work.
# CUDA_VISIBLE_DEVICES, when set, picks the GPUs DeepVariant uses.
if $DV_GPU; then
  require_nvidia_gpu "$DEEPVARIANT_GPU_IMAGE"
  DV_IMAGE=$DEEPVARIANT_GPU_IMAGE
  GPU_ARGS=(--gpus all)
  [ -z "${CUDA_VISIBLE_DEVICES+set}" ] || GPU_ARGS+=(-e "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES}")
fi

mkdir -p "$OUTPUT_DIR"
if $recovered; then
  realign_calls_empty
  call_stage=$(mktemp -d "$OUTPUT_DIR/.calls.XXXXXXXX")
  PART="$call_stage/$SAMPLE.part"
  TMP_DIR="$call_stage/deepvariant_tmp"
fi
publishing=false
parts=(g.vcf.gz g.vcf.gz.tbi g.vcf.gz.pair.tsv vcf.gz vcf.gz.tbi)
cleanup() {
  # A rename that failed half way would leave a receipt and a part of the calls, and the next run refuses those.
  # Under the sample lock, unlink only destinations whose device and inode still match the private hard link
  # created before publication; preserve anything replaced or ambiguous and report it.
  if $publishing; then
    local name src dest keep
    if [ -L "$OUTPUT_DIR" ] || [ ! -d "$OUTPUT_DIR" ]; then
      echo "WARNING: rollback kept files in ${OUTPUT_DIR} because the call directory is no longer a plain directory." >&2
    else
      for name in .og-written.sha256 "${parts[@]/#/${SAMPLE}.}"; do
        if [ "$name" = .og-written.sha256 ]; then src="$call_stage/.og-written.sha256"
        else src="$PART.${name#"${SAMPLE}."}"; fi
        dest="$OUTPUT_DIR/$name"
        keep="$call_stage/.keep/$name"
        [ ! -e "$src" ] || continue
        [ -e "$dest" ] || [ -L "$dest" ] || continue
        if [ ! -L "$dest" ] && [ -f "$dest" ] && [ -e "$keep" ] && [ "$dest" -ef "$keep" ]; then
          rm -f "$dest"
        else
          echo "WARNING: rollback kept ${dest} because it no longer matches the file staged by this run." >&2
        fi
      done
    fi
  fi
  if $recovered; then rm -rf "$call_stage"; else rm -rf "$TMP_DIR" "${PART}".*; fi
  if [ -n "$CONTAINER_LOCK" ]; then realign_cleanup; fi
}
if ! $recovered; then rm -rf "$TMP_DIR" "${PART}".*; fi
trap cleanup EXIT
mkdir -p "$TMP_DIR"

OUT_C=$(cpath "${PART%/*}")
DV_ARGS=(
  --model_type="${MODEL_TYPE}"
  --ref="${REF_FASTA_C}"
  --reads="$(cpath "$BAM")"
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
# With a GPU, call_variants starts one writer process per host CPU (up to 16)
# and ignores --cpus; the cap keeps them to the CPUs this step was given.
if $DV_GPU; then
  DV_ARGS+=(--call_variants_extra_args="writer_threads=${THREADS}")
fi

run_in \
  --cpus "${THREADS}" --memory "${DV_MEM}" ${GPU_ARGS[@]+"${GPU_ARGS[@]}"} \
  -v "${PAR_BED}:/pgp/par_grch38.bed:ro" ${CAPTURE_MOUNT[@]+"${CAPTURE_MOUNT[@]}"} \
  "${DV_IMAGE}" \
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
if $recovered; then
  realign_calls_empty
  for ext in "${parts[@]}"; do
    _record "$PART.$ext" "$call_stage/$SAMPLE.$ext"
  done
  mkdir -p "$call_stage/.keep"
  ln "$call_stage/.og-written.sha256" "$call_stage/.keep/.og-written.sha256"
  for ext in "${parts[@]}"; do
    ln "$PART.$ext" "$call_stage/.keep/$SAMPLE.$ext"
  done
  publishing=true
  take_name --new "$call_stage/.og-written.sha256" "$OUTPUT_DIR/.og-written.sha256"
  for ext in "${parts[@]}"; do
    take_name --new "$PART.$ext" "$OUTPUT_DIR/$SAMPLE.$ext"
  done
  publishing=false
  OUT_C=$(cpath "$OUTPUT_DIR")
else
  rm -f "${VCF}.tbi" "${GVCF}.tbi" "${GVCF}.pair.tsv"
  put_new "${PART}.g.vcf.gz" "$GVCF" "${PART}.g.vcf.gz.tbi" "${GVCF}.tbi" "${PART}.vcf.gz" "$VCF" \
    "${PART}.g.vcf.gz.pair.tsv" "${GVCF}.pair.tsv" "${PART}.vcf.gz.tbi" "${VCF}.tbi"
fi

echo "=== DeepVariant complete ==="
echo "VCF:  ${VCF}"
echo "gVCF: ${GVCF}"
echo ""
echo "Quick stats:"
echo "  VCF records (PASS and filtered): $(run_in "${BCFTOOLS_IMAGE}" bcftools stats "${OUT_C}/${SAMPLE}.vcf.gz" | grep '^SN' | grep 'number of records' | awk '{print $NF}' 2>/dev/null || echo 'run bcftools stats manually')"
# RefCall and filtered records are in that count (og-render's VARIANTS_NOTE).
echo "  Not every record is a variant: RefCall records (often 0/0) and other filtered ones count too. A variant of the sample is a PASS record whose genotype carries an ALT allele."
