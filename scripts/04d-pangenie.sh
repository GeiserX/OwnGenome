#!/usr/bin/env bash
# PanGenie: genotype the structural variants of the human pangenome (optional)
# Short reads rarely show an insertion to a caller like Manta. PanGenie looks
# instead for the k-mers of variants already known from 44 long-read
# assemblies (HPRC), so it finds only variants those 44 people carry: it
# adds to Manta's calls and does not replace them. See docs/04d-pangenie.md.
# Input: sorted BAM, GRCh38 reference, the panel in $GENOME_DIR/reference/pangenie
# Output: $GENOME_DIR/<sample>/sv_pangenie/<sample>_sv.vcf.gz (SVs of 50 bp or more)
# Runtime: about 10 hours per 30X genome, one chromosome at a time
# PANGENIE_MEM: container memory limit in GiB (default 16).
# PANGENIE_KEEP_WORK=true: keep a failed call's workspace for debugging.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
PANGENIE_MEM=${PANGENIE_MEM:-16}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
# shellcheck source=lib/resource-preflight.sh
. "$(dirname "$0")/lib/resource-preflight.sh"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
REF="$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/sv_pangenie"
VCF="${SAMPLE}_sv.vcf.gz"
PANEL_DIR="${GENOME_DIR}/reference/pangenie"
PANEL="${PANEL_DIR}/cactus_filtered_ids.vcf.gz"
PANEL_BIALLELIC="${PANEL_DIR}/cactus_filtered_ids_biallelic.vcf.gz"

echo "=== PanGenie SV genotyping: ${SAMPLE} ==="
echo "Input BAM: ${BAM}"
echo "Reference: ${REF}"
echo "Output: ${OUTPUT_DIR}"

for f in "$PANEL" "$PANEL_BIALLELIC"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: PanGenie panel file not found: ${f}" >&2
    echo "  Download it (about 2.9 GB for both files) as docs/04d-pangenie.md says:" >&2
    echo "  ${PANGENIE_PANEL_URL}/${f##*/}" >&2
    exit 1
  fi
done
for f in "$BAM" "${BAM}.bai" "$REF" "${REF}.fai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done
check_step_memory "$CONTAINER_ENGINE" PanGenie PANGENIE_MEM "$PANGENIE_MEM"

# The panel holds chr1-22 and chrX; the reference decides which of them run.
CHROMS=()
for c in chr{1..22} chrX; do
  if awk -F'\t' -v c="$c" '$1 == c {found = 1} END {exit !found}' "${REF}.fai"; then CHROMS+=("$c"); fi
done
if [ "${#CHROMS[@]}" -eq 0 ]; then
  echo "ERROR: ${REF}.fai names none of chr1-22 and chrX. PanGenie's panel is GRCh38 with 'chr' names." >&2
  exit 1
fi

mkdir -p "$OUTPUT_DIR"
WORK=$(mktemp -d "${OUTPUT_DIR}/.pangenie.XXXXXXXX")
cleanup_workspace() {
  local status=$?
  if [ "$status" -ne 0 ] && [[ "${PANGENIE_KEEP_WORK:-}" =~ ^(true|1)$ ]]; then
    echo "PanGenie kept its failed workspace at ${WORK}." >&2
  else
    rm -rf -- "$WORK"
  fi
}
trap cleanup_workspace EXIT
WORK_C=$(cpath "$WORK")
BAM_C=$(cpath "$BAM")
PANEL_C=$(cpath "$PANEL")
PANEL_BIALLELIC_C=$(cpath "$PANEL_BIALLELIC")

echo "[1/3] Indexing the panel and collecting the unmapped reads..."
run_in --cpus "$THREADS" --memory 4g "$BCFTOOLS_IMAGE" bash -c '
  set -euo pipefail
  bcftools index -f -t -o "$3/panel.tbi" "$1"
  bcftools index -f -t -o "$3/biallelic.tbi" "$2"
' bash "$PANEL_C" "$PANEL_BIALLELIC_C" "$WORK_C"
# Reads with no position: an inserted sequence the reference lacks can leave
# its reads unmapped, so every chromosome counts k-mers in these too.
run_in --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" bash -c '
  set -euo pipefail
  samtools view -u -F 0xD00 "$1" "*" | samtools fasta -@ "$2" - > "$3/unmapped.fa"
' bash "$BAM_C" "$THREADS" "$WORK_C"

echo "[2/3] Genotyping ${#CHROMS[@]} chromosome(s), one at a time..."
PARTS=()
for c in "${CHROMS[@]}"; do
  echo "  ${c}"
  run_in --cpus "$THREADS" --memory 4g "$BCFTOOLS_IMAGE" bash -c '
    set -euo pipefail
    bcftools view -r "$4" "$1##idx##$3/panel.tbi" -Ov -o "$3/panel.vcf"
    bcftools view -r "$4" "$2##idx##$3/biallelic.tbi" -Ov -o "$3/biallelic.vcf"
  ' bash "$PANEL_C" "$PANEL_BIALLELIC_C" "$WORK_C" "$c"
  run_in --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" bash -c '
    set -euo pipefail
    samtools faidx "$1" "$4" > "$3/ref.fa"
    samtools view -u -@ "$5" --input-fmt-option block_size=8388608 -F 0xD00 "$2" "$4" |
      samtools fasta -@ "$5" - > "$3/reads.fa"
    cat "$3/unmapped.fa" >> "$3/reads.fa"
  ' bash "$REF_FASTA_C" "$BAM_C" "$WORK_C" "$c" "$THREADS"
  run_in --cpus "$THREADS" --memory "${PANGENIE_MEM}g" -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
    "$PANGENIE_IMAGE" bash -c '
      set -euo pipefail
      cd "$1"
      PanGenie-index -v panel.vcf -r ref.fa -o idx -t "$2" -e 1000000000 > index.log 2>&1 ||
        { tail -n 20 index.log >&2; exit 1; }
      PanGenie -f idx -i reads.fa -o out -s "$3" -j "$2" -t "$2" -e 1000000000 > genotype.log 2>&1 ||
        { tail -n 20 genotype.log >&2; exit 1; }
      /pgp-bin/og sv pangenie-biallelic --panel biallelic.vcf out_genotyping.vcf genotypes.vcf
    ' bash "$WORK_C" "$THREADS" "$SAMPLE"
  # PanGenie writes no ##contig lines; keep the SVs the sample carries.
  run_in --cpus 1 --memory 4g "$BCFTOOLS_IMAGE" bash -c '
    set -euo pipefail
    bcftools reheader -f "$2" "$1/genotypes.vcf" |
      bcftools view -i "GT=\"alt\" && (ILEN>=50 || ILEN<=-50)" -Ou |
      bcftools sort -T "$1/sort" -Oz -o "$1/$3.sv.vcf.gz"
    cd "$1"
    rm -f panel.vcf biallelic.vcf ref.fa reads.fa idx* out_* genotypes.vcf
  ' bash "$WORK_C" "${REF_FASTA_C}.fai" "$c"
  PARTS+=("${WORK_C}/${c}.sv.vcf.gz")
done

echo "[3/3] Joining the chromosomes..."
run_in --cpus 1 --memory 4g "$BCFTOOLS_IMAGE" bash -c '
  set -euo pipefail
  out=$1
  shift
  bcftools concat "$@" -Oz -o "$out"
  bcftools index -f -t "$out"
' bash "${WORK_C}/${VCF}" "${PARTS[@]}"
if ! have_output "${WORK}/${VCF}" "${WORK}/${VCF}.tbi"; then
  echo "ERROR: PanGenie wrote no VCF." >&2
  exit 1
fi
SV_COUNT=$(gzip -cd "${WORK}/${VCF}" | grep -vc '^#' || true)
mv -f -- "${WORK}/${VCF}" "${OUTPUT_DIR}/${VCF}"
mv -f -- "${WORK}/${VCF}.tbi" "${OUTPUT_DIR}/${VCF}.tbi"

echo "=== PanGenie complete ==="
echo "SVs genotyped as carried: ${SV_COUNT}"
echo "Results: ${OUTPUT_DIR}/${VCF}"
