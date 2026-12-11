#!/usr/bin/env bash
# Manta — Structural variant calling (deletions, duplications, inversions, translocations)
# Input: sorted BAM + GRCh38 reference
# Output: diploidSV.vcf.gz (~7-9K structural variants per 30X WGS), with
#         inversions as SVTYPE=INV records, except a single inversion
#         junction of 1 Mb or more, which stays a pair of breakend (BND)
#         records; diploidSV.raw.vcf.gz is Manta's own file, where every
#         inversion junction is a pair of breakend records.
# Env: THREADS (default 8) caps the container and Manta's -j; ALIGN_DIR
#      (default aligned) is the folder under the sample that holds the BAM;
#      MANTA_CALL_REGIONS, a bgzipped BED under GENOME_DIR with its .tbi
#      beside it, limits calling to those regions (configManta.py
#      --callRegions), e.g. chr1-22, X and Y without the ALT and decoy contigs.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
REF="$REF_FASTA"
MANTA_DIR="${SAMPLE_DIR}/manta"
VARIANTS="${MANTA_DIR}/results/variants"
DIPLOID="${VARIANTS}/diploidSV.vcf.gz"
RAW="${VARIANTS}/diploidSV.raw.vcf.gz"
VARIANTS_C="/genome/${SAMPLE}/manta/results/variants"

echo "=== Manta SV Calling: ${SAMPLE} ==="
echo "Input BAM: ${BAM}"
echo "Reference: ${REF}"
echo "Output: ${DIPLOID}"

REGION_ARGS=()
if [ -n "${MANTA_CALL_REGIONS:-}" ]; then
  REGION_ARGS=(--callRegions "$(cpath "$MANTA_CALL_REGIONS")")
  echo "Call regions: ${MANTA_CALL_REGIONS}"
fi

# Validate inputs
for f in "$BAM" "${BAM}.bai" "$REF" "${REF}.fai" ${MANTA_CALL_REGIONS:+"$MANTA_CALL_REGIONS" "${MANTA_CALL_REGIONS}.tbi"}; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

# A finished run is not repeated, by content (scripts/lib/cache.sh): Manta's
# calls (diploidSV.raw.vcf.gz) are reused while they were made from this BAM,
# reference, image and call regions, and the converted file while it was made
# from those calls by this og. A replaced BAM, even under the same name, size
# and time, is called again. configManta.py refuses a runDir that already
# holds a workflow, which made every second run-all report Manta as failed:
# the configured workflow carries a receipt too, so an interrupted run of
# this BAM is resumed and any other is removed first.
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1
manta_call() {
  cache_step 04
  cache_image "$MANTA_IMAGE"
  cache_in alignment "$BAM"
  cache_res reference "$REF_FASTA"
  cache_res_opt call_regions "${MANTA_CALL_REGIONS:-}"
}
manta_inversions() {
  cache_step 04
  cache_image "$MANTA_IMAGE"
  cache_og
  cache_in raw "$RAW"
  cache_res reference "$REF_FASTA"
  cache_out diploid "$DIPLOID"
  cache_out diploid_index "${DIPLOID}.tbi"
}
# The checks from before receipts, which adopt what they would have reused
# once (docs/design/cache-keys.md): Manta's calls, a configured workflow
# without them, and the converted file.
old_manta_called() { [ -f "$RAW" ] && [ -f "${RAW}.tbi" ]; }
old_manta_configured() { [ -f "${MANTA_DIR}/runWorkflow.py" ] && [ ! -f "$RAW" ]; }
old_manta_done() { [ -f "$DIPLOID" ] && [ -f "${DIPLOID}.tbi" ] && old_manta_called; }

manta_call
cache_out raw "$RAW"
cache_out raw_index "${RAW}.tbi"
if cache_current old_manta_called; then
  echo "Manta calls found in ${VARIANTS}/."
  cache_kept
else
  # Step 1: Configure Manta (skipped when an interrupted run of this BAM can be resumed)
  manta_call
  cache_out workflow "${MANTA_DIR}/runWorkflow.py"
  if cache_current old_manta_configured; then
    echo "Found an unfinished Manta run in ${MANTA_DIR}/; resuming it."
    cache_kept
  else
    if [ -d "$MANTA_DIR" ]; then
      # Files written by the container belong to root, so remove them from a container
      echo "Removing ${MANTA_DIR}/: it holds no run configured on this BAM with these settings..."
      # --root: a directory left by an earlier version of this script belongs to root.
      run_in --root \
        "${MANTA_IMAGE}" \
        rm -rf "/genome/${SAMPLE}/manta"
    fi
    echo "Configuring Manta..."
    run_in \
      --cpus "$THREADS" --memory 16g \
      "${MANTA_IMAGE}" \
      configManta.py \
        --bam "/genome/${SAMPLE}/${ALIGN_DIR}/${SAMPLE}_sorted.bam" \
        --referenceFasta "${REF_FASTA_C}" \
        ${REGION_ARGS[@]+"${REGION_ARGS[@]}"} \
        --runDir "/genome/${SAMPLE}/manta"
    cache_seal
  fi
  # The key of the inputs the workspace was configured from: the run below is
  # sealed with it. A workspace kept from before the upgrade makes calls kept
  # from before it too.
  # shellcheck disable=SC2154  # set by cache_hit (scripts/lib/cache.sh)
  WORKSPACE_TOKEN=$CACHE_TOKEN WORKSPACE_LEGACY=$CACHE_LEGACY

  # Step 2: Run Manta workflow, as the run of the calls from here. It runs the
  # configured workspace, so it stops when an input changed since the check
  # above (docs/design/cache-keys.md, "Operating assumptions", rule 2).
  manta_call
  cache_out raw "$RAW"
  cache_out raw_index "${RAW}.tbi"
  cache_continue "$WORKSPACE_TOKEN"
  echo "Running Manta (this takes 1-3 hours for 30X WGS)..."
  run_in \
    --cpus "$THREADS" --memory 16g \
    "${MANTA_IMAGE}" \
    "/genome/${SAMPLE}/manta/runWorkflow.py" -j "$THREADS" -g 16

  if [ ! -f "$DIPLOID" ] || [ ! -f "${DIPLOID}.tbi" ]; then
    echo "ERROR: Manta finished without ${DIPLOID}(.tbi)." >&2
    echo "  Delete ${MANTA_DIR}/ and run this step again." >&2
    exit 1
  fi
  # Manta's own file keeps its own name; the converted file takes the one the
  # later steps read (step 3).
  mv -f "$DIPLOID" "$RAW"
  mv -f "${DIPLOID}.tbi" "${RAW}.tbi"
  cache_seal_kept "$WORKSPACE_LEGACY"
fi

manta_inversions
if cache_current old_manta_done; then
  echo "Manta already done for ${SAMPLE}: ${DIPLOID}"
  cache_kept
  echo "To run it again, delete ${MANTA_DIR}/ first."
  exit 0
fi
echo "Converting the inversions of Manta's calls."

# Step 3: Inversions. Manta writes each inversion junction as two breakend
# (BND) records, flagged INV3 or INV5; a balanced inversion has one junction
# of each. AnnotSV, duphold and the SV consensus (steps 05, 15, 22) read
# SVTYPE, so libexec/convertInversion.py, which ships with Manta, turns each
# pair into one SVTYPE=INV record. It needs a samtools and the reference:
# both come from the Manta image. It converts a lone junction too, and one
# whose breakends lie 150 Mb apart becomes a 150 Mb inversion that AnnotSV
# annotates over hundreds of genes, so og sv inv-filter (bin/og) then marks
# each INV with the junctions Manta found (INV_JUNCTIONS=2 or 1), puts a
# lone junction of 1 Mb or more back as its two breakends, and marks a lone
# one under 1 kb INVDUP_CANDIDATE (more likely an inverted insertion or
# duplication). Manta's own file stays as diploidSV.raw.vcf.gz, and the
# converted file takes the name the later steps read.
# The breakends convertInversion.py converts: ALT [p[t or t]p] with the mate
# on the same chromosome, two records per inversion.
N_BND=$(gzip -cd "$RAW" | awk -F'\t' '!/^#/ && ($5 ~ /^\[/ || $5 ~ /\]$/) {
  m = $5; sub(/^[^][]*[][]/, "", m); sub(/:.*/, "", m); if (m == $1) n++ } END { print n + 0 }')
if [ "$N_BND" -eq 0 ]; then
  # Nothing to convert, so no container: the calls stay as Manta wrote them.
  cp -f "$RAW" "$DIPLOID"
  cp -f "${RAW}.tbi" "${DIPLOID}.tbi"
  echo "Inversion conversion: 0 inversion breakend records in Manta's calls, nothing to convert; ${DIPLOID} is a copy of ${RAW}"
else
  echo "Converting inversions (libexec/convertInversion.py, then og sv inv-filter)..."
  # The filter is the static og binary, so it runs in the Manta image; its
  # summary line goes to stderr.
  # shellcheck disable=SC2016  # the $ expressions expand inside the container
  atomic_out "$DIPLOID" run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "${MANTA_IMAGE}" bash -c '
    set -euo pipefail
    libexec="$(dirname "$(readlink -f "$(command -v configManta.py)")")/../libexec"
    "${libexec}/convertInversion.py" "${libexec}/samtools" "$1" "$2" > /tmp/converted.vcf
    /pgp-bin/og sv inv-filter "$2" /tmp/converted.vcf | "${libexec}/bgzip" -c
  ' _ "$REF_FASTA_C" "${VARIANTS_C}/diploidSV.raw.vcf.gz"
  # shellcheck disable=SC2016  # expands inside the container
  run_in "${MANTA_IMAGE}" bash -c \
    '"$(dirname "$(readlink -f "$(command -v configManta.py)")")/../libexec/tabix" -f -p vcf "$1"' \
    _ "${VARIANTS_C}/diploidSV.vcf.gz"
  if ! have_output "$DIPLOID" || [ ! -s "${DIPLOID}.tbi" ]; then
    echo "ERROR: the inversion conversion did not write ${DIPLOID}(.tbi)." >&2
    exit 1
  fi
  N_INV=$(gzip -cd "$DIPLOID" | awk -F'\t' '!/^#/ && $8 ~ /(^|;)SVTYPE=INV(;|$)/ { n++ } END { print n + 0 }')
  echo "Inversion conversion: ${N_BND} inversion breakend records in, ${N_INV} SVTYPE=INV records out"
fi
cache_seal

echo "=== Manta complete ==="
echo "Diploid SVs: ${DIPLOID} (Manta's own file: ${RAW})"
echo "Candidates: ${VARIANTS}/candidateSV.vcf.gz"
echo ""
echo "SV count: $(gzip -cd "$DIPLOID" | grep -vc '^#' || true)"
echo ""
echo "Next: run 05-annotsv.sh to classify pathogenicity (ACMG)"
