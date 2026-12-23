#!/usr/bin/env bash
# GRIDSS — Assembly-based structural variant caller
# Input: sorted BAM + GRCh38 reference (with BWA index)
# Output, in $GENOME_DIR/<sample>/sv_gridss/:
#   <sample>_gridss.vcf.gz       every GRIDSS call, as breakends (SVTYPE=BND)
#   <sample>_gridss.high.vcf.gz  the calls GRIDSS rates high confidence:
#                                QUAL >= 1000 with assembly support on both
#                                sides (INFO/AS > 0 and INFO/RAS > 0), and its .tbi
#
# GRIDSS excels at complex rearrangements that Manta/Delly miss. Its calls are
# left out of the SV consensus (step 22): nothing here turns its breakend pairs
# into DEL, DUP or INV events, so SURVIVOR cannot count them as one caller.
#
# HEAVY: Requires 31 GB JVM heap, 8 threads, and ~50 GB intermediate disk space.
# Expected runtime: 4-8 hours for 30X WGS.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
validate_sample "$SAMPLE"
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
REF="$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/sv_gridss"
RAW="${OUTPUT_DIR}/${SAMPLE}_gridss.vcf.gz"
HIGH="${OUTPUT_DIR}/${SAMPLE}_gridss.high.vcf.gz"
# GRIDSS's own high-confidence rule: QUAL >= 1000 with assembly support on both
# sides of the breakpoint. Both breakends of a pair carry one QUAL, and each
# one's AS is the other's RAS, so the filter keeps or drops a pair together.
# A single breakend (no partner) has no RAS, so HIGH holds paired breakpoints only.
HIGH_EXPR='QUAL>=1000 && INFO/AS>0 && INFO/RAS>0'
require_image GRIDSS_IMAGE BCFTOOLS_IMAGE

# write_high: write HIGH from RAW with HIGH_EXPR, and its index. RAW stays as
# GRIDSS wrote it. Cheap (seconds), so it runs again on every call.
write_high() {
  rm -f "$HIGH" "${HIGH}.tbi"
  run_in --cpus 1 --memory 2g "$BCFTOOLS_IMAGE" \
    bcftools view -i "$HIGH_EXPR" -Oz -o "$(cpath "$HIGH")" "$(cpath "$RAW")"
  run_in --cpus 1 --memory 2g "$BCFTOOLS_IMAGE" bcftools index -f -t "$(cpath "$HIGH")"
  if ! wrote_vcf "$HIGH"; then
    echo "ERROR: bcftools wrote no ${HIGH}." >&2
    exit 1
  fi
  local n_in n_out
  n_in=$(run_in "$BCFTOOLS_IMAGE" bcftools view -H "$(cpath "$RAW")" | wc -l | tr -d ' ')
  n_out=$(run_in "$BCFTOOLS_IMAGE" bcftools view -H "$(cpath "$HIGH")" | wc -l | tr -d ' ')
  echo "High confidence: ${HIGH} (kept ${n_out} of ${n_in} breakend records: ${HIGH_EXPR})"
}

# say_consensus: what step 22 does with these calls.
say_consensus() {
  echo ""
  echo "NOTE: GRIDSS calls are left out of the SV consensus (step 22). GRIDSS writes"
  echo "  each event as a pair of breakends (SVTYPE=BND), and nothing here turns a pair"
  echo "  into a DEL, DUP or INV. Read both files here directly."
}

echo "=== GRIDSS: ${SAMPLE} ==="
echo "BAM: ${BAM}"
echo "WARNING: GRIDSS requires ~31 GB memory and 4-8 hours for 30X WGS."

# People delete the BAM to save disk space: a finished result then stays.
if keep_without_bam 04b-gridss.sh "" "$RAW" "$RAW"; then exit 0; fi
# Validate inputs
for f in "$BAM" "${BAM}.bai" "$REF" "${REF}.fai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

# GRIDSS requires classic BWA index files (.amb .ann .bwt .pac .sa) alongside the reference.
# NOTE: BWA-MEM2 index files (.bwt.2bit.64 etc.) are NOT compatible — GRIDSS bundles
# classic bwa internally for its realignment step and needs the classic format.
BWA_MISSING=""
for ext in amb ann bwt pac sa; do
  if [ ! -f "${REF}.${ext}" ]; then
    BWA_MISSING="${BWA_MISSING} .${ext}"
  fi
done
if [ -n "$BWA_MISSING" ]; then
  echo "ERROR: Classic BWA index files missing:${BWA_MISSING}" >&2
  echo "GRIDSS requires classic bwa index files (NOT BWA-MEM2's .bwt.2bit.64)." >&2
  echo "Generate them (~1 hour) with:" >&2
  echo "  docker run --rm -v \"${GENOME_DIR}:/genome\" ${BWA_IMAGE} \\" >&2
  echo "    bwa index ${REF_FASTA_C}" >&2
  exit 1
fi

# Skip only a finished VCF (complete BGZF file with a VCF header) that was called
# from this BAM: <sample>.run holds the BAM's input_stamp (size, modification time
# and the sha256 of its first and last MiB), so another BAM under the same name
# is called again, and so are a file cut short by a killed run and one with no record.
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}.run"
RUN_DESC="bam=${BAM} reference=${REF_FASTA} image=${GRIDSS_IMAGE}"
BAM_STAMP=$(input_stamp "$BAM")
RUN_KEY="${RUN_DESC}
${BAM_STAMP}"
same_run() { [ -f "$1" ] && [ "$(cat "$1")" = "$RUN_KEY" ]; }
if have_output "$RAW" && same_run "$RUN_FILE"; then
  echo "GRIDSS output already exists (the same BAM), skipping GRIDSS."
  echo "Delete to re-run: rm -rf ${OUTPUT_DIR}"
  write_high
  say_consensus
  exit 0
fi
# GRIDSS goes on from the assembly and the work files it finds, so only those of
# a cut-short run on this BAM stay (<sample>.run.part). Calls not known to be this
# BAM's go to previous/, also when the step is skipped below.
if ! same_run "${RUN_FILE}.part"; then
  rm -rf "${OUTPUT_DIR}/work" "${OUTPUT_DIR}/${SAMPLE}_assembly.bam"* "$RUN_FILE" "${RUN_FILE}.part"
  ASIDE=""
  for f in "$RAW" "${RAW}.tbi" "$HIGH" "${HIGH}.tbi"; do
    [ -e "$f" ] || [ -L "$f" ] || continue
    [ -n "$ASIDE" ] || ASIDE=$(previous_dir "$OUTPUT_DIR") || exit 1
    move_into "$ASIDE" "$f" || { echo "ERROR: could not move ${f} to ${ASIDE}/." >&2; exit 1; }
    [ "$f" != "$RAW" ] || echo "NOTE: ${RAW} is unfinished or not known to come from this BAM; moved to ${ASIDE}/."
  done
fi

# GRIDSS fails without a clear message when its JVM cannot get the memory
# (docs/lessons-learned.md). The engine's own limit is what counts, so the step
# is skipped, with the reason, when Docker or Podman has less than
# GRIDSS_MIN_MEM_GB (32). container_memory_bytes reads either engine.
GRIDSS_MIN_MEM_GB=${GRIDSS_MIN_MEM_GB:-32}
ENGINE_NAME=Docker
[ "${CONTAINER_ENGINE##*/}" != podman ] || ENGINE_NAME=Podman
# A Docker that reports a MemTotal of 0 is still skipped, as before; the
# shared reader treats 0 as no reading.
ENGINE_MEM=$(container_memory_bytes "$CONTAINER_ENGINE") \
  || ENGINE_MEM=$("$CONTAINER_ENGINE" info --format '{{.MemTotal}}' 2>/dev/null) || ENGINE_MEM=
if [[ "$ENGINE_MEM" =~ ^[0-9]+$ ]]; then
  if [ $((ENGINE_MEM / 1000000000)) -lt "$GRIDSS_MIN_MEM_GB" ]; then
    echo "SKIPPED: ${ENGINE_NAME} has $((ENGINE_MEM / 1000000000)) GB of memory; GRIDSS needs ${GRIDSS_MIN_MEM_GB} GB."
    echo "  Give ${ENGINE_NAME} more memory, or set GRIDSS_MIN_MEM_GB to try with less."
    exit 0
  fi
else
  echo "WARNING: could not read ${ENGINE_NAME}'s memory limit; GRIDSS needs ${GRIDSS_MIN_MEM_GB} GB."
fi

mkdir -p "$OUTPUT_DIR"
printf '%s\n' "$RUN_KEY" > "${RUN_FILE}.part"

# Download the ENCODE blacklist for hg38 if not present, from the commit of
# the GRIDSS repository pinned in versions.env. An empty file left by an
# earlier version of this script is fetched again.
BLACKLIST="${GENOME_DIR}/reference/ENCFF356LFX.bed"
if [ ! -s "$BLACKLIST" ]; then
  echo "Downloading ENCODE blacklist for GRCh38..."
  rm -f "$BLACKLIST"  # not kept: an empty file an earlier version left, never the download
  fetch "https://raw.githubusercontent.com/PapenfussLab/gridss/${GRIDSS_BLACKLIST_COMMIT}/example/ENCFF356LFX.bed" "$BLACKLIST" || {
    echo "WARNING: Failed to download blacklist. GRIDSS will run without it."
    BLACKLIST=""
  }
fi

# GRIDSS runs in a 32 GiB container. Its main JVM gets the heap scripts/lib/jvm-heap.sh
# allows there (23.75 GiB), through --jvmheap and JAVA_TOOL_OPTIONS.
GRIDSS_XMX=$(jvm_xmx 32g)
# Build GRIDSS command
GRIDSS_ARGS=(
  gridss
  -r "${REF_FASTA_C}"
  -o "/genome/${SAMPLE}/sv_gridss/${SAMPLE}_gridss.vcf.gz"
  -a "/genome/${SAMPLE}/sv_gridss/${SAMPLE}_assembly.bam"
  -t "${THREADS}"
  --jvmheap "${GRIDSS_XMX#-Xmx}"
  --workingdir "/genome/${SAMPLE}/sv_gridss/work"
)

if [ -n "${BLACKLIST}" ] && [ -f "${BLACKLIST}" ]; then
  GRIDSS_ARGS+=(-b /genome/reference/ENCFF356LFX.bed)
fi

GRIDSS_ARGS+=("/genome/${SAMPLE}/${ALIGN_DIR}/${SAMPLE}_sorted.bam")

# GRIDSS via Docker Hub image (1.4 GB, includes all dependencies: Java 11, R, bwa, samtools)
echo "Running GRIDSS (this takes 4-8 hours for 30X WGS)..."
# --rw reference/: on its first run GRIDSS writes <reference>.gridsscache,
# <reference>.img and <reference>.dict next to the FASTA (and a lock directory
# while it does). --workingdir: its ~50 GB of intermediate files go to
# sv_gridss/work/, removed once the VCF is written; -w puts its log in sv_gridss/.
run_in --rw "$(dirname "$REF_FASTA")" -w "/genome/${SAMPLE}/sv_gridss" \
  --cpus "${THREADS}" --memory 32g \
  -e JAVA_TOOL_OPTIONS="$(jvm_opts 32g)" \
  "${GRIDSS_IMAGE}" \
  "${GRIDSS_ARGS[@]}"

if ! wrote_vcf "$RAW"; then
  echo "ERROR: GRIDSS exited without a ${RAW}." >&2
  echo "  Its intermediate files are kept in ${OUTPUT_DIR}/work/ for a look." >&2
  exit 1
fi
rm -rf "${OUTPUT_DIR}/work"
mv -f "${RUN_FILE}.part" "$RUN_FILE"
write_high

echo "=== GRIDSS complete ==="
echo "VCF: ${RAW}"
echo "High-confidence VCF: ${HIGH}"
say_consensus
