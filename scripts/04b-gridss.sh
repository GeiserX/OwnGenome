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
# cache_step assigns these names after taking the token.
declare BAM GRIDSS_BLACKLIST RAW
validate_sample "$SAMPLE"
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT_DIR="${SAMPLE_DIR}/sv_gridss"
# The files assets/cache_inputs.tsv names; each variable is set by
# cache_step from what its token saw (scripts/lib/cache.sh).
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"
cache_at RAW "${OUTPUT_DIR}/${SAMPLE}_gridss.vcf.gz"
# The blacklist is always declared: the token sees it there or not, and -b
# follows what the token saw (cache_has), so the key and -b cannot disagree.
cache_at GRIDSS_BLACKLIST "${GENOME_DIR}/reference/ENCFF356LFX.bed"
HIGH="${OUTPUT_DIR}/${SAMPLE}_gridss.high.vcf.gz"
# GRIDSS's own high-confidence rule: QUAL >= 1000 with assembly support on both
# sides of the breakpoint. Both breakends of a pair carry one QUAL, and each
# one's AS is the other's RAS, so the filter keeps or drops a pair together.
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
echo "BAM: $(cache_path BAM)"
echo "WARNING: GRIDSS requires ~31 GB memory and 4-8 hours for 30X WGS."

# GRIDSS requires classic BWA index files (.amb .ann .bwt .pac .sa) alongside the reference.
# NOTE: BWA-MEM2 index files (.bwt.2bit.64 etc.) are NOT compatible — GRIDSS bundles
# classic bwa internally for its realignment step and needs the classic format.
BWA_MISSING=""
for ext in amb ann bwt pac sa; do
  if [ ! -f "${REF_FASTA}.${ext}" ]; then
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

# Skip only a finished VCF that was called from this BAM, reference, image
# and blacklist, by content (scripts/lib/cache.sh). A file cut short by a
# killed run, and one called from a replaced BAM, even under the same name,
# size and time, are called again.
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=1
# gridss_run: start the run, take its token and check the inputs as it saw
# them. GRIDSS writes the reference's dictionary beside it on its first run
# when there is none, which would change an input of this run while it runs:
# the seal would then refuse 4-8 hours of work. So a reference without its
# dictionary stops the step before GRIDSS starts.
gridss_run() {
  cache_step 04b call
  cache_image "$GRIDSS_IMAGE"
  cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
    res/reference "$REF_FASTA" 'res/reference#.fai' "${REF_FASTA}.fai"
  if ! cache_has 'res/reference#~.dict'; then
    echo "ERROR: Reference dictionary not found: ${REF_DICT}" >&2
    echo "  GRIDSS would write it beside the reference while it runs. Generate it first with:" >&2
    echo "  docker run --rm -v \"${GENOME_DIR}:/genome\" ${GATK_IMAGE} gatk CreateSequenceDictionary -R ${REF_FASTA_C}" >&2
    exit 1
  fi
}
# old_gridss_done: the check from before receipts, which adopts a finished VCF
# once (docs/design/cache-keys.md).
old_gridss_done() { have_output "$RAW"; }
gridss_run
if cache_current old_gridss_done; then
  echo "GRIDSS output already exists, skipping GRIDSS."
  cache_kept
  echo "Delete to re-run: rm -rf ${OUTPUT_DIR}"
  write_high
  say_consensus
  exit 0
fi

# GRIDSS fails without a clear message when its JVM cannot get the memory
# (docs/lessons-learned.md). Docker's own limit is what counts, so the step is
# skipped, with the reason, when Docker has less than GRIDSS_MIN_MEM_GB (32).
GRIDSS_MIN_MEM_GB=${GRIDSS_MIN_MEM_GB:-32}
DOCKER_MEM=$("$CONTAINER_ENGINE" info --format '{{.MemTotal}}' 2>/dev/null || true)
if [[ "$DOCKER_MEM" =~ ^[0-9]+$ ]]; then
  if [ $((DOCKER_MEM / 1000000000)) -lt "$GRIDSS_MIN_MEM_GB" ]; then
    echo "SKIPPED: Docker has $((DOCKER_MEM / 1000000000)) GB of memory; GRIDSS needs ${GRIDSS_MIN_MEM_GB} GB."
    echo "  Give Docker more memory, or set GRIDSS_MIN_MEM_GB to try with less."
    exit 0
  fi
else
  echo "WARNING: could not read Docker's memory limit; GRIDSS needs ${GRIDSS_MIN_MEM_GB} GB."
fi

mkdir -p "$OUTPUT_DIR"

# Download the ENCODE blacklist for hg38 if the token did not see it, from the
# commit of the GRIDSS repository pinned in versions.env. An empty file left
# by an earlier version of this script is fetched again.
if ! cache_nonempty res/blacklist; then
  BLACKLIST_AT=$(cache_path GRIDSS_BLACKLIST)
  echo "Downloading ENCODE blacklist for GRCh38..."
  rm -f "$BLACKLIST_AT"  # not kept: an empty file an earlier version left, never the download
  fetch "https://raw.githubusercontent.com/PapenfussLab/gridss/${GRIDSS_BLACKLIST_COMMIT}/example/ENCFF356LFX.bed" "$BLACKLIST_AT" || {
    echo "WARNING: Failed to download blacklist. GRIDSS will run without it."
    rm -f "$BLACKLIST_AT"
  }
fi

# GRIDSS runs in a 32 GiB container. Its main JVM gets the heap scripts/lib/jvm-heap.sh
# allows there (23.75 GiB), through --jvmheap and JAVA_TOOL_OPTIONS.
GRIDSS_XMX=$(jvm_xmx 32g)
# Build GRIDSS command
GRIDSS_ARGS=(
  gridss
  -r "${REF_FASTA_C}"
  -o "$(cpath "$RAW")"
  -a "/genome/${SAMPLE}/sv_gridss/${SAMPLE}_assembly.bam"
  -t "${THREADS}"
  --jvmheap "${GRIDSS_XMX#-Xmx}"
  --workingdir "/genome/${SAMPLE}/sv_gridss/work"
)

# The run as GRIDSS starts it, with the blacklist the token sees now (it may
# have just been downloaded): -b follows that, and the seal refuses when the
# blacklist came or went since. RAW names the output in the run's staging
# folder, the same one for both tokens of this run.
gridss_run
if cache_nonempty res/blacklist; then
  GRIDSS_ARGS+=(-b "$(cpath "$GRIDSS_BLACKLIST")")
fi
# GRIDSS resumes from what its working folder and assembly hold, whatever
# inputs made them: a run of other inputs starts from nothing.
rm -rf "${OUTPUT_DIR}/work" "${OUTPUT_DIR}/${SAMPLE}_assembly.bam" "${OUTPUT_DIR}/${SAMPLE}_assembly.bam.bai"

GRIDSS_ARGS+=("$(cpath "$BAM")")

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
  cache_clear RAW
  exit 1
fi
rm -rf "${OUTPUT_DIR}/work"
cache_seal
write_high

echo "=== GRIDSS complete ==="
echo "VCF: ${RAW}"
echo "High-confidence VCF: ${HIGH}"
say_consensus
