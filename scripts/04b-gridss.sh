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
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare BAM CACHE_TOKEN GRIDSS_BLACKLIST RAW
validate_sample "$SAMPLE"
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/sv_gridss"
cache_at RAW "${OUTPUT_DIR}/${SAMPLE}_gridss.vcf.gz"
cache_at GRIDSS_BLACKLIST "${GENOME_DIR}/reference/ENCFF356LFX.bed"
HIGH="${OUTPUT_DIR}/${SAMPLE}_gridss.high.vcf.gz"
# GRIDSS's own high-confidence rule: QUAL >= 1000 with assembly support on both
# sides of the breakpoint. Both breakends of a pair carry one QUAL, and each
# one's AS is the other's RAS, so the filter keeps or drops a pair together.
# A single breakend (no partner) has no RAS, so HIGH holds paired breakpoints only.
HIGH_EXPR='QUAL>=1000 && INFO/AS>0 && INFO/RAS>0'
require_image GRIDSS_IMAGE BCFTOOLS_IMAGE

# write_high: write HIGH from RAW with HIGH_EXPR, and its index. RAW stays as
# GRIDSS wrote it. Cheap (seconds), so it runs again on every call. Both are made
# in a folder of their own and moved when whole, so a run that fails or is killed
# leaves the pair from before, or no index, and never an index of other calls.
write_high() (
  dir=$(mktemp -d "${OUTPUT_DIR}/.high.XXXXXX")
  trap 'rm -rf "$dir"' EXIT
  new="${dir}/${HIGH##*/}"
  run_in --cpus 1 --memory 2g "$BCFTOOLS_IMAGE" \
    bcftools view -i "$HIGH_EXPR" -Oz -o "$(cpath "$new")" "$(cpath "$RAW")"
  run_in --cpus 1 --memory 2g "$BCFTOOLS_IMAGE" bcftools index -f -t "$(cpath "$new")"
  if ! wrote_vcf "$new" || [ ! -f "${new}.tbi" ]; then
    echo "ERROR: bcftools wrote no ${HIGH} with its index." >&2
    exit 1
  fi
  n_in=$(run_in "$BCFTOOLS_IMAGE" bcftools view -H "$(cpath "$RAW")" | wc -l | tr -d ' ')
  n_out=$(run_in "$BCFTOOLS_IMAGE" bcftools view -H "$(cpath "$new")" | wc -l | tr -d ' ')
  rm -f "${HIGH}.tbi"
  mv -f "$new" "$HIGH"
  mv -f "${new}.tbi" "${HIGH}.tbi"
  echo "High confidence: ${HIGH} (kept ${n_out} of ${n_in} breakend records: ${HIGH_EXPR})"
)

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

# People delete the BAM to save disk space: a finished result then stays.
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}.run"
if BAM=$(cache_path BAM) keep_without_bam 04b-gridss.sh "" "$RUN_FILE" "$(cache_path RAW)"; then exit 0; fi
# Validate inputs
for f in "$(cache_path BAM)" "$(cache_path BAM).bai" "$REF_FASTA" "${REF_FASTA}.fai"; do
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

# Skip only a finished VCF that was called from the same BAM, reference, image and
# blacklist, by content (scripts/lib/cache.sh).
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=alignment
# gridss_run: start the run and check its inputs.
gridss_run() {
  cache_step 04b call
  cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
    res/reference "$REF_FASTA" 'res/reference#.fai' "${REF_FASTA}.fai"
  cache_image "$GRIDSS_IMAGE"
}
# old_run: the check from before receipts. RUN_FILE held the settings and the
# BAM's input_stamp. Nothing writes it now.
old_run() {
  local key
  key="bam=${BAM} reference=${REF_FASTA} image=${GRIDSS_IMAGE}
$(input_stamp "$BAM")" || return 1
  have_output "$RAW" && [ -f "$RUN_FILE" ] && [ "$(cat "$RUN_FILE")" = "$key" ]
}
# gridss_done: the message of a skip.
gridss_done() {
  RAW=$(cache_path RAW)
  echo "GRIDSS output already exists (the same inputs), skipping GRIDSS."
  echo "Delete to re-run: rm -rf ${OUTPUT_DIR}"
  cache_kept kept_note 04b-gridss.sh "$RAW" "$RUN_FILE" ""
  write_high
  say_consensus
}
if cache_old BAM RAW old_run; then gridss_done; exit 0; fi
gridss_run
if cache_current old_run; then gridss_done; exit 0; fi
# Calls not known to be of these inputs go to previous/, also when the step is
# skipped below. GRIDSS writes the new ones in the staging folder.
ASIDE=""
for f in "$(cache_path RAW)" "$(cache_path RAW)".{tbi,ogkey,tbi.ogkey} "$HIGH" "${HIGH}.tbi"; do
  [ -e "$f" ] || [ -L "$f" ] || continue
  [ -n "$ASIDE" ] || ASIDE=$(previous_dir "$OUTPUT_DIR") || exit 1
  move_into "$ASIDE" "$f" || { echo "ERROR: could not move ${f} to ${ASIDE}/." >&2; exit 1; }
  [ "$f" != "$(cache_path RAW)" ] || echo "NOTE: ${f} is unfinished or not known to come from this BAM and these settings; moved to ${ASIDE}/."
done
# GRIDSS goes on from the assembly and the work files it finds, whatever made
# them. Only those of a cut-short run on the same files stay: PART holds its token.
PART="${RUN_FILE}.part"
drop_other_work() {
  [ ! -f "$PART" ] || [ "$(cat "$PART")" != "${CACHE_TOKEN} ${GRIDSS_IMAGE}" ] || return 0
  rm -rf "${OUTPUT_DIR}/work" "${OUTPUT_DIR}/${SAMPLE}_assembly.bam"* "$RUN_FILE" "$PART"
}
drop_other_work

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

# GRIDSS reads the reference's dictionary as <reference>.fasta.dict and writes it
# when it is not there. setup.sh writes <reference>.dict, so GRIDSS gets a copy of
# that one before it starts. og takes a copy for the same dictionary, so no other
# step's result misses because of it (docs/design/cache-keys.md).
if [ ! -s "$REF_DICT" ]; then
  echo "ERROR: Reference dictionary not found: ${REF_DICT}" >&2
  echo "Generate it with: docker run --rm -v \"${GENOME_DIR}:/genome\" ${GATK_IMAGE} gatk CreateSequenceDictionary -R ${REF_FASTA_C}" >&2
  exit 1
fi
if [ ! -s "${REF_FASTA}.dict" ]; then
  if ! cp "$REF_DICT" "${REF_FASTA}.dict.$$" || ! mv -f "${REF_FASTA}.dict.$$" "${REF_FASTA}.dict"; then
    rm -f "${REF_FASTA}.dict.$$"
    echo "ERROR: could not write ${REF_FASTA}.dict, a copy of ${REF_DICT} that GRIDSS needs. Make that folder writable, or copy the file by hand." >&2
    exit 1
  fi
fi
# contigs DICT: its sequences in order, as the first two columns of the .fai.
contigs() {
  awk -F'\t' '$1 == "@SQ" { sn = ln = ""
    for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^LN:/) ln = substr($i, 4) }
    print sn "\t" ln }' "$1"
}
for f in "$REF_DICT" "${REF_FASTA}.dict"; do
  contigs "$f" | cmp -s - <(cut -f 1,2 "${REF_FASTA}.fai") || {
    echo "ERROR: ${f} does not list the sequences of ${REF_FASTA}.fai in the same order. Delete it if it is of another reference, and make it again." >&2
    exit 1
  }
done
# Two references can have the same names and lengths. M5 is the digest of a
# sequence, so where both dictionaries give one, it is the same.
OTHER_M5=$(awk -F'\t' '$1 == "@SQ" { sn = m5 = ""
  for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^M5:/) m5 = tolower(substr($i, 4)) }
  if (m5 == "") next
  if (FILENAME == ARGV[1]) first[sn] = m5
  else if (sn in first && first[sn] != m5) { print sn; exit } }' "$REF_DICT" "${REF_FASTA}.dict")
if [ -n "$OTHER_M5" ]; then
  echo "ERROR: ${REF_DICT} and ${REF_FASTA}.dict are of two references: ${OTHER_M5} has another M5 (the digest of its sequence) in each. Delete the one that is not of ${REF_FASTA}. This step makes ${REF_FASTA}.dict again from ${REF_DICT}." >&2
  exit 1
fi

# Download the ENCODE blacklist for hg38 if not present, from the commit of
# the GRIDSS repository pinned in versions.env. An empty file left by an
# earlier version of this script is fetched again.
if ! cache_nonempty res/blacklist; then
  BLACKLIST_AT=$(cache_path GRIDSS_BLACKLIST)
  echo "Downloading ENCODE blacklist for GRCh38..."
  rm -f "$BLACKLIST_AT"  # not kept: an empty file an earlier version left, never the download
  fetch "https://raw.githubusercontent.com/PapenfussLab/gridss/${GRIDSS_BLACKLIST_COMMIT}/example/ENCFF356LFX.bed" "$BLACKLIST_AT" || {
    echo "WARNING: Failed to download blacklist. GRIDSS will run without it."
  }
fi
# The run as GRIDSS starts it: -b follows the blacklist its token sees now.
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=   # GRIDSS runs from here, so the BAM is read whole
gridss_run
drop_other_work
printf '%s\n' "${CACHE_TOKEN} ${GRIDSS_IMAGE}" > "$PART"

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

if cache_nonempty res/blacklist; then
  GRIDSS_ARGS+=(-b "$(cpath "$GRIDSS_BLACKLIST")")
fi

GRIDSS_ARGS+=("$(cpath "$BAM")")

# GRIDSS via Docker Hub image (1.4 GB, includes all dependencies: Java 11, R, bwa, samtools)
echo "Running GRIDSS (this takes 4-8 hours for 30X WGS)..."
# --rw reference/: on its first run GRIDSS writes <reference>.gridsscache and
# <reference>.img next to the FASTA (and a lock directory while it does). --workingdir: its ~50 GB of intermediate files go to
# sv_gridss/work/, removed once the VCF is written; -w puts its log in sv_gridss/.
run_in --rw "$(dirname "$REF_FASTA")" -w "/genome/${SAMPLE}/sv_gridss" \
  --cpus "${THREADS}" --memory 32g \
  -e JAVA_TOOL_OPTIONS="$(jvm_opts 32g)" \
  "${GRIDSS_IMAGE}" \
  "${GRIDSS_ARGS[@]}"

if ! wrote_vcf "$RAW"; then
  echo "ERROR: GRIDSS exited without a $(cache_path RAW)." >&2
  echo "  Its intermediate files are kept in ${OUTPUT_DIR}/work/ for a look." >&2
  exit 1
fi
cache_seal
rm -rf "${OUTPUT_DIR}/work"
rm -f "$PART"
write_high

echo "=== GRIDSS complete ==="
echo "VCF: ${RAW}"
echo "High-confidence VCF: ${HIGH}"
say_consensus
