#!/usr/bin/env bash
# Manta — Structural variant calling (deletions, duplications, inversions, translocations)
# Input: sorted BAM + GRCh38 reference
# Output: diploidSV.vcf.gz (the structural variant calls), with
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
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare BAM CALL_REGIONS DIPLOID RAW WORKFLOW
validate_sample "$SAMPLE"
ALIGN_DIR=${ALIGN_DIR:-aligned}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
cache_at REF "$REF_FASTA"
cache_at CALL_REGIONS "${MANTA_CALL_REGIONS:-}"
MANTA_DIR="${SAMPLE_DIR}/manta"
VARIANTS="${MANTA_DIR}/results/variants"
cache_at DIPLOID "${VARIANTS}/diploidSV.vcf.gz"
cache_at RAW "${VARIANTS}/diploidSV.raw.vcf.gz"
# The launcher configManta.py writes, in the run folder.
cache_at WORKFLOW "${MANTA_DIR}/runWorkflow.py"

echo "=== Manta SV Calling: ${SAMPLE} ==="
echo "Input BAM: $(cache_path BAM)"
echo "Reference: ${REF_FASTA}"
echo "Output: $(cache_path DIPLOID)"
[ -z "${MANTA_CALL_REGIONS:-}" ] || echo "Call regions: ${MANTA_CALL_REGIONS}"

# A finished run is reused only when it was called the way this run would call
# it, by content (scripts/lib/cache.sh): the same BAM, reference, call regions
# and image. Manta's own calls (RAW) have one receipt and the converted file
# (DIPLOID) another, so a run stopped between them goes on with the conversion.
# An interrupted run is resumed only when its workspace was configured from the
# same inputs. Else the old folder is moved to <sample>/previous/<time>/ and the
# BAM is called again.
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=alignment
# manta_run RUN: start RUN (call or configure) and check its inputs.
manta_run() {
  cache_step 04 "$1"
  cache_need alignment "$(cache_path BAM)" 'alignment#.bai' "$(cache_path BAM).bai" \
    res/reference "$REF_FASTA" 'res/reference#.fai' "${REF_FASTA}.fai"
  [ -z "${MANTA_CALL_REGIONS:-}" ] || cache_need res/call_regions "$MANTA_CALL_REGIONS" \
    'res/call_regions#.tbi' "${MANTA_CALL_REGIONS}.tbi"
  cache_image "$MANTA_IMAGE"
}
# old_run: the check from before receipts. DONE_FILE held the settings, the BAM's
# input_stamp and the stamp of the finished calls. Nothing writes it now.
DONE_FILE="${MANTA_DIR}/${SAMPLE}.done"
old_run() {
  local key diploid raw
  diploid=$(cache_path DIPLOID); raw=$(cache_path RAW)
  [ -f "$diploid" ] && [ -f "${diploid}.tbi" ] && [ -f "$raw" ] && [ -f "${raw}.tbi" ] && [ -f "${BAM}.bai" ] || return 1
  key="bam=${BAM} reference=${REF_FASTA} regions=${MANTA_CALL_REGIONS:-all} image=${MANTA_IMAGE}
$(input_stamp "$BAM")" || return 1
  made_from "$DONE_FILE" "$key" "$diploid"
}
# manta_done: the message of a skip.
manta_done() {
  echo "Manta already done for ${SAMPLE}: $(cache_path DIPLOID)"
  echo "To run it again, delete ${MANTA_DIR}/ first."
  cache_kept kept_note 04-manta.sh "$(cache_path DIPLOID)" "$DONE_FILE" ""
}
if cache_old BAM RAW old_run; then manta_done; exit 0; fi

# cache_step makes its staging folder in the run folder, so look before it. An
# empty folder is removed. What is in another one can be the user's, the
# pipeline's, an earlier version's or of another input, so all of it is kept.
OLD_RUN=false
if [ -d "$MANTA_DIR" ] && ! rmdir "$MANTA_DIR" 2>/dev/null; then OLD_RUN=true; fi
manta_run call
if cache_current old_run; then
  # Nobody can say what these calls were made from, so nothing is made from them.
  if [ "$CACHE_KEPT" = unknown ]; then manta_done; exit 0; fi
  CALLS=$CACHE_KEPT   # empty when the BAM was not read again
else
  CALLS=new
  # Step 1: Configure Manta (skipped when an interrupted run of these inputs can
  # be resumed). The workflow keeps a list of its finished tasks, so a finished
  # one writes nothing again: FINISHED says that it ended.
  FINISHED="${MANTA_DIR}/workflow.finished"
  # The workflow opens its files at the paths it was configured with, and the
  # receipt of the workspace knows only their content. READS_FILE holds those paths,
  # so with the same BAM in another ALIGN_DIR the workflow is configured again.
  READS_FILE="${MANTA_DIR}/workflow.reads"
  # shellcheck disable=SC2034  # cache_step reads it
  CACHE_MARK=   # Manta runs from here, so the BAM is read whole
  manta_run configure
  READS="bam=$(cpath "$BAM") reference=${REF_FASTA_C}"
  [ -z "$CALL_REGIONS" ] || READS+=" regions=$(cpath "$CALL_REGIONS")"
  if [ ! -e "$FINISHED" ] && [ "$(cat "$READS_FILE" 2> /dev/null)" = "$READS" ] && cache_hit; then
    echo "Found an unfinished Manta run in ${MANTA_DIR}/; resuming it."
  else
    cache_drop
    if $OLD_RUN; then
      ASIDE=$(previous_dir "$SAMPLE_DIR") || exit 1
      # A folder of root cannot be renamed by the user, so the container does it.
      move_into "$ASIDE" "$MANTA_DIR" 2>/dev/null \
        || run_in --root "${MANTA_IMAGE}" mv "/genome/${SAMPLE}/manta" "/genome/${ASIDE#"${GENOME_DIR}/"}/manta" \
        || { echo "ERROR: could not move ${MANTA_DIR}/ to ${ASIDE}/." >&2; exit 1; }
      echo "NOTE: ${MANTA_DIR}/ held no run known to come from these inputs. It was moved to ${ASIDE}/manta/; delete it when you no longer need it."
    fi
    manta_run configure
    REGION_ARGS=()
    [ -z "$CALL_REGIONS" ] || REGION_ARGS=(--callRegions "$(cpath "$CALL_REGIONS")")
    echo "Configuring Manta..."
    run_in \
      --cpus "$THREADS" --memory 16g \
      "${MANTA_IMAGE}" \
      configManta.py \
        --bam "$(cpath "$BAM")" \
        --referenceFasta "${REF_FASTA_C}" \
        ${REGION_ARGS[@]+"${REGION_ARGS[@]}"} \
        --runDir "/genome/${SAMPLE}/manta"
    printf '%s\n' "$READS" > "$READS_FILE"
    cache_take WORKFLOW
    cache_seal
  fi

  # Step 2: Run Manta workflow. It writes its results in the run folder. Its calls
  # go into staging under the name RAW, and cache_seal publishes them.
  manta_run call
  cache_continue "$WORKFLOW"
  echo "Running Manta (this takes 1-3 hours for 30X WGS)..."
  run_in \
    --cpus "$THREADS" --memory 16g \
    "${MANTA_IMAGE}" \
    "/genome/${SAMPLE}/manta/runWorkflow.py" -j "$THREADS" -g 16
  : > "$FINISHED"
  WROTE=$(cache_path DIPLOID)
  if [ ! -f "$WROTE" ] || [ ! -f "${WROTE}.tbi" ]; then
    echo "ERROR: Manta finished without ${WROTE}(.tbi)." >&2
    echo "  Run this step again: it starts from the beginning." >&2
    exit 1
  fi
  mv -f "$WROTE" "$RAW"
  mv -f "${WROTE}.tbi" "${RAW}.tbi"
  cache_seal
fi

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
# shellcheck disable=SC2034  # cache_step reads it
CACHE_MARK=   # the conversion does not read the BAM
cache_step 04 inversions
cache_need raw "$(cache_path RAW)" 'raw#.tbi' "$(cache_path RAW).tbi" \
  res/reference "$REF_FASTA" 'res/reference#.fai' "${REF_FASTA}.fai"
cache_image "$MANTA_IMAGE"
cache_og
if cache_current old_run; then
  # The converted file is no better known than the calls it was made from.
  [ -n "$CALLS" ] || CACHE_KEPT=
  manta_done
  exit 0
fi
[ "$CALLS" = new ] || echo "Manta's calls fit these inputs: ${RAW}; converting the inversions only."
# What is there under the name of the converted file can be the pipeline's, so it
# is kept, unless its receipt shows that a step of OwnGenome wrote these bytes (from
# other calls or with another og).
WROTE=$(cache_path DIPLOID)
OLD=("$WROTE")
[ ! -e "${WROTE}.tbi" ] || OLD+=("${WROTE}.tbi")
if [ -f "$WROTE" ] && "$(og_bin)" cache sealed "${OLD[@]}"; then
  rm -f "${OLD[@]}" "${OLD[@]/%/.ogkey}"
elif [ -e "$WROTE" ]; then
  ASIDE=$(previous_dir "$SAMPLE_DIR") || exit 1
  move_into "$ASIDE" "$WROTE" || { echo "ERROR: could not move ${WROTE} to ${ASIDE}/." >&2; exit 1; }
  [ ! -e "${WROTE}.tbi" ] || move_into "$ASIDE" "${WROTE}.tbi"
  echo "NOTE: ${WROTE} is not known to come from these calls and this og. It was moved to ${ASIDE}/; delete it when you no longer need it."
fi
# The breakends convertInversion.py converts: ALT [p[t or t]p] with the mate
# on the same chromosome, two records per inversion.
N_BND=$(gzip -cd "$RAW" | awk -F'\t' '!/^#/ && ($5 ~ /^\[/ || $5 ~ /\]$/) {
  m = $5; sub(/^[^][]*[][]/, "", m); sub(/:.*/, "", m); if (m == $1) n++ } END { print n + 0 }')
if [ "$N_BND" -eq 0 ]; then
  # Nothing to convert, so no container: the calls stay as Manta wrote them.
  cp -f "$RAW" "$DIPLOID"
  cp -f "${RAW}.tbi" "${DIPLOID}.tbi"
  echo "Inversion conversion: 0 inversion breakend records in Manta's calls, nothing to convert; $(cache_path DIPLOID) is a copy of ${RAW}"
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
  ' _ "$REF_FASTA_C" "$(cpath "$RAW")"
  # shellcheck disable=SC2016  # expands inside the container
  run_in "${MANTA_IMAGE}" bash -c \
    '"$(dirname "$(readlink -f "$(command -v configManta.py)")")/../libexec/tabix" -f -p vcf "$1"' \
    _ "$(cpath "$DIPLOID")"
  if ! have_output "$DIPLOID" || [ ! -s "${DIPLOID}.tbi" ]; then
    echo "ERROR: the inversion conversion did not write $(cache_path DIPLOID)(.tbi)." >&2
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
