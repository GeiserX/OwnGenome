#!/usr/bin/env bash
# Long-read Alignment — minimap2 + samtools sort (FASTQ/BAM to sorted BAM)
# Supports Oxford Nanopore (ONT) and PacBio HiFi long-read data.
# Alternative to step 02 (short-read alignment). Outputs to aligned_longread/ to avoid conflicts.
# Input: single FASTQ (.fastq.gz) or unaligned BAM (.bam) + GRCh38 reference
# Output: sorted BAM + BAI index in $GENOME_DIR/<sample>/aligned_longread/
#
# Long reads are single-end (no R1/R2 pairs). Set PLATFORM to select the minimap2 preset:
#   PLATFORM=ont   -> Oxford Nanopore (minimap2 preset: map-ont)
#   PLATFORM=hifi  -> PacBio HiFi/CCS (minimap2 preset: map-hifi)
# An unaligned BAM whose read groups name the other platform stops the step
# (og longread platform-check).
#
# ONT: the basecaller model goes into the BAM's @RG DS field
# (DS:basecall_model=...), where step 03e reads it to pick the Clair3 model.
# It comes from BASECALL_MODEL (e.g. dna_r10.4.1_e8.2_400bps_sup@v5.0.0;
# needed for FASTQ input), else from the unaligned BAM's own @RG DS, which
# Dorado writes.
# HiFi: the instrument goes into the @RG PM field (PM:REVIO, PM:SEQUELII),
# where step 03e reads it to pick hifi_revio or hifi_sequel2. It comes from
# an unaligned PacBio BAM's own @RG PM; FASTQ input has none.
#
# Runtime: ~1-3 hours for 30X long-read WGS depending on read length and throughput.
#
# The BAM is written under a temporary name, indexed and checked with samtools
# quickcheck, and only then renamed, as in step 02: a killed run leaves no
# <sample>_sorted.bam behind for steps 03e and 04c to trust. THREADS (default
# 8) sets the CPUs of minimap2 and of samtools sort.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
PLATFORM=${PLATFORM:?Set PLATFORM to ont or hifi}
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
REF="$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/aligned_longread"

# Select minimap2 preset based on platform
case "$PLATFORM" in
  ont)
    MM2_PRESET="map-ont"
    RG_PLATFORM="ONT"
    ;;
  hifi)
    MM2_PRESET="map-hifi"
    RG_PLATFORM="PACBIO"
    ;;
  *)
    echo "ERROR: PLATFORM must be 'ont' or 'hifi', got '${PLATFORM}'" >&2
    exit 1
    ;;
esac

# Find input file: look for FASTQ first, then unaligned BAM
# Long-read data is typically a single file (not paired-end)
INPUT_FILE=""
for candidate in \
  "${SAMPLE_DIR}/fastq/${SAMPLE}.fastq.gz" \
  "${SAMPLE_DIR}/fastq/${SAMPLE}_lr.fastq.gz" \
  "${SAMPLE_DIR}/fastq/${SAMPLE}.fq.gz" \
  "${SAMPLE_DIR}/fastq/${SAMPLE}.bam"; do
  if [ -f "$candidate" ]; then
    INPUT_FILE="$candidate"
    break
  fi
done

# Allow explicit override via INPUT env var
INPUT_FILE="${INPUT:-${INPUT_FILE}}"

# Resolve GENOME_DIR once (Docker resolves symlinks for bind mounts, so the
# container-relative path must be computed from the real filesystem path).
_resolve() {
  realpath -- "$1" 2>/dev/null \
    || readlink -f -- "$1" 2>/dev/null \
    || printf '%s\n' "$1"
}
REAL_GENOME=$(_resolve "$GENOME_DIR")

# Validate INPUT is physically inside GENOME_DIR (Docker only mounts GENOME_DIR).
# Resolve symlinks so a link under GENOME_DIR pointing outside still fails.
if [ -n "${INPUT_FILE}" ] && [ -f "${INPUT_FILE}" ]; then
  REAL_INPUT=$(_resolve "$INPUT_FILE")
  case "$REAL_INPUT" in
    "${REAL_GENOME}/"*)
      ;;
    *)
      echo "ERROR: INPUT path must be physically inside GENOME_DIR (${GENOME_DIR})." >&2
      echo "  Resolved INPUT: ${REAL_INPUT}" >&2
      echo "  Resolved GENOME_DIR: ${REAL_GENOME}" >&2
      echo "  The Docker container only mounts GENOME_DIR. Copy or move your file:" >&2
      echo "  cp \"${INPUT_FILE}\" \"${SAMPLE_DIR}/fastq/\"" >&2
      exit 1
      ;;
  esac
fi

if [ -z "$INPUT_FILE" ] || [ ! -f "$INPUT_FILE" ]; then
  echo "ERROR: No long-read input file found." >&2
  echo "Looked for:" >&2
  echo "  ${SAMPLE_DIR}/fastq/${SAMPLE}.fastq.gz" >&2
  echo "  ${SAMPLE_DIR}/fastq/${SAMPLE}_lr.fastq.gz" >&2
  echo "  ${SAMPLE_DIR}/fastq/${SAMPLE}.fq.gz" >&2
  echo "  ${SAMPLE_DIR}/fastq/${SAMPLE}.bam" >&2
  echo "Set INPUT=/path/to/reads to override." >&2
  exit 1
fi

# An unaligned BAM names its own platform in its read groups (Dorado writes
# PL:ONT and basecall_model=, PacBio PL:PACBIO and READTYPE=). Stop when they
# name the other platform than PLATFORM: map-hifi on nanopore reads, or
# map-ont on HiFi reads, still aligns, and step 03e then calls with the wrong
# model. A FASTQ names no platform, so it is not checked.
if [[ "$REAL_INPUT" == *.bam ]]; then
  run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$SAMTOOLS_IMAGE" \
    /pgp-bin/og longread platform-check --platform "$PLATFORM" --bam "/genome/${REAL_INPUT#"${REAL_GENOME}/"}" \
    || { echo "ERROR: the reads' platform does not match PLATFORM=${PLATFORM} (see above); nothing was aligned." >&2; exit 1; }
fi

# The basecaller model, for step 03e. Read only for ONT: the HiFi model
# follows the instrument instead (below).
BASECALLER=""
[ "$PLATFORM" != ont ] || BASECALLER="${BASECALL_MODEL:-}"
case "$BASECALLER" in
  *[!A-Za-z0-9._@+-]*)
    echo "ERROR: BASECALL_MODEL holds characters a basecaller model name never has: '${BASECALLER}'" >&2
    exit 2 ;;
esac
# An unaligned BAM's read groups say which basecaller made the reads.
# BASECALL_MODEL may only fill in a header that names none: one that names
# another model, or several, stops here, so the aligned BAM never carries a
# model the reads were not basecalled with. Read groups that name several
# models stop also with CLAIR3_MODEL: one Clair3 model cannot fit reads from
# several basecallers, and the aligned BAM has one read group, so step 03e
# could no longer see them. Read groups that name one model and others none
# stop only when neither override resolves them: a BASECALL_MODEL equal to the
# named model (recorded in the aligned BAM), or CLAIR3_MODEL, which forces
# step 03e's model (the aligned BAM then names none).
if [ "$PLATFORM" = ont ] && [[ "$REAL_INPUT" == *.bam ]]; then
  BC_ARGS=(--basecaller-only --bam "/genome/${REAL_INPUT#"${REAL_GENOME}/"}")
  [ -z "$BASECALLER" ] || BC_ARGS+=(--basecaller "$BASECALLER")
  [ -z "${CLAIR3_MODEL:-}" ] || BC_ARGS+=(--model "$CLAIR3_MODEL")
  if ! BASECALLER=$(run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$SAMTOOLS_IMAGE" \
    /pgp-bin/og longread clair3-model "${BC_ARGS[@]}"); then
    if [ -n "${BASECALL_MODEL:-}" ]; then
      echo "ERROR: BASECALL_MODEL does not fit the unaligned BAM's read groups (see above)." >&2
    elif [ -n "${CLAIR3_MODEL:-}" ]; then
      echo "ERROR: the unaligned BAM's read groups name more than one basecaller model (see above); CLAIR3_MODEL cannot stand for them all." >&2
    else
      echo "ERROR: the unaligned BAM's read groups do not name one basecaller model (see above). Set BASECALL_MODEL when some name it and the others none, or CLAIR3_MODEL to force one Clair3 model for every read." >&2
    fi
    exit 2
  fi
  if [ -z "$BASECALLER" ] && [ -n "${CLAIR3_MODEL:-}" ]; then
    echo "NOTE: the unaligned BAM's read groups do not name one basecaller model for every read; CLAIR3_MODEL picks step 03e's model." >&2
  fi
  # The header value goes into the minimap2 -R string too: same character rule,
  # but a bad header is not the user's input, so warn and drop it.
  case "$BASECALLER" in
    *[!A-Za-z0-9._@+-]*)
      echo "WARNING: ignoring a basecall_model in the BAM header with characters a model name never has: '${BASECALLER}'" >&2
      BASECALLER="" ;;
  esac
fi
RG_DS=""
if [ -n "$BASECALLER" ]; then
  RG_DS="\tDS:basecall_model=${BASECALLER}"
elif [ "$PLATFORM" = ont ]; then
  echo "NOTE: no basecaller model known (set BASECALL_MODEL); step 03e will then need BASECALL_MODEL or CLAIR3_MODEL."
fi
# HiFi: the instrument (PM) of an unaligned PacBio BAM, for step 03e, which
# picks the Revio or the Sequel II Clair3 model from it.
RG_PM=""
if [ "$PLATFORM" = hifi ]; then
  INSTRUMENT=""
  if [[ "$REAL_INPUT" == *.bam ]]; then
    INSTRUMENT=$(run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$SAMTOOLS_IMAGE" \
      /pgp-bin/og longread clair3-model --instrument-only --bam "/genome/${REAL_INPUT#"${REAL_GENOME}/"}") \
      || { echo "NOTE: the instrument of the unaligned BAM could not be read (see above)." >&2; INSTRUMENT=""; }
  fi
  case "$INSTRUMENT" in
    *[!A-Za-z0-9]*)
      echo "WARNING: ignoring an instrument (PM) in the BAM header with characters an instrument name never has: '${INSTRUMENT}'" >&2
      INSTRUMENT="" ;;
  esac
  if [ -n "$INSTRUMENT" ]; then
    RG_PM="\tPM:${INSTRUMENT}"
  else
    echo "NOTE: no PacBio instrument known (no PM in an unaligned BAM's @RG); step 03e will then need CLAIR3_MODEL (hifi_revio or hifi_sequel2)."
  fi
fi

echo "=== Long-read Alignment: ${SAMPLE} ==="
echo "Platform: ${PLATFORM} (minimap2 preset: ${MM2_PRESET})"
echo "Input: ${INPUT_FILE}"
echo "Reference: ${REF}"
echo "Output: ${OUTPUT_DIR}/"
echo "Threads: ${THREADS}"
[ -z "$BASECALLER" ] || echo "Basecaller model: ${BASECALLER}"

# Validate reference exists
if [ ! -f "$REF" ]; then
  echo "ERROR: Reference not found: ${REF}" >&2
  exit 1
fi

mkdir -p "$OUTPUT_DIR"

BAM="${OUTPUT_DIR}/${SAMPLE}_sorted.bam"
TMP_BAM="${OUTPUT_DIR}/${SAMPLE}_sorted.tmp.bam"
SORT_TMP="${OUTPUT_DIR}/${SAMPLE}.sort_tmp"
# Whatever this run leaves half written goes when it exits, finished or not.
cleanup() { rm -rf "$TMP_BAM" "${TMP_BAM}.bai" "$SORT_TMP"; }
trap cleanup EXIT

# Compute container-relative input path from resolved paths.
# Docker resolves symlinks on bind mounts, so /genome/ maps to REAL_GENOME.
REAL_INPUT=${REAL_INPUT:-$(_resolve "$INPUT_FILE")}
INPUT_RELPATH="${REAL_INPUT#"${REAL_GENOME}/"}"

# Align + sort
# Long-read minimap2 does NOT use a pre-built .mmi index — the preset-specific index
# differs from the short-read one. minimap2 builds it on the fly from the FASTA.
# $1 = reads path inside the container, or - to read FASTQ from stdin.
# Any further arguments are extra minimap2 options.
# samtools sort spills to SORT_TMP (aligned_longread/<sample>.sort_tmp), a
# directory of its own that the trap removes, not to the container's own disk;
# -m is per thread, so the container gets THREADS + 4 GB.
SORT_MEM_GB=$((THREADS + 4))
_align_and_sort() {
  local reads="$1"
  shift
  # Only the uBAM path pipes reads in; -i on file input would make docker
  # read this script's stdin.
  local stdin_flag=()
  [ "$reads" = "-" ] && stdin_flag=(-i)
  run_in ${stdin_flag[@]+"${stdin_flag[@]}"} \
    --cpus "${THREADS}" --memory 16g \
    "$MINIMAP2_IMAGE" \
    minimap2 -t "${THREADS}" -a -x "${MM2_PRESET}" \
      --MD -Y \
      -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:${RG_PLATFORM}\tLB:${SAMPLE}${RG_DS}${RG_PM}" \
      "$@" \
      "${REF_FASTA_C}" \
      "$reads" \
  | run_in -i \
    --cpus "${THREADS}" --memory "${SORT_MEM_GB}g" \
    "$SAMTOOLS_IMAGE" \
    samtools sort -@ "${THREADS}" -m 1G -T "$(cpath "$SORT_TMP")/sort" \
      -o "$(cpath "$TMP_BAM")"
}

# PacBio HiFi reads are CCS reads with a predicted accuracy (the rq tag) of
# 0.99 (Q20) or more. A CLR subreads.bam is not HiFi, and the reads.bam that
# ccs --all writes (Sequel IIe, SMRT Link 10 and later) mixes HiFi reads with
# polished reads under Q20 and unpolished ones (rq -1). minimap2's map-hifi
# and Clair3's HiFi model assume Q20 reads. So for an unaligned HiFi BAM the
# step stops on a read group whose READTYPE is not CCS, and keeps only the
# reads with rq >= 0.99, or with no rq tag at all.
HIFI_KEEP='!exists([rq]) || [rq]>=0.99'
if [ "$PLATFORM" = hifi ] && [[ "$INPUT_RELPATH" == *.bam ]]; then
  HEADER=$(run_in --cpus 1 --memory 1g "$SAMTOOLS_IMAGE" \
    samtools view -H "/genome/${INPUT_RELPATH}")
  READTYPES=$(grep '^@RG' <<<"$HEADER" | grep -o 'READTYPE=[A-Za-z_]*' | cut -d= -f2 | sort -u || true)
  for t in $READTYPES; do
    if [ "$t" != CCS ]; then
      echo "ERROR: a read group of ${INPUT_FILE} says READTYPE=${t}: these are not HiFi (CCS) reads." >&2
      echo "  CLR subreads need ccs first; a reads.bam with several read types needs extracthifi (PacBio pbtk)." >&2
      exit 1
    fi
  done
  TOTAL_READS=$(run_in --cpus "${THREADS}" --memory 2g "$SAMTOOLS_IMAGE" \
    samtools view -c -@ "${THREADS}" "/genome/${INPUT_RELPATH}")
  HIFI_READS=$(run_in --cpus "${THREADS}" --memory 2g "$SAMTOOLS_IMAGE" \
    samtools view -c -@ "${THREADS}" -e "$HIFI_KEEP" "/genome/${INPUT_RELPATH}")
  if ! [[ "$TOTAL_READS" =~ ^[0-9]+$ && "$HIFI_READS" =~ ^[0-9]+$ ]]; then
    echo "ERROR: could not count the reads of ${INPUT_FILE} (got '${TOTAL_READS}' and '${HIFI_READS}')." >&2
    exit 1
  fi
  echo "HiFi reads (rq >= 0.99 or no rq tag): ${HIFI_READS} of ${TOTAL_READS} kept, $((TOTAL_READS - HIFI_READS)) dropped."
  if [ "$HIFI_READS" -eq 0 ]; then
    echo "ERROR: no HiFi read is left in ${INPUT_FILE}: every read has rq below 0.99." >&2
    echo "  Use the hifi_reads.bam of the run, or make one with extracthifi (PacBio pbtk)." >&2
    exit 1
  fi
  if [ "$HIFI_READS" -lt "$TOTAL_READS" ]; then
    echo "NOTE: the dropped reads are under Q20 (rq below 0.99, or -1 for unpolished reads), not HiFi."
  fi
fi

mkdir -p "$SORT_TMP"
echo "[1/2] Aligning long reads with minimap2 (preset: ${MM2_PRESET})..."
echo "       This takes 1-3 hours for 30X long-read WGS."
if [[ "$INPUT_RELPATH" == *.bam ]]; then
  # minimap2 reads FASTA/FASTQ only. An unaligned BAM (the usual PacBio HiFi
  # delivery) is streamed through samtools fastq; -T MM,ML,MN puts the base
  # modification tags in the read comment and minimap2 -y copies them back.
  # MN is the read length MM and ML were written for: it lets a reader tell
  # stale offsets, and modkit needs it to use supplementary records. -Y keeps
  # every record's full sequence, so the original MN stays true.
  echo "       Unaligned BAM input: converting to FASTQ on the fly (MM/ML/MN tags kept)."
  if [ "$PLATFORM" = hifi ]; then
    # Only the HiFi reads counted above reach minimap2.
    run_in \
      --cpus 2 --memory 4g \
      "$SAMTOOLS_IMAGE" \
      samtools view -u -e "$HIFI_KEEP" "/genome/${INPUT_RELPATH}" \
    | run_in -i \
      --cpus 2 --memory 4g \
      "$SAMTOOLS_IMAGE" \
      samtools fastq -T MM,ML,MN - \
    | _align_and_sort - -y
  else
    run_in \
      --cpus 2 --memory 4g \
      "$SAMTOOLS_IMAGE" \
      samtools fastq -T MM,ML,MN "/genome/${INPUT_RELPATH}" \
    | _align_and_sort - -y
  fi
else
  _align_and_sort "/genome/${INPUT_RELPATH}"
fi

# Index and check, then rename. The old index goes first, so an index never
# sits next to a BAM it was not built from.
echo "[2/2] Indexing and checking BAM..."
run_in \
  --cpus "${THREADS}" --memory 2g \
  "$SAMTOOLS_IMAGE" \
  samtools index -@ "${THREADS}" "$(cpath "$TMP_BAM")"
run_in \
  --cpus 1 --memory 1g \
  "$SAMTOOLS_IMAGE" \
  samtools quickcheck -v "$(cpath "$TMP_BAM")"
rm -f "${BAM}.bai"
mv -f "$TMP_BAM" "$BAM"
mv -f "${TMP_BAM}.bai" "${BAM}.bai"

echo "=== Long-read Alignment complete ==="
echo "BAM: ${BAM}"
echo "Index: ${BAM}.bai"
ls -lh "$BAM" 2>/dev/null || true
echo ""
echo "Next steps:"
echo "  - Variant calling: PLATFORM=${PLATFORM} ./scripts/03e-clair3.sh ${SAMPLE} [male|female]"
echo "  - SV calling:      ALIGN_DIR=aligned_longread ./scripts/04c-sniffles2.sh ${SAMPLE}"
# DeepVariant's only ONT model is trained on R10.4 reads and it has none for
# R9 chemistry, so suggest it only when the basecaller allows it.
if [ "$PLATFORM" != ont ]; then
  echo "  - Or DeepVariant: ALIGN_DIR=aligned_longread MODEL_TYPE=PACBIO ./scripts/03-deepvariant.sh ${SAMPLE} [male|female]"
else
  case "$BASECALLER" in
    *r9.[0-9]*|*r9[0-9][0-9]*)
      echo "  - Not DeepVariant: it has no model for R9 reads (${BASECALLER}). Step 03e needs CLAIR3_MODEL set to a Clair3 R9.4.1 model; the pinned image holds none." ;;
    *r10.4*)
      echo "  - Or DeepVariant: ALIGN_DIR=aligned_longread MODEL_TYPE=ONT_R104 ./scripts/03-deepvariant.sh ${SAMPLE} [male|female]" ;;
    *)
      echo "  - Or DeepVariant, for R10.4 reads only (it has no model for R9.4.1): ALIGN_DIR=aligned_longread MODEL_TYPE=ONT_R104 ./scripts/03-deepvariant.sh ${SAMPLE} [male|female]" ;;
  esac
fi
