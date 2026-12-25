#!/usr/bin/env bash
# Step 34: keep the alignments as CRAM (samtools)
# Input:  ${SAMPLE}/aligned/${SAMPLE}_sorted.bam (+ .bai) and the reference
# Output: ${SAMPLE}/aligned/${SAMPLE}_sorted.cram (+ .crai), about half the
#         size of the BAM, checked against it before anything else happens
#
# Usage: ./scripts/34-cram-archive.sh <sample_name>               write and check the CRAM
#        ./scripts/34-cram-archive.sh <sample_name> --delete-bam  the same, then delete the BAM
#        ./scripts/34-cram-archive.sh <sample_name> --restore     write the BAM back from the CRAM
#
# A CRAM stores each read as its difference from the reference, so it can only
# be read with the same reference FASTA it was written with: keep that file
# (REF_FASTA) as long as you keep the CRAM. The check is that the CRAM passes
# `samtools quickcheck`, matching `flagstat` counts and matching full-content
# `samtools checksum` reports (all records, fields and auxiliary tags).
# The BAM is deleted only with --delete-bam, only after that check passed in
# this run, and never when it failed. --restore writes the BAM back the same
# way, checked against the CRAM, for the bash steps, which read the BAM (the
# Nextflow pipeline reads a CRAM row itself; see docs/34-cram-archive.md).
# Archive and restore take the sample's lock, aligned/<sample>_sorted.lock:
# while one runs, a second one stops with an error instead of racing it.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [--delete-bam | --restore]}
MODE=${2:-archive}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
THREADS=${THREADS:-4}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
case "$MODE" in
  archive|--delete-bam|--restore) ;;
  *) echo "ERROR: unknown option '${MODE}'. Usage: $0 <sample_name> [--delete-bam | --restore]" >&2; exit 2 ;;
esac
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALN="${SAMPLE_DIR}/aligned"
BAM="${ALN}/${SAMPLE}_sorted.bam"
CRAM="${ALN}/${SAMPLE}_sorted.cram"
C="/genome/${SAMPLE}/aligned/${SAMPLE}_sorted"   # the same files inside a container

echo "=== Step 34: CRAM archive: ${SAMPLE} (${MODE#--}) ==="
echo "Reference: ${REF_FASTA}"

for f in "$REF_FASTA" "${REF_FASTA}.fai"; do
  [ -f "$f" ] || { echo "ERROR: File not found: ${f}" >&2; exit 1; }
done

# One archive or restore of a sample at a time. A second run on the same
# sample (another terminal, or a Nextflow CRAM_ARCHIVE task that reads this
# BAM, which takes the same lock) would delete or overwrite the files this one
# writes and checks, so it stops here. flock holds the lock on fd 9 until this
# script and the containers it started are gone, however they end (kill -9
# too), so a lock is never left behind; the empty file stays and means nothing
# on its own. It is opened read-only: a Nextflow task running as root may have
# made it.
LOCK="${ALN}/${SAMPLE}_sorted.lock"
[ -d "$ALN" ] || { echo "ERROR: Directory not found: ${ALN}" >&2; exit 1; }
if command -v flock >/dev/null 2>&1; then
  [ -e "$LOCK" ] || : >> "$LOCK"
  exec 9<"$LOCK"
  if ! flock -n 9; then
    echo "ERROR: another archive or restore of ${SAMPLE} is running: it holds ${LOCK}. Let it finish, then run this again." >&2
    exit 1
  fi
else
  echo "WARNING: flock is not installed (on macOS: brew install flock), so nothing stops a second archive or restore of ${SAMPLE} from running beside this one." >&2
fi

# flagstat FILE_IN_CONTAINER OUT: samtools flagstat of a BAM or CRAM, to OUT.
# flagstat takes no --reference; a CRAM gets the reference as an input option.
flagstat() {
  local -a ref=()
  case "$1" in *.cram) ref=(--input-fmt-option "reference=${REF_FASTA_C}") ;; esac
  atomic_out "$2" run_in --cpus "$THREADS" --memory 2g "$SAMTOOLS_IMAGE" \
    samtools flagstat -@ "$THREADS" ${ref[@]+"${ref[@]}"} "$1"
}

# same_reads A B: the two flagstat files agree line for line. Prints the reads.
same_reads() {
  if [ ! -s "$1" ] || [ ! -s "$2" ]; then
    echo "  flagstat missing: ${1} or ${2}" >&2
    return 1
  fi
  echo "  reads (BAM):  $(awk 'NR == 1 { print $1 + $3 }' "$1")"
  echo "  reads (CRAM): $(awk 'NR == 1 { print $1 + $3 }' "$2")"
  if ! diff "$1" "$2" >&2; then
    echo "  flagstat differs between the two files (lines above: < BAM, > CRAM)" >&2
    return 1
  fi
}

# How a CRAM is decoded. This step's encoder stores MD and NM explicitly, so
# its CRAMs decode with generation off and a tag the BAM lacked stays missing.
# A CRAM written without them (an older step 34, or one made elsewhere) holds
# only the MD/NM that differ from the reference: it decodes with samtools'
# default, which regenerates them. Both sides of a check decode the same way.
CRAM_DECODE=(--input-fmt-option decode_md=0)

# md_stored CRAM_IN_CONTAINER: the last program that wrote the CRAM stored MD
# and NM (its @PG command line has store_md=1 and store_nm=1).
md_stored() {
  run_in "$SAMTOOLS_IMAGE" samtools view -H --no-PG "$1" \
    | awk '/^@PG/ { last = $0 } END { exit !(last ~ /store_md=1/ && last ~ /store_nm=1/) }'
}

# The checksum reads every block, unlike flagstat. Use all record fields and
# tags, including secondary/supplementary records, with order-independent
# aggregation. Normalize the format-level repairs CRAM makes to unmapped
# records and CIGARs. Only the filename header is removed; sorting makes
# read-group row order immaterial too.
checksum_rows() {
  local -a ref=()
  case "$1" in *.cram) ref=(--input-fmt-option "reference=${REF_FASTA_C}" ${CRAM_DECODE[@]+"${CRAM_DECODE[@]}"}) ;; esac
  run_in --cpus "$THREADS" --memory 2g "$SAMTOOLS_IMAGE" \
    samtools checksum -@ "$THREADS" -PCMc -b 0xfff -f0 -F0 -z all,cigarx -t '*' \
      ${ref[@]+"${ref[@]}"} "$1" | tail -n +2 | LC_ALL=C sort
}
content_checksum() { atomic_out "$2" checksum_rows "$1"; }
same_content() {
  if [ ! -s "$1" ] || [ ! -s "$2" ] || ! diff "$1" "$2" >&2; then
    echo "  content checksum differs or is missing" >&2
    return 1
  fi
}

if [ "$MODE" = --restore ]; then
  for f in "$CRAM" "${CRAM}.crai"; do
    [ -f "$f" ] || { echo "ERROR: File not found: ${f}" >&2; exit 1; }
  done
  if [ -e "$BAM" ]; then
    echo "ERROR: ${BAM} exists already; there is nothing to restore. Remove it first to write it again." >&2
    exit 1
  fi
  echo "Writing ${BAM} from ${CRAM}..."
  # fail_restore WHY: remove the partial BAM and its index, then stop.
  fail_restore() {
    rm -f "${ALN}/${SAMPLE}_sorted.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.bai" "${ALN}/${SAMPLE}_sorted.part.bam.flagstat" "${ALN}/${SAMPLE}_sorted.part.bam.checksum"
    echo "ERROR: $1 Nothing was kept." >&2
    exit 1
  }
  rm -f "${ALN}/${SAMPLE}_sorted.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.bai"
  if ! md_stored "${C}.cram"; then
    CRAM_DECODE=()
    echo "  The CRAM has no stored MD/NM tags: the BAM gets them regenerated from the reference."
  fi
  run_in --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" \
    samtools view -@ "$THREADS" -b --reference "$REF_FASTA_C" ${CRAM_DECODE[@]+"${CRAM_DECODE[@]}"} \
      -o "${C}.part.bam" "${C}.cram" || fail_restore "samtools could not write the BAM from the CRAM."
  run_in --cpus "$THREADS" --memory 2g "$SAMTOOLS_IMAGE" \
    samtools index -@ "$THREADS" "${C}.part.bam" || fail_restore "samtools could not index the BAM."
  flagstat "${C}.cram" "${ALN}/${SAMPLE}_sorted.cram.flagstat" || fail_restore "samtools flagstat failed on the CRAM."
  flagstat "${C}.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.flagstat" || fail_restore "samtools flagstat failed on the BAM."
  run_in "$SAMTOOLS_IMAGE" samtools quickcheck -v "${C}.part.bam" || fail_restore "The BAM fails samtools quickcheck."
  same_reads "${ALN}/${SAMPLE}_sorted.part.bam.flagstat" "${ALN}/${SAMPLE}_sorted.cram.flagstat" \
    || fail_restore "The BAM written from the CRAM does not hold the same reads."
  content_checksum "${C}.cram" "${CRAM}.checksum" || fail_restore "samtools checksum failed on the CRAM."
  content_checksum "${C}.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.checksum" || fail_restore "samtools checksum failed on the BAM."
  same_content "${ALN}/${SAMPLE}_sorted.part.bam.checksum" "${CRAM}.checksum" \
    || fail_restore "The restored BAM content differs from the CRAM."
  mv -f "${ALN}/${SAMPLE}_sorted.part.bam.checksum" "${BAM}.checksum"
  mv -f "${ALN}/${SAMPLE}_sorted.part.bam.bai" "${BAM}.bai"
  # The same reads as before keep the time the CRAM took from its BAM, so the
  # results made from them do not look older than their input.
  touch -r "$CRAM" "${ALN}/${SAMPLE}_sorted.part.bam"
  mv -f "${ALN}/${SAMPLE}_sorted.part.bam" "$BAM"
  rm -f "${ALN}/${SAMPLE}_sorted.part.bam.flagstat"
  # The index is newer than the BAM once both are in place.
  touch "${BAM}.bai"
  echo "=== Step 34 complete: ${BAM} restored and checked against the CRAM ==="
  exit 0
fi

for f in "$BAM" "${BAM}.bai"; do
  [ -f "$f" ] || { echo "ERROR: File not found: ${f}" >&2; exit 1; }
done

# The CRAM is written under a .part name and takes its real name only after
# the check, so a CRAM that exists was checked. An older CRAM is replaced, not
# trusted: the BAM may have been aligned again since.
PART="${ALN}/${SAMPLE}_sorted.part.cram"
discard() {
  rm -f "$PART" "${PART}.crai" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" "${ALN}/${SAMPLE}_sorted.part.cram.checksum"
  echo "ERROR: $1 The CRAM was removed; the BAM is kept." >&2
  exit 1
}
rm -f "$PART" "${PART}.crai" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" "${ALN}/${SAMPLE}_sorted.part.cram.checksum"
echo "Writing ${CRAM}..."
run_in --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" \
  samtools view -@ "$THREADS" -C --reference "$REF_FASTA_C" \
    --output-fmt-option store_md=1 --output-fmt-option store_nm=1 \
    -o "${C}.part.cram" "${C}.bam" || discard "samtools could not write the CRAM."

echo "Checking the CRAM against the BAM..."
run_in "$SAMTOOLS_IMAGE" samtools quickcheck -v "${C}.part.cram" \
  || discard "The CRAM fails samtools quickcheck (truncated, or not a CRAM)."
run_in --cpus "$THREADS" --memory 2g "$SAMTOOLS_IMAGE" \
  samtools index -@ "$THREADS" "${C}.part.cram" || discard "samtools could not index the CRAM."
flagstat "${C}.bam" "${ALN}/${SAMPLE}_sorted.bam.flagstat" || discard "samtools flagstat failed on the BAM."
flagstat "${C}.part.cram" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" || discard "samtools flagstat failed on the CRAM."
same_reads "${ALN}/${SAMPLE}_sorted.bam.flagstat" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" \
  || discard "The CRAM does not hold the same reads as the BAM."
content_checksum "${C}.bam" "${BAM}.checksum" || discard "samtools checksum failed on the BAM."
content_checksum "${C}.part.cram" "${PART}.checksum" || discard "samtools checksum failed on the CRAM."
same_content "${BAM}.checksum" "${PART}.checksum" \
  || discard "The CRAM content differs from the BAM."
mv -f "${PART}.checksum" "${CRAM}.checksum"
mv -f "${PART}.crai" "${CRAM}.crai"
touch -r "$BAM" "$PART"  # --restore gives this time back to the BAM
mv -f "$PART" "$CRAM"
mv -f "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" "${ALN}/${SAMPLE}_sorted.cram.flagstat"
touch "${CRAM}.crai"

BAM_KB=$(du -k "$BAM" | awk '{ print $1 }')
CRAM_KB=$(du -k "$CRAM" | awk '{ print $1 }')
echo "  BAM:  $((BAM_KB / 1024)) MB"
echo "  CRAM: $((CRAM_KB / 1024)) MB ($(awk -v c="$CRAM_KB" -v b="$BAM_KB" 'BEGIN { printf "%d", b ? 100 * c / b : 0 }')% of the BAM)"
echo "The CRAM can only be read with ${REF_FASTA}: keep that file as long as you keep the CRAM."

if [ "$MODE" = --delete-bam ]; then
  rm -f "$BAM" "${BAM}.bai"
  echo "Deleted ${BAM} and its index (the CRAM was checked against it in this run)."
  echo "The bash steps read the BAM: write it back with $0 ${SAMPLE} --restore before running one of them."
else
  echo "The BAM is kept. Delete it with: $0 ${SAMPLE} --delete-bam"
fi
echo "=== Step 34 complete: ${CRAM} ==="
