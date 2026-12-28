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
# Archive and restore take the sample's run lock, <sample>/.run-all.lock, as
# run-all.sh does, and then the BAM's own, aligned/<sample>_sorted.lock: while
# one of them runs, a second one stops with an error instead of racing it, and
# the BAM never goes away under the steps of a run.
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

[ -d "$ALN" ] || { echo "ERROR: Directory not found: ${ALN}" >&2; exit 1; }
# The checksum of the BAM goes with the CRAM: a restore compares what it writes with it.
CRAM_SET=("${BAM}.checksum" "${CRAM}.checksum" "${CRAM}.crai" "${CRAM}.flagstat" "$CRAM")   # the CRAM leaves first and is back last
# holds_older DIR: a run that did not end left a file of the older CRAM there, or its
# list of the new files. A file of another program is neither.
holds_older() {
  local f
  for f in put "${CRAM_SET[@]##*/}"; do
    if [ -e "${1}/${f}" ] || [ -L "${1}/${f}" ]; then return 0; fi
  done
  return 1
}
# files_ready: the files this mode reads are there, and no folder has the name
# of one it writes. Before the locks, so a call that cannot work changes
# nothing, and again under them.
files_ready() {
  local f old at first
  if [ "$MODE" = --restore ]; then set -- "$CRAM" "${CRAM}.crai"; else set -- "$BAM" "${BAM}.bai"; fi
  names_free || return 1
  for f in "$@"; do
    [ -f "$f" ] && continue
    echo "ERROR: File not found: ${f}" >&2
    # Only a folder that holds the BAM or its index: after a deletion that ended, a
    # file of another program can be all that is in it.
    for old in "${BAM}.old."*/; do
      at="${old}${BAM##*/}"
      [ -f "$at" ] || [ -L "$at" ] || [ -f "${at}.bai" ] || [ -L "${at}.bai" ] || continue
      echo "  A --delete-bam that was killed left files in ${old}. Keep them: its last check had not ended, so they can hold reads that the CRAM does not. Move them back to ${ALN}/, then run this again." >&2
    done
    for old in "${CRAM}.older."*/; do
      at="${old}${CRAM##*/}"
      # With "done" there, the new CRAM counts, and can be all that is left of the reads.
      if [ "$MODE" != --restore ] || [ -e "${old}done" ] || { [ ! -f "$at" ] && [ ! -L "$at" ]; }; then continue; fi
      # "put" comes once every older file is in the folder: from then on the ones at the names are new.
      first=""
      [ ! -e "${old}put" ] || first="First move ${CRAM##*/} and its .crai, .checksum and .flagstat, and ${BAM##*/}.checksum, those of them that are in ${ALN}/, to another place and keep them. "
      echo "  An archive that was killed left the older CRAM in ${old}. ${first}Move the ${SAMPLE}_sorted.* files of that folder to ${ALN}/, delete the folder, and run this again." >&2
    done
    return 1
  done
}
# names_free: no file this step writes has the name of a folder, or of a link to
# one. mv would put the new file inside that folder and say nothing.
names_free() {
  local f
  for f in "$BAM" "${BAM}.bai" "${BAM}.checksum" "${BAM}.flagstat" "$CRAM" "${CRAM}.crai" "${CRAM}.checksum" "${CRAM}.flagstat"; do
    [ ! -d "$f" ] || { echo "ERROR: ${f} is a folder, or a link to one, and this step needs a file of that name. Move it away, then run this again. Nothing was changed." >&2; return 1; }
  done
}
files_ready || exit 1
# run-all.sh holds this lock from its start to its end, and many of its steps
# read the BAM. It locks the sample's folder in GENOME_DIR, not the one in another
# --outdir. Always this lock first and the BAM's second, as the
# CRAM_ARCHIVE task of a run takes them, so no two wait for each other.
# The lock of a run that was cut off is taken over, and goes back when this step
# ends: og run state and og recheck read from it that the run has stopped.
RUN_LOCK="${SAMPLE_DIR}/.run-all.lock"
rc=0
LOCK_NOWAIT=true LOCK_KEEP=true lock_acquire "$RUN_LOCK" || rc=$?
if [ "$rc" -eq 1 ]; then
  echo "ERROR: a run-all.sh run or another archive or restore of ${SAMPLE} is running: it holds ${RUN_LOCK}. Let it finish, then run this again." >&2
fi
[ "$rc" -eq 0 ] || exit 1
trap 'lock_hand_back "$RUN_LOCK"' EXIT

# One archive or restore of a sample at a time. A second run on the same
# sample (another terminal, or a Nextflow CRAM_ARCHIVE task that reads this
# BAM, which takes the same lock) would delete or overwrite the files this one
# writes and checks, so it stops here. flock holds the lock on fd 9 until this
# script and the containers it started are gone, however they end (kill -9
# too), so a lock is never left behind; the empty file stays and means nothing
# on its own. It is opened read-only: a Nextflow task running as root may have
# made it.
LOCK="${ALN}/${SAMPLE}_sorted.lock"
if command -v flock >/dev/null 2>&1; then
  [ -e "$LOCK" ] || : >> "$LOCK"
  exec 9<"$LOCK"
  if ! flock -n 9; then
    echo "ERROR: another archive or restore of ${SAMPLE} is running: it holds ${LOCK}. Let it finish, then run this again." >&2
    exit 1
  fi
else
  echo "WARNING: flock is not installed (on macOS: brew install flock), so nothing stops a CRAM_ARCHIVE task of a bare Nextflow run on ${SAMPLE} from running beside this one." >&2
fi
files_ready || exit 1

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

# cram_header CRAM_IN_CONTAINER: its header. A header that cannot be read is an
# error of its own: it says nothing about how the CRAM was written.
cram_header() {
  local header
  header=$(run_in "$SAMTOOLS_IMAGE" samtools view -H --no-PG "$1") && [ -n "$header" ] && printf '%s\n' "$header"
}
# md_stored HEADER: the last program that wrote the CRAM stored MD and NM (its
# @PG command line has store_md=1 and store_nm=1).
md_stored() {
  awk '/^@PG/ { last = $0 } END { exit !(last ~ /store_md=1/ && last ~ /store_nm=1/) }' <<< "$1"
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

# The checks read the .part files, and what counts afterwards is the file at the
# real name. So the sha256 of a .part file is taken before its checks, and the
# file at the real name must have it at the end.
# place NEW FILE SHA256 [--new]: NEW, which has that sha256, gets the name FILE
# (take_name). PUT has every file that got its name so.
declare -A PUT=()
place() {
  PUT[$2]=$3
  take_name ${4:+"$4"} "$1" "$2" && return 0
  # NEW is still there, so what FILE is now was there before.
  [ ! -e "$1" ] || PUT[$2]=""
  return 1
}
# take_back: after a failure no file stays at a name that place gave. The very
# file it put there goes, and so does an empty one. Any other holds data that is
# not this step's to delete, and moves to previous/.
take_back() {
  local f
  for f in ${PUT[@]+"${!PUT[@]}"}; do
    if [ -z "${PUT[$f]}" ] || [ ! -f "$f" ] || [ -L "$f" ]; then continue; fi
    if [ ! -s "$f" ] || same_bytes "$f" "${PUT[$f]}"; then
      rm -f "$f"
    else
      echo "ERROR: ${f} is not the file that this step put there, or it cannot be read. It is kept, under another name:" >&2
      set_previous_aside "$f" >&2 || true
    fi
  done
}

# set_aside FILE DIR: move FILE to DIR, a folder of this run alone, in one rename. og
# moves no link, and mv finds no folder of that name in DIR.
set_aside() { if [ -L "$1" ]; then mv "$1" "${2}/"; else take_name --new "$1" "${2}/${1##*/}"; fi; }
# name_back AT FILE: what is at AT gets the name FILE back, over nothing.
name_back() {
  if [ -L "$1" ]; then
    if [ ! -e "$2" ] && ln -s "$(readlink "$1")" "$2" && [ -L "$2" ]; then rm -f "$1"; fi
  elif [ -f "$1" ]; then
    take_name --new "$1" "$2" || true
  fi
  if [ -e "$1" ] || [ -L "$1" ]; then echo "NOTE: what was ${2} is now ${1}." >&2; fi
}

# The older CRAM and its files wait in WAS, a folder of this run alone, until the new
# ones are at their names and passed the last check. When the attempt fails, they go
# back. WAS/put has the sha256 of each new file, written before the first one gets its
# name. WAS/done comes after the last look at the new ones: from then on they count, and
# the older ones are only left to delete. So the next run can tell what a killed one left.
WAS=""
older_aside() {
  local i f
  for ((i = ${#CRAM_SET[@]} - 1; i >= 0; i--)); do
    f=${CRAM_SET[i]}
    if [ ! -e "$f" ] && [ ! -L "$f" ]; then continue; fi
    [ -n "$WAS" ] || WAS=$(mktemp -d "${CRAM}.older.XXXXXX") || return 1
    set_aside "$f" "$WAS" || return 1
  done
  [ -z "$WAS" ] || printf '%s\t%s\n' "$BAM_SUM_SHA" "${BAM##*/}.checksum" "$SUM_SHA" "${CRAM##*/}.checksum" "$CRAI_SHA" "${CRAM##*/}.crai" \
    "$FLAGSTAT_SHA" "${CRAM##*/}.flagstat" "$CRAM_SHA" "${CRAM##*/}" > "${WAS}/put"
}
# older_back: the new files go, as take_back says, and the older ones get their names
# back. Never in a child of this step, which bash can let run the EXIT trap.
older_back() {
  local f
  [ "$BASHPID" = "$$" ] && [ -d "$WAS" ] || return 0
  rm -f "${WAS}/done"
  take_back || true
  # Without WAS/put a file at one of the names is an older one, also when it holds the
  # same bytes as the new one.
  PUT=()
  rm -f "${WAS}/put"
  for f in "${CRAM_SET[@]}"; do name_back "${WAS}/${f##*/}" "$f"; done
  holds_older "$WAS" || [ ! -e "$CRAM" ] || echo "The older CRAM is back at ${CRAM}." >&2
  rmdir "$WAS" 2>/dev/null || true
  WAS=""
}
# older_gone: delete the older files. WAS/done goes last.
older_gone() {
  local f
  [ -d "$WAS" ] || return 0
  for f in "${CRAM_SET[@]}"; do rm -f "${WAS}/${f##*/}"; done
  rm -f "${WAS}/put"
  rm -f "${WAS}/done"
  rmdir "$WAS" || echo "NOTE: ${WAS} is not empty, so it stays." >&2
  WAS=""
}
# What a killed run left. A restore has no BAM to make a CRAM from again, so it takes no
# CRAM away. Nor does it read one that can be the new one without its last check.
for left in "${CRAM}.older."*/; do
  [ -d "$left" ] || continue
  WAS=${left%/}
  if [ -e "${WAS}/done" ]; then
    older_gone
  elif ! holds_older "$WAS"; then
    rmdir "$WAS" 2>/dev/null || true
  elif [ "$MODE" = --restore ]; then
    echo "ERROR: an archive of ${SAMPLE} was killed before its last check had ended. The older CRAM is in ${left}, and the one at ${CRAM} can be the new one. Nothing was changed." >&2
    echo "  With the BAM: run $0 ${SAMPLE}. It puts the older CRAM back and writes a new one. When the BAM is in a folder ${BAM}.old.*/, move it and its index back to ${ALN}/ first." >&2
    echo "  Without the BAM: move the folder ${left} out of ${ALN}/ and run this again. The restore checks the CRAM that is at its name. When it fails, move that CRAM and its .crai, .checksum and .flagstat, and ${BAM##*/}.checksum, to another place and keep them, move the ${SAMPLE}_sorted.* files of the folder to ${ALN}/, and run this again." >&2
    exit 1
  else
    if [ -f "${WAS}/put" ]; then while IFS=$'\t' read -r sha f; do PUT["${ALN}/${f}"]=$sha; done < "${WAS}/put"; fi
    older_back
    ! holds_older "$left" || { echo "ERROR: ${left} holds the older CRAM of a run that did not end, and it cannot get its name back. Move its files back to ${ALN}/ or away, then run this again." >&2; exit 1; }
  fi
done
WAS=""

if [ "$MODE" = --restore ]; then
  if [ -e "$BAM" ] || [ -L "$BAM" ]; then
    echo "ERROR: ${BAM} exists already; there is nothing to restore. Remove it first to write it again." >&2
    exit 1
  fi
  echo "Writing ${BAM} from ${CRAM}..."
  # The CRAM's checksum as it is read now. The one written with the CRAM is
  # what this one is compared with, so it is never written over. Nor is the one
  # of the original BAM, which the restored BAM must match: a CRAM that changed
  # since agrees with the BAM made from it, and with nothing that is older.
  NOW="${ALN}/${SAMPLE}_sorted.part.cram.checksum" MADE="" ORIGINAL="${BAM}.checksum"
  # fail_restore WHY: remove the partial BAM, its index and what this restore put in place, then stop.
  fail_restore() {
    rm -f "${ALN}/${SAMPLE}_sorted.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.bai" "${ALN}/${SAMPLE}_sorted.part.bam.flagstat" "${ALN}/${SAMPLE}_sorted.part.bam.checksum" "$NOW" || true
    take_back
    echo "ERROR: $1 Nothing was kept." >&2
    exit 1
  }
  NO_PLACE="The restored BAM could not be put in place with its index and checksums."
  rm -f "${ALN}/${SAMPLE}_sorted.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.bai" "$NOW"
  HEADER=$(cram_header "${C}.cram") || fail_restore "samtools could not read the header of the CRAM, which says how to decode it."
  if md_stored "$HEADER"; then
    if [ -s "${CRAM}.checksum" ]; then MADE="${CRAM}.checksum"; fi
  else
    CRAM_DECODE=()
    echo "  The CRAM has no stored MD/NM tags: the BAM gets them regenerated from the reference."
  fi
  run_in --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" \
    samtools view -@ "$THREADS" -b --reference "$REF_FASTA_C" ${CRAM_DECODE[@]+"${CRAM_DECODE[@]}"} \
      -o "${C}.part.bam" "${C}.cram" || fail_restore "samtools could not write the BAM from the CRAM."
  BAM_SHA=$(_digest sha256 "${ALN}/${SAMPLE}_sorted.part.bam") || fail_restore "The BAM written from the CRAM cannot be read."
  run_in --cpus "$THREADS" --memory 2g "$SAMTOOLS_IMAGE" \
    samtools index -@ "$THREADS" "${C}.part.bam" || fail_restore "samtools could not index the BAM."
  BAI_SHA=$(_digest sha256 "${ALN}/${SAMPLE}_sorted.part.bam.bai") || fail_restore "The index of the BAM cannot be read."
  flagstat "${C}.cram" "${ALN}/${SAMPLE}_sorted.cram.flagstat" || fail_restore "samtools flagstat failed on the CRAM."
  flagstat "${C}.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.flagstat" || fail_restore "samtools flagstat failed on the BAM."
  run_in "$SAMTOOLS_IMAGE" samtools quickcheck -v "${C}.part.bam" || fail_restore "The BAM fails samtools quickcheck."
  same_reads "${ALN}/${SAMPLE}_sorted.part.bam.flagstat" "${ALN}/${SAMPLE}_sorted.cram.flagstat" \
    || fail_restore "The BAM written from the CRAM does not hold the same reads."
  content_checksum "${C}.cram" "$NOW" || fail_restore "samtools checksum failed on the CRAM."
  if [ -n "$MADE" ] && ! same_content "$MADE" "$NOW"; then
    fail_restore "The CRAM does not hold what ${MADE} recorded when it was written: it changed since, or that file belongs to another CRAM. If you know that the CRAM is right, move that file away and run this again."
  fi
  content_checksum "${C}.part.bam" "${ALN}/${SAMPLE}_sorted.part.bam.checksum" || fail_restore "samtools checksum failed on the BAM."
  same_content "${ALN}/${SAMPLE}_sorted.part.bam.checksum" "$NOW" \
    || fail_restore "The restored BAM content differs from the CRAM."
  names_free || fail_restore "The BAM could not get its name."   # again: the work above takes hours
  if [ -e "$ORIGINAL" ] || [ -L "$ORIGINAL" ]; then
    same_content "$ORIGINAL" "${ALN}/${SAMPLE}_sorted.part.bam.checksum" \
      || fail_restore "The restored BAM does not hold what ${ORIGINAL} recorded of the original BAM: the CRAM changed since it was written, or that file is of another BAM. If you know that the CRAM is right, move that file away and run this again."
    rm -f "${ALN}/${SAMPLE}_sorted.part.bam.checksum"
  else
    [ -n "$MADE" ] || echo "NOTE: no checksum of the original BAM or of this CRAM from when it was written is here, so the BAM is checked against the CRAM as it is now." >&2
    SUM="${ALN}/${SAMPLE}_sorted.part.bam.checksum"
    SUM_SHA=$(_digest sha256 "$SUM") || fail_restore "The checksum of the BAM cannot be read."
    place "$SUM" "$ORIGINAL" "$SUM_SHA" --new || fail_restore "$NO_PLACE"
  fi
  if [ -e "${CRAM}.checksum" ] || [ -L "${CRAM}.checksum" ]; then rm -f "$NOW"
  else
    SUM_SHA=$(_digest sha256 "$NOW") || fail_restore "The checksum of the CRAM cannot be read."
    place "$NOW" "${CRAM}.checksum" "$SUM_SHA" --new || fail_restore "$NO_PLACE"
  fi
  place "${ALN}/${SAMPLE}_sorted.part.bam.bai" "${BAM}.bai" "$BAI_SHA" || fail_restore "$NO_PLACE"
  place "${ALN}/${SAMPLE}_sorted.part.bam" "$BAM" "$BAM_SHA" --new || fail_restore "$NO_PLACE"
  # The index is newer than the BAM once both are in place. The BAM keeps the
  # time it was written at now, never the CRAM's: a step that compares times
  # would take a result older than this BAM for a current one.
  touch -c "${BAM}.bai" || true
  echo "Checking that the BAM at its name is the one that was checked..."
  { same_bytes "${BAM}.bai" "$BAI_SHA" && same_bytes "$BAM" "$BAM_SHA"; } \
    || fail_restore "The BAM and the index that were checked are not both at ${BAM} and ${BAM}.bai."
  rm -f "${ALN}/${SAMPLE}_sorted.part.bam.flagstat"
  echo "=== Step 34 complete: ${BAM} restored and checked against the CRAM ==="
  exit 0
fi

# The CRAM is written under a .part name and takes its real name only after
# the check, so a CRAM that exists was checked. An older CRAM is replaced, not
# trusted: the BAM may have been aligned again since. It goes only when the new one
# passed every check, and is back when this attempt fails.
PART="${ALN}/${SAMPLE}_sorted.part.cram"
BAM_SUM="${ALN}/${SAMPLE}_sorted.part.bam.checksum"
discard() {
  rm -f "$BAM_SUM" "$PART" "${PART}.crai" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" "${ALN}/${SAMPLE}_sorted.part.cram.checksum"
  echo "ERROR: $1 The CRAM was removed; the BAM is kept." >&2
  exit 1
}
rm -f "$BAM_SUM" "$PART" "${PART}.crai" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" "${ALN}/${SAMPLE}_sorted.part.cram.checksum"
# With --delete-bam, the SHA-256 of the whole BAM and of its index before anything
# reads them. Their size, time and ends are not enough: a BAM that differs only in
# the middle can have the same ones.
if [ "$MODE" = --delete-bam ]; then
  echo "Reading ${BAM}..."
  BAM_LINK=$(readlink "$BAM") || BAM_LINK=""   # what it names, when it is a link
  BAI_LINK=$(readlink "${BAM}.bai") || BAI_LINK=""
  { BAM_WAS=$(_digest sha256 "$BAM") && BAI_WAS=$(_digest sha256 "${BAM}.bai") && [ -n "$BAM_WAS" ] && [ -n "$BAI_WAS" ]; } \
    || { echo "ERROR: the BAM or its index cannot be read." >&2; exit 1; }
fi
echo "Writing ${CRAM}..."
run_in --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" \
  samtools view -@ "$THREADS" -C --reference "$REF_FASTA_C" \
    --output-fmt-option store_md=1 --output-fmt-option store_nm=1 \
    -o "${C}.part.cram" "${C}.bam" || discard "samtools could not write the CRAM."
CRAM_SHA=$(_digest sha256 "$PART") || discard "The CRAM cannot be read."

echo "Checking the CRAM against the BAM..."
run_in "$SAMTOOLS_IMAGE" samtools quickcheck -v "${C}.part.cram" \
  || discard "The CRAM fails samtools quickcheck (truncated, or not a CRAM)."
run_in --cpus "$THREADS" --memory 2g "$SAMTOOLS_IMAGE" \
  samtools index -@ "$THREADS" "${C}.part.cram" || discard "samtools could not index the CRAM."
CRAI_SHA=$(_digest sha256 "${PART}.crai") || discard "The index of the CRAM cannot be read."
flagstat "${C}.bam" "${ALN}/${SAMPLE}_sorted.bam.flagstat" || discard "samtools flagstat failed on the BAM."
flagstat "${C}.part.cram" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" || discard "samtools flagstat failed on the CRAM."
same_reads "${ALN}/${SAMPLE}_sorted.bam.flagstat" "${ALN}/${SAMPLE}_sorted.part.cram.flagstat" \
  || discard "The CRAM does not hold the same reads as the BAM."
content_checksum "${C}.bam" "$BAM_SUM" || discard "samtools checksum failed on the BAM."
content_checksum "${C}.part.cram" "${PART}.checksum" || discard "samtools checksum failed on the CRAM."
same_content "$BAM_SUM" "${PART}.checksum" \
  || discard "The CRAM content differs from the BAM."
# Again: the work above takes hours.
names_free || discard "The CRAM could not get its name."
# lost WHAT FILE: stop, because FILE is not the one that was checked. The files
# this run gave a name go too: a CRAM at that name counts as a checked one.
lost() {
  rm -f "$BAM_SUM" "$PART" "${PART}.crai" "${PART}.flagstat" "${PART}.checksum" || true
  take_back
  echo "ERROR: the $1 that was checked is not at ${2}. The BAM is kept. Look at ${ALN}/, then run this again." >&2
  exit 1
}
BAM_SUM_SHA=$(_digest sha256 "$BAM_SUM") || discard "The checksum of the BAM cannot be read."
SUM_SHA=$(_digest sha256 "${PART}.checksum") || discard "The checksum of the CRAM cannot be read."
FLAGSTAT_SHA=$(_digest sha256 "${PART}.flagstat") || discard "The flagstat of the CRAM cannot be read."
trap 'older_back; lock_hand_back "$RUN_LOCK"' EXIT
older_aside || discard "The older CRAM could not make room for the new one."
place "$BAM_SUM" "${BAM}.checksum" "$BAM_SUM_SHA" || lost "checksum of the BAM" "${BAM}.checksum"
place "${PART}.checksum" "${CRAM}.checksum" "$SUM_SHA" || lost checksum "${CRAM}.checksum"
place "${PART}.crai" "${CRAM}.crai" "$CRAI_SHA" || lost index "${CRAM}.crai"
place "$PART" "$CRAM" "$CRAM_SHA" || lost CRAM "$CRAM"
place "${PART}.flagstat" "${CRAM}.flagstat" "$FLAGSTAT_SHA" || lost flagstat "${CRAM}.flagstat"
touch -c "${CRAM}.crai" || true
echo "Checking that the CRAM at its name is the one that was checked..."
same_bytes "${BAM}.checksum" "$BAM_SUM_SHA" || lost "checksum of the BAM" "${BAM}.checksum"
same_bytes "${CRAM}.checksum" "$SUM_SHA" || lost checksum "${CRAM}.checksum"
same_bytes "${CRAM}.crai" "$CRAI_SHA" || lost index "${CRAM}.crai"
same_bytes "$CRAM" "$CRAM_SHA" || lost CRAM "$CRAM"

BAM_KB=$(du -k "$BAM" | awk '{ print $1 }')
CRAM_KB=$(du -k "$CRAM" | awk '{ print $1 }')
echo "  BAM:  $((BAM_KB / 1024)) MB"
echo "  CRAM: $((CRAM_KB / 1024)) MB ($(awk -v c="$CRAM_KB" -v b="$BAM_KB" 'BEGIN { printf "%d", b ? 100 * c / b : 0 }')% of the BAM)"
echo "The CRAM can only be read with ${REF_FASTA}: keep that file as long as you keep the CRAM."

# The BAM and its index give up their names before the last look at them, and move to
# OLD, a folder of this run alone. No other program finds them there, and a file that
# takes one of the names later stays. Nothing is deleted before both are right, and
# the CRAM and its index too: they are all that is left afterwards.
OLD=""
# put_back: what is in OLD gets its name back, over nothing. Also when this step is
# stopped, but never in a child of it, which bash can let run the EXIT trap.
put_back() {
  local f
  [ "$BASHPID" = "$$" ] && [ -d "$OLD" ] || return 0
  for f in "$BAM" "${BAM}.bai"; do name_back "${OLD}/${f##*/}" "$f"; done
  rmdir "$OLD" 2>/dev/null || true
}
# still_it FILE SHA256 LINK: what was at the name FILE is what this run read there: a
# plain file that holds the bytes of SHA256, or the link to LINK, whose file holds them.
still_it() {
  local at="${OLD}/${1##*/}" from=$3
  if [ -z "$from" ]; then same_bytes "$at" "$2"; return; fi
  case "$from" in /*) ;; *) from="${ALN}/${from}" ;; esac
  [ -L "$at" ] && [ "$(readlink "$at")" = "$3" ] && has_sha256 "$from" "$2"
}
# file_ids FILE...: each FILE by device and number, with its size and the times of
# the last write and of the last change. A program that had one open can still write
# to a part that was read already, and set back the first of the times, not the second.
file_ids() { stat -c '%d:%i:%s:%y:%z' "$@" 2>/dev/null || stat -f '%d:%i:%z:%Fm:%Fc' "$@"; }
# unchanged IDS FILE...: file_ids says the same as when it said IDS.
unchanged() { local ids=$1 now; shift; now=$(file_ids "$@") && [ "$now" = "$ids" ]; }
# cram_is_there: the CRAM and its index that were checked are at their names. CRAM_IDS
# is what file_ids said of them before they were read.
cram_is_there() {
  CRAM_IDS=$(file_ids "$CRAM" "${CRAM}.crai") && same_bytes "$CRAM" "$CRAM_SHA" && same_bytes "${CRAM}.crai" "$CRAI_SHA"
}
# no_other: nothing came to the two names.
no_other() { [ ! -e "$BAM" ] && [ ! -L "$BAM" ] && [ ! -e "${BAM}.bai" ] && [ ! -L "${BAM}.bai" ]; }
# lost_cram: stop, because the CRAM or its index is not the one that was checked.
lost_cram() { put_back; lost CRAM "${CRAM}, with its index"; }
# keep_bam: stop, because the BAM is not the one that was read.
keep_bam() {
  put_back
  echo "ERROR: ${BAM} or its index changed while the CRAM was made from it, or cannot be read again, so the CRAM may not hold its reads. The BAM is kept. Run this again." >&2
  exit 1
}
if [ "$MODE" = --delete-bam ]; then
  echo "Checking that the BAM and its index are still the ones that the CRAM was made from, and that the CRAM is still there..."
  trap 'put_back; older_back; lock_hand_back "$RUN_LOCK"' EXIT
  OLD=$(mktemp -d "${BAM}.old.XXXXXX") || { echo "ERROR: no folder can be made in ${ALN}/ for the last check. The BAM is kept." >&2; exit 1; }
  # The CRAM is all that is left afterwards, so it goes to the disk first, and its name too.
  # Not later: this can take minutes.
  flush "$CRAM" "${CRAM}.crai" "$ALN" || lost CRAM "${CRAM}, with its index, whole on the disk"
  # By name: "$OLD"/* finds no file of a sample whose name starts with a dot.
  STAGED=("${OLD}/${BAM##*/}" "${OLD}/${BAM##*/}.bai")
  { set_aside "$BAM" "$OLD" && set_aside "${BAM}.bai" "$OLD" && IDS=$(file_ids "${STAGED[@]}") \
    && still_it "$BAM" "$BAM_WAS" "$BAM_LINK" && still_it "${BAM}.bai" "$BAI_WAS" "$BAI_LINK"; } || keep_bam
  # After the BAM, because that read takes minutes, and the CRAM can go in them.
  cram_is_there || lost_cram
  # Every file can change while another one is read. So one call looks at all four, the
  # CRAM and its index last, and the next program that starts is the rm. WAS/done
  # needs none.
  if ! unchanged "${IDS}"$'\n'"${CRAM_IDS}" "${STAGED[@]}" "$CRAM" "${CRAM}.crai"; then
    if unchanged "$CRAM_IDS" "$CRAM" "${CRAM}.crai"; then keep_bam; else lost_cram; fi
  fi
  no_other || keep_bam
  # The BAM goes now, so nothing may take the new CRAM away any more, also not the next
  # run when this one is killed.
  [ -z "$WAS" ] || : > "${WAS}/done"
  trap 'put_back; lock_hand_back "$RUN_LOCK"' EXIT
  rm -f "${STAGED[@]}"
  rmdir "$OLD" || echo "NOTE: ${OLD} is not empty, so it stays." >&2
  older_gone
  echo "Deleted ${BAM} and its index (the CRAM was checked against it in this run)."
  echo "The bash steps read the BAM: write it back with $0 ${SAMPLE} --restore before running one of them."
else
  [ -z "$WAS" ] || : > "${WAS}/done"
  trap 'lock_hand_back "$RUN_LOCK"' EXIT
  older_gone
  echo "The BAM is kept. Delete it with: $0 ${SAMPLE} --delete-bam"
fi
echo "=== Step 34 complete: ${CRAM} ==="
