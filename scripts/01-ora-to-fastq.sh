#!/usr/bin/env bash
# ORA to FASTQ — Convert Illumina ORA-compressed files to standard FASTQ
# Input: .ora file(s) from Illumina DRAGEN sequencing
# Output: .fastq.gz in $GENOME_DIR/<sample>/fastq/
# NOTE: orad is a native binary (not Docker), typically at /opt/orad/bin/orad
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> <ora_reference_dir> <ora_file>}
ORA_REF=${2:?Usage: $0 <sample_name> <ora_reference_dir> <ora_file>}
ORA_FILE=${3:?Usage: $0 <sample_name> <ora_reference_dir> <ora_file>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/keep-user-files.sh
. "$(dirname "$0")/lib/keep-user-files.sh"
validate_sample "$SAMPLE"
ORAD=${ORAD:-/opt/orad/bin/orad}
OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/fastq"

echo "=== ORA to FASTQ: ${SAMPLE} ==="
echo "Illumina's DRAGEN ORA Decompression Software requires acceptance of its end-user licence. See docs/01-ora-to-fastq.md."
echo "ORA file: ${ORA_FILE}"
echo "ORA reference: ${ORA_REF}"
echo "Output: ${OUTPUT_DIR}/"

# Validate inputs
if [ ! -f "$ORA_FILE" ]; then
  echo "ERROR: ORA file not found: ${ORA_FILE}" >&2
  exit 1
fi

if [ ! -d "$ORA_REF" ]; then
  echo "ERROR: ORA reference directory not found: ${ORA_REF}" >&2
  echo "  Pass the oradata/ folder that came with orad; it holds the human reference. Other species: see docs/01-ora-to-fastq.md." >&2
  exit 1
fi

if ! command -v "$ORAD" &>/dev/null; then
  echo "ERROR: orad binary not found at ${ORAD}" >&2
  echo "Download from Illumina and set ORAD=/path/to/orad" >&2
  exit 1
fi

mkdir -p "$OUTPUT_DIR"

# A FASTQ that is there already is replaced only when this step wrote it. The file orad will write has the ORA file's
# name, so that one is looked at before the hours of work. All of them are looked at again before any is moved.
KEEP="Move them out of ${OUTPUT_DIR}/, or give the ORA file another name, then run this again."
name=${ORA_FILE##*/} name=${name%.ora}
refuse_unknown "$KEEP" "${OUTPUT_DIR}/${name%.fastq}.fastq.gz" || exit 1

# orad writes into a directory of its own, so this call's output can be told
# from files an earlier call left (step 01 runs once for R1 and once for R2).
# The step fails unless orad wrote at least one .fastq.gz and each one it wrote
# is whole, from its first record to its last; only then are they moved into
# fastq/. An orad that exits 0 having written nothing leaves nothing behind.
# The directory names its run: one that was killed cannot remove its own, which
# can hold a whole genome, so the next run does.
PART_DIR="" PUBLISH_LOCK="${OUTPUT_DIR}/.ora-publish.lock" LOCKED=""
# drop_stage DIR: remove DIR, a directory of this step. When its run ended while it was moving the files into fastq/,
# the files that were there before are in DIR: they go back first, and DIR stays when they cannot.
drop_stage() {
  undo_set "$1" "$OUTPUT_DIR" && rm -rf "$1" && return 0   # a bare return in a trap gives the status from before it
  echo "ERROR: could not put back the FASTQ files that were in ${OUTPUT_DIR}/ before, and are in ${1}/old/ now: ${OUTPUT_DIR}/ holds a file that is not of the same run, or cannot be written." >&2
  echo "  Leave the R1 and R2 of one set in ${OUTPUT_DIR}/, remove ${1}, then run this again." >&2
  return 1
}
at_end() {
  local rc=$?
  [ -z "$PART_DIR" ] || drop_stage "$PART_DIR" || rc=1
  [ -z "$LOCKED" ] || lock_release "$PUBLISH_LOCK"
  exit "$rc"
}
trap at_end EXIT
publish_lock() { lock_acquire "$PUBLISH_LOCK"; LOCKED=1; }
publish_unlock() { LOCKED=""; lock_release "$PUBLISH_LOCK"; }
# recover_stages: remove the directories of killed runs. One that was moving its files into fastq/ gets undone first.
# Only with the publish lock: another run may be moving files, or removing the same directory.
recover_stages() {
  local d
  for d in "$OUTPUT_DIR"/.orad.*; do
    [ -d "$d" ] && [ "$d" != "$PART_DIR" ] || continue
    if [ -s "${d}/pid" ] && lock_stale "$d" "$(lock_owner "$d")"; then
      echo "Removing ${d}, which a killed run left."
      drop_stage "$d" || return 1
    elif [ -d "${d}/old" ]; then
      # Its run does not have the lock, so it moves nothing now, and nothing here shows that it has ended.
      echo "ERROR: ${d} holds FASTQ files that another run took out of ${OUTPUT_DIR}/ and did not finish replacing. It ran as process $(cat "${d}/pid" 2>/dev/null || echo '(unknown)') on $(awk '{ print $NF }' "${d}/host" 2>/dev/null || echo 'another computer')." >&2
      echo "  Nothing was changed. If that run has ended, move the files in ${d}/old/ back into ${OUTPUT_DIR}/, remove ${d}, then run this again." >&2
      return 1
    fi
  done
}
publish_lock
recover_stages || exit 1
publish_unlock
PART_DIR=$(mktemp -d "${OUTPUT_DIR}/.orad.XXXXXX")
lock_sign "$PART_DIR"

"$ORAD" \
  --ora-reference "$ORA_REF" \
  --path "$PART_DIR" \
  "$ORA_FILE"

# whole_fastq FILE: print how many records FILE has, or why it is not a whole gzip of whole records. It reads all of
# FILE: gzip checks its checksum at the end, and a record can be cut short anywhere.
whole_fastq() (
  set -o pipefail
  said=$(gzip -cd "$1" 2>/dev/null | LC_ALL=C awk '
    function bad(what) { print "record " int((NR + 3) / 4) " " what; stop = 1; exit 3 }
    NR % 4 == 1 { if (!/^@/) bad("has no @ header") }
    NR % 4 == 2 { bases = length($0); if (!bases) bad("has no bases") }
    NR % 4 == 3 { if (!/^\+/) bad("has no + line") }
    NR % 4 == 0 { if (length($0) != bases) bad("has " bases " bases and " length($0) " qualities") }
    END { if (stop) exit 3
          if (!NR) { print "it holds no record"; exit 3 }
          if (NR % 4) { print "record " int((NR + 3) / 4) " is cut short"; exit 3 }
          printf "%.0f\n", NR / 4 }') && { echo "$said"; exit 0; }
  # The awk stopped at a bad record, or gzip failed after the last one it could give.
  [[ "$said" =~ ^[0-9]*$ ]] && echo "it is not a whole gzip file" || echo "$said"
  exit 1
)
WROTE=() TO=()
declare -A RECORDS=()
for f in "$PART_DIR"/*.fastq.gz; do
  [ -e "$f" ] || continue
  if ! n=$(whole_fastq "$f"); then
    echo "ERROR: orad exited 0 but its ${f##*/} is not a whole FASTQ: ${n}." >&2
    echo "  Nothing was written to ${OUTPUT_DIR}/." >&2
    exit 1
  fi
  RECORDS[${f##*/}]=$n
  # R1 is first (put_set), as in the order of the names: every reader needs it, step 02 for one.
  WROTE+=("${f##*/}") TO+=("${OUTPUT_DIR}/${f##*/}")
done
if [ "${#WROTE[@]}" -eq 0 ]; then
  echo "ERROR: orad exited 0 but wrote no .fastq.gz for ${ORA_FILE}." >&2
  echo "  Check the ORA file, and that the ORA reference (${ORA_REF}) holds the species reference it was compressed with (human: the oradata/ folder that came with orad)." >&2
  exit 1
fi
# An ORA file can hold both mates: they belong together only with as many reads each.
for f in "${!RECORDS[@]}"; do
  mate=$(sed -E 's/_R1(_[0-9]+)?\.fastq\.gz$/_R2\1.fastq.gz/' <<< "$f")
  if [ "$mate" != "$f" ] && [ -n "${RECORDS[$mate]:-}" ] && [ "${RECORDS[$mate]}" != "${RECORDS[$f]}" ]; then
    echo "ERROR: orad wrote mates of different length: ${f} has ${RECORDS[$f]} reads and ${mate} has ${RECORDS[$mate]}." >&2
    echo "  Nothing was written to ${OUTPUT_DIR}/." >&2
    exit 1
  fi
done
# R1 and R2 can be decompressed at the same time, and both write the list of files this step made.
publish_lock
# Again: in the hours that orad took, another run can have been killed while it replaced files. Its half goes out before
# these files come in, or a later run would put its older files back beside them.
recover_stages || exit 1
refuse_unknown "$KEEP" "${TO[@]}" || exit 1
# Both mates or none: a new R1 beside the R2 of an older set aligns without an error, as wrong pairs.
rc=0
put_set "$PART_DIR" "$OUTPUT_DIR" "${WROTE[@]}" || rc=$?
if [ "$rc" -eq 2 ]; then PART_DIR=""; exit 1; fi   # the older files are in it, and put_set said so
[ "$rc" -eq 0 ] ||
  { echo "ERROR: could not move the FASTQ files into ${OUTPUT_DIR}/. It is as it was before. Run this again." >&2; exit 1; }

# One ORA file can hold one mate: the other one beside it may be of another set, until its ORA file is converted too.
# first_read FILE: the name of the first read, without its mate number.
first_read() { gzip -cd "$1" 2>/dev/null | awk 'NR == 1 { sub(/^@/, ""); sub(/[ \t].*/, ""); sub(/\/[12]$/, ""); print; exit }' || true; }
for f in "${WROTE[@]}"; do
  case "$f" in
    *_R1_*.fastq.gz | *_R1.fastq.gz) mate=$(sed -E 's/_R1(_[0-9]+)?\.fastq\.gz$/_R2\1.fastq.gz/' <<< "$f") ;;
    *_R2_*.fastq.gz | *_R2.fastq.gz) mate=$(sed -E 's/_R2(_[0-9]+)?\.fastq\.gz$/_R1\1.fastq.gz/' <<< "$f") ;;
    *) continue ;;
  esac
  if [ "$mate" = "$f" ] || [ -n "${RECORDS[$mate]:-}" ] || [ ! -f "${OUTPUT_DIR}/${mate}" ]; then continue; fi
  if [ "$(first_read "${OUTPUT_DIR}/${f}")" != "$(first_read "${OUTPUT_DIR}/${mate}")" ]; then
    echo "WARNING: ${mate} in ${OUTPUT_DIR}/ does not start with the same read as ${f}: they are not mates of one run." >&2
    echo "  Convert the ORA file of ${mate} too before you align them." >&2
  fi
done

echo "=== ORA to FASTQ complete ==="
echo "FASTQ files: ${OUTPUT_DIR}/"
for f in "${WROTE[@]}"; do
  ls -lh "${OUTPUT_DIR}/${f}"
done
