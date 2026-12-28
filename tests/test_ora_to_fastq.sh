#!/usr/bin/env bash
# Step 01 (scripts/01-ora-to-fastq.sh) fails when orad exits 0 but writes no
# FASTQ, and keeps nothing it wrote then. A fake orad on ORAD stands in for
# Illumina's: FAKE_ORAD=good writes <name>.fastq.gz with one record (orad keeps
# the ORA file's name), none writes nothing, empty writes a gzip with no
# record, zero writes a 0-byte file, at writes a gzip of a lone '@', short a
# record with fewer qualities than bases, crash exits 3 after a partial write.
# late, cut, header and tail write a good first record and a fault after it: fewer
# qualities, a record cut short, no @, and a gzip without its last bytes; blank
# writes a second record without bases or qualities. pair writes both mates of
# the file, uneven R2 with a record less. other and otherpair are good and pair
# with other reads. stop is killed with the step. during is a third pair, and
# while it is written another conversion of the same file runs and is killed at
# its rename KILL_AT.
#
# The case that matters: step 01 runs once for R1 and once for R2 into the
# same fastq/ folder, so the R1 file from the first call must not make an R2
# call that wrote nothing look like a success (before the fix it printed a
# WARNING only when fastq/ held no .fastq.gz at all, and exited 0).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
STEP=${STEP_SCRIPT:-${REPO}/scripts/01-ora-to-fastq.sh}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

cat > "${WORK}/orad" <<'FAKE'
#!/usr/bin/env bash
# fake orad: --ora-reference DIR --path OUT FILE
set -euo pipefail
out="" file=""
while [ $# -gt 0 ]; do
  case "$1" in
    --ora-reference) shift 2 ;;
    --path) out=$2; shift 2 ;;
    *) file=$1; shift ;;
  esac
done
name=$(basename "${file%.ora}").gz
case "${FAKE_ORAD:-good}" in
  good) printf '@r1 1:N:0\nACGT\n+\nIIII\n' | gzip -c > "${out}/${name}" ;;
  other) printf '@n1 1:N:0\nACGT\n+\nIIII\n' | gzip -c > "${out}/${name}" ;;
  blank) printf '@r1\nACGT\n+\nIIII\n@r2\n\n+\n\n' | gzip -c > "${out}/${name}" ;;
  none) : ;;
  empty) gzip -c < /dev/null > "${out}/${name}" ;;
  zero) : > "${out}/${name}" ;;
  at) printf '@' | gzip -c > "${out}/${name}" ;;
  short) printf '@r1\nACGT\n+\nII\n' | gzip -c > "${out}/${name}" ;;
  crash) printf '@r1\nAC' | gzip -c > "${out}/${name}"; exit 3 ;;
  late) printf '@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nII\n' | gzip -c > "${out}/${name}" ;;
  cut) printf '@r1\nACGT\n+\nIIII\n@r2\nACGT\n' | gzip -c > "${out}/${name}" ;;
  header) printf '@r1\nACGT\n+\nIIII\nr2\nACGT\n+\nIIII\n' | gzip -c > "${out}/${name}" ;;
  tail) printf '@r1\nACGT\n+\nIIII\n' | gzip -c > "${out}/x"; head -c "$(($(wc -c < "${out}/x") - 8))" "${out}/x" > "${out}/${name}"; rm "${out}/x" ;;
  pair|uneven)
    printf '@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n' | gzip -c > "${out}/${name}"
    n=8; [ "$FAKE_ORAD" = pair ] || n=4
    printf '@r1\nTTTT\n+\nIIII\n@r2\nTTTT\n+\nIIII\n' | head -n "$n" | gzip -c > "${out}/${name/_R1_/_R2_}" ;;
  otherpair)
    printf '@n1\nACGT\n+\nIIII\n' | gzip -c > "${out}/${name}"
    printf '@n1\nTTTT\n+\nIIII\n' | gzip -c > "${out}/${name/_R1_/_R2_}" ;;
  during)
    echo 0 > "$MV_COUNT"
    PATH="${SLOW_BIN}:${PATH}" MV_AT=$KILL_AT MV_HOW=kill FAKE_ORAD=otherpair \
      bash "$STEP" s1 "${file%/in/*}/oraref" "$file" > "${file%/in/*}/out.other" 2>&1 || true
    printf '@b1\nACGT\n+\nIIII\n' | gzip -c > "${out}/${name}"
    printf '@b1\nTTTT\n+\nIIII\n' | gzip -c > "${out}/${name/_R1_/_R2_}" ;;
  stop) printf '@r1\nAC' | gzip -c > "${out}/${name}"; kill -KILL "$PPID" ;;
esac
FAKE
chmod +x "${WORK}/orad"

export GENOME_DIR="${WORK}/genome" ORAD="${WORK}/orad" STEP SLOW_BIN="${WORK}/bin"
mkdir -p "${GENOME_DIR}" "${WORK}/oraref" "${WORK}/in"
for r in R1 R2; do printf 'ora\n' > "${WORK}/in/s1_S1_L001_${r}_001.fastq.ora"; done
FQ="${GENOME_DIR}/s1/fastq"

# step RC MODE READ: run step 01 on READ's ORA file with FAKE_ORAD=MODE; true
# when it exited RC. Its output is in ${WORK}/out.
step() {
  local rc=0
  FAKE_ORAD=$2 bash "$STEP" s1 "${WORK}/oraref" "${WORK}/in/s1_S1_L001_${3}_001.fastq.ora" > "${WORK}/out" 2>&1 || rc=$?
  [ "$rc" -eq "$1" ] || { echo "  exit ${rc}, expected $1:"; sed 's/^/    /' "${WORK}/out"; return 1; }
}
leftovers() { find "$FQ" -mindepth 1 -name '.orad.*' 2>/dev/null; }

# R1 decompresses: the file lands in fastq/ under the ORA file's name.
if step 0 good R1 && [ -s "${FQ}/s1_S1_L001_R1_001.fastq.gz" ] && [ -z "$(leftovers)" ]; then
  pass "a good orad run puts s1_S1_L001_R1_001.fastq.gz in fastq/ and leaves no temporary folder"
else fail "a good orad run did not leave exactly the R1 FASTQ in fastq/"; fi

# R2 writes nothing, with the R1 file already in fastq/: the step fails.
if step 1 none R2 && grep -q 'orad exited 0 but wrote no .fastq.gz' "${WORK}/out" \
   && [ ! -e "${FQ}/s1_S1_L001_R2_001.fastq.gz" ] && [ -z "$(leftovers)" ]; then
  pass "an orad that writes nothing fails the step, even with R1 already in fastq/"
else fail "an orad that wrote nothing for R2 did not fail the step"; fi

# A gzip with no record, a 0-byte file, a lone '@' and a record cut short:
# each fails, and none reaches fastq/.
for m in empty zero at short; do
  if step 1 "$m" R2 && grep -q 'is not a whole FASTQ: ' "${WORK}/out" \
     && [ ! -e "${FQ}/s1_S1_L001_R2_001.fastq.gz" ] && [ -z "$(leftovers)" ]; then
    pass "FAKE_ORAD=${m}: a .fastq.gz with no whole first record fails the step and is not kept"
  else fail "FAKE_ORAD=${m}: a .fastq.gz with no whole first record did not fail the step, or was kept"; fi
done

# A fault after the first record: the whole file is read before it is kept.
while read -r m why; do
  if step 1 "$m" R2 && grep -q "is not a whole FASTQ: ${why}" "${WORK}/out" \
     && [ ! -e "${FQ}/s1_S1_L001_R2_001.fastq.gz" ] && [ -z "$(leftovers)" ]; then
    pass "FAKE_ORAD=${m}: a fault after the first record fails the step (${why})"
  else fail "FAKE_ORAD=${m}: a fault after the first record did not fail the step, or not with '${why}'"; fi
done <<'CASES'
late record 2 has 4 bases and 2 qualities
cut record 2 is cut short
header record 2 has no @ header
blank record 2 has no bases
tail it is not a whole gzip file
CASES

# orad fails after a partial write: the step fails and the partial file goes.
if step 3 crash R2 && [ ! -e "${FQ}/s1_S1_L001_R2_001.fastq.gz" ] && [ -z "$(leftovers)" ]; then
  pass "a failing orad fails the step with its exit code and leaves no partial file"
else fail "a failing orad left a partial file or did not fail the step"; fi

# A reference directory that does not exist fails before orad runs, and the
# message points to the oradata/ folder that comes with orad.
if FAKE_ORAD=good bash "$STEP" s1 "${WORK}/no-such-ref" "${WORK}/in/s1_S1_L001_R2_001.fastq.ora" > "${WORK}/out" 2>&1; then
  fail "a missing ORA reference directory did not fail the step"
elif grep -q 'ORA reference directory not found' "${WORK}/out" && grep -q 'oradata/ folder that came with orad' "${WORK}/out" \
     && [ ! -e "${FQ}/s1_S1_L001_R2_001.fastq.gz" ]; then
  pass "a missing ORA reference directory fails the step and names the oradata/ folder that comes with orad"
else fail "a missing ORA reference directory did not name the oradata/ folder:"; sed 's/^/    /' "${WORK}/out"; fi

# R2 then decompresses: both files are in fastq/, R1 untouched.
if step 0 good R2 && [ -s "${FQ}/s1_S1_L001_R2_001.fastq.gz" ] && [ -s "${FQ}/s1_S1_L001_R1_001.fastq.gz" ]; then
  pass "a good R2 run adds its file next to R1"
else fail "a good R2 run did not add its file"; fi

# A FASTQ of the user's with the name orad will use: refused before orad runs, and left as it was.
MINE="${FQ}/s1_S1_L001_R1_001.fastq.gz"
printf '@mine\nAC\n+\nII\n' | gzip -c > "$MINE"
SUM=$(cksum < "$MINE")
if step 1 crash R1 && grep -q 'cannot prove it wrote' "${WORK}/out" && [ "$(cksum < "$MINE")" = "$SUM" ]; then
  pass "a FASTQ that the step did not write is not replaced, and orad does not run"
else fail "a FASTQ that the step did not write was replaced, or orad ran"; fi
# The second file of a pair is one the step did not write: none of the two is moved.
rm -f "$MINE" "${FQ}/s1_S1_L001_R2_001.fastq.gz"
printf '@mine\nAC\n+\nII\n' | gzip -c > "${FQ}/s1_S1_L001_R2_001.fastq.gz"
SUM=$(cksum < "${FQ}/s1_S1_L001_R2_001.fastq.gz")
if step 1 pair R1 && grep -q 'cannot prove it wrote' "${WORK}/out" && [ ! -e "$MINE" ] && [ -z "$(leftovers)" ] \
   && [ "$(cksum < "${FQ}/s1_S1_L001_R2_001.fastq.gz")" = "$SUM" ]; then
  pass "one file of the user's among those orad wrote: none is moved"
else fail "a pair was moved in part, or over a file of the user's"; fi
rm -f "${FQ}/s1_S1_L001_R2_001.fastq.gz"
if step 1 uneven R1 && grep -q 'mates of different length' "${WORK}/out" && [ ! -e "$MINE" ] && [ -z "$(leftovers)" ]; then
  pass "mates with another number of reads fail the step"
else fail "mates with another number of reads were kept"; fi
if step 0 pair R1 && [ -s "$MINE" ] && [ -s "${FQ}/s1_S1_L001_R2_001.fastq.gz" ] && step 0 pair R1; then
  pass "both mates are moved, and a rerun replaces the step's own files"
else fail "a whole pair was not kept, or a rerun refused the step's own files"; fi

# A new pair takes the place of an older one: both files or none. The K-th
# rename of a FASTQ (or of the folder that keeps the older ones) fails, takes
# the step with it, or finds that the user has just put something at one of its two
# names: a folder where the file goes, or a folder, a link to one or another file in the
# place of the file to move. At no moment is an R1 there beside the R2 of another set.
# This stands for mv and for og, so it does not matter which of the two renames.
R2="${FQ}/s1_S1_L001_R2_001.fastq.gz"
mkdir "${WORK}/bin"
cat > "${WORK}/bin/mv" <<'MV'
#!/bin/bash
to=${*: -1} from=${*: -2:1}
if [ -n "${MV_NO_BACK:-}" ] && [ "${from##*/}" = replaced ]; then exit 1; fi
if [ -n "${MV_NO_LIST:-}" ] && [ "${to##*/}" = .og-written.sha256 ]; then exit 1; fi
case "${0##*/} $*" in
  "mv "*.fastq.gz* | "og setup take-name "*.fastq.gz* | */old\ *)
    n=$(($(cat "$MV_COUNT") + 1)); echo "$n" > "$MV_COUNT"
    how=""
    if [ "$n" -eq "$MV_AT" ]; then how=$MV_HOW; elif [ "$n" -eq "$((MV_AT + 1))" ]; then how=${MV_THEN:-}; fi
    case "$how" in
      kill) kill -KILL "$PPID"; exit 1 ;;
      fail) exit 1 ;;
      both-names) ln "$from" "$to"; kill -KILL "$PPID"; exit 1 ;;   # a disk without rename --new, and a kill before the first name goes
      keep-name) ln "$from" "$to"; exit 0 ;;   # the same disk, where the first name cannot be removed: og says all is well
      folder) mkdir "$to"; echo mine > "${to}/${from##*/}" ;;
      swap-folder) rm "$from"; mkdir "$from"; echo mine > "${from}/notes" ;;
      swap-link) rm "$from"; ln -s "$MV_LINKED" "$from" ;;
      swap-file) rm "$from"; echo mine > "$from" ;;
    esac ;;
esac
# ON_DISK lists what was flushed and each rename, in their order: a file as its inode and its checksum.
case "${0##*/} $*" in
  "og setup flush "*)
    echo flush >> "$ON_DISK"
    if [ "$(grep -c '^flush$' "$ON_DISK")" -eq "${FLUSH_AT:-0}" ]; then exit 1; fi
    "$REAL_OG" "$@" || exit 1
    for f in "${@:3}"; do
      if [ -d "$f" ]; then echo "folder ${f##*/}"; else echo "file $(ls -i "$f" | awk '{ print $1 }') $(cksum < "$f")"; fi
    done >> "$ON_DISK"
    exit 0 ;;
  "og setup take-name "*.fastq.gz | "mv "*/old\ *) echo "rename ${to##*/}" >> "$ON_DISK" ;;
esac
if [ "${0##*/}" = og ]; then exec "$REAL_OG" "$@"; fi
exec /bin/mv "$@"
MV
cp "${WORK}/bin/mv" "${WORK}/bin/og"
chmod +x "${WORK}/bin/mv" "${WORK}/bin/og"
export MV_COUNT="${WORK}/mv.count" MV_AT=0 MV_HOW=fail MV_LINKED="${WORK}/linked" REAL_OG="${OG:-${REPO}/bin/og}"
echo 0 > "$MV_COUNT"
export OG="${WORK}/bin/og" ON_DISK="${WORK}/on.disk"
: > "$ON_DISK"
# reads: the first read of R1 and of R2 in fastq/, "-" for a file that is not there
reads() {
  local f
  for f in "$MINE" "$R2"; do
    if [ -e "$f" ]; then gzip -cd "$f" | sed -n '1s/^@//p'; else echo -; fi
  done | paste -sd' ' -
}
fresh() { rm -rf "$FQ"; step "$@" pair R1 || fail "no older pair to start from"; }
moves=0
for how in fail kill; do
  for at in 1 2 3 4 5 6; do
    fresh 0
    echo 0 > "$MV_COUNT"
    rc=0
    MV_AT=$at MV_HOW=$how PATH="${WORK}/bin:${PATH}" FAKE_ORAD=otherpair \
      bash "$STEP" s1 "${WORK}/oraref" "${WORK}/in/s1_S1_L001_R1_001.fastq.ora" > "${WORK}/out" 2>&1 || rc=$?
    [ "$(cat "$MV_COUNT")" -ge "$at" ] || { [ "$rc" -eq 0 ] && [ "$(reads)" = "n1 n1" ] || fail "a run no rename failed in: exit ${rc}, $(reads)"; break; }
    moves=$((moves + 1))
    seen=$(reads)
    case "$seen" in "r1 n1" | "n1 r1") fail "rename ${at} (${how}): R1 and R2 of two sets are there: ${seen}" ;; esac
    if [ "$how" = fail ]; then
      if [ "$rc" -eq 1 ] && [ "$seen" = "r1 r1" ] && [ -z "$(leftovers)" ]; then
        pass "rename ${at} fails: the step fails, and the older pair is back"
      else fail "rename ${at} fails: exit ${rc}, R1 and R2 are ${seen}"; sed 's/^/    /' "${WORK}/out"; fi
    else
      [ "$rc" -eq 137 ] || fail "rename ${at}: the step was not killed (exit ${rc})"
      # The next run puts the older pair back before its orad starts, here one that writes nothing.
      if step 1 none R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ] && step 0 otherpair R1 && [ "$(reads)" = "n1 n1" ]; then
        pass "a step killed at rename ${at} (R1 and R2: ${seen}): the next one puts the older pair back"
      else fail "a step killed at rename ${at} (${seen}): then $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -la "$FQ"; fi
    fi
  done
done
[ "$moves" -ge 8 ] || fail "only ${moves} renames were tried"
for at in 3 4; do
  fresh 0
  echo 0 > "$MV_COUNT"
  [ "$at" = 3 ] && f=$R2 || f=$MINE   # R1 comes last
  if MV_AT=$at MV_HOW=folder PATH="${WORK}/bin:${PATH}" step 1 otherpair R1 && [ "$(cat "$f"/*)" = mine ] && [ "$(ls -A "$f")" = "${f##*/}" ] \
     && rm -r "$f" && step 1 none R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ]; then
    pass "a folder named ${f##*/} just before the rename, with a file of that name in it: the step fails and leaves that file, and the older pair comes back"
  else fail "a folder named ${f##*/} just before the rename: $(ls -lR "$FQ")"; sed 's/^/    /' "${WORK}/out"; fi
done
# The same kills on a disk where take_name --new has to give a second name first: the file is there under both. With
# fail-N, rename N fails, and the killed one is the next, as the step undoes its work.
for case in pair:1 pair:2 pair:3 pair:4 pair:fail-3 pair:fail-4 R2:1 R2:2 R2:3 R2:fail-3; do
  fresh 0
  [ "${case%:*}" = pair ] || rm "$MINE"   # an older R2 alone, so one rename less
  was=$(reads)
  echo 0 > "$MV_COUNT"
  case "$case" in *fail-*) how=fail next=both-names ;; *) how=both-names next="" ;; esac
  MV_AT=${case##*[:-]} MV_HOW=$how MV_THEN=$next PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "${case}: the step was not killed"
  both=$(find "$FQ" -name '*.fastq.gz' -links 2 | wc -l | tr -d ' ')
  if [ "$both" -eq 2 ] && step 1 none R1 && [ "$(reads)" = "$was" ] && [ -z "$(leftovers)" ] && step 0 otherpair R1 && [ "$(reads)" = "n1 n1" ]; then
    pass "a step killed with a file under both its names (${case}): the next one puts back what was there (${was})"
  else fail "a step killed with a file under both its names (${case}): ${both} names, then $(reads), not ${was}"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi
done
# On such a disk an older file can keep its first name. No new file may then come beside it: a kill just after that would
# leave the files of two sets. So no rename follows but the one that puts the other older file back.
for at in 1 2; do
  fresh 0
  echo 0 > "$MV_COUNT"
  [ "$at" = 1 ] && f=$MINE want=1 || f=$R2 want=3
  if MV_AT=$at MV_HOW=keep-name PATH="${WORK}/bin:${PATH}" step 1 otherpair R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ] && [ "$(cat "$MV_COUNT")" -eq "$want" ]; then
    pass "${f##*/} keeps its first name as it is moved away: the step fails before a new file comes in, and the older pair is there"
  else fail "${f##*/} keeps its first name as it is moved away: $(cat "$MV_COUNT") renames, not ${want}, and $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi
done
# The user puts something of their own in the place of an older file after the step has looked at it, just before the step
# moves the file out of the way. It stays, or the step would delete it with its own folder.
# own FILE HOW: what the user put at FILE is there, as it was
own() {
  case "$2" in
    swap-folder) [ "$(cat "$1/notes")" = mine ] ;;
    swap-link) [ -L "$1" ] && [ "$(cat "$1/notes")" = mine ] ;;
    swap-file) [ "$(cat "$1")" = mine ] ;;
  esac
}
mkdir "$MV_LINKED"
echo mine > "${MV_LINKED}/notes"
for how in swap-folder swap-link swap-file; do
  for at in 1 2; do
    fresh 0
    echo 0 > "$MV_COUNT"
    f=$MINE other=$R2
    [ "$at" = 1 ] || f=$R2 other=$MINE
    if MV_AT=$at MV_HOW=$how PATH="${WORK}/bin:${PATH}" step 1 otherpair R1 && own "$f" "$how" && [ "$(gzip -cd "$other" | head -n 1)" = @r1 ] && [ -z "$(leftovers)" ]; then
      pass "${how} at ${f##*/} just before it is moved away: the step fails, and all that was there stays"
    else fail "${how} at ${f##*/} just before it is moved away: $(ls -lR "$FQ")"; sed 's/^/    /' "${WORK}/out"; fi
  done
  # The new R1 does not get its name, and as the new R2 is taken back the same comes in its place.
  fresh 0
  echo 0 > "$MV_COUNT"
  if MV_AT=4 MV_THEN=$how PATH="${WORK}/bin:${PATH}" step 1 otherpair R1 && own "$R2" "$how" && [ ! -e "$MINE" ] \
     && [ "$(gzip -cd "$FQ"/.orad.*/old/s1_S1_L001_R1_001.fastq.gz | head -n 1)" = @r1 ] && [ -s "$(leftovers)/old/s1_S1_L001_R2_001.fastq.gz" ]; then
    pass "${how} at ${R2##*/} as a failed step undoes its work: it stays, and the older pair is kept where the message says"
  else fail "${how} at ${R2##*/} as a failed step undoes its work: $(ls -lR "$FQ")"; sed 's/^/    /' "${WORK}/out"; fi
done
# The user's file comes as a failed step takes the new R2 back, and the step is killed while it reads it in its own
# folder. The next one gives it back. When its name is taken by then, both files stay.
cat > "${WORK}/bin/sha256sum" <<'SUM'
#!/bin/bash
# The step's process ID is in the lock it holds: the parent is a subshell. KILL_READ is what the file starts with, or "back".
case "$1" in
  */back/*) if [ "${KILL_READ:-}" = back ] || [ "$(head -c 4 "$1")" = "${KILL_READ:-}" ]; then kill -KILL "$(cat "${1%/.orad.*}/.ora-publish.lock/pid")"; exit 1; fi ;;
esac
PATH=${PATH#*:}
if command -v sha256sum > /dev/null; then exec sha256sum "$1"; else exec shasum -a 256 "$1"; fi
SUM
chmod +x "${WORK}/bin/sha256sum"
for name in free taken; do
  fresh 0
  echo 0 > "$MV_COUNT"
  KILL_READ=mine MV_AT=4 MV_THEN=swap-file PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed as it read the user's file"
  held=$(echo "$FQ"/.orad.*/back/"${R2##*/}")
  [ "$(cat "$held")" = mine ] && [ ! -e "$R2" ] || fail "the user's file is not in the step's folder: $(ls -laR "$FQ")"
  at=$R2
  [ "$name" = free ] || { echo another > "$R2"; at=$held; }
  if step 1 none R1 && step 1 none R1 && [ "$(cat "$at")" = mine ] && [ "$(gzip -cd "$FQ"/.orad.*/old/"${R2##*/}" | head -n 1)" = @r1 ] \
     && { [ "$name" = free ] || { [ "$(cat "$R2")" = another ] && grep -qF "ERROR: ${held} is not a file of this step" "${WORK}/out"; }; }; then
    pass "a step killed while it held the user's file, whose name is ${name}: the file stays, and so do the older ones"
  else fail "a step killed while it held the user's file, whose name is ${name}:"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi
done
# undo STATUS: the next run, whose orad writes nothing, with the renames counted from 0.
undo() { echo 0 > "$MV_COUNT"; PATH="${WORK}/bin:${PATH}" step "$1" none R1; }
# The run that puts the older pair back is killed too: at each of its renames, before it and with both names there, and as
# it reads the new file it has just taken out of fastq/. 3 to 5 are where the first run is killed.
again=0
for first in 3 4 5; do for second in kill:1 kill:2 kill:3 kill:4 both-names:1 both-names:2 both-names:3 both-names:4 read; do
  fresh 0
  echo 0 > "$MV_COUNT"
  MV_AT=$first MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed at rename ${first}"
  if [ "$second" = read ]; then
    [ "$first" -gt 3 ] || continue   # nothing new is in fastq/
    KILL_READ=back undo 137 2> /dev/null || fail "${first}, ${second}: the second run was not killed"
  else
    [ "${second#*:}" -le "$((first - 1))" ] || continue   # two older files come back, after 0, 1 or 2 new ones go out
    MV_AT=${second#*:} MV_HOW=${second%:*} undo 137 2> /dev/null || fail "${first}, ${second}: the second run was not killed"
  fi
  again=$((again + 1))
  seen=$(reads)
  case "$seen" in "r1 n1" | "n1 r1") fail "${first}, ${second}: R1 and R2 of two sets are there: ${seen}" ;; esac
  if undo 1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ] && step 0 otherpair R1 && [ "$(reads)" = "n1 n1" ]; then
    pass "a step killed at rename ${first}, and the next one at ${second} (${seen}): the third one puts the older pair back"
  else fail "a step killed at rename ${first}, and the next one at ${second} (${seen}): then $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi
done; done
[ "$again" -eq 20 ] || fail "${again} second kills were tried, not 20"
# A power cut can also damage what orad wrote and the step had not moved yet. That is never the user's: it does not get a
# name in fastq/, and the older pair comes back. 4: the new R2 is in already. 3: nothing new is. 1 and 2: an older file is.
for at in 1 2 3 4; do for bytes in zero short; do
  fresh 0
  echo 0 > "$MV_COUNT"
  MV_AT=$at MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed at rename ${at}"
  hurt=0
  for f in "$FQ"/.orad.*/*.fastq.gz; do
    [ -e "$f" ] || continue
    if [ "$bytes" = zero ]; then : > "$f"; else head -c 20 "$f" > "${WORK}/short"; cat "${WORK}/short" > "$f"; fi
    hurt=$((hurt + 1))
  done
  [ "$hurt" -eq "$((at == 4 ? 1 : 2))" ] || fail "${hurt} files were damaged after rename ${at}"
  if step 1 none R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ] && step 0 otherpair R1 && [ "$(reads)" = "n1 n1" ]; then
    pass "a step killed at rename ${at}, and its own files damaged (${bytes}): they get no name in fastq/, and the older pair is back"
  else fail "a step killed at rename ${at}, and its own files damaged (${bytes}): then $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi
done; done
# A power cut keeps only what was on the disk by then. cut_power FILE...: each of these files that was not flushed as it is
# now is cut short, as the disk can leave it. A step is killed at the moment of the cut.
cut_power() {
  local f
  for f in "$@"; do
    [ -f "$f" ] || { fail "a power cut: ${f} is not there"; continue; }
    # shellcheck disable=SC2012  # a plain name, and stat has other options on macOS
    grep -qxF "file $(ls -i "$f" | awk '{ print $1 }') $(cksum < "$f")" "$ON_DISK" && continue
    head -c "$(($(wc -c < "$f") / 2))" "$f" > "${WORK}/short"
    cat "${WORK}/short" > "$f"
  done
}
# The step's own rm, killed with the step when it has deleted the first of the older files.
cat > "${WORK}/bin/rm" <<'RM'
#!/bin/bash
if [ -n "${KILL_RM:-}" ] && [ "$1" = -rf ] && [ -d "$2/replaced" ]; then
  echo delete >> "$ON_DISK"
  /bin/rm -f "$2"/replaced/*_R1_*
  kill -KILL "$PPID"
  exit 1
fi
exec /bin/rm "$@"
RM
chmod +x "${WORK}/bin/rm"
# power: what a power cut left, for the message of a failed check
power() { fail "$1: then $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; }
# The next run has just taken the new R2 out of fastq/ again, and has not looked at it yet.
fresh 0
: > "$ON_DISK"
echo 0 > "$MV_COUNT"
MV_AT=4 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed at rename 4"
KILL_READ=back undo 137 2> /dev/null || fail "the second run was not killed as it read the new R2"
cut_power "$FQ"/.orad.*/back/"${R2##*/}"
if step 1 none R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ]; then
  pass "a power cut before the step looks at the new R2 it took back: the file is whole, and the older pair is back"
else power "a power cut before the step looks at the new R2 it took back"; fi
# The new pair is in, and the older one is being deleted.
fresh 0
: > "$ON_DISK"
echo 0 > "$MV_COUNT"
KILL_RM=1 PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed as it deleted the older pair"
cut_power "$MINE" "$R2"
if [ "$(reads 2> /dev/null)" = "n1 n1" ] && gzip -t "$MINE" "$R2" 2> /dev/null && step 1 none R1 && [ "$(reads)" = "n1 n1" ] && [ -z "$(leftovers)" ]; then
  pass "a power cut while the older pair is deleted: the new pair is whole, and stays"
else power "a power cut while the older pair is deleted"; fi
# The list of the new files is short: with R1 alone in it, the new R2 would stay beside the older R1.
fresh 0
: > "$ON_DISK"
echo 0 > "$MV_COUNT"
MV_AT=4 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed at rename 4"
cut_power "$FQ"/.orad.*/set
if step 1 none R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ]; then
  pass "a power cut after the new R2 came in: the list of the new files is whole, and the older pair is back"
else power "a power cut after the new R2 came in"; fi
# A rename is on the disk when its folder is: the new names before the older files lose theirs, and those before they go.
fresh 0
: > "$ON_DISK"
PATH="${WORK}/bin:${PATH}" KILL_RM=1 step 137 otherpair R1 2> /dev/null || fail "the step was not killed as it deleted the older pair"
said=$(sed -E 's/\.orad\..*/stage/; s/^file .*/file/; s/s1_S1_L001_(R[12])_001\.fastq\.gz/\1/' "$ON_DISK" | paste -sd, -)
want="flush,file,file,file,file,folder stage,folder fastq,rename R1,rename R2,rename R2,rename R1,flush,folder fastq,folder stage,rename replaced,flush,folder stage,delete"
if [ "$said" = "$want" ]; then pass "each file and folder is on the disk before the step that relies on it"
else fail "what is on the disk, in this order: ${said}"; fi
# The disk cannot write one of them: the step fails, and the older pair is back.
for at in 1 2 3; do
  fresh 0
  : > "$ON_DISK"
  if FLUSH_AT=$at PATH="${WORK}/bin:${PATH}" step 1 otherpair R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ] && step 0 otherpair R1 && [ "$(reads)" = "n1 n1" ]; then
    pass "flush ${at} fails: the step fails, and the older pair is back"
  else power "flush ${at} fails"; fi
done
# The disk fails once more, and the older files cannot be named old/ again. The new pair is whole in fastq/ by then, so the
# step stops, says where the older pair is, and neither it nor a later run deletes that.
fresh 0
: > "$ON_DISK"
kept() { [ "$(gzip -cd "$FQ"/.orad.*/replaced/s1_S1_L001_R1_001.fastq.gz | head -n 1)" = @r1 ] && [ -s "$(leftovers)/replaced/${R2##*/}" ]; }
if FLUSH_AT=3 MV_NO_BACK=1 PATH="${WORK}/bin:${PATH}" step 1 otherpair R1 && [ "$(reads)" = "n1 n1" ] && kept \
   && grep -qF "The older files are in $(leftovers)/replaced/." "${WORK}/out" && ! grep -q 'as it was before' "${WORK}/out" \
   && step 1 none R1 && [ "$(reads)" = "n1 n1" ] && kept && step 0 pair R1 && [ "$(reads)" = "r1 r1" ] && kept; then
  pass "the disk fails after the new pair came in, twice: the older pair is kept, and the message says where"
else power "the disk fails after the new pair came in, twice"; fi
# A folder with an & in its name: bash 5.2 and later put the matched text there in a replacement.
AMP="${WORK}/a&b"
if GENOME_DIR=$AMP step 0 pair R1 && [ -s "${AMP}/s1/fastq/${MINE##*/}" ] && [ -s "${AMP}/s1/fastq/${R2##*/}" ]; then
  pass "a GENOME_DIR with an & in its name"
else fail "a GENOME_DIR with an & in its name:"; sed 's/^/    /' "${WORK}/out"; fi
# The older files are back but maybe not on the disk: they keep their folder, and the next run ends the work.
fresh 0
: > "$ON_DISK"
echo 0 > "$MV_COUNT"
MV_AT=4 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed at rename 4"
: > "$ON_DISK"
if FLUSH_AT=1 PATH="${WORK}/bin:${PATH}" step 1 none R1 && [ -n "$(leftovers)" ] && step 1 none R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ]; then
  pass "the older pair that came back is not on the disk: the folder of the killed run stays until it is"
else power "the older pair that came back is not on the disk"; fi
# The user takes the new file away after the kill, or both are lost: there is nothing to take back, and the older pair comes.
for lost in fastq both; do
  fresh 0
  echo 0 > "$MV_COUNT"
  MV_AT=4 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed at rename 4"
  rm "$R2"
  [ "$lost" = fastq ] || rm "$FQ"/.orad.*/"${MINE##*/}"
  if step 1 none R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ]; then
    pass "a killed step whose new file is gone from ${lost}: the older pair is back"
  else fail "a killed step whose new file is gone from ${lost}: then $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi
done
# The new pair is in, and only the list of the step's files cannot be shortened: that is no failure.
fresh 0
if MV_NO_LIST=1 PATH="${WORK}/bin:${PATH}" step 0 otherpair R1 && [ "$(reads)" = "n1 n1" ] && [ -z "$(leftovers)" ] \
   && grep -q '^WARNING: .*still lists older files' "${WORK}/out" && ! grep -q 'as it was before' "${WORK}/out" && step 0 pair R1 && [ "$(reads)" = "r1 r1" ]; then
  pass "a list that cannot be shortened after the new pair came in is a warning"
else fail "a list that cannot be shortened: $(reads)"; sed 's/^/    /' "${WORK}/out"; fi
# Killed with nothing there before: the next run knows the files and completes the pair.
rm -rf "$FQ"
echo 0 > "$MV_COUNT"
MV_AT=2 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 pair R1 2> /dev/null || fail "the step was not killed between the two moves"
half=$(reads)
if [ "$half" = "- r1" ] && [ -n "$(leftovers)" ] && step 0 pair R1 && [ "$(reads)" = "r1 r1" ] && [ -z "$(leftovers)" ]; then
  pass "after a first run killed between the two moves the next one completes the pair and removes what was left"
else fail "a first run killed between the two moves was not completed by the next one: $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -la "$FQ"; fi
# Somebody puts an own R1 there after such a kill: it stays, and so do the older files, where the message says.
fresh 0
echo 0 > "$MV_COUNT"
MV_AT=3 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed after it moved the older files"
printf '@mine\nAC\n+\nII\n' | gzip -c > "$MINE"
SUM=$(cksum < "$MINE")
if step 1 none R2 && grep -q '^ERROR: could not put back the FASTQ files' "${WORK}/out" && [ "$(cksum < "$MINE")" = "$SUM" ] \
   && [ "$(gzip -cd "$FQ"/.orad.*/old/s1_S1_L001_R1_001.fastq.gz | head -n 1)" = @r1 ]; then
  pass "an own file in the place of an older one is not written over, and the older one is kept"
else fail "an own file in the place of an older one:"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi

# The same after both new files came in: one of them is the user's now, so the other one does not move either.
fresh 0
echo 0 > "$MV_COUNT"
MV_AT=5 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed after it moved the new files"
printf '@mine\nAC\n+\nII\n' | gzip -c > "$R2"
if [ "$(reads)" = "n1 mine" ] && step 1 none R1 && grep -q '^ERROR: could not put back the FASTQ files' "${WORK}/out" && [ "$(reads)" = "n1 mine" ] && [ -n "$(leftovers)" ]; then
  pass "with one own file in a set, no file of the set is moved"
else fail "with one own file in a set: $(reads)"; sed 's/^/    /' "${WORK}/out"; fi

# Two conversions at once: the second one starts, and while its orad works the first one is killed as it replaces the
# pair. What the first one left goes out before the pair of the second comes in, so no later run takes it for its own.
for at in 1 2 3 4 5; do
  fresh 0
  if KILL_AT=$at step 0 during R1 && grep -q 'which a killed run left' "${WORK}/out" && [ "$(reads)" = "b1 b1" ] && [ -z "$(leftovers)" ] \
     && step 1 none R1 && [ "$(reads)" = "b1 b1" ] && [ -z "$(leftovers)" ]; then
    pass "a conversion killed at rename ${at} while another one decompresses: the pair of the other one is whole, and stays"
  else fail "a conversion killed at rename ${at} while another one decompresses: then $(reads)"; sed 's/^/    /' "${WORK}/out"; ls -laR "$FQ"; fi
done
# A newer pair that the step wrote, and recorded, stands where the killed run was at work: it is not taken for that run's.
for at in 1 2 3 4 5; do
  fresh 0
  echo 0 > "$MV_COUNT"
  MV_AT=$at MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed at rename ${at}"
  printf '@b1\nACGT\n+\nIIII\n' | gzip -c > "$MINE"
  printf '@b1\nTTTT\n+\nIIII\n' | gzip -c > "$R2"
  (. "${REPO}/scripts/lib/common.sh"; . "${REPO}/scripts/lib/keep-user-files.sh"; wrote "$MINE" "$R2")
  step 1 none R1 || fail "a run whose orad wrote nothing did not fail"
  if [ "$(reads)" = "b1 b1" ]; then pass "a newer pair stays whole beside what a run killed at rename ${at} left"
  else fail "a newer pair beside what a run killed at rename ${at} left: $(reads)"; sed 's/^/    /' "${WORK}/out"; fi
done
# The half of a run on another computer: nothing here shows that it ended, so no pair goes in beside it.
fresh 0
echo 0 > "$MV_COUNT"
MV_AT=4 MV_HOW=kill PATH="${WORK}/bin:${PATH}" step 137 otherpair R1 2> /dev/null || fail "the step was not killed between the two new files"
echo 'b0 none 0123456789ab box-b' > "$(leftovers)/host"
if step 1 pair R1 && grep -q '^ERROR: .*/\.orad\..* on box-b\.' "${WORK}/out" && [ "$(reads)" = "- n1" ] && [ -n "$(leftovers)" ]; then
  pass "no pair is moved in beside the half of a run that may still go on elsewhere"
else fail "beside the half of a run on another computer: $(reads)"; sed 's/^/    /' "${WORK}/out"; fi

# One mate per call: a new R1 beside the R2 of an older set is said, and the R2 that belongs to it is not.
rm -rf "$FQ"
if ! step 0 good R1 || ! step 0 good R2 || grep -q WARNING "${WORK}/out"; then fail "two mates of one set gave a warning, or were refused"; fi
if step 0 other R1 && grep -q '^WARNING: s1_S1_L001_R2_001.fastq.gz in .* does not start with the same read as s1_S1_L001_R1_001.fastq.gz' "${WORK}/out" \
   && step 0 other R2 && ! grep -q WARNING "${WORK}/out"; then
  pass "a mate of another set beside the new one is named, until it is converted too"
else fail "a mate of another set was not named, or the right one was"; sed 's/^/    /' "${WORK}/out"; fi
# orad and the step are killed: what orad wrote goes with the next run.
step 137 stop R2 2>/dev/null || fail "the step was not killed with its orad"
if [ -n "$(leftovers)" ] && step 0 good R2 && [ -z "$(leftovers)" ]; then
  pass "the folder of a killed run is removed by the next one"
else fail "the folder of a killed run stays"; fi

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "All step 01 orad checks passed."
