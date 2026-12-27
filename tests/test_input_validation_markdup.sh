#!/usr/bin/env bash
# DeepVariant, like the other callers, skips only reads already flagged as
# duplicates (0x400); it does not find them. scripts/lib/input-validation.sh
# `alignment` therefore notes a supplied BAM that shows no duplicate marking,
# without stopping:
#   no marker in the @PG lines, no flagged read in the sample -> a NOTE
#   samtools markdup, Picard MarkDuplicates or sambamba markdup @PG -> silent
#   no @PG marker but a read with the 0x400 flag                 -> silent
#   a long-read BAM (PL:PACBIO or PL:ONT)                        -> silent
# A header that fails the reference check still stops the run.
#
# A fake `samtools` on PATH prints <file>.header for `view -H` and
# <file>.reads for `head`, so no real BAM or image is needed.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/samtools" <<'FAKE'
#!/usr/bin/env bash
file=${*: -1}
case "$1" in
  view) cat "${file}.header" ;;
  head) cat "${file}.reads" ;;
  quickcheck) ;;
  *) echo "fake samtools: unexpected $*" >&2; exit 2 ;;
esac
FAKE
chmod +x "${WORK}/bin/samtools"
export PATH="${WORK}/bin:${PATH}"

printf 'chr1\t248956422\t6\t60\t61\n' > "${WORK}/ref.fa.fai"
: > "${WORK}/ref.fa"

SQ=$'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422'
RG_SR=$'@RG\tID:L1\tSM:S\tPL:ILLUMINA'
BWA=$'@PG\tID:bwa\tPN:bwa\tVN:0.7.18\tCL:bwa mem ref.fa r1.fq r2.fq'
READ=$'r1\t99\tchr1\t100\t60\t150M\t=\t300\t350\t*\t*'
DUP=$'r2\t1123\tchr1\t100\t60\t150M\t=\t300\t350\t*\t*'

# make NAME HEADER READS: a fake BAM with this header and these reads
make() {
  printf '%s\n' "$2" > "${WORK}/$1.bam.header"
  printf '%s\n' "$3" > "${WORK}/$1.bam.reads"
}
# run NAME: the validator's stderr; its exit status in ${WORK}/rc
run() {
  local rc=0
  { bash "${REPO}/scripts/lib/input-validation.sh" alignment "${WORK}/$1.bam" \
    "${WORK}/ref.fa" "${WORK}/ref.fa.fai" "" > /dev/null; } 2>&1 || rc=$?
  echo "$rc" > "${WORK}/rc"
}

make unmarked "${SQ}"$'\n'"${RG_SR}"$'\n'"${BWA}" "$READ"
out=$(run unmarked)
if [ "$(cat "${WORK}/rc")" = 0 ] && grep -q 'NOTE: .*unmarked.bam: no duplicate marking found' <<<"$out" &&
  grep -q 'skip only reads flagged as duplicates' <<<"$out"; then
  pass "an unmarked short-read BAM gets a note and passes"
else
  fail "an unmarked short-read BAM: rc $(cat "${WORK}/rc"), output: $out"
fi

for case in \
  "samtools-markdup|"$'@PG\tID:samtools.1\tPN:samtools\tPP:bwa\tVN:1.24\tCL:samtools markdup -@ 4 in.bam out.bam' \
  "picard|"$'@PG\tID:MarkDuplicates\tVN:3.1.1\tCL:MarkDuplicates INPUT=in.bam OUTPUT=out.bam\tPN:MarkDuplicates' \
  "sambamba|"$'@PG\tID:sambamba\tPN:sambamba\tVN:1.0\tCL:markdup in.bam out.bam'; do
  name=${case%%|*}
  make "$name" "${SQ}"$'\n'"${RG_SR}"$'\n'"${BWA}"$'\n'"${case#*|}" "$READ"
  out=$(run "$name")
  if [ "$(cat "${WORK}/rc")" = 0 ] && [ -z "$out" ]; then
    pass "a ${name} @PG line: silent"
  else
    fail "a ${name} @PG line: rc $(cat "${WORK}/rc"), output: $out"
  fi
done

make flagged "${SQ}"$'\n'"${RG_SR}"$'\n'"${BWA}" "$READ"$'\n'"$DUP"
out=$(run flagged)
if [ "$(cat "${WORK}/rc")" = 0 ] && [ -z "$out" ]; then
  pass "no marker in @PG but a read flagged 0x400: silent"
else
  fail "a flagged read: rc $(cat "${WORK}/rc"), output: $out"
fi

for pl in PACBIO ONT; do
  make "long-${pl}" "${SQ}"$'\n'$'@RG\tID:L1\tSM:S\tPL:'"${pl}" "$READ"
  out=$(run "long-${pl}")
  if [ "$(cat "${WORK}/rc")" = 0 ] && [ -z "$out" ]; then
    pass "a long-read BAM (PL:${pl}): silent"
  else
    fail "a long-read BAM (PL:${pl}): rc $(cat "${WORK}/rc"), output: $out"
  fi
done

make badref $'@SQ\tSN:chr1\tLN:1000\n'"${RG_SR}" "$READ"
out=$(run badref)
if [ "$(cat "${WORK}/rc")" != 0 ] && grep -q 'is incompatible with the reference' <<<"$out"; then
  pass "a header that fails the reference check still stops"
else
  fail "a bad header: rc $(cat "${WORK}/rc"), output: $out"
fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all checks passed"
