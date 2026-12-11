#!/usr/bin/env bash
# A capture BED's contig names do not tell its build: UCSC's hg19 and hg38
# both name the chromosomes chr1..chrX. A kit's hg19 BED on the GRCh38
# reference would have DeepVariant call, and mosdepth measure, regions that
# are not the kit's targets, and the run would finish with no warning.
# scripts/lib/capture-bed-check.sh stops such a BED: an interval past the end
# of its contig in the reference, or a header that names an older build.
# main.nf (--capture_bed) and step 16b (CAPTURE_BED) both run it.
#   1. the check itself, on synthetic BEDs and a GRCh38 .fai;
#   2. step 16b stops before mosdepth on an hg19 BED and runs on a GRCh38 one
#      (a fake `docker` on PATH logs every call), and warns, without naming
#      one cause, when an exome reads under 10x over its capture regions;
#   3. main.nf runs the check on the BED text it read, so a BED in object
#      storage is checked too (the stub runs are in
#      tests/e2e/nf-exome-1-stub.sh).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
CHECK="${REPO}/scripts/lib/capture-bed-check.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# GRCh38 lengths of three contigs (the analysis set's .fai)
FAI="${WORK}/ref.fasta.fai"
printf 'chr1\t248956422\t112\t70\t71\nchr21\t46709983\t0\t70\t71\nchr22\t50818468\t0\t70\t71\n' > "$FAI"

# The same two targets in both builds: an exon near the start of chr1 and one
# of COL6A1 near the end of chr21, which GRCh38 moved and shortened.
HG38="${WORK}/kit_hg38.bed"
printf 'chr1\t65564\t65573\tT1\nchr21\t45989600\t45989800\tCOL6A1\n' > "$HG38"
HG19="${WORK}/kit_hg19.bed"
printf 'chr1\t65564\t65573\tT1\nchr21\t47401600\t47401800\tCOL6A1\n' > "$HG19"
gzip -c "$HG19" > "${HG19}.gz"
# A small panel far from the contig ends, tagged as hg19 in its track line
TAGGED="${WORK}/panel_hg19.bed"
printf 'track name=panel description="kit targets" db=hg19\nchr1\t65564\t65573\tT1\n' > "$TAGGED"
# A GRCh38 BED whose header also mentions hg19
LIFTED="${WORK}/panel_lifted.bed"
printf '# lifted from hg19 to hg38\nchr1\t65564\t65573\tT1\n' > "$LIFTED"
# A track line that declares hg19, with hg38 named only in its description
DECLARED="${WORK}/panel_db_hg19.bed"
printf 'track name=panel db=hg19 description="convert to hg38"\nchr1\t65564\t65573\tT1\n' > "$DECLARED"
# A track line that declares hg38, with hg19 named in its description
DECLARED38="${WORK}/panel_db_hg38.bed"
printf 'track name=panel db=hg38 description="lifted from hg19"\nchr1\t65564\t65573\tT1\n' > "$DECLARED38"
# An alt contig the reference does not have is not checked
ALT="${WORK}/kit_alt.bed"
printf 'chr1\t65564\t65573\tT1\nchr6_GL000250v2_alt\t1\t9999999\tALT\n' > "$ALT"

# expect_check LABEL WANT_RC BED [TEXT]: the check exits WANT_RC, and says TEXT
expect_check() {
  local label=$1 want=$2 bed=$3 text=${4:-} out rc
  set +e
  out=$(bash "$CHECK" "$bed" "$FAI" 2>&1)
  rc=$?
  set -e
  if [ "$rc" -ne "$want" ]; then
    fail "${label}: the check exited ${rc}, not ${want}: ${out}"
  elif [ -n "$text" ] && ! grep -qF -- "$text" <<<"$out"; then
    fail "${label}: the check does not say '${text}': ${out}"
  else
    pass "${label}"
  fi
}

# --- 1. the check -----------------------------------------------------------------------
if [ ! -f "$CHECK" ]; then
  fail "scripts/lib/capture-bed-check.sh is missing"
else
  expect_check "a GRCh38 BED passes" 0 "$HG38"
  expect_check "an hg19 BED with chr names stops" 1 "$HG19" \
    "chr21:47401600-47401800 (chr21 is 46709983 bp in the reference)"
  expect_check "the stop names the conversion" 1 "$HG19" "liftOver or CrossMap and the hg19ToHg38 chain"
  expect_check "a bgzipped hg19 BED stops" 1 "${HG19}.gz" "end past the end of their contig"
  expect_check "a BED whose header says db=hg19 stops" 1 "$TAGGED" "its header declares another build"
  expect_check "db=hg19 stops even when the description names hg38" 1 "$DECLARED" \
    'declares another build than the reference (GRCh38): "track name=panel db=hg19'
  expect_check "db=hg38 passes even when the description names hg19" 0 "$DECLARED38"
  expect_check "a header naming hg38 too passes" 0 "$LIFTED"
  expect_check "a contig the reference lacks is not checked" 0 "$ALT"
  # BED - reads the text on stdin (main.nf passes the text it read), and
  # NAME names it in the message.
  set +e
  out=$(bash "$CHECK" - "$FAI" s3://bucket/kit_hg19.bed < "$HG19" 2>&1)
  rc=$?
  set -e
  if [ "$rc" -eq 1 ] && grep -qF "capture BED s3://bucket/kit_hg19.bed: 1 interval(s) end past" <<<"$out"; then
    pass "a BED read on stdin is checked, under the name given"
  else
    fail "a BED read on stdin: exit ${rc}: ${out}"
  fi
  set +e
  out=$(bash "$CHECK" - "$FAI" kit_hg38.bed < "$HG38" 2>&1)
  rc=$?
  set -e
  if [ "$rc" -eq 0 ]; then pass "a GRCh38 BED read on stdin passes"; else fail "a GRCh38 BED on stdin: exit ${rc}: ${out}"; fi
fi

# --- 2. step 16b ------------------------------------------------------------------------
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
printf '%s\n' "$*" >> "$FAKE_DOCKER_LOG"
# mosdepth's depth pass writes its summary: FAKE_MEAN over the whole genome
# and over the regions (the capture, or 500 bp windows)
case "$*" in
  *--fast-mode*)
    mkdir -p "${GENOME_DIR}/S1/mosdepth"
    printf 'chrom\tlength\tbases\tmean\tmin\tmax\ntotal\t3000000000\t1\t%s\t0\t9\ntotal_region\t60000000\t1\t%s\t0\t9\n' \
      "$FAKE_MEAN" "$FAKE_MEAN" > "${GENOME_DIR}/S1/mosdepth/S1.mosdepth.summary.txt" ;;
esac
FAKE
chmod +x "${WORK}/bin/docker"
GD="${WORK}/genome"
mkdir -p "${GD}/S1/aligned" "${GD}/reference"
: > "${GD}/S1/aligned/S1_sorted.bam"
: > "${GD}/S1/aligned/S1_sorted.bam.bai"
: > "${GD}/reference/GRCh38_no_alt_analysis_set.fasta"
cp "$FAI" "${GD}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
cp "$HG19" "$HG38" "${GD}/reference/"
LOG="${WORK}/docker.log"

# run_16b BED [MEAN]: sets OUT, RC and MOSDEPTH (the mosdepth --by call with
# the BED, or empty); mosdepth reports MEAN (default 80) as the mean depth
run_16b() {
  : > "$LOG"
  rm -rf "${GD}/S1/mosdepth"
  set +e
  OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" FAKE_DOCKER_LOG="$LOG" CAPTURE_BED="$1" FAKE_MEAN="${2:-80}" \
    bash "${REPO}/scripts/16b-mosdepth.sh" S1 2>&1)
  RC=$?
  set -e
  MOSDEPTH=$(grep -- "--by /genome/reference/$(basename "$1")" "$LOG" || true)
}

run_16b "${GD}/reference/kit_hg19.bed"
if [ "$RC" -eq 0 ]; then
  fail "16b, an hg19 BED: the step exited 0"
elif [ -n "$MOSDEPTH" ]; then
  fail "16b, an hg19 BED: mosdepth ran on it"
elif ! grep -qF 'ERROR: capture BED' <<<"$OUT"; then
  fail "16b, an hg19 BED: the step does not say why it stopped: $(tail -2 <<<"$OUT" | tr '\n' '|')"
else
  pass "16b stops on an hg19 BED before mosdepth runs"
fi

run_16b "${GD}/reference/kit_hg38.bed"
if [ -z "$MOSDEPTH" ]; then
  fail "16b, a GRCh38 BED: mosdepth was not run on it (exit ${RC}): $(tail -2 <<<"$OUT" | tr '\n' '|')"
else
  pass "16b runs mosdepth on a GRCh38 BED"
fi
THIN="the mean depth over the capture regions is"
if grep -qF "$THIN" <<<"$OUT"; then
  fail "16b, a GRCh38 BED read at 80x: the step warns of low depth"
else
  pass "16b does not warn of an exome read at 80x"
fi

# An exome of the right build read thinly: the warning names the possible
# causes, never one as the cause.
run_16b "${GD}/reference/kit_hg38.bed" 1.2
if ! grep -qF "WARNING: ${THIN} 1.2x, under 10x" <<<"$OUT"; then
  fail "16b, an exome at 1.2x: no low-depth warning: $(tail -3 <<<"$OUT" | tr '\n' '|')"
elif ! grep -qF "Low depth there has more than one cause" <<<"$OUT" || grep -qiF "most likely" <<<"$OUT"; then
  fail "16b, an exome at 1.2x: the warning names one cause: $(grep -F "$THIN" <<<"$OUT")"
else
  pass "16b warns of an exome at 1.2x and names the possible causes"
fi

# A whole genome (no CAPTURE_BED) at 9.9x is no capture problem.
run_16b "" 9.9
if grep -qF "$THIN" <<<"$OUT"; then
  fail "16b, a genome at 9.9x: the step warns of the capture regions"
else
  pass "16b does not warn of a genome at 9.9x"
fi

# --- 3. main.nf -------------------------------------------------------------------------
if grep -qF "scripts/lib/capture-bed-check.sh\", '-'," "${REPO}/main.nf" &&
  grep -qF "w -> w << bed_text" "${REPO}/main.nf"; then
  pass "main.nf runs the build check on --capture_bed"
else
  fail "main.nf does not run scripts/lib/capture-bed-check.sh on --capture_bed"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all capture-BED build checks passed"
