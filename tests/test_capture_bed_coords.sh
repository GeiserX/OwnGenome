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
#      (a fake `docker` on PATH logs every call);
#   3. main.nf runs the check (the stub run is in tests/e2e/nf-exome-1-stub.sh).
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
  expect_check "a BED whose header says db=hg19 stops" 1 "$TAGGED" "its header names another build"
  expect_check "a header naming hg38 too passes" 0 "$LIFTED"
  expect_check "a contig the reference lacks is not checked" 0 "$ALT"
fi

# --- 2. step 16b ------------------------------------------------------------------------
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
printf '%s\n' "$*" >> "$FAKE_DOCKER_LOG"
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

# run_16b BED: sets OUT, RC and MOSDEPTH (the mosdepth --by call with the BED, or empty)
run_16b() {
  : > "$LOG"
  rm -rf "${GD}/S1/mosdepth"
  set +e
  OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" FAKE_DOCKER_LOG="$LOG" CAPTURE_BED="$1" \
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

# --- 3. main.nf -------------------------------------------------------------------------
if grep -qF 'scripts/lib/capture-bed-check.sh", capture.toString(), ref_fai.toString()' "${REPO}/main.nf"; then
  pass "main.nf runs the build check on --capture_bed"
else
  fail "main.nf does not run scripts/lib/capture-bed-check.sh on --capture_bed"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all capture-BED build checks passed"
