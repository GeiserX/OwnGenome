#!/usr/bin/env bash
# A capture BED's contig names do not tell its build: UCSC's hg19 and hg38
# both name the chromosomes chr1..chrX. A kit's hg19 BED on the GRCh38
# reference would have DeepVariant call, and mosdepth measure, regions that
# are not the kit's targets, and the run would finish with no warning.
# scripts/lib/capture-bed-check.sh stops such a BED: an interval past the end
# of its contig in the reference, or a header that names an older build.
# main.nf (--capture_bed) and steps 03 and 16b (CAPTURE_BED) all run it. An
# hg19 BED whose intervals fit GRCh38's contigs, under a header that names no
# build, passes it; scripts/lib/capture-bed-exons.sh then warns when fewer than
# a quarter of the BED's bases lie on GENCODE's exons (CAPTURE_BED_PANEL=1
# skips it for a non-coding panel).
#   1. the check itself, on synthetic BEDs and a GRCh38 .fai, and the share
#      of a BED on exons;
#   2. step 16b stops before mosdepth on an hg19 BED and runs on a GRCh38 one
#      (a fake `docker` on PATH logs every call), and warns, without naming
#      one cause, when an exome reads under 10x over its capture regions;
#      with GENCODE's exons installed it warns of an hg19 BED that fits
#      GRCh38's contigs even at 80x, and not of a GRCh38 BED or a panel;
#   3. main.nf runs both checks on the BED text it read, so a BED in object
#      storage is checked too, and logs the thin-exome warning for MOSDEPTH
#      (the stub runs are in tests/e2e/nf-exome-1-stub.sh).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
CHECK="${REPO}/scripts/lib/capture-bed-check.sh"
EXONS_CHECK="${REPO}/scripts/lib/capture-bed-exons.sh"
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
# A db= inside a quoted description is text: the track line's own db= decides,
# in either order, for either build (UCSC custom-track attributes)
QUOTED19="${WORK}/panel_quoted_hg19.bed"
printf 'track name=panel description="previous source db=hg38" db=hg19\nchr1\t65564\t65573\tT1\n' > "$QUOTED19"
QUOTED19B="${WORK}/panel_quoted_hg19_first.bed"
printf "track name=panel db=hg19 description='previous source db=hg38'\nchr1\t65564\t65573\tT1\n" > "$QUOTED19B"
QUOTED38="${WORK}/panel_quoted_hg38.bed"
printf 'track name=panel description="previous source db=hg19" db=hg38\nchr1\t65564\t65573\tT1\n' > "$QUOTED38"
QUOTED38B="${WORK}/panel_quoted_hg38_first.bed"
printf "track name=panel db=hg38 description='previous source db=hg19'\nchr1\t65564\t65573\tT1\n" > "$QUOTED38B"
# A BED declared GRCh38 with an interval past chr21's end: it still stops,
# and the message does not call it hg19
PAST38="${WORK}/kit_db_hg38_past.bed"
printf 'track name=kit db=hg38\nchr1\t65564\t65573\tT1\nchr21\t47401600\t47401800\tCOL6A1\n' > "$PAST38"
# An alt contig the reference does not have is not checked
ALT="${WORK}/kit_alt.bed"
printf 'chr1\t65564\t65573\tT1\nchr6_GL000250v2_alt\t1\t9999999\tALT\n' > "$ALT"
# GENCODE-like GRCh38 exons around the two kit targets, two transcripts
# overlapping on chr21 (each base counts once)
EXONS="${WORK}/exons.bed"
printf 'chr1\t65520\t65573\nchr21\t45989500\t45989900\nchr21\t45989700\t45990000\n' > "$EXONS"
# An hg19 BED that the build check passes: no header, every interval inside
# GRCh38's contigs. Only the chr1 target sits where GRCh38 has an exon (the
# start of chr1 did not move); the others land off the exons.
SHIFTED="${WORK}/kit_hg19_fits.bed"
printf 'chr1\t65564\t65573\tT1\nchr1\t1000000\t1000200\tT2\nchr21\t30000000\t30000200\tT3\n' > "$SHIFTED"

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
  expect_check "db=hg19 stops though a quoted description before it says db=hg38" 1 "$QUOTED19" \
    "its header declares another build"
  expect_check "db=hg19 stops though a quoted description after it says db=hg38" 1 "$QUOTED19B" \
    "its header declares another build"
  expect_check "db=hg38 passes though a quoted description before it says db=hg19" 0 "$QUOTED38"
  expect_check "db=hg38 passes though a quoted description after it says db=hg19" 0 "$QUOTED38B"
  expect_check "a BED declared GRCh38 past its contig's end stops" 1 "$PAST38" \
    "Such an interval does not fit the reference (GRCh38). The BED may be from another build, such as GRCh37/hg19"
  expect_check "the stop names a wrong interval as a cause too" 1 "$PAST38" "or the interval may be wrong"
  expect_check "the stop asks for the build before any change" 1 "$PAST38" "Check the build of the BED first."
  set +e
  out=$(bash "$CHECK" "$PAST38" "$FAI" 2>&1)
  set -e
  if grep -qiF "most likely" <<<"$out"; then
    fail "a BED declared GRCh38 past its contig's end is called most likely hg19: ${out}"
  else
    pass "a BED past its contig's end is not called most likely hg19"
  fi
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

# The share of a BED's bases on GENCODE's exons: a GRCh38 kit BED has most of
# its bases there, the hg19 one above 9 of 409.
if [ ! -f "$EXONS_CHECK" ]; then
  fail "scripts/lib/capture-bed-exons.sh is missing"
else
  set +e
  out=$(bash "$EXONS_CHECK" "$SHIFTED" "$EXONS" 2>&1); rc=$?
  set -e
  if [ "$rc" -eq 0 ] && grep -qF "capture BED ${SHIFTED}: only 2.2% of its bases (9 of 409 bp" <<<"$out"; then
    pass "an hg19 BED that fits GRCh38's contigs gets the warning on its share of exons"
  else
    fail "an hg19 BED that fits GRCh38's contigs: exit ${rc}: ${out}"
  fi
  if grep -qF "CAPTURE_BED_PANEL=1 (Nextflow: --capture_bed_panel)" <<<"$out"; then
    pass "the warning names the panel override"
  else
    fail "the warning does not name the panel override: ${out}"
  fi
  set +e
  out=$(bash "$EXONS_CHECK" "$HG38" "$EXONS" 2>&1); rc=$?
  set -e
  if [ "$rc" -eq 0 ] && [ -z "$out" ]; then pass "a GRCh38 BED on the exons gets no warning"; else fail "a GRCh38 BED: exit ${rc}: ${out}"; fi
  set +e
  out=$(bash "$EXONS_CHECK" - "$EXONS" s3://bucket/kit.bed < "$SHIFTED" 2>&1); rc=$?
  set -e
  if [ "$rc" -eq 0 ] && grep -qF "capture BED s3://bucket/kit.bed: only 2.2%" <<<"$out"; then
    pass "a BED read on stdin gets the share check, under the name given"
  else
    fail "a BED on stdin, share of exons: exit ${rc}: ${out}"
  fi
  set +e
  out=$(bash "$EXONS_CHECK" "$SHIFTED" "${WORK}/no-exons.bed" 2>&1); rc=$?
  set -e
  if [ "$rc" -eq 2 ]; then pass "a missing exon BED exits 2"; else fail "a missing exon BED: exit ${rc}: ${out}"; fi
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
# the BED, or empty); mosdepth reports MEAN (default 80) as the mean depth.
# PANEL is passed as CAPTURE_BED_PANEL.
run_16b() {
  : > "$LOG"
  rm -rf "${GD}/S1/mosdepth"
  set +e
  OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" FAKE_DOCKER_LOG="$LOG" CAPTURE_BED="$1" FAKE_MEAN="${2:-80}" \
    CAPTURE_BED_PANEL="${PANEL:-}" bash "${REPO}/scripts/16b-mosdepth.sh" S1 2>&1)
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

# GENCODE's exons not installed: the step says the share is not checked.
if grep -qF "NOTE: GENCODE's exons" <<<"$OUT" || { run_16b "${GD}/reference/kit_hg38.bed"; grep -qF "NOTE: GENCODE's exons" <<<"$OUT"; }; then
  pass "16b says the share of exons is not checked without GENCODE's exons"
else
  fail "16b without GENCODE's exons: no note: $(tail -3 <<<"$OUT" | tr '\n' '|')"
fi

# With GENCODE's exons installed (setup.sh's data file gencode_exons), an hg19
# BED that fits GRCh38's contigs is warned of even when the exome reads 80x,
# where the thin-exome warning stays quiet; mosdepth still runs.
GENCODE_RELEASE=$(sed -n 's/^GENCODE_RELEASE=//p' "${REPO}/versions.env" | tr -d '"')
cp "$EXONS" "${GD}/reference/gencode.v${GENCODE_RELEASE}.basic.exons.bed"
cp "$SHIFTED" "${GD}/reference/"
SHARE="lie on GENCODE's GRCh38 exons"
run_16b "${GD}/reference/kit_hg19_fits.bed"
if [ "$RC" -ne 0 ] || [ -z "$MOSDEPTH" ]; then
  fail "16b, an hg19 BED that fits GRCh38: the step stopped (exit ${RC}): $(tail -2 <<<"$OUT" | tr '\n' '|')"
elif ! grep -qF "WARNING: capture BED ${GD}/reference/kit_hg19_fits.bed: only 2.2% of its bases" <<<"$OUT"; then
  fail "16b, an hg19 BED that fits GRCh38 read at 80x: no warning on its share of exons: $(tail -3 <<<"$OUT" | tr '\n' '|')"
elif grep -qF "$THIN" <<<"$OUT"; then
  fail "16b, an hg19 BED that fits GRCh38 read at 80x: the thin-exome warning fired"
else
  pass "16b warns of an hg19 BED that fits GRCh38's contigs at 80x, and runs mosdepth"
fi
# The warning goes beside mosdepth's summary, where og summary collect reads
# it into the coverage section: the depth over the BED looked normal (80x).
NOTE_FILE="${GD}/S1/mosdepth/S1_capture_bed_exons.txt"
if [ -s "$NOTE_FILE" ] && grep -qF "capture BED ${GD}/reference/kit_hg19_fits.bed: only 2.2% of its bases" "$NOTE_FILE"; then
  pass "16b writes the share-of-exons warning beside its summary, at 80x"
else
  fail "16b, an hg19 BED that fits GRCh38 at 80x: no ${NOTE_FILE##*/}: $(cat "$NOTE_FILE" 2>&1)"
fi
PANEL=1 run_16b "${GD}/reference/kit_hg19_fits.bed"
if [ -e "$NOTE_FILE" ]; then
  fail "16b, CAPTURE_BED_PANEL=1: a warning file was written: $(cat "$NOTE_FILE")"
else
  pass "16b writes no warning file for a panel (CAPTURE_BED_PANEL=1)"
fi
if grep -qF "$SHARE" <<<"$OUT" || [ -z "$MOSDEPTH" ]; then
  fail "16b, CAPTURE_BED_PANEL=1: $(tail -2 <<<"$OUT" | tr '\n' '|')"
else
  pass "16b skips the share of exons for a panel (CAPTURE_BED_PANEL=1)"
fi
run_16b "${GD}/reference/kit_hg38.bed"
if [ -e "$NOTE_FILE" ]; then
  fail "16b, a GRCh38 BED on the exons: a warning file was written: $(cat "$NOTE_FILE")"
fi
if grep -qF "$SHARE" <<<"$OUT" || grep -qF "NOTE: GENCODE's exons" <<<"$OUT"; then
  fail "16b, a GRCh38 BED with GENCODE's exons installed: $(tail -2 <<<"$OUT" | tr '\n' '|')"
else
  pass "16b does not warn of a GRCh38 BED on the exons"
fi
PANEL=1 run_16b "${GD}/reference/kit_hg19.bed"
if [ "$RC" -eq 0 ] || [ -n "$MOSDEPTH" ]; then
  fail "16b, CAPTURE_BED_PANEL=1 with an hg19 BED past chr21's end: the step went on"
else
  pass "16b still stops a BED past its contig's end with CAPTURE_BED_PANEL=1"
fi

# Step 16b reads the track line's own db= too: a quoted description naming the
# other build changes nothing, in either order.
cp "$QUOTED19" "$QUOTED19B" "$QUOTED38" "$QUOTED38B" "${GD}/reference/"
for bed in panel_quoted_hg19.bed panel_quoted_hg19_first.bed; do
  run_16b "${GD}/reference/${bed}"
  if [ "$RC" -ne 0 ] && [ -z "$MOSDEPTH" ] && grep -qF "its header declares another build" <<<"$OUT"; then
    pass "16b stops ${bed} (db=hg19, db=hg38 only in its description)"
  else
    fail "16b, ${bed}: exit ${RC}: $(tail -2 <<<"$OUT" | tr '\n' '|')"
  fi
done
for bed in panel_quoted_hg38.bed panel_quoted_hg38_first.bed; do
  run_16b "${GD}/reference/${bed}"
  if [ "$RC" -eq 0 ] && [ -n "$MOSDEPTH" ]; then
    pass "16b runs ${bed} (db=hg38, db=hg19 only in its description)"
  else
    fail "16b, ${bed}: exit ${RC}: $(tail -2 <<<"$OUT" | tr '\n' '|')"
  fi
done

# --- 3. main.nf -------------------------------------------------------------------------
# A BED none of whose contigs is in the reference: the error asks for the
# assembly to be checked before any renaming, since names do not tell it.
contig_err=$(awk '/none of its contigs/,/chrMT is chrM/' "${REPO}/main.nf")
if grep -qF "Check the BED's assembly first" <<<"$contig_err" &&
  grep -qF "only a BED you have confirmed is GRCh38 may get chr" <<<"$contig_err" &&
  ! grep -qF "or add chr to a BED named like" <<<"$contig_err"; then
  pass "main.nf's contig error asks for the assembly before a rename"
else
  fail "main.nf's contig error suggests a rename before the assembly is checked: ${contig_err}"
fi
# shellcheck disable=SC2016  # the patterns are Groovy text, never expanded here
if grep -qF 'Channel.value(capture_bed_exons_note())' "${REPO}/workflows/bam_analysis.nf" &&
  grep -qF 'emit: capture_note, optional: true' "${REPO}/modules/local/mosdepth/main.nf" &&
  grep -qF '${id}_capture_bed_exons.txt) place coverage' "${REPO}/modules/local/html_report/main.nf"; then
  pass "MOSDEPTH publishes the share-of-exons warning and the report places it in coverage/"
else
  fail "the Nextflow run does not carry the share-of-exons warning to the report"
fi
if grep -qF "scripts/lib/capture-bed-check.sh\", '-'," "${REPO}/main.nf" &&
  grep -qF "w -> w << bed_text" "${REPO}/main.nf"; then
  pass "main.nf runs the build check on --capture_bed"
else
  fail "main.nf does not run scripts/lib/capture-bed-check.sh on --capture_bed"
fi
if grep -qF "scripts/lib/capture-bed-exons.sh\", '-'," "${REPO}/modules/local/mosdepth/main.nf" &&
  grep -qF "capture_bed_exons_check(bed_text," "${REPO}/main.nf" &&
  grep -qF "params.capture_bed_panel" "${REPO}/main.nf"; then
  pass "main.nf runs the share of exons on --capture_bed, unless --capture_bed_panel"
else
  fail "main.nf does not run scripts/lib/capture-bed-exons.sh on --capture_bed"
fi
# The text of the thin-exome warning is bin/thin-exome-warning's for both
# runners: step 16b prints it and the workflow logs it for MOSDEPTH.
out=$(printf 'chrom\tlength\tbases\tmean\tmin\tmax\ntotal_region\t6\t0\t1.2\t0\t0\n' | bash "${REPO}/bin/thin-exome-warning" - 2>&1 || true)
if grep -qF "${THIN} 1.2x, under 10x" <<<"$out" &&
  grep -qF "thin_exome_warning(summary)" "${REPO}/workflows/bam_analysis.nf" &&
  grep -qF "bin/thin-exome-warning" "${REPO}/scripts/16b-mosdepth.sh"; then
  pass "both runners take the thin-exome warning from bin/thin-exome-warning"
else
  fail "the thin-exome warning is not bin/thin-exome-warning's in both runners: ${out}"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all capture-BED build checks passed"
