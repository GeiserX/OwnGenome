#!/usr/bin/env bash
# The unfiltered-input note on the Nextflow path. Stub runs of main.nf
# (profile test_all, no containers) on the stub VCF row, with VCF_PRECHECK's
# stub reporting a FILTER status (ext.stub_filter_status), all into one
# --outdir:
#   1. unfiltered (what --allow_unfiltered gives a VCF with only FILTER '.'):
#      CLINICAL_FILTER and SLIVAR_PRIORITIZE publish clinical/ and
#      slivar/<id>_unfiltered.tsv with the reason allow_unfiltered, as steps
#      23 and 31 write it, and HTML_REPORT places the note beside both
#      tables;
#      og report render on those tables puts the caveat in summary.json (what
#      Live's cards read), in the text report and in the HTML report;
#   2. array_review (an all-dot chip-to-vcf export): the same, with the
#      reason array_export;
#   3. pass: both notes now read none, so the earlier runs' caveat is gone
#      from the published folder and from the reports.
# The stubs only touch files; nothing here needs a database or an image.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

ST="${REPO}/assets/stub"
OG_BIN="${OG:-${REPO}/bin/og}"
OUT="${CASE_TMP}/out"
ID=un1
# stub_run NAME STATUS: one stub run in its own launch directory, VCF_PRECHECK
# reporting STATUS; sets RC, LOG and DIR
stub_run() {
  local name=$1 status=$2
  DIR="${CASE_TMP}/${name}"
  rm -rf "$DIR"
  mkdir -p "$DIR"
  printf 'sample,vcf,vcf_index,sex\n%s,%s,%s,female\n' "$ID" "${ST}/sample.vcf.gz" "${ST}/sample.vcf.gz.tbi" > "${DIR}/samplesheet.csv"
  printf "process { withName: 'VCF_PRECHECK' { ext.stub_filter_status = '%s' } }\n" "$status" > "${DIR}/status.config"
  # test_all turns KIR typing on, which needs hla_typing; only a params file
  # turns it off (on the command line, --kir false is a string and stays on)
  echo '{"kir": false, "hla_qc": false}' > "${DIR}/no-kir.json"
  echo "+ nextflow run main.nf -profile test_all -stub (${name}, FILTER status ${status})"
  ( cd "$DIR" && nextflow run "${REPO}/main.nf" -profile test_all -stub -ansi-log false -c "${DIR}/status.config" \
      -work-dir "${DIR}/work" --input "${DIR}/samplesheet.csv" --outdir "$OUT" \
      --tools vep,clinical_filter,slivar,html_report -params-file "${DIR}/no-kir.json" ) > "${DIR}/run.log" 2>&1
  RC=$?
  LOG=$(cat "${DIR}/run.log")
  echo "$LOG"
  cp "${DIR}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.${name}.nextflow.log" 2>/dev/null
}
# layout_dir: the sample folder HTML_REPORT's task laid out for og summary collect
layout_dir() {
  local sh
  sh=$(find "${DIR}/work" -name .command.sh -exec grep -l 'HTML_REPORT got an input it has no place for' {} + 2>/dev/null | head -n 1)
  [ -n "$sh" ] && echo "$(dirname "$sh")/layout/${ID}"
}
# render NAME: og report render (as steps 24 and generate-report.sh run it) on
# the step 23 and 31 tables and notes of HTML_REPORT's layout; sets SUMMARY,
# TEXT, HTML and HTML_FILE
render() {
  local layout sd="${CASE_TMP}/render-$1/${ID}"
  layout=$(layout_dir)
  rm -rf "$(dirname "$sd")"
  mkdir -p "${sd}/clinical" "${sd}/slivar"
  cp "${layout}/clinical/"*.tsv "${sd}/clinical/" 2>/dev/null
  cp "${layout}/slivar/"*.tsv "${sd}/slivar/" 2>/dev/null
  "$OG_BIN" report render --assets "${REPO}/assets" --sample "$ID" --sample-dir "$sd" \
    --json "${sd}/summary.json" -o "${sd}/${ID}_report.html" > "${sd}/render-html.log" 2>&1
  "$OG_BIN" report render --assets "${REPO}/assets" --sample "$ID" --sample-dir "$sd" \
    -o "${sd}/${ID}_report.txt" > "${sd}/render-text.log" 2>&1
  SUMMARY=$(cat "${sd}/summary.json" 2>/dev/null)
  TEXT=$(cat "${sd}/${ID}_report.txt" 2>/dev/null)
  HTML_FILE="${sd}/${ID}_report.html"
  HTML=$(cat "$HTML_FILE" 2>/dev/null)
}
# reason SECTION: the unfiltered reason summary.json carries for SECTION
reason() { jq -r --arg s "$1" '.sections[$s].data.unfiltered.reason // "absent"' <<< "$SUMMARY" 2>/dev/null; }
# note DIR: the note published in DIR (clinical or slivar)
note() { cat "${OUT}/${ID}/$1/${ID}_unfiltered.tsv" 2>/dev/null; }

OPTIN="ALLOW_UNFILTERED (--allow_unfiltered) was set"
CHIP="this array (chip) export has no FILTER on any record"

for leg in "unfiltered allow_unfiltered ${OPTIN}" "array_review array_export ${CHIP}"; do
  read -r status why says <<< "$leg"
  # --- 1 and 2. a working copy that read FILTER '.' as PASS ---------------------------------
  stub_run "$status" "$status"
  check_eq "${status}: the run exits 0" "$RC" 0
  for d in clinical slivar; do
    check_eq "${status}: ${d}/${ID}_unfiltered.tsv holds the reason ${why}" "$(note "$d")" "$(printf 'reason\n%s' "$why")"
  done
  L=$(layout_dir)
  check "${status}: HTML_REPORT's task ran" test -n "$L"
  for d in clinical slivar; do
    check "${status}: HTML_REPORT places ${d}/${ID}_unfiltered.tsv" test -e "${L:-/x}/${d}/${ID}_unfiltered.tsv"
  done
  render "$status"
  for sec in clinical slivar; do
    check_eq "${status}: summary.json's ${sec} section carries the reason (Live's input)" "$(reason "$sec")" "$why"
  done
  check_eq "${status}: the text report says it once per step" "$(grep -cF -- "$says" <<< "$TEXT")" 2
  check "${status}: the HTML report says it" grep -qF -- "$says" "$HTML_FILE"
done

# --- 3. a VCF with PASS records, same --outdir: the notes say none -----------------------
stub_run pass pass
check_eq "pass: the run exits 0" "$RC" 0
for d in clinical slivar; do
  check_eq "pass: ${d}/${ID}_unfiltered.tsv now says none" "$(note "$d")" "$(printf 'reason\nnone')"
done
render pass
for sec in clinical slivar; do
  check_eq "pass: summary.json's ${sec} section has no unfiltered reason" "$(reason "$sec")" absent
  check_eq "pass: the ${sec} section reads" "$(jq -r --arg s "$sec" '.sections[$s].state' <<< "$SUMMARY")" ok
done
check "pass: the text report has no unfiltered caveat" lacks 'Unfiltered input' "$TEXT"
check "pass: the HTML report has no unfiltered caveat" lacks 'Unfiltered input' "$HTML"

finish
