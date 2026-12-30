#!/usr/bin/env bash
# Step 24 and generate-report.sh leave a summary, an HTML report and a text
# report that belong together (write_reports in scripts/lib/common.sh). With
# one ClinVar hit replaced by another, GENEA by GENEB, each file shows which
# results it was made from.
#   1. generate-report.sh reads a changed file also when the file kept its old
#      time, and takes the newest PharmCAT report when the other one got older;
#   2. generate-report.sh writes an HTML report that is there again;
#   3. step 24 writes a text report that is there again;
#   4. a publication that cannot write a file stops the step, and no old
#      report stands beside a new summary; the next step writes both reports
#      again, whichever it is;
#   5. a render that fails leaves every file as it was;
#   6. a run that starts while a report is made keeps its folder as it is, and
#      the step says so and fails;
#   7. a family check (step 38) that refuses while a report is made: the report
#      is saved without the couple screen, and when that report cannot be made
#      nothing is saved and the step fails. A results folder that is not there
#      stops the publisher;
#   8. the end of a pipeline run, for two samples, with the host's og and with
#      the container's: each one's snapshot has the time.
# 1 to 5 run without and with a run's snapshot (logs/run_snapshot.json).
# The hook runs og report render with the host's bin/og, so the reports are
# the real ones (the Guard fake-docker job builds it into bin/.og).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"

export GENOME_DIR="${CASE_WORK}/genome"
use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${*:2}" in
  "/pgp-bin/og "*)
    # The real tool, on the host paths of every /... argument.
    shift
    mapped=()
    for a in "$@"; do
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("$h"); else mapped+=("$a"); fi
    done
    if [ "$2 $3" = 'report render' ]; then
      [ ! -e "${CASE_WORK}/fail-render" ] || exit 1
      if [ -e "${CASE_WORK}/start-run" ]; then "${REPO_ROOT}/bin/og" report publish start "${GENOME_DIR}/sample1" later-run; fi
      if [ -e "${CASE_WORK}/refuse-now" ]; then cp "${CASE_WORK}/refuse-now" "${GENOME_DIR}/fam/relationships.tsv"; fi
    fi
    exec "${mapped[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

S="${GENOME_DIR}/sample1"
HITS="${S}/clinvar/sample1_clinvar_hits.vcf"
HTML="${S}/sample1_report.html" TXT="${S}/sample1_report.txt" SUM="${S}/summary.json" INDEX="${S}/sample1_search_index.json"
PC1="${S}/pharmcat/sample1.report.json" PC2="${S}/vcf/sample1.report.json"
MISSES=0
miss() { echo "ASSERT FAIL: ${mode}: $*" >&2; MISSES=$((MISSES + 1)); }
hit() { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchr1\t1000\t.\tA\tG\t.\tPASS\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;GENEINFO=%s:1\tGT\t0/1\n' "$1" > "$HITS"; }
# replace: GENEB for GENEA, with the time of the file kept.
replace() { touch -r "$HITS" "${CASE_WORK}/time"; hit GENEB; touch -r "${CASE_WORK}/time" "$HITS"; }
html() { bash "${SCRIPTS}/24-html-report.sh" sample1 > "${CASE_WORK}/step.out" 2>&1; }
text() { bash "${SCRIPTS}/generate-report.sh" sample1 > "${CASE_WORK}/step.out" 2>&1; }
# start_with STEP...: a new sample with GENEA, and the reports of these steps.
# The steps run once for each mode; after that the sample is copied back.
start_with() {
  local step saved="${CASE_WORK}/saved.${mode}.$*"
  rm -rf "$GENOME_DIR"
  if [ -d "$saved" ]; then mkdir "$GENOME_DIR"; seed_reference "$GENOME_DIR"; cp -a "$saved" "$S"; return 0; fi
  seed_reference "$GENOME_DIR"; seed_sample "$GENOME_DIR" sample1
  mkdir -p "${S}/clinvar" "${S}/pharmcat"
  hit GENEA
  printf '{"pharmcatVersion":"3.4.0"}\n' > "$PC1"
  printf '{"pharmcatVersion":"3.5.0"}\n' > "$PC2"
  touch -t 202001010000 "$PC2"
  [ "$mode" = standalone ] || "${REPO_ROOT}/bin/og" report publish start "$S" this-run
  for step in "$@"; do "$step" || fail "${mode}: the first ${step} report failed: $(tail -5 "${CASE_WORK}/step.out")"; done
  cp -a "$S" "$saved"
}
# shows WHAT GENE FILE...: each file has this gene and not the other one.
shows() {
  local what=$1 gene=$2 other=GENEA f; shift 2
  [ "$gene" = GENEB ] || other=GENEB
  for f in "$@"; do
    [ -f "$f" ] || { miss "${what}: ${f##*/} is missing"; continue; }
    grep -q "$gene" "$f" || miss "${what}: ${f##*/} does not show ${gene}"
    ! grep -q "$other" "$f" || miss "${what}: ${f##*/} shows ${other}"
  done
}
files() { (cd "$S" && find . -type f ! -path './logs/*' -exec cksum {} + | LC_ALL=C sort -k 3); }

for mode in standalone snapshot; do
  # --- 1. every source is read again ---
  start_with html
  replace
  text || miss "1: the text report failed"
  shows "1: a file with its old time" GENEB "$SUM" "$TXT"
  start_with html
  grep -q '"source": "pharmcat/sample1.report.json"' "$SUM" || fail "step 24 did not read the newest PharmCAT report"
  touch -t 201901010000 "$PC1"
  text || miss "1: the text report failed"
  grep -q '"source": "vcf/sample1.report.json"' "$SUM" || miss "1: the PharmCAT report that is now the newest was not read"

  # --- 2 and 3. the other report ---
  start_with html text
  shows "control" GENEA "$SUM" "$HTML" "$TXT"
  replace; touch "$HITS"
  text || miss "2: the text report failed"
  shows "2: after the text report" GENEB "$SUM" "$HTML" "$TXT"
  start_with html text
  replace
  html || miss "3: step 24 failed"
  shows "3: after step 24" GENEB "$SUM" "$HTML" "$TXT"

  # --- 4. a publication that stops ---
  for step in html text; do
    # A folder in the place of the search index: nothing is replaced yet.
    start_with html text
    replace; touch "$HITS"
    rm "$INDEX"; mkdir "$INDEX"
    ! "$step" || miss "4: the search index could not be written, but the ${step} step ended well"
    shows "4: after the ${step} step failed on the search index" GENEA "$SUM" "$HTML" "$TXT"
    # A folder in the place of the summary: the old reports are gone already.
    start_with html text
    replace; touch "$HITS"
    rm "$SUM"; mkdir "$SUM"
    ! "$step" || miss "4: the summary could not be written, but the ${step} step ended well"
    for f in "$HTML" "$TXT"; do [ ! -e "$f" ] || miss "4: ${f##*/} of the results before is still there after the ${step} step stopped half way"; done
    for next in html text; do
      rm -rf "$SUM"
      "$next" || miss "4: the ${next} step after a publication that stopped failed: $(tail -3 "${CASE_WORK}/step.out")"
      shows "4: the ${next} step after a publication that stopped" GENEB "$SUM" "$HTML" "$TXT"
      rm -f "$HTML" "$TXT"; mkdir -p "${S}/logs"; : > "${S}/logs/.report-unfinished"
    done
  done

  # --- 5. a render that fails ---
  for step in html text; do
    start_with html text
    replace; touch "$HITS"
    before=$(files)
    touch "${CASE_WORK}/fail-render"
    ! "$step" || miss "5: the ${step} step ended well without its render"
    rm "${CASE_WORK}/fail-render"
    [ "$(files)" = "$before" ] || miss "5: the ${step} step changed files although its render failed: $(diff <(echo "$before") <(files) | tr '\n' ' ')"
  done
done

# --- 6. a run starts meanwhile, for a sample without a run and with an earlier one ---
for mode in standalone snapshot; do
  for step in html text; do
    start_with html text
    replace; touch "$HITS"
    before=$(files)
    touch "${CASE_WORK}/start-run"
    ! "$step" || miss "6: a run started while the ${step} step made its report, and the step ended well"
    rm "${CASE_WORK}/start-run"
    grep -q 'a run of this sample started while the reports were made' "${CASE_WORK}/step.out" || miss "6: the ${step} step does not say that a run started"
    [ "$(files)" = "$before" ] || miss "6: the ${step} step wrote into the folder of the run that started: $(diff <(echo "$before") <(files) | tr '\n' ' ')"
    [ "$("${REPO_ROOT}/bin/og" report publish id "$S")" = later-run ] || miss "6: the run that started is no longer the sample's run"
    ! grep -q '"summary"' "${S}/logs/run_snapshot.json" || miss "6: the snapshot of the run that started holds a report"
    [ -z "$(find "${S}/logs" -name '.report*')" ] || miss "6: the ${step} step left its private folder"
  done
done

# --- 7. the family check refuses meanwhile ---
# with_family: the couple screen of sample1 and sample2, and their family with a check that passed.
# A table of the same check with a refusal is left in ${CASE_WORK}/refused.
with_family() {
  local f="${GENOME_DIR}/fam" mark
  mkdir -p "$f" "${S}/couple"
  printf 'gene\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\nGENECPL\tCondition\tshared\t1 in 4\tsample1\tc.1A>G\tsample2\tc.2A>G\twhy\n' > "${S}/couple/sample1_couple_carrier.tsv"
  printf 'sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\nsample1\tfemale\t\t\tsample2\tyes\tyes\tr1\nsample2\tmale\t\t\tsample1\tyes\tyes\tr1\n' > "${f}/members.tsv"
  mark=$(python3 -c 'import hashlib, sys; print(hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest())' "${f}/members.tsv")
  printf 'sample\tverdict\treason\trun\nsample1\tok\tr\t%s\nsample2\tok\tr\t%s\n' "$mark" "$mark" > "${f}/sex_check.tsv"
  printf 'sample_a\tsample_b\tverdict\treason\trun\nsample1\tsample2\tok\tr\t%s\n' "$mark" > "${f}/relationships.tsv"
  sed 's/\tok\t/\tmismatch\t/' "${f}/relationships.tsv" > "${CASE_WORK}/refused"
  grep -q mismatch "${CASE_WORK}/refused" || fail "7: this case has no refusal to give"
}
for mode in standalone snapshot; do
  for step in html text; do
    if [ "$step" = html ]; then made=$HTML; else made=$TXT; fi
    start_with html text
    with_family
    "$step" || miss "7: the ${step} step failed on a family that passed: $(tail -3 "${CASE_WORK}/step.out")"
    grep -q GENECPL "$made" || miss "7: control: the ${step} report does not show the couple screen"
    cp "${CASE_WORK}/refused" "${CASE_WORK}/refuse-now"
    replace; touch "$HITS"
    "$step" || miss "7: the check refused while the ${step} step made its report, and the step failed: $(tail -3 "${CASE_WORK}/step.out")"
    shows "7: the report without the couple screen" GENEB "$SUM" "$made"
    for f in "$SUM" "$made" "$INDEX"; do ! grep -q GENECPL "$f" || miss "7: ${f##*/} shows the couple screen of a refused family"; done
    ! grep -q GENECPL "${S}/logs/run_snapshot.json" 2>/dev/null || miss "7: the snapshot holds the couple screen of a refused family"
    if [ "$step" = html ]; then
      grep -q '<meta name="owngenome-family-results" content="none">' "$HTML" || miss "7: the HTML report does not say that it has no family result"
    fi
    [ -z "$(find "${S}/logs" -name '.report*')" ] || miss "7: the ${step} step left its private folder"
    rm "${CASE_WORK}/refuse-now"
  done
done
start_with html text
with_family
cp "${CASE_WORK}/refused" "${GENOME_DIR}/fam/relationships.tsv"
before=$(files)
# This summary was made for a sample that hides its secondary findings, so no report can be made from it now.
stage="${CASE_WORK}/stage"; mkdir -p "$stage"
printf '{"sample":"sample1","secondary_findings":false,"sections":{"couple":{"title":"Couple","state":"ok","data":{"partner":"sample2","shared":["GENECPL"]}}}}\n' > "${stage}/summary.json"
rc=0; bash "${SCRIPTS}/publish-run.sh" standalone "$S" "" "$stage" > "${CASE_WORK}/step.out" 2>&1 || rc=$?
[ "$rc" -eq 3 ] || miss "7: a report with a held result that cannot be made without it gave exit ${rc}, not 3"
grep -q 'sample1: no new report was saved, because it shows a result that the family check (step 38) holds back' "${CASE_WORK}/step.out" \
  || miss "7: the publisher does not say why it saved nothing: $(tail -3 "${CASE_WORK}/step.out")"
[ "$(files)" = "$before" ] || miss "7: a publisher that saved nothing changed files"
rc=0; "${REPO_ROOT}/bin/og" report publish standalone "$S" "" "$stage" --results-root "${GENOME_DIR}/none" > "${CASE_WORK}/step.out" 2>&1 || rc=$?
[ "$rc" -eq 1 ] || miss "7: a results folder that is not there gave exit ${rc}, not 1"
rc=0; "${REPO_ROOT}/bin/og" report publish standalone "$S" "" "$stage" > "${CASE_WORK}/step.out" 2>&1 || rc=$?
[ "$rc" -eq 2 ] || miss "7: a publisher that was given no results folder gave exit ${rc}, not 2"
[ "$(files)" = "$before" ] || miss "7: a publisher that refused changed files"

# --- 8. the end of a run ---
# A tree whose og does not start on the host, so publish-run.sh takes the container.
root="${CASE_WORK}/no-host-og"
mkdir -p "${root}/bin"
for d in scripts assets versions.env; do ln -s "${REPO_ROOT}/${d}" "${root}/${d}"; done
cat > "${root}/bin/og" << EOF
#!/bin/sh
[ "\$1" != --version ] || exit 1
exec "${REPO_ROOT}/bin/og" "\$@"
EOF
chmod +x "${root}/bin/og"
seed_sample "$GENOME_DIR" sample2
for mode in host container; do
  publisher="${SCRIPTS}/publish-run.sh"
  [ "$mode" = host ] || publisher="${root}/scripts/publish-run.sh"
  : > "$FAKE_DOCKER_LOG"
  for s in sample1 sample2; do
    bash "$publisher" start "${GENOME_DIR}/${s}" "run-${mode}" || miss "8: ${s}: the start failed"
  done
  for s in sample1 sample2; do
    stamp="2026-01-0${s#sample}T00:00:00Z"
    bash "$publisher" finish "${GENOME_DIR}/${s}" "run-${mode}" "$stamp" || miss "8: ${s}: the end failed"
    grep -qF "finished_utc\\t${stamp}\\n" "${GENOME_DIR}/${s}/logs/run_snapshot.json" || miss "8: ${s}: the snapshot has no time of the end"
  done
  if grep -q '^run ' "$FAKE_DOCKER_LOG"; then ran=container; else ran=host; fi
  [ "$ran" = "$mode" ] || miss "8: the publisher ran with the ${ran}'s og"
  # --wait is for a report alone.
  rc=0; bash "$publisher" finish "${GENOME_DIR}/sample1" "run-${mode}" "$stamp" --wait 60 > /dev/null 2>&1 || rc=$?
  [ "$rc" -eq 2 ] || miss "8: an end with an option of a report gave exit ${rc}, not 2"
done

[ "$MISSES" -eq 0 ] || fail "${MISSES} checks failed, see above"
echo "PASS: the summary, the HTML report and the text report of a sample belong together, also after a step that failed or was cut short."
