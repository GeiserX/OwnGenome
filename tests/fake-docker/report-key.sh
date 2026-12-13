#!/usr/bin/env bash
# generate-report.sh collects ${SAMPLE}/summary.json again on every report,
# after step 24 wrote it, so the report reads every file as it is then
# (docs/design/cache-keys.md, rollout -4b). Each case starts from the
# summary step 24 just wrote, as in a run-all.sh run:
#   1. only assets/caveats.tsv changed, its time kept: collected again;
#   2. a source summary.json lists is gone: collected again, never current;
#   3. .owngenome-secondary-findings turned from false to true: the next
#      report shows the secondary finding (a MYBPC3 hit) it held back;
#   4. a second PharmCAT report touched to be the newest: the next report
#      reads it, as a fresh step 24 would;
#   5. in a run (a run snapshot, as run-all.sh starts one), the text report
#      right after step 24 keeps step 24's HTML and summary published, and
#      one after a new hit publishes its summary and withdraws the HTML,
#      which no longer matches it.
# With the content key this replaced, 3 and 4 reused the summary: the key
# left out the setting, and the collect chooses a PharmCAT report by time.
# The report renderer (og report render) runs with the host's bin/og, on the
# host side of the call's mounts, so it is the real code. The Guard
# fake-docker job builds og into bin/.og.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
S="${GENOME_DIR}/sample1"
mkdir -p "${S}/clinvar"
REV='criteria_provided,_multiple_submitters,_no_conflicts'
HITS="${S}/clinvar/sample1_clinvar_hits.vcf"
printf '%s\n' '##fileformat=VCFv4.2' \
  "$(printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1')" \
  "$(printf 'chr1\t1000\t.\tA\tG\t.\tPASS\tCLNSIG=Pathogenic;CLNREVSTAT=%s;GENEINFO=GENEA:1\tGT\t0/1' "$REV")" \
  "$(printf 'chr2\t2000\t.\tC\tT\t.\tPASS\tCLNSIG=Likely_pathogenic;CLNREVSTAT=%s;GENEINFO=GENEB:2\tGT\t0/1' "$REV")" \
  > "$HITS"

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
    # Simulate an incomplete render that exits successfully.
    if [ -f "$CASE_WORK/drop-text" ] && [ "$2 $3" = "report render" ]; then
      "${mapped[@]}"
      for path in "${mapped[@]}"; do
        if [[ "$path" == */sample1_report.txt ]]; then rm "$path"; fi
      done
      exit 0
    fi
    exec "${mapped[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"

# assets/caveats.tsv as the checkout has it, or one made for this case (the
# caveat table lands with the caveat work); put back as it was on exit.
CAV="${REPO_ROOT}/assets/caveats.tsv"
if [ -e "$CAV" ]; then cp -p "$CAV" "${CASE_WORK}/caveats.saved"; else printf 'kind\tnote\n' > "$CAV"; fi
cp -p "$CAV" "${CASE_WORK}/caveats.case"
restore() { if [ -e "${CASE_WORK}/caveats.saved" ]; then cp -p "${CASE_WORK}/caveats.saved" "$CAV"; else rm -f "$CAV"; fi; }
trap restore EXIT

# fresh NAME: step 24 collects the summary, as run-all.sh runs it just
# before generate-report.sh; then a second passes, so any time set after it
# is newer.
fresh() {
  run_expect 0 "step24-$1" "${SCRIPTS}/24-html-report.sh" sample1
  /bin/sleep 1
}
# collected NAME: generate-report.sh collected the summary, never rendered
# from the one step 24 wrote.
collected() {
  ! grep -q '^Rendering from summary.json' "${CASE_WORK}/$1.out" &&
    grep -q '/pgp-bin/og report render --assets ' "$FAKE_DOCKER_LOG"
}
# rewrite FILE TEXT: FILE's bytes become TEXT, in place (same inode, its
# folder untouched), and its time stays what it was.
rewrite() {
  touch -r "$1" "${CASE_WORK}/time.ref"
  printf '%s' "$2" > "$1"
  touch -r "${CASE_WORK}/time.ref" "$1"
}

# 1. only assets/caveats.tsv, its time kept
fresh caveats
[ ! -e "$S/sample1_report.txt" ] || fail "fresh step 24 created an unsolicited text report"
rewrite "$CAV" "$(cat "$CAV")"$'\nfake-docker\tone more row\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 caveats "${SCRIPTS}/generate-report.sh" sample1
cp -p "${CASE_WORK}/caveats.case" "$CAV"
collected caveats || fail "generate-report.sh did not collect the summary again after assets/caveats.tsv changed"

# 2. a listed source gone
fresh gone
grep -q '"source": "clinvar/sample1_clinvar_hits.vcf"' "${S}/summary.json" \
  || fail "summary.json does not list the ClinVar hits as a source: $(grep -m3 '"source"' "${S}/summary.json")"
mv "$HITS" "${CASE_WORK}/hits.away"
: > "$FAKE_DOCKER_LOG"
run_expect 0 gone "${SCRIPTS}/generate-report.sh" sample1
mv "${CASE_WORK}/hits.away" "$HITS"
collected gone || fail "generate-report.sh did not collect the summary again, but clinvar/sample1_clinvar_hits.vcf, a source it lists, is gone"
if grep -q '"source": "clinvar/sample1_clinvar_hits.vcf"' "${S}/summary.json"; then
  fail "summary.json still lists clinvar/sample1_clinvar_hits.vcf after it was gone"
fi

# 3. secondary findings turned on: a MYBPC3 hit, held back while they were off
printf 'chr11\t47332000\t.\tG\tA\t.\tPASS\tCLNSIG=Pathogenic;CLNREVSTAT=%s;GENEINFO=MYBPC3:4607\tGT\t0/1\n' "$REV" >> "$HITS"
printf 'false\n' > "${S}/.owngenome-secondary-findings"
fresh secondary
if grep -q 'MYBPC3' "${S}/sample1_report.html"; then
  fail "step 24 showed the MYBPC3 secondary finding with secondary findings off"
fi
printf 'true\n' > "${S}/.owngenome-secondary-findings"
run_expect 0 secondary "${SCRIPTS}/generate-report.sh" sample1
grep -q 'MYBPC3' "${S}/sample1_report.txt" \
  || fail "the report after secondary findings were turned on does not show the MYBPC3 finding: $(grep -m3 -i 'pathogenic' "${S}/sample1_report.txt")"
rm -f "${S}/.owngenome-secondary-findings"

# 4. a second PharmCAT report, touched to be the newest
mkdir -p "${S}/pharmcat" "${S}/vcf"
printf '{"pharmcatVersion":"3.4.0"}\n' > "${S}/pharmcat/sample1.report.json"
printf '{"pharmcatVersion":"3.5.0"}\n' > "${S}/vcf/sample1.report.json"
touch -t 202001010000 "${S}/vcf/sample1.report.json"
fresh pharmcat
grep -q '"source": "pharmcat/sample1.report.json"' "${S}/summary.json" \
  || fail "step 24 did not read the newest PharmCAT report, pharmcat/sample1.report.json: $(grep -m5 '"source"' "${S}/summary.json")"
touch "${S}/vcf/sample1.report.json"
run_expect 0 pharmcat "${SCRIPTS}/generate-report.sh" sample1
grep -q '"source": "vcf/sample1.report.json"' "${S}/summary.json" \
  || fail "the report after vcf/sample1.report.json became the newest PharmCAT report did not read it: $(grep -m5 '"source"' "${S}/summary.json")"

# Without a snapshot the text renderer must replace any existing page.
html="$S/sample1_report.html"
remember_pair() {
  cp "$html" "$CASE_WORK/original.html"
  cp "$S/summary.json" "$CASE_WORK/original.json"
}
same_pair() {
  cmp -s "$html" "$CASE_WORK/original.html" || fail "unchanged data lost its original HTML"
  cmp -s "$S/summary.json" "$CASE_WORK/original.json" || fail "unchanged data lost its original summary"
}
fresh standalone
# A pre-upgrade text render could have replaced the summary and search
# index without changing the HTML. The next collect agrees with both files.
printf 'legacy-page\n' > "$html"
run_expect 0 standalone-same "${SCRIPTS}/generate-report.sh" sample1
grep -q 'GENEA' "$html" || fail "standalone report retained an unproven HTML page"
# Now run step 24 last. Even an agreeing summary cannot vouch for an
# old text export, and a removed result must disappear from all three.
text="$S/sample1_report.txt"
grep -q 'GENEA' "$text" || fail "missing text fixture before standalone step 24"
mv "$HITS" "$CASE_WORK/hits.step24"
: > "$FAKE_DOCKER_LOG"
run_expect 0 standalone-step24 "${SCRIPTS}/24-html-report.sh" sample1
for file in "$S/summary.json" "$html" "$text"; do
  [ -s "$file" ] || fail "step 24 did not refresh ${file##*/}"
  if grep -q 'GENEA' "$file"; then fail "standalone step 24 kept a removed hit in ${file##*/}"; fi
done
[ "$(grep -c '/pgp-bin/og report render ' "$FAKE_DOCKER_LOG")" -eq 1 ] || fail "step 24 collected twice"
printf 'legacy text\n' > "$text"
run_expect 0 standalone-repeat "${SCRIPTS}/24-html-report.sh" sample1
if grep -q 'legacy text' "$text"; then fail "step 24 trusted unproven text on repeat"; fi
mv "$CASE_WORK/hits.step24" "$HITS"
run_expect 0 standalone-restored "${SCRIPTS}/24-html-report.sh" sample1
for file in "$S/summary.json" "$html" "$text"; do
  grep -q 'GENEA' "$file" || fail "step 24 missed a restored hit in ${file##*/}"
done
# Missing requested text must fail before replacing any part of the set.
remember_pair
cp "$text" "$CASE_WORK/original.txt"
mv "$HITS" "$CASE_WORK/hits.standalone"
touch "$CASE_WORK/drop-text"
run_expect 1 standalone-incomplete "${SCRIPTS}/24-html-report.sh" sample1
rm "$CASE_WORK/drop-text"
output_has standalone-incomplete 'the renderer did not write the requested report'
same_pair
cmp -s "$text" "$CASE_WORK/original.txt" || fail "incomplete render replaced the text report"
run_expect 0 standalone-changed "${SCRIPTS}/generate-report.sh" sample1
[ -s "$html" ] || fail "standalone report did not regenerate HTML"
if grep -q 'GENEA' "$html"; then fail "standalone report kept a removed hit in HTML"; fi
[ ! -e "$S/logs/run_snapshot.json" ] || fail "standalone publication created a run"
mv "$CASE_WORK/hits.standalone" "$HITS"

# 5. the published set after step 24, then after a new hit
SNAP="${S}/logs/run_snapshot.json"
# has_html: the run snapshot publishes an HTML report.
has_html() { grep -Eq '(^|[^\\])"html": ?"' "$SNAP"; }
"${REPO_ROOT}/bin/og" report publish start "$S" fake-docker-run || fail "could not start a run snapshot"
fresh published
[ ! -e "$text" ] || fail "snapshot step 24 left the previous text report in place"
remember_pair
has_html || fail "step 24 did not publish its HTML report"
# Keep the original inode as well as the byte copy. A needless replacement
# can still be byte-identical within the same minute.
ln "$html" "$CASE_WORK/original.link"
run_expect 0 published "${SCRIPTS}/generate-report.sh" sample1
same_pair
[[ "$html" -ef "$CASE_WORK/original.link" ]] || fail "unchanged data replaced the original page"
has_html || fail "the text report right after step 24 withdrew the HTML report of the same data"
# The snapshot page follows preference changes in both directions.
for pref in false true; do
  printf '%s\n' "$pref" > "$S/.owngenome-secondary-findings"
  run_expect 0 "published-$pref" "${SCRIPTS}/generate-report.sh" sample1
  has_html && [ -s "$html" ] || fail "preference change did not refresh the snapshot page"
  for view in "$html" "$S/sample1_report.txt"; do
    [ -s "$view" ] || fail "preference change left a missing report"
    if [ "$pref" = false ]; then
      if grep -q MYBPC3 "$view"; then fail "preference change left a withheld hit visible"; fi
    else
      grep -q MYBPC3 "$view" || fail "preference change did not restore a requested hit"
    fi
  done
done
rm -f "$S/.owngenome-secondary-findings"
printf 'chr3\t3000\t.\tG\tA\t.\tPASS\tCLNSIG=Pathogenic;CLNREVSTAT=%s;GENEINFO=GENEC:3\tGT\t0/1\n' "$REV" >> "$HITS"
run_expect 0 published-new-hit "${SCRIPTS}/generate-report.sh" sample1
[ ! -e "$html" ] || fail "snapshot publication left stale HTML on disk"
if has_html; then fail "an HTML report rendered before the new hit stayed published beside the summary that has it"; fi
grep -q 'GENEC' "$SNAP" || fail "the run snapshot does not publish the summary with the new hit"

echo "generate-report.sh collects the summary again on every report: after assets/caveats.tsv changed, with a listed source gone, with secondary findings turned on, and with another PharmCAT report the newest; a run's published HTML stays only beside the summary it was rendered from."
