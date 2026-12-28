#!/usr/bin/env bash
# run-all.sh never leaves an earlier run's OwnHealth file (facts/<sample>_genome_facts.json)
# beside a new run's results, where it could be imported by mistake:
#   - step 24 fails: the file is skipped (summary.json may be an earlier
#     run's) and the earlier file is removed;
#   - the text report fails: the file is skipped too, because that script also
#     writes summary.json;
#   - step 24 works but og facts writes nothing (the fake og here): the
#     earlier file is removed before og facts runs, so none is left;
#   - the earlier file is gone before the pipeline starts, so a run cut
#     short before og facts leaves none beside the new results.
# The last line of the run names a report only when this run wrote it.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
mkdir -p "${G}/prs_scores"

# The ExpansionHunter catalog comes out of its image; step 24's render fails while fail-24 exists.
use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
case "${*:2}" in
  "cat /usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json") echo '[{"LocusId": "HTT"}]' ;;
  "/pgp-bin/og report render"*)
    [ ! -e "${GENOME_DIR}/sample1/facts/sample1_genome_facts.json" ] || touch "${CASE_WORK}/facts-seen-at-24"
    n=$(cat "${CASE_WORK}/renders" 2> /dev/null || echo 0); echo $((n + 1)) > "${CASE_WORK}/renders"
    # fail-24: the first render of a run, step 24's. fail-text: the second one.
    if [ "$n" -eq 0 ] && [ -e "${CASE_WORK}/fail-24" ]; then touch "${CASE_WORK}/render-failed"; exit 1; fi
    if [ "$n" -eq 1 ] && [ -e "${CASE_WORK}/fail-text" ]; then exit 1; fi ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

FACTS="${G}/sample1/facts/sample1_genome_facts.json"
stale() { rm -f "${CASE_WORK}/renders"; mkdir -p "${G}/sample1/facts"; echo '{"format":"an earlier run"}' > "$FACTS"; }

stale; touch "${CASE_WORK}/fail-24"
run_expect 1 report-failed "${SCRIPTS}/run-all.sh" sample1 male
[ -e "${CASE_WORK}/render-failed" ] || fail "step 24 failed before its render, not at the planted failure"
output_has report-failed '^\[ownhealth-facts\] skipped: 24-html-report.sh failed'
[ ! -e "$FACTS" ] || fail "step 24 failed and the earlier run's OwnHealth file is still there"
[ ! -e "${CASE_WORK}/facts-seen-at-24" ] || fail "the earlier run's OwnHealth file was still there when step 24 ran"
! grep -q '/pgp-bin/og facts' "$FAKE_DOCKER_LOG" || fail "og facts ran although step 24 failed"
# The text report's script writes both reports.
BOTH="the HTML report ${G}/sample1/sample1_report.html, the text report ${G}/sample1/sample1_report.txt"
grep -qF "$BOTH" "${CASE_WORK}/report-failed.out" || fail "both reports of this run are not named: $(tail -1 "${CASE_WORK}/report-failed.out")"

stale; rm -f "${CASE_WORK}/fail-24"; touch "${CASE_WORK}/fail-text"
run_expect 1 text-failed "${SCRIPTS}/run-all.sh" sample1 male
output_has text-failed '^\[ownhealth-facts\] skipped: generate-report.sh failed'
[ ! -e "$FACTS" ] || fail "the text report failed and the earlier run's OwnHealth file is still there"
! grep -q '/pgp-bin/og facts' "$FAKE_DOCKER_LOG" || fail "og facts ran although the text report failed"
# Step 24 wrote both reports of this run.
grep -qF "$BOTH" "${CASE_WORK}/text-failed.out" || fail "both reports of this run are not named: $(tail -1 "${CASE_WORK}/text-failed.out")"

# Both fail: the reports on the disk are the earlier run's.
stale; touch "${CASE_WORK}/fail-24"
run_expect 1 both-failed "${SCRIPTS}/run-all.sh" sample1 male
[ -e "${G}/sample1/sample1_report.html" ] && [ -e "${G}/sample1/sample1_report.txt" ] || fail "the earlier run's reports are gone, so the check of the last line would prove nothing"
output_has both-failed 'Done: results in .*, the HTML report was not written, the text report was not written; the OwnHealth file was not written'
rm -f "${CASE_WORK}/fail-text"

stale; rm -f "${CASE_WORK}/fail-24"
run_expect 0 report-ok "${SCRIPTS}/run-all.sh" sample1 male
grep -q '/pgp-bin/og facts --sample sample1 ' "$FAKE_DOCKER_LOG" || fail "og facts did not run after step 24 worked"
grep -qF -- "--host-dir ${G}/sample1 " "$FAKE_DOCKER_LOG" || fail "og facts was not told where the sample folder is on the host"
[ ! -e "$FACTS" ] || fail "og facts wrote nothing and the earlier run's OwnHealth file is still there"
(cd "$CASE_WORK" && GENOME_DIR=./genome "${SCRIPTS}/ownhealth-facts.sh" sample1) > /dev/null || fail "ownhealth-facts.sh failed with a relative GENOME_DIR"
grep -qF -- "--host-dir ${CASE_WORK}/./genome/sample1 " "$FAKE_DOCKER_LOG" || fail "a relative GENOME_DIR did not become an absolute --host-dir"
output_has report-ok 'the OwnHealth file [^ ]*/sample1/facts/sample1_genome_facts\.json'
echo "run-all.sh removes an earlier run's OwnHealth file before the pipeline starts, and writes none when a report fails; its last line names only reports of this run."
