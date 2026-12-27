#!/usr/bin/env bash
# A step is 'ok' only when main.nf's table shows a finished task of the process
# that writes its result (assets/steps.tsv, column producers).
#   none      a pipeline that ended well and left no process_status.tsv
#   header    the same with a table that holds its header line alone
#             -> every step 'not finished', exit 1, and an error says so
#   damaged   a table with one wrong place: another header, a count that is no
#             number or too large for one, a row or a last line that was cut, a
#             process named twice
#             -> the same, also for the steps whose own row looks right
#   part      MITO_VARIANTS ended, and MITO_VARIANTS_ANNOTATE, which writes the
#             last table of step 20, did not end, got no task or has no row
#             -> step 20 'not finished', exit 1, and the other steps ok
#   recovery  the same tables after a run that left its outputs marked as
#             incomplete -> the mark stays and no report reads them; with a
#             whole table it goes, also when processes that a whole run can
#             leave idle have no task. Of the outputs of a run-all.sh that was
#             killed, a report says the same with each of these tables
#   unsaid    a task that was ignored and one that failed, with no
#             failed_tasks.tsv -> their steps 'failed', exit 1, and an error
#             names each process, also one that belongs to no step
#   prs-only  PRS ran, and PRS_SUMMARY, which publishes the tables of steps 25
#             and 26, did not              -> both 'skipped (no task ran)', and
#             og run state calls neither done
#   whole     PRS_SUMMARY ran too          -> both ok, in og run state too
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true TOOLS=prs,ancestry,mito_variants,pharmcat,multiqc,mosdepth
G=$GENOME_DIR
S="${G}/sample1"
ST="${S}/logs/run_status.tsv"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
use_output_hook
PANEL="${G}/reference/pgsc_calc/${PGSC_PANEL}.tar.zst"
mkdir -p "${G}/prs_scores" "${PANEL%/*}" "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}" "${CASE_WORK}/nfbin"
printf 'placeholder\n' | gzip -c > "${G}/prs_scores/PGS000001.txt.gz"
printf 'placeholder\n' > "$PANEL"
printf 'chr1\t1\tA\tG\n' > "${PANEL%.tar.zst}_GRCh38_sites.tsv"
: > "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}/main.nf"

cat > "${CASE_WORK}/nfbin/nextflow" <<'NF'
#!/usr/bin/env bash
if [ "${1:-}" = run ]; then
  rm -f process_status.tsv
  [ -z "${TABLE:-}" ] || printf '%s'"${TABLE_END-\n}" "$TABLE" > process_status.tsv
fi
exec "${REPO_ROOT}/scripts/ci/fake-docker/nextflow" "$@"
NF
chmod +x "${CASE_WORK}/nfbin/nextflow"
export PATH="${CASE_WORK}/nfbin:${PATH}" FAKE_NEXTFLOW_NO_TABLE=1
BROKEN='^ERROR: the pipeline ended well, but .*process_status\.tsv is missing or not whole'
HEAD=$'process\tsucceeded\tcached\tfailed\tignored\tunfinished'
result() { awk -F'\t' -v s="$1" '$1 == "step" && $2 == s { r = $3 } END { print r }' "$ST"; }
state() { "${OG:-${REPO_ROOT}/bin/og}" run state --sample sample1 --sample-dir "$S" | awk -v s="$1" '$1 == s'; }

for name in none header; do
  table=""
  [ "$name" = none ] || table=$HEAD
  TABLE=$table run_expect 1 "$name" "${SCRIPTS}/run-all.sh" sample1 male
  for s in 07 16b 20 25 26 28; do
    [ "$(result "$s")" = 'not finished' ] || fail "${name}: step ${s} is '$(result "$s")', not 'not finished'"
  done
  output_has "$name" "$BROKEN"
done

# rows PROCESS...: a whole table with one finished task of each
rows() {
  local p
  printf '%s' "$HEAD"
  for p in "$@"; do printf '\nX:%s\t1\t0\t0\t0\t0' "$p"; done
}
EVERY=(PHARMCAT MOSDEPTH MULTIQC MITO_VARIANTS PRS_PREPARE PRS_SCORE_SITES PRS PRS_SUMMARY)
WHOLE=$(rows "${EVERY[@]}" MITO_VARIANTS_ANNOTATE)
# damaged NAME TABLE [END]: no row of a table like this is believed
damaged() {
  local s
  [ "$2" != "$WHOLE" ] || [ "${3-x}" = '' ] || fail "$1: the table was not changed"
  TABLE=$2 TABLE_END=${3-\\n} run_expect 1 "$1" "${SCRIPTS}/run-all.sh" sample1 male
  for s in 07 16b 20 25 26 28; do
    [ "$(result "$s")" = 'not finished' ] || fail "$1: step ${s} is '$(result "$s")', not 'not finished'"
  done
  output_has "$1" "$BROKEN"
  if state 07 | grep -w 'done' > /dev/null; then fail "$1: og run state calls step 07 done"; fi
}
damaged other-header "${WHOLE/unfinished/running}"
damaged no-header "${WHOLE#*$'\n'}"
damaged no-number "${WHOLE/PHARMCAT$'\t1'/PHARMCAT$'\t1bad'}"
damaged too-large "${WHOLE/PHARMCAT$'\t1\t0'/PHARMCAT$'\t170141183460469231731687303715884105727\t1'}"
damaged below-zero "${WHOLE/MULTIQC$'\t1\t0'/MULTIQC$'\t1\t-1'}"
damaged empty-count "${WHOLE/MULTIQC$'\t1\t0'/MULTIQC$'\t1\t'}"
damaged row-cut "${WHOLE}"$'\nX:ROH\t1\t0'
damaged seven-columns "${WHOLE}"$'\nX:ROH\t1\t0\t0\t0\t0\t0'
damaged named-twice "${WHOLE}"$'\nX:PHARMCAT\t0\t0\t0\t0\t0'
damaged empty-line "${WHOLE}"$'\n'
damaged no-last-line-end "$WHOLE" ''

MARK="${S}/.owngenome-incomplete" RECORD="${S}/nextflow/open-run"
# reads_whole: a report would read the results of the sample
# shellcheck disable=SC2016  # the inner bash expands them
reads_whole() { bash -c '. "$1/scripts/lib/common.sh"; require_complete_pipeline_outputs "$2" sample1' _ "$REPO_ROOT" "$G" > /dev/null 2>&1; }
# mark NAME: an earlier run left the outputs of the sample marked as incomplete
mark() {
  echo "the run before $1" > "$MARK"
  if reads_whole; then fail "$1: outputs marked as incomplete can be read before the run"; fi
}
# part NAME TABLE: a part of step 20 did not finish
part() {
  local s
  TABLE=$2 run_expect 1 "$1" "${SCRIPTS}/run-all.sh" sample1 male
  [ "$(result 20)" = 'not finished' ] || fail "$1: step 20 is '$(result 20)', not 'not finished'"
  for s in 07 16b 25 26 28; do [ "$(result "$s")" = ok ] || fail "$1: step ${s} is '$(result "$s")', not ok"; done
  output_has "$1" '^ERROR: the pipeline ended well, but .*process_status\.tsv shows a part of step 20 that did not finish'
}
# recovery NAME TABLE: the same in the run after one that left the mark
recovery() {
  mark "$1"
  part "$1" "$2"
  [ "$(cat "$MARK" 2>/dev/null)" = "the run before $1" ] || fail "$1: the mark is gone though a part of step 20 did not finish"
  if reads_whole; then fail "$1: a report reads the outputs though a part of step 20 did not finish"; fi
  output_has "$1" 'shows a part of step 20 that did not finish.* Run the same command again\.$'
  output_has "$1" '^ERROR: Fresh recovery did not confirm completion of all tasks'
}
PART=$(rows "${EVERY[@]}")
OPEN=$'\nX:MITO_VARIANTS_ANNOTATE\t0\t0\t0\t0\t1' NO_TASK=$'\nX:MITO_VARIANTS_ANNOTATE\t0\t0\t0\t0\t0'
part annotate-no-row "$PART"
recovery recovery-open "${PART}${OPEN}"
recovery recovery-no-task "${PART}${NO_TASK}"
recovery recovery-no-row "$PART"
DELETIONS=$'\nX:MITO_DELETIONS\t0\t0\t0\t0\t0' IDLE=""
for p in MULTIQC_COHORT SOMALIER_RELATE_COHORT PGX_CONSENSUS BLOODTYPE_DEPTH TRAITS_PHASE ALIGNMENT_PRECHECK CRAM_TO_BAM GVCF_PRECHECK; do IDLE+=$'\n'"X:${p}"$'\t0\t0\t0\t0\t0'; done
recovery recovery-deletions "${WHOLE}${DELETIONS}"
for name in whole idle; do
  mark "recovery-${name}"
  TABLE=$WHOLE
  [ "$name" = whole ] || TABLE+=$IDLE
  TABLE=$TABLE run_expect 0 "recovery-${name}" "${SCRIPTS}/run-all.sh" sample1 male
  [ ! -e "$MARK" ] || fail "recovery-${name}: the mark is still there after a whole run"
  reads_whole || fail "recovery-${name}: no report reads the outputs of a whole run"
done
unset TABLE
# run-all.sh was killed, and its pipeline went on to an end with this table.
# shellcheck disable=SC2016
printf 'run\tr1\nhost\t%s\noutdir\t%s\nend\n' "$(bash -c '. "$1/scripts/lib/common.sh"; lock_host' _ "$REPO_ROOT")" "$G" > "${CASE_WORK}/open-run"
for case in "open|1|${PART}${OPEN}" "no-task|1|${PART}${NO_TASK}" "no-row|1|${PART}" "deletions|1|${WHOLE}${DELETIONS}" "whole|0|${WHOLE}" "idle|0|${WHOLE}${IDLE}"; do
  IFS='|' read -r -d '' name want table <<< "$case" || true
  cp "${CASE_WORK}/open-run" "$RECORD"
  printf '%s' "$table" > "${S}/nextflow/process_status.tsv"
  rc=0; reads_whole || rc=$?
  [ "$rc" -eq "$want" ] || fail "killed-${name}: a report that reads the outputs ends with ${rc}, not ${want}"
done
rm -f "$RECORD"

# Only the table shows that a task of step 07 was ignored and one of step 16 failed.
TABLE="${WHOLE/PHARMCAT$'\t1\t0\t0\t0'/PHARMCAT$'\t0\t0\t0\t1'}"$'\nX:INDEXCOV\t0\t0\t1\t0\t0\nX:OTHER\t0\t0\t0\t1\t0' \
  run_expect 1 unsaid "${SCRIPTS}/run-all.sh" sample1 male
[ ! -e "${S}/nextflow/failed_tasks.tsv" ] || fail "unsaid: failed_tasks.tsv is there"
for s in 07 16; do
  [ "$(result "$s")" = failed ] || fail "unsaid: step ${s} is '$(result "$s")', not failed"
done
for p in PHARMCAT INDEXCOV OTHER; do output_has unsaid "^ERROR: the pipeline ended well, but .*process_status\\.tsv shows a failed task of ${p}\\. "; done
[ "$(result 28)" = ok ] || fail "unsaid: step 28 is '$(result 28)', not ok"

# scores NAME WANT [ROW]: a run whose table has PRS's rows and ROW
scores() {
  local s
  # shellcheck disable=SC2086  # ROW is one word or none
  TABLE=$(rows PHARMCAT MOSDEPTH MULTIQC MITO_VARIANTS MITO_VARIANTS_ANNOTATE PRS_PREPARE PRS_SCORE_SITES PRS ${3:-}) run_expect 0 "$1" "${SCRIPTS}/run-all.sh" sample1 male
  for s in 25 26; do [ "$(result "$s")" = "$2" ] || fail "$1: step ${s} is '$(result "$s")', not '$2'"; done
}
scores prs-only 'skipped (no task ran)'
scores whole ok PRS_SUMMARY
echo "Without a task of the process that writes it, no result counts as this run's."
