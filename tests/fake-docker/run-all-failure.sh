#!/usr/bin/env bash
# run-all.sh stops on a failed validation (exit 1, nextflow not started). After
# the pipeline it reads <sample>/nextflow/failed_tasks.tsv, which main.nf's
# completion handler writes when a task failed:
#   - a report-only tool that failed and was ignored (the pipeline went on and
#     exited 0): its step is 'failed' in run_status.tsv, the others 'ok', both
#     reports are written, the console names the tool and the TOOLS list
#     without it, and run-all.sh exits 1;
#   - a failed pipeline (exit 3): the exit code is passed on, the reports are
#     still written, no step is recorded ok (the fake leaves no
#     process_status.tsv; run-all-partial-failure.sh has the runs with one), the
#     failed tool's step is 'failed', and the error names the process and the
#     TOOLS entry to drop;
#   - a pipeline that failed outside every task (exit 1: Nextflow could not
#     write pipeline_info/software_versions.yml) while a report-only tool
#     failed and was skipped: the console does not offer to drop that tool,
#     the error says no step's task stopped the run and quotes the first
#     ERROR in .nextflow.log; a process the log does not show failing is not
#     named; a log with an mtime no later than the run's start is still read
#     (it is a new file); with no ERROR line in the log the error points to
#     the log; that log, left from an earlier run, is not read by the next one;
#   - a later clean run does not read the earlier run's file.
# A fake nextflow (logs its arguments) stands in; a wrapper in front of it
# writes the file the completion handler would, and .nextflow.log when given.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_clinvar "$G"
use_output_hook   # the reports at the end read the files their containers write
seed_sample "$G" sample1
calls() { grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG" || true; }
ST="${G}/sample1/logs/run_status.tsv"

# No reference: validate-setup.sh fails
run_expect 1 novalidate "${SCRIPTS}/run-all.sh" sample1 male
output_has novalidate '=== Summary ==='
output_has novalidate 'ERROR: setup validation failed'
[ "$(calls)" -eq 0 ] || fail "nextflow started after a failed validation"

# The same, with the validation skipped: nextflow starts
run_expect 0 skipvalidate env SKIP_VALIDATION=true "${SCRIPTS}/run-all.sh" sample1 male
output_lacks skipvalidate '=== Summary ==='
[ "$(calls)" -eq 1 ] || fail "nextflow calls: $(calls), expected 1"

# A nextflow that leaves FAILED_TASKS (process<TAB>status lines) where the
# completion handler writes them, in its launch directory
mkdir -p "${CASE_WORK}/nfbin"
cat > "${CASE_WORK}/nfbin/nextflow" <<'NF'
#!/usr/bin/env bash
[ -z "${FAILED_TASKS:-}" ] || printf 'process\tstatus\n%b' "$FAILED_TASKS" > failed_tasks.tsv
# Nextflow moves the last log to .nextflow.log.1 and starts a new file. NF_LOG_MTIME (touch -t) sets the new log's
# mtime, as a log written in the same clock tick as the run's start would have it.
if [ -n "${NF_LOG:-}" ]; then
  [ ! -e .nextflow.log ] || mv -f .nextflow.log .nextflow.log.1
  cp "$NF_LOG" .nextflow.log
  [ -z "${NF_LOG_MTIME:-}" ] || touch -t "$NF_LOG_MTIME" .nextflow.log
fi
exec "${REPO_ROOT}/scripts/ci/fake-docker/nextflow" "$@"
NF
chmod +x "${CASE_WORK}/nfbin/nextflow"
NFPATH="${CASE_WORK}/nfbin:${PATH}"
TOOLS_ALL='pharmcat,cpic,roh,mito_haplogroup,mosdepth,telomere_hunter,mito_variants,manta,delly,duphold,survivor_merge,multiqc,clinvar'

# A report-only tool failed and was ignored; the pipeline exited 0
rm -rf "${G}/sample1/logs"
run_expect 1 ignored env SKIP_VALIDATION=true PATH="$NFPATH" FAILED_TASKS='BAM_ANALYSIS:TELOMERE_HUNTER\tignored\n' \
  "${SCRIPTS}/run-all.sh" sample1 male
grep -q $'^step\t10\tfailed$' "$ST" || fail "step 10 (TelomereHunter) is not 'failed': $(cat "$ST")"
for s in 07 16 16b 19 28; do grep -q $'^step\t'"${s}"$'\tok$' "$ST" || fail "step ${s} is not ok: $(cat "$ST")"; done
[ "$(grep -c $'\tfailed$' "$ST")" -eq 1 ] || fail "more than one step is failed: $(cat "$ST")"
for r in sample1_report.html sample1_report.txt; do [ -f "${G}/sample1/${r}" ] || fail "${r} was not written"; done
output_has ignored 'telomere_hunter \(TELOMERE_HUNTER\) failed'
output_has ignored "TOOLS=${TOOLS_ALL/telomere_hunter,/}"

# The pipeline failed in a tool's task (exit 3)
rm -rf "${G}/sample1/logs" "${G}/sample1/sample1_report.html" "${G}/sample1/sample1_report.txt"
run_expect 3 nffail env SKIP_VALIDATION=true PATH="$NFPATH" FAKE_NEXTFLOW_RC=3 FAILED_TASKS='SV:DELLY\tfailed\n' \
  "${SCRIPTS}/run-all.sh" sample1 male
output_has nffail 'ERROR: the pipeline failed \(exit 3\)'
output_has nffail 'nextflow/\.nextflow\.log'
output_has nffail 'delly \(DELLY\) failed'
output_has nffail "TOOLS=${TOOLS_ALL/delly,/}"
for r in sample1_report.html sample1_report.txt; do [ -f "${G}/sample1/${r}" ] || fail "${r} was not written after the pipeline failed"; done
if grep -q $'\tok$' "$ST"; then fail "a step is recorded ok after the pipeline failed: $(cat "$ST")"; fi
grep -q $'^step\t19\tfailed$' "$ST" || fail "step 19 (Delly) is not 'failed': $(cat "$ST")"
grep -q $'^step\t07\tnot finished$' "$ST" || fail "step 07 is not 'not finished': $(cat "$ST")"

# The pipeline failed outside every task, as Nextflow 26.10 logs it when it cannot write
# software_versions.yml, after TelomereHunter's task failed and was skipped. Its log never
# shows DELLY failing, so the row failed_tasks.tsv has for it is not named.
cat > "${CASE_WORK}/outside.log" <<'LOG'
Dec-07 23:12:38.512 [Task submitter] INFO  nextflow.Session - [e9/e53350] Submitted process > BAM_ANALYSIS:TELOMERE_HUNTER (sample1)
Dec-07 23:12:39.171 [TaskFinalizer-2] INFO  nextflow.processor.TaskProcessor - [e9/e53350] NOTE: Process `BAM_ANALYSIS:TELOMERE_HUNTER (sample1)` terminated with an error exit status (1) -- Error is ignored
Dec-07 23:12:39.639 [Actor Thread 14] ERROR nextflow.extension.OperatorImpl - @unknown
java.nio.file.AccessDeniedException: /genome/pipeline_info/software_versions.yml
	at java.base/sun.nio.fs.UnixException.translateToIOException(UnixException.java:90)
Dec-07 23:12:39.709 [Actor Thread 14] DEBUG nextflow.Session - Session aborted -- Cause: /genome/pipeline_info/software_versions.yml
Dec-07 23:12:39.905 [Actor Thread 14] ERROR nextflow.Nextflow - Pipeline failed. Check .nextflow.log for details.
LOG
rm -rf "${G}/sample1/logs"
run_expect 1 outside env SKIP_VALIDATION=true PATH="$NFPATH" FAKE_NEXTFLOW_RC=1 NF_LOG="${CASE_WORK}/outside.log" \
  FAILED_TASKS='BAM_ANALYSIS:TELOMERE_HUNTER\tignored\nSV:DELLY\tfailed\n' "${SCRIPTS}/run-all.sh" sample1 male
output_has outside 'telomere_hunter \(TELOMERE_HUNTER\) failed, skipped: the pipeline went on without it'
output_lacks outside 'To run without it'
output_lacks outside 'DELLY'
output_has outside "ERROR: the pipeline failed \(exit 1\), and no step's task stopped it\. The first error in .*/sample1/nextflow/\.nextflow\.log is at line 3: java\.nio\.file\.AccessDeniedException: /genome/pipeline_info/software_versions\.yml$"
output_has outside 'Leaving a step out of TOOLS does not fix this'
output_lacks outside 'see above'
grep -q $'^step\t10\tfailed$' "$ST" || fail "step 10 (TelomereHunter) is not 'failed': $(cat "$ST")"

# The same, with the new log's mtime set back: it is still this run's log (a log written in the
# same clock tick as the run's start has no later mtime than the start either)
rm -rf "${G}/sample1/logs"
run_expect 1 sametick env SKIP_VALIDATION=true PATH="$NFPATH" FAKE_NEXTFLOW_RC=1 NF_LOG="${CASE_WORK}/outside.log" NF_LOG_MTIME=200001010000 \
  FAILED_TASKS='BAM_ANALYSIS:TELOMERE_HUNTER\tignored\nSV:DELLY\tfailed\n' "${SCRIPTS}/run-all.sh" sample1 male
output_lacks sametick 'To run without it'
output_has sametick "no step's task stopped it\. The first error in .*/\.nextflow\.log is at line 3: java\.nio\.file\.AccessDeniedException"

# A log with no ERROR line (Nextflow was stopped before it logged one): the error still says no step's
# task stopped the run and points to the log, not to the skipped step above
cat > "${CASE_WORK}/noerror.log" <<'LOG'
Dec-07 23:12:38.512 [Task submitter] INFO  nextflow.Session - [e9/e53350] Submitted process > BAM_ANALYSIS:TELOMERE_HUNTER (sample1)
Dec-07 23:12:39.171 [TaskFinalizer-2] INFO  nextflow.processor.TaskProcessor - [e9/e53350] NOTE: Process `BAM_ANALYSIS:TELOMERE_HUNTER (sample1)` terminated with an error exit status (1) -- Error is ignored
LOG
rm -rf "${G}/sample1/logs"
run_expect 1 noerror env SKIP_VALIDATION=true PATH="$NFPATH" FAKE_NEXTFLOW_RC=1 NF_LOG="${CASE_WORK}/noerror.log" \
  FAILED_TASKS='BAM_ANALYSIS:TELOMERE_HUNTER\tignored\n' "${SCRIPTS}/run-all.sh" sample1 male
output_has noerror "ERROR: the pipeline failed \(exit 1\), and no step's task stopped it\. See .*/sample1/nextflow/\.nextflow\.log\.$"
output_has noerror 'Leaving a step out of TOOLS does not fix this'
output_lacks noerror 'see above'

# An ERROR line with a month name in another language, with no message ("@unknown") on the last line
printf '%s\n' 'Dec-07 23:12:38.512 [main] INFO  nextflow.Session - started' 'Mär-07 23:12:39.639 [Actor Thread 14] ERROR nextflow.extension.OperatorImpl - @unknown' \
  > "${CASE_WORK}/locale.log"
rm -rf "${G}/sample1/logs"
run_expect 1 locale env SKIP_VALIDATION=true PATH="$NFPATH" FAKE_NEXTFLOW_RC=1 NF_LOG="${CASE_WORK}/locale.log" \
  FAILED_TASKS='BAM_ANALYSIS:TELOMERE_HUNTER\tignored\n' "${SCRIPTS}/run-all.sh" sample1 male
output_has locale "no step's task stopped it\. The first error in .*/\.nextflow\.log is at line 2: @unknown$"

# The same log shows a task that stopped the pipeline: it is named, and the error points above
printf '%s\n' "Dec-07 23:12:39.171 [TaskFinalizer-2] ERROR nextflow.processor.TaskProcessor - Error executing process > 'SV:DELLY (sample1)'" \
  >> "${CASE_WORK}/outside.log"
rm -rf "${G}/sample1/logs"
run_expect 1 stopped env SKIP_VALIDATION=true PATH="$NFPATH" FAKE_NEXTFLOW_RC=1 NF_LOG="${CASE_WORK}/outside.log" \
  FAILED_TASKS='BAM_ANALYSIS:TELOMERE_HUNTER\tignored\nSV:DELLY\tfailed\n' "${SCRIPTS}/run-all.sh" sample1 male
output_has stopped "delly \(DELLY\) failed: .*TOOLS=${TOOLS_ALL/delly,/}"
output_has stopped 'ERROR: the pipeline failed \(exit 1\): see above'
output_lacks stopped "no step's task stopped it"

# The pipeline failed before any task (no file): the exit code is passed on
rm -rf "${G}/sample1/logs"
run_expect 3 nffail-early env SKIP_VALIDATION=true FAKE_NEXTFLOW_RC=3 "${SCRIPTS}/run-all.sh" sample1 male
output_has nffail-early 'ERROR: the pipeline failed \(exit 3\)'
output_lacks nffail-early 'DELLY'
output_lacks nffail-early 'AccessDeniedException'   # the .nextflow.log of the run before
if grep -qE $'\t(ok|failed)$' "$ST"; then fail "a step is recorded ok or failed: $(cat "$ST")"; fi

# A clean run after them: nothing is failed
run_expect 0 clean env SKIP_VALIDATION=true "${SCRIPTS}/run-all.sh" sample1 male
if grep -q $'\tfailed$' "$ST"; then fail "the clean run read an earlier run's failed tasks: $(cat "$ST")"; fi
echo "A failed validation stops run-all.sh before nextflow; a failed or ignored task is named, its step is failed, and the reports are written."
