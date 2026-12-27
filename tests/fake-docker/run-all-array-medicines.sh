#!/usr/bin/env bash
# run-all.sh when PharmCAT and CPIC get no task. main.nf leaves a genotyping
# array VCF out of PharmCAT unless --allow_unfiltered is true, the pipeline
# still ends well, and process_status.tsv holds a row of zeros for both. The
# steps (07 and 27) did not run, so they are 'skipped' and not 'ok': the
# reports take an 'ok' step's file as this run's, however old it is, and
# would show the medicines of an earlier run as current. PyPGx (step 32) reads
# the same VCF: it gets no task either, but its depth check reads the BAM and
# ends well, and that task alone must not make the step ok.
#   sequenced   PharmCAT and CPIC ran                     -> ok
#   array       the array VCF replaced that one           -> skipped, with the
#               reason; both reports mark the old results STALE
#   array-bam   the same with a BAM: PGX_CONSENSUS ran, PharmCAT did not
#               and CYP2D6_DEPTH ran, PyPGx did not       -> skipped, and the old
#               PyPGx results are STALE; with its own task, ok
#   optin       --allow_unfiltered true, tasks completed  -> ok
#   cached      the same with -resume, tasks cached       -> ok, and the older
#               files are current (the control of the STALE checks)
#   unnamed     no task, and the log does not name the array -> skipped (no task ran)
#   fresh       array VCF, no earlier results             -> skipped, no STALE line
#   stopped     another step stopped the pipeline         -> not finished
#   unfinished  PharmCAT's task was still running then    -> not finished
#   failed      PharmCAT's task failed                    -> failed, not finished
#   notable     no process_status.tsv                     -> as before, from the exit code
#               and a warning says so
#   norow       a table with no row for the two: nothing in main.nf called them -> skipped (no task ran)
# A fake nextflow stands in; a wrapper in front of it writes what main.nf
# leaves. The reports are the real ones, from the host's bin/og.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
S="${G}/sample1"
ST="${S}/logs/run_status.tsv" TXT="${S}/sample1_report.txt" HTML="${S}/sample1_report.html"
seed_clinvar "$G"
seed_sample "$G" sample1
mkdir -p "${CASE_WORK}/bam"
mv "${S}/aligned" "${CASE_WORK}/bam/"

use_output_hook
cat > "${CASE_WORK}/render-hook" <<'HOOK'
#!/usr/bin/env bash
# The real renderer, on the host paths of every /... argument.
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${*:2}" in
  "/pgp-bin/og report render"*)
    shift
    mapped=()
    for a in "$@"; do
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("$h"); else mapped+=("$a"); fi
    done
    exec "${mapped[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/render-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/render-hook"

# A nextflow that leaves the tables and the log main.nf would.
mkdir -p "${CASE_WORK}/nfbin"
cat > "${CASE_WORK}/nfbin/nextflow" <<'NF'
#!/usr/bin/env bash
if [ "${1:-}" = run ]; then
  [ ! -e .nextflow.log ] || mv -f .nextflow.log .nextflow.log.1
  printf '%s\n' "${NF_LOG:-Dec-22 10:00:00.000 [main] DEBUG nextflow.cli.Launcher - a run}" > .nextflow.log
  [ -z "${PROCESS_STATUS:-}" ] || { printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\n'; printf '%s\n' "$PROCESS_STATUS"; } > process_status.tsv
  [ -z "${FAILED_TASKS:-}" ] || printf 'process\tstatus\n%s\n' "$FAILED_TASKS" > failed_tasks.tsv
fi
exec "${REPO_ROOT}/scripts/ci/fake-docker/nextflow" "$@"
NF
chmod +x "${CASE_WORK}/nfbin/nextflow"
NFPATH="${CASE_WORK}/nfbin:${PATH}"
# As main.nf's log.warn writes it.
WARNING="Dec-22 10:00:01.000 [Actor Thread 7] WARN  nextflow.Nextflow - Sample 'sample1': sample1.vcf.gz is a genotyping array VCF (0 PASS, 600000 '.', 0 other). Clinical review is available. To include this VCF in PGx, add --allow_unfiltered."
ARRAY='skipped (genotyping array VCF: runs only with --allow_unfiltered true)'

# table PREPROCESS PHARMCAT CPIC [ROW...]: process_status.tsv's rows; each of the three is its five counts.
table() {
  printf '%s\t%s\n' VCF_PRECHECK $'1\t0\t0\t0\t0' PGX:CLINVAR_SCREEN $'1\t0\t0\t0\t0' CLINICAL:ROH $'1\t0\t0\t0\t0' \
    PGX:PHARMCAT_PREPROCESS "${1// /$'\t'}" PGX:PHARMCAT "${2// /$'\t'}" PGX:CPIC_LOOKUP "${3// /$'\t'}"
  shift 3
  [ $# -eq 0 ] || printf '%s\n' "$@"
}
NONE='0 0 0 0 0' DONE='1 0 0 0 0' CACHED='0 1 0 0 0'
MISSES=0
miss() { echo "ASSERT FAIL: $*" >&2; MISSES=$((MISSES + 1)); }
# want NAME STEP RESULT: the step's line in run_status.tsv
want() { grep -qxF $'step\t'"$2"$'\t'"$3" "$ST" || miss "$1: step $2 is not '$3' but '$(awk -F'\t' -v s="$2" '$2 == s {print $3}' "$ST")'"; }
# run CODE NAME [OPTION...]: run-all.sh on the VCF, or on the BAM and the VCF when the BAM is there
run() {
  local code=$1 name=$2
  shift 2
  run_expect "$code" "$name" env PATH="$NFPATH" FAKE_NEXTFLOW_RC="$code" "${SCRIPTS}/run-all.sh" sample1 male "$@"
}
# stale STEP REPORT: the report says that the step's file is an earlier run's
stale() { grep -q "STALE: from an earlier run.*step $1 was" "$2"; }

# --- the results of a sequenced VCF, 30 days old ------------------------------------------
mkdir -p "${S}/pharmcat" "${S}/cpic"
cp "${REPO_ROOT}/tests/fixtures/pharmcat/report-3.4.0.json" "${S}/pharmcat/sample1.report.json"
printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2D6\t*4/*4\tPoor Metabolizer\tnon-normal\n' \
  > "${S}/cpic/sample1_phenotypes.tsv"
printf 'Gene\tDrug\tRecommendation\nCYP2D6\tcodeine\tAvoid codeine use\n' > "${S}/cpic/sample1_cpic_recommendations.tsv"
touch -d '30 days ago' "${S}/pharmcat/"* "${S}/cpic/"*
PROCESS_STATUS=$(table "$DONE" "$DONE" "$DONE") run 0 sequenced
want sequenced 07 ok
want sequenced 27 ok

# --- the array VCF in the same folder -----------------------------------------------------
printf 'an array VCF\n' > "${S}/vcf/sample1.vcf.gz"
printf 'its index\n' > "${S}/vcf/sample1.vcf.gz.tbi"
PROCESS_STATUS=$(table "$NONE" "$NONE" "$NONE") NF_LOG=$WARNING run 0 array
want array 07 "$ARRAY"
want array 27 "$ARRAY"
want array 06 ok
want array 11 ok
[ -s "$TXT" ] && [ -s "$HTML" ] || fail "no reports: $(cat "${S}/logs/24-html-report.log" "${S}/logs/generate-report.log" 2>/dev/null)"
for r in "$TXT" "$HTML"; do for s in 07 27; do
  stale "$s" "$r" || miss "array: ${r##*/} shows step ${s}'s old medicines as this run's"
done; done

mv "${CASE_WORK}/bam/aligned" "${S}/"
# The bundle makes run-all.sh select PyPGx; its results are of the sequenced VCF.
mkdir -p "${G}/reference/pypgx-bundle" "${S}/pypgx"
printf 'Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\nCYP2D6\t*4/*4\tPoor Metabolizer\tNormal,Normal\tNGS\tok\n' \
  > "${S}/pypgx/sample1_pypgx_summary.tsv"
touch -d '30 days ago' "${S}/pypgx/"*
HELPERS=($'PGX:PGX_CONSENSUS\t1\t0\t0\t0\t0' $'PGX:CYP2D6_DEPTH\t1\t0\t0\t0\t0')
PROCESS_STATUS=$(table "$NONE" "$NONE" "$NONE" "${HELPERS[@]}" $'PGX:PYPGX\t0\t0\t0\t0\t0') NF_LOG=$WARNING run 0 array-bam
want array-bam 07 "$ARRAY"
want array-bam 27 "$ARRAY"
want array-bam 32 "$ARRAY"
for r in "$TXT" "$HTML"; do
  stale 32 "$r" || miss "array-bam: ${r##*/} shows step 32's old medicines as this run's"
done
PROCESS_STATUS=$(table "$DONE" "$DONE" "$DONE" "${HELPERS[@]}" $'PGX:PYPGX\t0\t1\t0\t0\t0') run 0 pypgx-cached --allow_unfiltered true
want pypgx-cached 32 ok
for r in "$TXT" "$HTML"; do
  ! stale 32 "$r" || miss "pypgx-cached: ${r##*/} marks step 32 stale, but its task came from the cache"
done
PROCESS_STATUS=$(table "$DONE" "$DONE" "$DONE" "${HELPERS[@]}" $'CLINICAL:MITO_HAPLOGROUP\t0\t0\t1\t0\t0') \
  FAILED_TASKS=$'CLINICAL:MITO_HAPLOGROUP\tfailed' run 1 pypgx-stopped --allow_unfiltered true
want pypgx-stopped 32 'not finished'
rm -rf "${G}/reference/pypgx-bundle" "${S}/pypgx"
mv "${S}/aligned" "${CASE_WORK}/bam/"
rm -f "${S}/nextflow/samplesheet.csv"

# --- opted in, then cached ----------------------------------------------------------------
PROCESS_STATUS=$(table "$DONE" "$DONE" "$DONE") run 0 optin --allow_unfiltered true
want optin 07 ok
want optin 27 ok
PROCESS_STATUS=$(table "$CACHED" "$CACHED" "$CACHED") run 0 cached --allow_unfiltered true
want cached 07 ok
want cached 27 ok
for r in "$TXT" "$HTML"; do for s in 07 27; do
  ! stale "$s" "$r" || miss "cached: ${r##*/} marks step ${s} stale, but its task came from the cache"
done; done

# --- no task, for a reason the log does not give ------------------------------------------
PROCESS_STATUS=$(table "$NONE" "$NONE" "$NONE") run 0 unnamed
want unnamed 07 'skipped (no task ran)'
want unnamed 27 'skipped (no task ran)'

# --- no earlier results -------------------------------------------------------------------
rm -rf "${S}/pharmcat" "${S}/cpic"
PROCESS_STATUS=$(table "$NONE" "$NONE" "$NONE") NF_LOG=$WARNING run 0 fresh
want fresh 07 "$ARRAY"
want fresh 27 "$ARRAY"
for r in "$TXT" "$HTML"; do for s in 07 27; do
  ! stale "$s" "$r" || miss "fresh: ${r##*/} marks step ${s} stale, but there is no earlier result"
done; done

# --- a pipeline that stopped --------------------------------------------------------------
PROCESS_STATUS=$(table "$NONE" "$NONE" "$NONE" $'CLINICAL:MITO_HAPLOGROUP\t0\t0\t1\t0\t0') \
  FAILED_TASKS=$'CLINICAL:MITO_HAPLOGROUP\tfailed' NF_LOG=$WARNING run 1 stopped
want stopped 07 'not finished'
want stopped 27 'not finished'
want stopped 12 failed
PROCESS_STATUS=$(table "$DONE" '0 0 0 0 1' "$NONE" $'CLINICAL:MITO_HAPLOGROUP\t0\t0\t1\t0\t0') \
  FAILED_TASKS=$'CLINICAL:MITO_HAPLOGROUP\tfailed' run 1 unfinished
want unfinished 07 'not finished'
want unfinished 27 'not finished'
PROCESS_STATUS=$(table "$DONE" '0 0 1 0 0' "$NONE") FAILED_TASKS=$'PGX:PHARMCAT\tfailed' run 1 failed
want failed 07 failed
want failed 27 'not finished'

# --- no table, or a table without the two -------------------------------------------------
run 0 notable
want notable 07 ok
want notable 27 ok
grep -q 'nothing shows which steps got a task' "${CASE_WORK}/notable.out" || miss "notable: no warning that nothing shows which steps got a task"
PROCESS_STATUS=$'CLINICAL:ROH\t1\t0\t0\t0\t0' run 0 norow
want norow 07 'skipped (no task ran)'
want norow 27 'skipped (no task ran)'
want norow 11 ok

[ "$MISSES" -eq 0 ] || fail "${MISSES} result(s) above are wrong"
echo "Steps 07, 27 and 32 are ok only when PharmCAT, CPIC and PyPGx ran or came from the cache; with no task they are skipped, and older medicines are marked as an earlier run's."
