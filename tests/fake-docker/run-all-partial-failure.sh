#!/usr/bin/env bash
# run-all.sh after a pipeline that one tool stopped (exit 3). main.nf's
# completion handler leaves <sample>/nextflow/process_status.tsv: one row per
# process with its tasks succeeded, cached, failed, ignored and unfinished.
# run-all.sh must record each step from those rows, not from the exit code:
#   1. a -resume run where PRS fails, some tools' tasks completed and others
#      came from the cache: completed and cached steps are 'ok', PRS and the
#      ancestry step inside it 'failed', a report-only tool whose task was
#      ignored 'failed', and only the steps the stop cut short 'not finished'
#      (a process that got no task, or one left running);
#   2. the reports of that run: a cached step's file from an earlier run is
#      shown as current in both, and a step that did not finish keeps the STALE
#      mark on its old file;
#   3. the same failure on a first run (nothing cached): the same statuses;
#   4. no process_status.tsv (the pipeline died before its handler ran): no
#      step is 'ok';
#   5. haplocheck and the chrM extraction count for step 12 (the mito
#      haplogroup): left running or failed, they make it 'not finished' or
#      'failed'; with no task it is 'ok' only when step 20's Mutect2 calls,
#      which haplocheck reads, were not made;
#   6. every tool run-all.sh can select has a process named after it in
#      modules/local, which is how a row finds its step;
#   7. and the reverse: each process assets/steps.tsv lists for a step finds
#      that step's tool, so a failed part (the mtDNA deletions of step 20, the
#      outside calls PharmCAT reads) shows on its step. MULTIQC_COHORT gets no
#      task in a run of one sample, which does not hold step 28 back;
#   8. a run that aligns and calls itself records steps 02 and 03 as well. A
#      run that starts from a BAM or a VCF has no row for what it reuses;
#   9. main.nf writes a row of zeros for each process that a kind of input does
#      not need. The table of a whole run is whole for each kind of input, and
#      an index with no alignment leaves step 02 not finished;
#  10. steps 21 and 32 (Cyrius, pypgx): run-all.sh, pipeline_results_whole and og run state read one table alike. A
#      no-call (long reads, no install) is a finished task, so CYRIUS with no task always means that it never started.
# A fake nextflow stands in; a wrapper in front of it writes the two files the
# completion handler would. The reports are the real ones: the hook runs
# og report render with the host's bin/og (the Guard fake-docker job builds
# it into bin/.og).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
S="${G}/sample1"
ST="${S}/logs/run_status.tsv"
seed_clinvar "$G"
seed_sample "$G" sample1
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
PANEL="${G}/reference/pgsc_calc/${PGSC_PANEL}.tar.zst"
mkdir -p "${G}/prs_scores" "$(dirname "$PANEL")"
printf 'placeholder\n' | gzip -c > "${G}/prs_scores/PGS000018.txt.gz"
printf 'placeholder\n' > "$PANEL"
printf 'chr1\t1\tA\tG\n' > "${PANEL%.tar.zst}_GRCh38_sites.tsv"

# Results of an earlier run, 30 days old: ROH and Manta (cached in this run)
# and Delly (cut short in this run).
mkdir -p "${S}/roh" "${S}/manta/results/variants" "${S}/delly"
printf 'RG\tsample1\tchr1\t1000000\t3000000\t2000000\t500\t40.0\n' > "${S}/roh/sample1_roh.txt"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' | gzip -c > "${S}/manta/results/variants/diploidSV.vcf.gz"
cp "${S}/manta/results/variants/diploidSV.vcf.gz" "${S}/delly/sample1_sv.vcf.gz"
touch -d '30 days ago' "${S}/roh/sample1_roh.txt" "${S}/manta/results/variants/diploidSV.vcf.gz" "${S}/delly/sample1_sv.vcf.gz"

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

# A nextflow that leaves PROCESS_STATUS and FAILED_TASKS (files of rows) where
# the completion handler writes them, in its launch directory.
mkdir -p "${CASE_WORK}/nfbin"
cat > "${CASE_WORK}/nfbin/nextflow" <<'NF'
#!/usr/bin/env bash
[ -z "${PROCESS_STATUS:-}" ] || { printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\n'; cat "$PROCESS_STATUS"; } > process_status.tsv
# Every run that checked an alignment leaves its route. Here the indexed BAM matches.
if [ -n "${PROCESS_STATUS:-}" ] && awk -F'\t' '$1 == "ALIGNMENT_PRECHECK" && $2 + $3 > 0 {f = 1} END {exit !f}' "$PROCESS_STATUS"; then
  { printf 'run\tsample\troute\tkey\tgeneration\tbam\tbai\tbam_sha256\tbai_sha256\tgroups\n'
    printf '%s\t%s\tbam\t-\t-\t-\t-\t-\t-\t0\n' "${OWNGENOME_RUN_ID:?}" "$(awk -F, 'NR == 2 {print $1}' samplesheet.csv)"
  } > alignment-route.tsv
fi
[ -z "${FAILED_TASKS:-}" ] || { printf 'process\tstatus\n'; cat "$FAILED_TASKS"; } > failed_tasks.tsv
exec "${REPO_ROOT}/scripts/ci/fake-docker/nextflow" "$@"
NF
chmod +x "${CASE_WORK}/nfbin/nextflow"
NFPATH="${CASE_WORK}/nfbin:${PATH}"

# process, succeeded, cached, failed (not retried, not ignored), ignored, unfinished
row() { printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$@"; }
{
  row UPSTREAM:INDEXCOV 0 1 0 0 0
  row VCF_PRECHECK 0 1 0 0 0
  row PGX:CLINVAR_SCREEN 0 1 0 0 0
  row PGX:CLINVAR_CDNA_CHECK 0 1 0 0 0
  row PGX:PHARMCAT_PREPROCESS 0 1 0 0 0
  row PGX:PHARMCAT 1 0 0 0 0
  row PGX:CPIC_LOOKUP 1 0 0 0 0
  row CLINICAL:ROH 0 1 0 0 0
  row CLINICAL:MITO_EXTRACT_CHRM 1 0 0 0 0
  row CLINICAL:MITO_HAPLOGROUP 1 0 0 0 0
  row CLINICAL:HAPLOCHECK 1 0 0 0 0
  row BAM_ANALYSIS:MOSDEPTH 1 0 0 0 0
  row BAM_ANALYSIS:TELOMERE_HUNTER 0 0 0 1 0
  row BAM_ANALYSIS:MITO_VARIANTS 0 1 0 0 0
  row BAM_ANALYSIS:MITO_VARIANTS_ANNOTATE 0 1 0 0 0
  row SV:MANTA 0 1 0 0 0
  row SV:DELLY 1 0 0 0 0
  row SV:DELLY_BCF2VCF 0 0 0 0 0
  row SV:DUPHOLD 0 0 0 0 1
  row SV:DUPHOLD_FILTER 0 0 0 0 0
  row SV:SURVIVOR_PREP 1 0 0 0 0
  row SV:SURVIVOR_MERGE 0 0 0 0 0
  row SV:SURVIVOR_SORT 0 0 0 0 0
  row CLINICAL:PRS_PREPARE 0 1 0 0 0
  row CLINICAL:PRS_SCORE_SITES 0 1 0 0 0
  row CLINICAL:PRS 0 0 1 0 0
  row CLINICAL:PRS_SUMMARY 0 0 0 0 0
  row REPORTING:MULTIQC 0 0 0 0 0
} > "${CASE_WORK}/resume.tsv"
printf 'BAM_ANALYSIS:TELOMERE_HUNTER\tignored\nCLINICAL:PRS\tfailed\n' > "${CASE_WORK}/failed.tsv"

# A wrong result is counted, not fatal, so one run lists every step and report line that is wrong.
MISSES=0
miss() { echo "ASSERT FAIL: $*" >&2; MISSES=$((MISSES + 1)); }
# want NAME STEP RESULT: the step's line in run_status.tsv
want() { grep -q $'^step\t'"$2"$'\t'"$3"'$' "$ST" || miss "$1: step $2 is not '$3' but '$(awk -F'\t' -v s="$2" '$2 == s {print $3}' "$ST")'"; }
statuses() {
  local s
  for s in 16 06 07 27 11 12 16b 20 04; do want "$1" "$s" ok; done   # completed or cached
  for s in 25 26 10; do want "$1" "$s" failed; done                   # PRS, the ancestry step inside it, the ignored tool
  for s in 19 15 22 28; do want "$1" "$s" 'not finished'; done        # no task, or one left running
  [ "$(grep -c $'\tok$' "$ST")" -eq 9 ] || miss "$1: $(grep -c $'\tok$' "$ST") steps are ok, want 9"
  [ "$(grep -c $'\tnot finished$' "$ST")" -eq 4 ] || miss "$1: $(grep -c $'\tnot finished$' "$ST") steps are not finished, want 4"
}

# --- 1. a -resume run that PRS stops ------------------------------------------------------
run_expect 3 resume env PATH="$NFPATH" FAKE_NEXTFLOW_RC=3 PROCESS_STATUS="${CASE_WORK}/resume.tsv" \
  FAILED_TASKS="${CASE_WORK}/failed.tsv" "${SCRIPTS}/run-all.sh" sample1 male
output_has resume '^  26 Ancestry \(pgsc_calc\) +runs$'
output_has resume 'prs \(PRS\) failed: '
output_has resume 'telomere_hunter \(TELOMERE_HUNTER\) failed, skipped'
statuses resume

# The runs below ask for the digest of each image again, almost 300 calls in each run. This answers such a call as the
# fake docker does (nothing, exit 0), without its start. Any other call, and an empty image, goes to the fake docker.
cat > "${CASE_WORK}/nfbin/docker" <<'DK'
#!/bin/sh
case "$#:$1:$2:$3:$5" in 5:image:inspect:--format:?*:?*) exit 0 ;; esac
exec "${REPO_ROOT}/scripts/ci/fake-docker/docker" "$@"
DK
chmod +x "${CASE_WORK}/nfbin/docker"

# --- 2. the reports of that run -----------------------------------------------------------
TXT="${S}/sample1_report.txt"
HTML="${S}/sample1_report.html"
[ -s "$TXT" ] || fail "no text report: $(cat "${S}/logs/generate-report.log" 2>/dev/null)"
[ -s "$HTML" ] || fail "no HTML report: $(cat "${S}/logs/24-html-report.log" 2>/dev/null)"
grep -q '^## Runs of Homozygosity' "$TXT" || fail "the text report has no ROH section, so its stale check would prove nothing"
grep -q '^## Structural Variants' "$TXT" || fail "the text report has no SV section, so its stale check would prove nothing"
for r in "$TXT" "$HTML"; do
  for s in 11 04; do
    if grep -q "STALE: from an earlier run.*step ${s} was" "$r"; then
      miss "${r##*/} marks step ${s} stale, but its task came from the cache in this run: $(grep -o -m1 "STALE: from an earlier run[^<]*step ${s} was[^<]*" "$r")"
    fi
  done
  grep -q 'STALE: from an earlier run.*step 19 was not finished' "$r" \
    || miss "${r##*/} does not mark step 19's old result stale, but Delly did not finish in this run"
done
# generate-report.sh collects the summary again after step 24 and writes both
# reports from it, so the three carry one time.
one_time() {
  local sum txt html
  sum=$(sed -n 's/^ "generated_utc": "\([^"]*\)",\{0,1\}$/\1/p' "${S}/summary.json")
  txt=$(sed -n 's/^  Generated: //p' "$TXT" | head -1)
  html=$(grep -o 'Generated: [^<&]*' "$HTML" 2> /dev/null | head -1 | sed 's/^Generated: //; s/ *$//')
  [ -n "$sum" ] || fail "summary.json has no generated_utc, so the check of the times would prove nothing"
  [ "$txt" = "$sum" ] && [ "$html" = "$sum" ] || miss "$1: the summary says generated '${sum}', the text report '${txt}', the HTML report '${html}'"
}
one_time resume
# The secondary-findings setting: each report reads it again, also when the
# marker is removed or an older copy of it is restored.
sf_off() { grep -Eq '^ "secondary_findings": false,?$' "${S}/summary.json"; }
SFM="${S}/.owngenome-secondary-findings"
! sf_off || fail "summary.json was collected with secondary findings off before the marker cases"
printf 'false\n' > "$SFM"
run_expect 0 sf-off "${SCRIPTS}/generate-report.sh" sample1
sf_off || fail "generate-report.sh did not collect a filtered summary after the setting was turned off: $(head -3 "${CASE_WORK}/sf-off.out")"
rm -f "$SFM"   # back to the run status, which records no opt-out: on
run_expect 0 sf-removed "${SCRIPTS}/generate-report.sh" sample1
! sf_off || miss "the summary holds secondary findings back, but the marker was removed, so they are on"
one_time sf-removed
grep -q '"html"' "${S}/logs/run_snapshot.json" || miss "after the setting changed, the published run has no HTML report, so the live report has none"
printf 'false\n' > "$SFM"
run_expect 0 sf-off-again "${SCRIPTS}/generate-report.sh" sample1
sf_off || fail "generate-report.sh did not collect a filtered summary after the setting was turned off again"
printf 'true\n' > "$SFM"
touch -d '30 days ago' "$SFM"   # an older copy restored (cp -p, a sync tool)
run_expect 0 sf-restored "${SCRIPTS}/generate-report.sh" sample1
! sf_off || miss "the summary holds secondary findings back, but the marker now says true with an older time"
# The marker removed while the recorded launch command holds one escaped
# --outdir path that ends in the opt-out's text: og reads it as a path, so on.
cp -p "$ST" "${CASE_WORK}/run_status.keep"
printf 'meta\tcommand\t%s\n' 'cd /d && /x/scripts/run-all.sh sample1 male --outdir /data/output\ --cpsr_secondary_findings=false' >> "$ST"
rm -f "$SFM"
run_expect 0 sf-outdir "${SCRIPTS}/generate-report.sh" sample1
! sf_off || miss "the summary holds secondary findings back, but the marker was removed and the recorded command has no opt-out, only an --outdir path with its text"
cp -p "${CASE_WORK}/run_status.keep" "$ST"
rm -f "$SFM"

# --- 3. the same failure on a first run: nothing cached ------------------------------------
awk -F'\t' -v OFS='\t' '{$2 += $3; $3 = 0; print}' "${CASE_WORK}/resume.tsv" > "${CASE_WORK}/first.tsv"
if awk -F'\t' '$3 != 0 {f = 1} END {exit !f}' "${CASE_WORK}/first.tsv"; then fail "first.tsv still has a cached task"; fi
rm -rf "${S}/logs"
run_expect 3 first env PATH="$NFPATH" FAKE_NEXTFLOW_RC=3 PROCESS_STATUS="${CASE_WORK}/first.tsv" \
  FAILED_TASKS="${CASE_WORK}/failed.tsv" "${SCRIPTS}/run-all.sh" sample1 male
statuses first

# --- 4. no process table: nothing is ok ---------------------------------------------------
rm -rf "${S}/logs"
run_expect 3 notable env PATH="$NFPATH" FAKE_NEXTFLOW_RC=3 FAILED_TASKS="${CASE_WORK}/failed.tsv" "${SCRIPTS}/run-all.sh" sample1 male
if grep -q $'\tok$' "$ST"; then miss "notable: a step is ok with no process_status.tsv: $(grep $'\tok$' "$ST" | tr '\n' '|')"; fi
want notable 25 failed
want notable 11 'not finished'
[ ! -e "${S}/nextflow/process_status.tsv" ] || miss "notable: run-all.sh kept an earlier run's process_status.tsv"

# --- 5. haplocheck and the chrM extraction are step 12's ---------------------------------
# setrow PROCESS COUNTS...: replace the process's row in case 1's table
setrow() {
  { grep -v "^${1}"$'\t' "${CASE_WORK}/resume.tsv"; row "$@"; } > "${CASE_WORK}/resume.new"
  mv "${CASE_WORK}/resume.new" "${CASE_WORK}/resume.tsv"
}
# hc NAME WANT TOOLS COUNTS...: case 1's run with HAPLOCHECK's row set to COUNTS; step 12 must be WANT
hc() {
  local name=$1 want=$2 tools=$3; shift 3
  setrow CLINICAL:HAPLOCHECK "$@"
  rm -rf "${S}/logs"
  run_expect 3 "$name" env PATH="$NFPATH" FAKE_NEXTFLOW_RC=3 PROCESS_STATUS="${CASE_WORK}/resume.tsv" \
    FAILED_TASKS="${CASE_WORK}/failed.tsv" TOOLS="$tools" "${SCRIPTS}/run-all.sh" sample1 male
  want "$name" 12 "$want"
}
hc hc-running 'not finished' '' 0 0 0 0 1
hc hc-failed failed '' 0 0 1 0 0
hc hc-notask 'not finished' '' 0 0 0 0 0         # step 20's calls were made: haplocheck had not started
hc hc-nomutect2 ok roh,mito_haplogroup 0 0 0 0 0  # step 20 not selected: haplocheck never gets a task
want hc-nomutect2 11 ok
setrow BAM_ANALYSIS:MITO_VARIANTS 0 0 0 1 0
printf 'BAM_ANALYSIS:MITO_VARIANTS\tignored\n' >> "${CASE_WORK}/failed.tsv"
hc hc-mutect2-failed ok '' 0 0 0 0 0              # step 20 failed and was ignored: no calls to read
want hc-mutect2-failed 20 failed
setrow CLINICAL:MITO_EXTRACT_CHRM 0 0 0 0 1
hc hc-extract-running 'not finished' '' 1 0 0 0 0
[ "$(grep -c '^CLINICAL:\(HAPLOCHECK\|MITO_EXTRACT_CHRM\)'$'\t' "${CASE_WORK}/resume.tsv")" -eq 2 ] || fail "setrow left a duplicate or no row"

# --- 6. every selectable tool has a process named after it --------------------------------
run_expect 2 known env TOOLS=no_such_tool "${SCRIPTS}/run-all.sh" sample1 male
KNOWN=$(sed -n "s/^ERROR: unknown step 'no_such_tool' in TOOLS\. Known: //p" "${CASE_WORK}/known.out")
PROCS=$(sed -n 's/^process \([A-Z0-9_]*\).*/\1/p' "${REPO_ROOT}"/modules/local/*/main.nf)
[ "$(wc -w <<<"$KNOWN")" -ge 25 ] || fail "run-all.sh names too few tools to check: '${KNOWN}'"
[ "$(wc -l <<<"$PROCS")" -ge 40 ] || fail "too few processes found in modules/local to check"
for t in $KNOWN; do
  case "$t" in
    ancestry) continue ;;   # step 26 is computed inside the PRS run
    y_haplogroup) re='^Y_' ;;
    survivor_merge) re='^SURVIVOR_' ;;
    *) re="^${t^^}(_|\$)" ;;
  esac
  grep -qE "$re" <<<"$PROCS" || miss "tool '${t}' has no process named ${t^^} or ${t^^}_<part> in modules/local: run-all.sh could never record its step ok after a failed run"
done
if grep -qE '^NO_SUCH_TOOL(_|$)' <<<"$PROCS"; then fail "control: a made-up tool name found a process"; fi

# --- 7. every process of a step finds the step's tool -------------------------------------
eval "$(sed -n '/^tool_of() {$/,/^}$/p' "${SCRIPTS}/run-all.sh")"
[ "$(type -t tool_of)" = function ] || fail "tool_of was not found in run-all.sh"
read -ra SEL <<<"${KNOWN//,/ }"
# Check the actual producer list for every plan tool and the steps added to RUNS directly.
declare -A PRODUCERS=()
PGP_ROOT=$REPO_ROOT
eval "$(sed -n '/^while .*do PRODUCERS\[/p; /^PRODUCERS\[/p' "${SCRIPTS}/run-all.sh")"
mapfile -t planned < <(awk -F'\t' -v tools=" ${SEL[*]} " '!/^#/ && $3 != "" && index(tools, " " $3 " ") {print $1}' "${PGP_ROOT}/assets/steps.tsv")
mapfile -t direct < <(sed -nE '/^[[:space:]]*#/!s/.*RUNS\+?=\(([0-9]+[a-z]?)\).*/\1/p' "${SCRIPTS}/run-all.sh")
[ "${#planned[@]}" -eq "${#SEL[@]}" ] && [ "${#direct[@]}" -ge 3 ] || fail "could not identify every step run-all.sh can run"
for step in "${planned[@]}" "${direct[@]}"; do
  [ -n "${PRODUCERS[$step]:-}" ] || miss "run-all.sh puts step ${step} in RUNS without a producer"
done
n=0
while IFS='|' read -r step tool recorded procs; do
  case "$step" in 16) tool=indexcov ;; 26) tool='prs' ;; 36) tool=pharmcat recorded=yes ;; esac   # 26 is computed inside the PRS run
  if [ -z "$tool" ] || [ "$recorded" != yes ]; then continue; fi
  for p in ${procs//,/ }; do
    # Runs of two samples or more only: run-all.sh starts one, and no task of it can fail.
    [ "$p" != SOMALIER_RELATE_COHORT ] || continue
    n=$((n + 1)); got=$(tool_of "WORKFLOW:${p}")
    [ "$got" = "$tool" ] || miss "process ${p} of step ${step} counts for '${got}', not for '${tool}': its failure would not show on the step"
  done
done < <(grep -v '^#' "${REPO_ROOT}/assets/steps.tsv" | awk -F'\t' 'NR > 1 {print $1 "|" $3 "|" $4 "|" $5}')
[ "$n" -ge 80 ] || fail "only ${n} processes of assets/steps.tsv were checked"
SEL=("${SEL[@]/pypgx/}")
[ "$(tool_of PGX:CYP2D6_DEPTH)" = cyrius ] || miss "without pypgx, CYP2D6_DEPTH counts for '$(tool_of PGX:CYP2D6_DEPTH)', not for cyrius"

# parts NAME EXIT NEXTFLOW_EXIT FAILED_ROW ROW...: a run of five tools with the given failed task and process rows
parts() {
  local name=$1 code=$2 rc=$3; printf '%b\n' "$4" > "${CASE_WORK}/parts.failed"; shift 4
  { row CLINICAL:MITO_HAPLOGROUP 1 0 0 0 0; row PGX:PHARMCAT_PREPROCESS 1 0 0 0 0; row BAM_ANALYSIS:MITO_VARIANTS_ANNOTATE 1 0 0 0 0; printf '%s\n' "$@" | tr ' ' '\t'; } > "${CASE_WORK}/parts.tsv"
  rm -rf "${S}/logs"
  run_expect "$code" "$name" env PATH="$NFPATH" FAKE_NEXTFLOW_RC="$rc" PROCESS_STATUS="${CASE_WORK}/parts.tsv" \
    FAILED_TASKS="${CASE_WORK}/parts.failed" TOOLS=roh,pharmcat,hla_typing,mito_variants,multiqc "${SCRIPTS}/run-all.sh" sample1 male
}
parts deletions-ignored 1 0 'BAM_ANALYSIS:MITO_DELETIONS\tignored' 'CLINICAL:ROH 1 0 0 0 0' 'PGX:PGX_CONSENSUS 1 0 0 0 0' 'PGX:PHARMCAT 1 0 0 0 0' \
  'BAM_ANALYSIS:MITO_VARIANTS 1 0 0 0 0' 'BAM_ANALYSIS:MITO_DELETIONS 0 0 0 1 0' 'REPORTING:MULTIQC 1 0 0 0 0' 'REPORTING:MULTIQC_COHORT 0 0 0 0 0'
want deletions-ignored 20 failed
for s in 11 07 28; do want deletions-ignored "$s" ok; done
parts roh-stopped 3 3 'CLINICAL:ROH\tfailed' 'CLINICAL:ROH 0 0 1 0 0' 'PGX:PGX_CONSENSUS 1 0 0 0 0' 'PGX:PHARMCAT 1 0 0 0 0' \
  'BAM_ANALYSIS:MITO_VARIANTS 1 0 0 0 0' 'BAM_ANALYSIS:MITO_DELETIONS 0 0 0 0 1' 'REPORTING:MULTIQC 1 0 0 0 0' 'REPORTING:MULTIQC_COHORT 0 0 0 0 0'
want roh-stopped 11 failed
want roh-stopped 20 'not finished'   # the deletions were still running
for s in 07 28; do want roh-stopped "$s" ok; done
parts consensus-stopped 3 3 'PGX:PGX_CONSENSUS\tfailed' 'CLINICAL:ROH 1 0 0 0 0' 'PGX:PGX_CONSENSUS 0 0 1 0 0' 'PGX:PHARMCAT 0 0 0 0 0' \
  'BAM_ANALYSIS:MITO_VARIANTS 1 0 0 0 0' 'BAM_ANALYSIS:MITO_DELETIONS 1 0 0 0 0' 'REPORTING:MULTIQC 0 0 0 0 0' 'REPORTING:MULTIQC_COHORT 0 0 0 0 0'
want consensus-stopped 07 failed
want consensus-stopped 28 'not finished'
for s in 11 20; do want consensus-stopped "$s" ok; done

# --- 8. a run that aligns and calls itself ------------------------------------------------
# own SAMPLE NAME EXIT ROW...: a run of SAMPLE, stopped (EXIT 3) or not, with these process rows. Nextflow ends with
# EXIT too, or with NF_RC.
own() {
  local id=$1 name=$2 code=$3; shift 3
  ST="${G}/${id}/logs/run_status.tsv"
  printf '%s\n' "$@" | tr ' ' '\t' > "${CASE_WORK}/own.tsv"
  awk -F'\t' '$4 > 0 {print $1 "\tfailed"}' "${CASE_WORK}/own.tsv" > "${CASE_WORK}/own.failed"
  rm -rf "${G:?}/${id}/logs"
  run_expect "$code" "$name" env PATH="$NFPATH" FAKE_NEXTFLOW_RC="${NF_RC:-$code}" PROCESS_STATUS="${CASE_WORK}/own.tsv" \
    FAILED_TASKS="${CASE_WORK}/own.failed" TOOLS="${OWN_TOOLS:-roh}" "${SCRIPTS}/run-all.sh" "$id" male
}
mkdir -p "${G}/sample2/fastq"
for r in R1 R2; do printf 'placeholder\n' > "${G}/sample2/fastq/sample2_${r}.fastq.gz"; done
own sample2 align-stopped 3 'MINIMAP2_INDEX 1 0 0 0 0' 'ALIGN_MINIMAP2 0 0 1 0 0' 'DEEPVARIANT 0 0 0 0 0' 'CLINICAL:ROH 0 0 0 0 0'
want align-stopped 02 failed
want align-stopped 03 'not finished'
own sample2 index-stopped 3 'MINIMAP2_INDEX 0 0 1 0 0' 'ALIGN_MINIMAP2 0 0 0 0 0' 'DEEPVARIANT 0 0 0 0 0' 'CLINICAL:ROH 0 0 0 0 0'
want index-stopped 02 failed
own sample2 calls-stopped 3 'MINIMAP2_INDEX 0 1 0 0 0' 'ALIGN_MINIMAP2 0 1 0 0 0' 'DEEPVARIANT 0 0 1 0 0' 'CLINICAL:ROH 0 0 0 0 0'
want calls-stopped 02 ok
want calls-stopped 03 failed
own sample2 all-ran 0 'MINIMAP2_INDEX 0 1 0 0 0' 'ALIGN_MINIMAP2 0 1 0 0 0' 'DEEPVARIANT 1 0 0 0 0' 'CLINICAL:ROH 1 0 0 0 0'
for s in 02 03 11; do want all-ran "$s" ok; done
# From a BAM: it calls and does not align. From a BAM and a VCF: neither.
seed_sample "$G" sample3
rm -f "${G}/sample3/vcf/sample3.vcf.gz" "${G}/sample3/vcf/sample3.vcf.gz.tbi"
own sample3 from-bam 3 'ALIGNMENT_PRECHECK 1 0 0 0 0' 'DEEPVARIANT 0 0 1 0 0' 'CLINICAL:ROH 0 0 0 0 0'
output_has from-bam '^Starting from the existing BAM: calling variants$'
want from-bam 03 failed
! grep -q $'^step\t02\t' "$ST" || miss "from-bam: step 02 has a row, but the run did not align"
seed_sample "$G" sample4
own sample4 from-vcf 0 'ALIGNMENT_PRECHECK 1 0 0 0 0' 'VCF_PRECHECK 1 0 0 0 0' 'CLINICAL:ROH 1 0 0 0 0'
want from-vcf 11 ok
! grep -Eq $'^step\t0[23]\t' "$ST" || miss "from-vcf: the run has a row for a step it did not run: $(grep -E $'^step\t0[23]\t' "$ST" | tr '\n' '|')"

# --- 9. the whole table of a run that ended well, for each kind of input ------------------
# table NAME...: a row for each process of a run of one sample. The named ones had no task; one named with a '-' has no row,
# and one with a '~' was cut off. No run here recovers reads, so those processes never had a task.
RECOVERY="PRIVATE_BAI PROBE_CRAM_REF FETCH_CRAM_REF RECOVER_READS REALIGN_INDEX BWA_REALIGN_INDEX REALIGN_FASTP BWA_REALIGN_SAM REALIGN_RG
  FINALIZE_REALIGN VERIFY_REALIGN PUBLISH_REALIGN"
table() {
  local idle=" SOMALIER_RELATE_COHORT MULTIQC_COHORT $RECOVERY $* "
  awk -F'\t' -v idle="${idle//$'\n'/ }" '/^#/ || $1 == "step" || $1 == 38 || $1 == 39 {next}
    { n = split($5, p, ","); for (i = 1; i <= n; i++) if (!seen[p[i]]++ && !index(idle, " -" p[i] " ")) {
        cut = index(idle, " ~" p[i] " ") > 0; print p[i], (cut || index(idle, " " p[i] " ") ? 0 : 1), 0, 0, 0, cut } }' "${REPO_ROOT}/assets/steps.tsv"
}
# whole NAME WANT: what the reports and the next run read from the table of the run before (0: whole)
whole() {
  local rc=0
  { printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\n'; cat "${CASE_WORK}/own.tsv"; } > "${CASE_WORK}/process_status.tsv"
  # shellcheck disable=SC2016  # the inner bash expands them
  bash -c '. "$1/scripts/lib/common.sh"; pipeline_results_whole "$2"' _ "$REPO_ROOT" "$CASE_WORK" || rc=$?
  [ "$rc" -eq "$2" ] || miss "$1: pipeline_results_whole ends with ${rc}, not $2"
}
READS="FASTP MINIMAP2_INDEX ALIGN_MINIMAP2"
# The processes with no task in a run from a VCF, as main.nf wrote them for a stub run of every tool.
NO_BAM="ALIGNMENT_PRECHECK CRAM_TO_BAM ${READS} INDEXCOV DEEPVARIANT HLA_TYPING KIR_TYPING HLA_QC_READS HLA_QC EXPANSION_HUNTER STRANGER
  STRANGER_RFC1 TELOMERE_HUNTER MOSDEPTH MITO_VARIANTS MITO_VARIANTS_ANNOTATE MITO_DELETIONS PARASCOPY PARAPHASE_CHECK PARAPHASE
  PARAPHASE_REPORT SOMALIER SOMALIER_RELATE VERIFYBAMID2 SAMPLE_QC Y_PILEUP Y_HAPLOGROUP Y_PRIVATE Y_STR CYP2D6_DEPTH PYPGX CYRIUS
  PGX_CONSENSUS HAPLOCHECK TRAITS_PHASE CRAM_ARCHIVE MANTA DELLY DELLY_BCF2VCF CNVPYTOR CNVPYTOR_VCF DUPHOLD DUPHOLD_FILTER ANNOTSV
  SURVIVOR_PREP SURVIVOR_MERGE SURVIVOR_SORT BLOODTYPE_DEPTH LPA_DEPTH LPA VNTYPER VIRAL_READS VIRAL_REPORT CHIP_MUTECT2 CHIP_ANNOTATE
  CHIP_REPORT MEI_DEPTH MEI MEI_REPORT LOCITYPER MULTIQC"
NO_GVCF="GVCF_PRECHECK CONSUMER_EXPORT TRAITS_SITES TRAITS ANCIENT_SITES ANCIENT_GENO ANCIENT_PCA ANCIENT_REPORT ARCHAIC_GENOTYPES
  ARCHAIC_IBDMIX ARCHAIC_REPORT"
# kind SAMPLE NAME PROCESS...: a run of SAMPLE that ended well, those processes without a task
kind() {
  local id=$1 name=$2 rows; shift 2
  mapfile -t rows < <(table "$@")
  own "$id" "$name" 0 "${rows[@]}"
  want "$name" 11 ok
  whole "$name" 0
}
kind sample2 fastq ALIGNMENT_PRECHECK CRAM_TO_BAM GVCF_PRECHECK
for s in 02 03; do want fastq "$s" ok; done
kind sample2 fastq-ready-index ALIGNMENT_PRECHECK CRAM_TO_BAM GVCF_PRECHECK -MINIMAP2_INDEX
for s in 02 03; do want fastq-ready-index "$s" ok; done
kind sample3 bam "$READS" CRAM_TO_BAM GVCF_PRECHECK
want bam 03 ok
kind sample3 cram "$READS" CRAM_ARCHIVE GVCF_PRECHECK
kind sample4 bam-vcf "$READS" CRAM_TO_BAM DEEPVARIANT GVCF_PRECHECK
kind sample4 vcf "$NO_BAM" "$NO_GVCF"
kind sample4 gvcf "$NO_BAM"
# stop SAMPLE NAME STEPS PROCESS...: the same, stopped before it had a VCF to check. Each reader sees it, and STEPS are not finished.
stop() {
  local id=$1 name=$2 steps=$3 rows s; shift 3
  mapfile -t rows < <(table "$@" VCF_PRECHECK ROH)
  own "$id" "$name" 3 "${rows[@]}"
  for s in $steps 11; do want "$name" "$s" 'not finished'; done
  whole "$name" 1
}
FROM_READS="ALIGNMENT_PRECHECK CRAM_TO_BAM GVCF_PRECHECK"
stop sample2 fastq-trim-cut "02 03" "$FROM_READS" ~FASTP MINIMAP2_INDEX ALIGN_MINIMAP2 DEEPVARIANT
stop sample2 fastq-align-cut "02 03" "$FROM_READS" ~ALIGN_MINIMAP2 DEEPVARIANT
stop sample2 fastq-not-aligned "02 03" "$FROM_READS" -MINIMAP2_INDEX ALIGN_MINIMAP2 DEEPVARIANT
stop sample2 fastq-not-called 03 "$FROM_READS" DEEPVARIANT
want fastq-not-called 02 ok
stop sample3 bam-not-called 03 "$READS" CRAM_TO_BAM GVCF_PRECHECK DEEPVARIANT
stop sample3 bam-calls-cut 03 "$READS" CRAM_TO_BAM GVCF_PRECHECK ~DEEPVARIANT
stop sample3 cram-not-converted 03 "$READS" CRAM_TO_BAM GVCF_PRECHECK CRAM_ARCHIVE DEEPVARIANT
stop sample4 vcf-not-checked "" "$NO_BAM" "$NO_GVCF"
stop sample4 gvcf-not-checked "" "$NO_BAM"
# Cut short: the index is there and the reads were not aligned, with and without a failed pipeline; and no VCF was checked.
CUT="MINIMAP2_INDEX 1 0 0 0 0|ALIGN_MINIMAP2 0 0 0 0 0|ALIGNMENT_PRECHECK 0 0 0 0 0|CRAM_TO_BAM 0 0 0 0 0|DEEPVARIANT 0 0 0 0 0|VCF_PRECHECK 0 0 0 0 0|CLINICAL:ROH 0 0 0 0 0"
IFS='|' read -ra cut <<< "$CUT"
own sample2 index-only 3 "${cut[@]}"
for s in 02 03 11; do want index-only "$s" 'not finished'; done
whole index-only 1
NF_RC=0 own sample2 index-only-exit-0 1 "${cut[@]}"
for s in 02 03; do want index-only-exit-0 "$s" 'not finished'; done
output_has index-only-exit-0 '^ERROR: the pipeline ended well, but .*process_status\.tsv shows a part of step 02 that did not finish'

# --- 10. steps 21 and 32: one table, three readers ----------------------------------------
mkdir -p "${G}/reference/pypgx-bundle" "${CASE_WORK}/state/nextflow"
# cyp NAME TOOLS EXIT NF_EXIT WHOLE STEP=RESULT... -- ROW...: a run of TOOLS with these rows
CYP=0
cyp() {
  local name=$1 tools=$2 code=$3 nf=$4 ends=$5 wants=() w got; shift 5
  while [ "$1" != -- ]; do wants+=("$1"); shift; done; shift
  OWN_TOOLS=$tools NF_RC=$nf own sample4 "$name" "$code" 'ALIGNMENT_PRECHECK 1 0 0 0 0' 'VCF_PRECHECK 1 0 0 0 0' "$@"
  whole "$name" "$ends"
  cp "${CASE_WORK}/process_status.tsv" "${CASE_WORK}/state/nextflow/"
  "${REPO_ROOT}/bin/og" run state --sample sample4 --sample-dir "${CASE_WORK}/state" --steps "${REPO_ROOT}/assets/steps.tsv" --out "${CASE_WORK}/state.json" > /dev/null
  for w in "${wants[@]}"; do
    want "$name" "${w%%=*}" "${w#*=}"
    got=$(jq -r --arg s "${w%%=*}" '.steps[] | select(.step == $s) | .state' "${CASE_WORK}/state.json")
    [ "${got/#done/ok}" = "${w#*=}" ] || miss "${name}: og run state says '${got}' for step ${w%%=*}, not '${w#*=}'"
  done
  CYP=$((CYP + 1))
}
DEPTH='PGX:CYP2D6_DEPTH 1 0 0 0 0' PYPGX_ROW='PGX:PYPGX 1 0 0 0 0' CYRIUS_ROW='PGX:CYRIUS 1 0 0 0 0'
# These three also stand for long reads and for no install: each task then ends with a no-call.
cyp both-ran pypgx,cyrius 0 0 0 21=ok 32=ok -- "$DEPTH" "$PYPGX_ROW" "$CYRIUS_ROW"
cyp cyrius-ran cyrius 0 0 0 21=ok -- "$DEPTH" "$CYRIUS_ROW"
cyp pypgx-ran pypgx 0 0 0 32=ok -- "$DEPTH" "$PYPGX_ROW"
cyp resumed pypgx,cyrius 0 0 0 21=ok 32=ok -- 'PGX:CYP2D6_DEPTH 0 1 0 0 0' 'PGX:PYPGX 0 1 0 0 0' 'PGX:CYRIUS 0 1 0 0 0'
cyp resumed-after-install pypgx,cyrius 0 0 0 21=ok 32=ok -- 'PGX:CYP2D6_DEPTH 0 1 0 0 0' 'PGX:PYPGX 0 1 0 0 0' "$CYRIUS_ROW"
cyp never-started pypgx,cyrius 3 3 1 "21=not finished" "32=not finished" -- "$DEPTH" 'PGX:PYPGX 0 0 0 0 1' 'PGX:CYRIUS 0 0 0 0 0'
cyp never-started-alone cyrius 3 3 1 "21=not finished" -- 'PGX:CYP2D6_DEPTH 0 0 0 0 1' 'PGX:CYRIUS 0 0 0 0 0'
# Nothing was cut off: step 21 still did not finish. pipeline_results_whole asks only for a step with a part of its
# result, and a step without any task has none, whichever step it is.
cyp never-started-no-cut pypgx,cyrius 3 3 0 "21=not finished" 32=ok -- "$DEPTH" "$PYPGX_ROW" 'PGX:CYRIUS 0 0 0 0 0'
cyp broken-install pypgx,cyrius 3 3 1 21=failed 32=ok -- "$DEPTH" "$PYPGX_ROW" 'PGX:CYRIUS 0 0 1 0 0'
[ "$CYP" -eq 9 ] || fail "ran ${CYP} of 9 cases of steps 21 and 32"

[ "$MISSES" -eq 0 ] || fail "${MISSES} result(s) above are wrong"
echo "After a failed pipeline each step is recorded from its own processes: completed and cached steps are ok and current in the reports, and only a step that did not finish is stale."
