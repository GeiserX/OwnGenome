#!/usr/bin/env bash
# What process_status.tsv says when a run ends early. A task succeeds before
# its results are copied. An aborted Nextflow does not wait for the copies, so
# the table must not count that task as succeeded. A real Nextflow runs a small
# pipeline with conf/base.config and with main.nf's own writer of the table:
#
#   good     every task ends well               -> succeeded, not aborted
#   killed   a task is killed on both attempts  -> no abort: the other task
#            succeeded and its result is whole
#   outside  an error outside every task aborts -> the other task is unfinished
#   resume   the same launch folder again       -> that task comes from the cache
#            and its result is copied again. That needs overwrite, which is off
#            in a resumed run by default: each publishDir line must set it
#   unknown  Nextflow has no session to ask     -> a table, all unfinished
#
# Beside the table, process_input.tsv says what each sample started from, and
# whether it has a gVCF. A stub run of main.nf itself, with a row of each kind,
# compares that with ch_gvcf: TRAITS_SITES gets a task for each sample in it, and
# main.nf says "traits skipped" for each of the others.
#
# Needs nextflow, no Docker. Without it the test says SKIP; nextflow.yml runs it
# with ABORT_TABLE_REQUIRE=1, where that is a failure.
#
# Run: bash tests/test_abort_table_nf.sh [CHECKOUT]
set -euo pipefail

REPO=$(cd "${1:-$(dirname "$0")/..}" && pwd)
if ! command -v nextflow > /dev/null; then
  if [ -n "${ABORT_TABLE_REQUIRE:-}" ]; then echo "FAIL: nextflow is not on PATH" >&2; exit 1; fi
  echo "SKIP: nextflow is not on PATH"
  exit 0
fi
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
export NXF_ANSI_LOG=false
FAILS=0

cat > "${WORK}/main.nf" << EOF
params.case = 'good'
process DONE {
    publishDir params.outdir, mode: 'copy', overwrite: true
    output:
    path 'result'
    script:
    'head -c 300000000 /dev/zero > result'
}
process OTHER {
    input:
    path result
    output:
    val true
    script:
    "[ \${params.case} != killed ] || exit 137"
}
workflow {
    DONE()
    OTHER(DONE.out)
    if (params.case == 'outside') {
        // After OTHER, so that Nextflow has counted DONE as succeeded.
        OTHER.out.map { _r -> throw new IllegalStateException('outside every task') }
    }
    def run_info = workflow
    def status_file = file("\${workflow.launchDir}/process_status.tsv")
    def samplesheet_rows = [[sample: 'A', fastq_1: 'x'], [sample: 'B', bam: 'x', vcf: 'x'], [sample: 'C', cram: 'x'], [sample: 'D', vcf: 'x'], [sample: 'E', vcf: 'x', gvcf: 'x']]
$(sed -n -e '/^    def write_whole = /,/^    }/p' -e '/^    def input_file  = /,/^    }/p' "${REPO}/main.nf")
    run_info.onComplete {
$(sed -n "/^ *write_whole\.call(status_file, /,/^ *write_whole\.call(input_file, /p" "${REPO}/main.nf")
    }
}
EOF
grep -q 'write_whole.call(status_file, ' "${WORK}/main.nf" || { echo "FAIL: main.nf no longer writes process_status.tsv as this test reads it"; exit 1; }
sed 's/nextflow\.Global\.session\./(null)./' "${WORK}/main.nf" > "${WORK}/unknown.nf"
grep -q '(null)\.' "${WORK}/unknown.nf" || { echo "FAIL: main.nf no longer asks nextflow.Global.session"; exit 1; }
cat > "${WORK}/test.config" << EOF
params.max_cpus = 1
params.max_memory = '1.GB'
params.max_time = '1.h'
includeConfig '${REPO}/conf/base.config'
EOF

run() {  # run FOLDER CASE [OPTION...]: the exit status goes to FOLDER/rc
  local dir="${WORK}/$1" case=$2 rc=0
  shift 2
  mkdir -p "$dir"
  (cd "$dir" && nextflow run "${WORK}/${SCRIPT:-main.nf}" -c "${WORK}/test.config" --outdir "${dir}/out" --case "$case" "$@") > "${dir}/log" 2>&1 || rc=$?
  echo "$rc" > "${dir}/rc"
}
check() {  # check FOLDER WHAT COMMAND...
  local dir=$1 what=$2
  shift 2
  if "$@"; then echo "PASS ${dir}: ${what}"
  else FAILS=$((FAILS + 1)); echo "FAIL ${dir}: ${what}"; tail -n 12 "${WORK}/${dir}/log" "${WORK}/${dir}/process_status.tsv" | sed 's/^/  | /'; fi
}
rc() { [ "$(cat "${WORK}/$1/rc")" -eq "$2" ]; }
aborted() { grep -q ' - Session aborted -- Cause: ' "${WORK}/$1/.nextflow.log"; }
not_aborted() { ! aborted "$1"; }
row() { [ "$(awk -F'\t' '$1 == "DONE" {print $2, $3, $4, $5, $6}' "${WORK}/$1/process_status.tsv")" = "$2" ]; }
inputs() {  # after the table, or og takes it for an earlier run's
  [ "$(tr '\t\n' ' ,' < "${WORK}/$1/process_input.tsv")" = "sample input gvcf,A fastq yes,B bam no,C cram yes,D vcf no,E vcf yes," ] &&
    [ ! "${WORK}/$1/process_status.tsv" -nt "${WORK}/$1/process_input.tsv" ]
}
# A reader that has an older file open, here a second name of it, never sees a part of the new one in it.
in_one_rename() { [ "$(cat "${WORK}/$1/older.status" "${WORK}/$1/older.input")" = $'older\nolder' ] && [ ! -e "${WORK}/$1/.process_status.tsv.part" ] && [ ! -e "${WORK}/$1/.process_input.tsv.part" ]; }
whole() { [ "$(wc -c < "${WORK}/$1/out/result")" -eq 300000000 ]; }

none=$(grep -rn 'publishDir *[{"]' "${REPO}/modules" --include '*.nf' | grep -v 'overwrite: ') || none=""
if [ -z "$none" ]; then echo "PASS modules: each publishDir line sets overwrite"
else FAILS=$((FAILS + 1)); echo "FAIL modules: publishDir without overwrite: ${none}"; fi

mkdir "${WORK}/good"
for f in status input; do echo older > "${WORK}/good/older.${f}"; ln "${WORK}/good/older.${f}" "${WORK}/good/process_${f}.tsv"; done
run good good
run killed killed & run outside outside & wait
check good "exit 0" rc good 0
check good "the task succeeded" row good "1 0 0 0 0"
check good "each sample has the input it started from" inputs good
check good "each file gets its name when it is whole" in_one_rename good
check killed "exit 1" rc killed 1
check killed "the task was tried twice" grep -q 'Re-submitted process > OTHER' "${WORK}/killed/log"
check killed "Nextflow does not abort" not_aborted killed
check killed "the other task succeeded" row killed "1 0 0 0 0"
check killed "its result is whole" whole killed
check outside "exit 1" rc outside 1
check outside "Nextflow aborts" aborted outside
check outside "the task that succeeded counts as unfinished" row outside "0 0 0 0 1"
check outside "each sample has the input it started from" inputs outside
run outside good -resume & SCRIPT=unknown.nf run unknown good & wait
check outside "the next run ends well" rc outside 0
check outside "it takes the task from the cache" row outside "0 1 0 0 0"
check outside "the result is whole" whole outside
check unknown "a good run without that answer still writes the table" row unknown "0 0 0 0 1"

A="${REPO}/assets/stub" BAM="${REPO}/assets/stub/sample.bam,${REPO}/assets/stub/sample.bam.bai"
CRAM="${A}/sample.cram,${A}/sample.cram.crai" VCF="${A}/sample.vcf.gz,${A}/sample.vcf.gz.tbi" GVCF="${A}/sample.g.vcf.gz,${A}/sample.g.vcf.gz.tbi"
mkdir "${WORK}/rows"
cat > "${WORK}/rows/sheet.csv" << EOF
sample,sex,fastq_1,fastq_2,bam,bam_index,cram,crai,vcf,vcf_index,gvcf,gvcf_index
fastq,male,${A}/sample_R1.fastq.gz,${A}/sample_R2.fastq.gz,,,,,,,,
bam,male,,,${BAM},,,,,,
cram,male,,,,,${CRAM},,,,
bam_vcf,male,,,${BAM},,,${VCF},,
cram_vcf,male,,,,,${CRAM},${VCF},,
bam_gvcf,male,,,${BAM},,,${VCF},${GVCF}
vcf,male,,,,,,,${VCF},,
gvcf,male,,,,,,,${VCF},${GVCF}
EOF
rc=0
(cd "${WORK}/rows" && nextflow run "${REPO}/main.nf" -profile test -stub --tools traits --input sheet.csv --outdir out) > "${WORK}/rows/log" 2>&1 || rc=$?
echo "$rc" > "${WORK}/rows/rc"
said() { awk -F'\t' -v g="$1" 'NR > 1 && $3 == g { print $1 }' "${WORK}/rows/process_input.tsv" | sort | paste -sd' ' -; }
skipped() { sed -nE 's/.*traits skipped for ([a-z_]+):.*/\1/p' "${WORK}/rows/log" | sort -u | paste -sd' ' -; }
no_gvcf() { [ "$(said no)" = "bam_vcf cram_vcf vcf" ] && [ "$(skipped)" = "$(said no)" ]; }
has_gvcf() {
  [ "$(said yes)" = "bam bam_gvcf cram fastq gvcf" ] &&
    [ "$(awk -F'\t' '$1 == "TRAITS_SITES" { print $2 + $3 }' "${WORK}/rows/process_status.tsv")" -eq 5 ]
}
check rows "exit 0" rc rows 0
# A prebuilt ordinary index cannot turn a failed precheck into completed
# recovery. Even a companion with pair proof cannot enter the call channel.
mkdir "$WORK/conflict"
touch "$WORK/conflict/prebuilt.sr.mmi"
cat > "$WORK/conflict/input.csv" << EOF
sample,sex,bam,bam_index,vcf,vcf_index,gvcf,gvcf_index
stub_realign,male,$BAM,$VCF,$GVCF
EOF
rc=0
(cd "$WORK/conflict" && nextflow run "$REPO/main.nf" -profile test -stub --tools traits \
  --input input.csv --outdir out --minimap2_index prebuilt.sr.mmi) > "$WORK/conflict/log" 2>&1 || rc=$?
echo "$rc" > "$WORK/conflict/rc"
check conflict "companion conflict stops the run" rc conflict 1
check conflict "the diagnostic identifies the conflict" grep -q 'unverified alignment' "$WORK/conflict/log"
check conflict "precheck left the sample pending" grep -q $'\tstub_realign\tpending\t' "$WORK/conflict/alignment-route.tsv"
# shellcheck disable=SC2016  # awk field references
check conflict "no extraction, calls or publication" awk -F'\t' '
    $1 ~ /ALIGNMENT_PRECHECK$/ {seen++}
    $1 ~ /(GVCF_PRECHECK|VCF_PRECHECK|RECOVER_READS|DEEPVARIANT|PUBLISH_REALIGN)$/ && $2+$3+$4+$5+$6 {bad=1}
    END {exit (!seen || bad)}' "$WORK/conflict/process_status.tsv"
check rows "the record says no gVCF for the samples that main.nf skips for that" no_gvcf
check rows "it says yes for as many as ch_gvcf holds" has_gvcf
echo
if [ "$FAILS" -ne 0 ]; then echo "${FAILS} check(s) failed."; exit 1; fi
echo "All checks passed."
