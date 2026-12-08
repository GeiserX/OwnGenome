#!/usr/bin/env bash
# In a Nextflow run of two samples or more, SAMPLE_QC must take each
# sample's sex from that sample's own SOMALIER_RELATE table and the pairs
# from the cohort's SOMALIER_RELATE_COHORT table. In the cohort table
# somalier checks chrY only when more than 5 samples, or more than a tenth
# of them, have chrY reads, so a sample with a heterozygous chrX and chrY
# reads can read as plain female there and as an aneuploidy on its own
# (`og qc sample` on both tables: rust/crates/og-summary/src/qc/tests.rs,
# a_cohort_run_takes_the_sex_from_the_sample_alone).
#
# A stub run (the stubs only touch files) of sample_qc on the test profile's
# samplesheet, whose four rows each reach a BAM, checks the binding of every
# SAMPLE_QC task:
#   - it stages <id>.samples.tsv, which lists that sample only (each
#     SOMALIER_RELATE stub lists the .somalier files it was given), and no
#     cohort somalier.samples.tsv;
#   - it stages somalier.pairs.tsv from the SOMALIER_RELATE_COHORT task, so
#     the pairs still cover every sample of the run.
#
# Needs nextflow on PATH. The Guard unit-test job has none, so there it says
# SKIP; nextflow.yml runs it with SAMPLE_QC_SEX_REQUIRE=1, where a missing
# nextflow is a failure.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v nextflow > /dev/null 2>&1; then
  if [ "${SAMPLE_QC_SEX_REQUIRE:-}" = 1 ]; then
    echo "FAIL: nextflow is not on PATH and SAMPLE_QC_SEX_REQUIRE=1"; exit 1
  fi
  echo "SKIP: nextflow is not on PATH (nextflow.yml runs this test)"; exit 0
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
DB="${REPO}/assets/stub/db"
fails=0

rc=0
(cd "$REPO" && nextflow -q run main.nf -profile test -stub -ansi-log false \
  -work-dir "${WORK}/work" --outdir "${WORK}/out" --tools sample_qc \
  --somalier_sites "${DB}/somalier_sites.vcf.gz" --verifybamid2_panel "${DB}/verifybamid2_panel") \
  > "${WORK}/stub.log" 2>&1 || rc=$?
if [ "$rc" -ne 0 ]; then
  cat "${WORK}/stub.log"; echo "FAIL: stub run of sample_qc: exit ${rc}"; exit 1
fi

# task_of NAME FILE: whether the task folder that FILE (a staged link) points
# into is a task of process NAME (its .command.run names it).
task_of() {
  local target
  target=$(readlink -f "$2") || return 1
  grep -qE "^### name: '?([A-Za-z_]+:)*${1}('| |\$)" "$(dirname "$target")/.command.run"
}

tasks=0 bad=0
while IFS= read -r run; do
  grep -qE "^### name: '?([A-Za-z_]+:)*SAMPLE_QC('| |\$)" "$run" || continue
  dir=$(dirname "$run")
  id=$(find "$dir" -maxdepth 1 -name '*_sample_qc.tsv' -exec basename {} _sample_qc.tsv \;)
  tasks=$((tasks + 1))
  own="${dir}/${id}.samples.tsv"
  if [ ! -e "$own" ]; then
    echo "FAIL: the SAMPLE_QC task of ${id} does not stage ${id}.samples.tsv"; bad=1; continue
  fi
  rows=$(awk -F'\t' '!/^#/ { print $2 }' "$own" | tr '\n' ' ')
  [ "$rows" = "${id} " ] || { echo "FAIL: ${id}.samples.tsv of ${id} lists '${rows}', want ${id} alone"; bad=1; }
  task_of SOMALIER_RELATE "$own" \
    || { echo "FAIL: ${id}.samples.tsv of ${id} is not from its SOMALIER_RELATE task"; bad=1; }
  [ ! -e "${dir}/somalier.samples.tsv" ] \
    || { echo "FAIL: the SAMPLE_QC task of ${id} stages the cohort's somalier.samples.tsv"; bad=1; }
  if [ -e "${dir}/somalier.pairs.tsv" ] && task_of SOMALIER_RELATE_COHORT "${dir}/somalier.pairs.tsv"; then
    :
  else
    echo "FAIL: the SAMPLE_QC task of ${id} does not stage the cohort's somalier.pairs.tsv"; bad=1
  fi
done < <(find "${WORK}/work" -name .command.run)
echo "SAMPLE_QC tasks: ${tasks}"
if [ "$bad" -eq 0 ] && [ "$tasks" -ge 2 ]; then
  echo "PASS: each SAMPLE_QC task reads its own sample's sex table and the cohort's pairs"
else
  [ "$tasks" -ge 2 ] || echo "FAIL: want two or more SAMPLE_QC tasks, got ${tasks}"
  fails=$((fails + 1))
fi

[ "$fails" -eq 0 ]
