#!/usr/bin/env bash
# --medications is one person's list of drugs. Each CPIC_LOOKUP task used to
# get it, so in a run of more than one sample every person with a callable
# CYP2D6 could be phenoconverted by drugs only one of them takes. The test
# profile's samplesheet has four samples. With -preview (no task runs) it
# checks that:
#   - --medications without --medications_sample stops the run and asks for it;
#   - a --medications_sample that is not in the samplesheet stops the run;
#   - a --medications_sample from the samplesheet passes.
#
# Needs nextflow on PATH. The Guard unit-test job has none, so there it says
# SKIP; nextflow.yml runs it with MEDICATIONS_SAMPLE_REQUIRE=1, where a
# missing nextflow is a failure.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v nextflow > /dev/null 2>&1; then
  if [ "${MEDICATIONS_SAMPLE_REQUIRE:-}" = 1 ]; then
    echo "FAIL: nextflow is not on PATH and MEDICATIONS_SAMPLE_REQUIRE=1"; exit 1
  fi
  echo "SKIP: nextflow is not on PATH (nextflow.yml runs this test)"; exit 0
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
# A synthetic list: no one's medications.
printf 'paroxetine 20 mg\n' > "${WORK}/medications.txt"
fails=0

# preview NAME ARGS...: a -preview run of the test profile with the list; sets rc.
preview() {
  local name=$1; shift
  rc=0
  (cd "$REPO" && nextflow -q run main.nf -profile test -stub -preview -ansi-log false \
    -work-dir "${WORK}/work-${name}" --outdir "${WORK}/out-${name}" \
    --tools pharmcat,cpic --medications "${WORK}/medications.txt" "$@") > "${WORK}/${name}.log" 2>&1 || rc=$?
}

preview unnamed
if [ "$rc" -ne 0 ] && grep -q -- '--medications_sample' "${WORK}/unnamed.log"; then
  echo "PASS: four samples and no --medications_sample stop the run"
else
  cat "${WORK}/unnamed.log"; echo "FAIL: four samples and no --medications_sample: exit ${rc}"; fails=$((fails + 1))
fi

preview unknown --medications_sample not_a_sample
if [ "$rc" -ne 0 ] && grep -q 'not_a_sample is not a sample' "${WORK}/unknown.log"; then
  echo "PASS: a --medications_sample not in the samplesheet stops the run"
else
  cat "${WORK}/unknown.log"; echo "FAIL: --medications_sample not_a_sample: exit ${rc}"; fails=$((fails + 1))
fi

preview named --medications_sample stub_bam
if [ "$rc" -eq 0 ]; then
  echo "PASS: --medications_sample stub_bam passes"
else
  cat "${WORK}/named.log"; echo "FAIL: --medications_sample stub_bam: exit ${rc}"; fails=$((fails + 1))
fi

[ "$fails" -eq 0 ]
