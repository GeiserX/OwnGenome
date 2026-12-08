#!/usr/bin/env bash
# The sex is optional for a sample that starts from its VCF alone, and both
# ways of running OwnGenome treat it the same: run-all.sh passes an empty
# sex, and main.nf's SEX_INFER reads it from the VCF (docs/33-sample-qc.md).
# A sample that is aligned or called still needs it, on both.
#
# Cases, with run-all.sh under env -i and the fakes of scripts/ci/fake-docker
# first on PATH (no Docker, no Java):
#   VCF alone, no sex                -> runs: the samplesheet's sex is empty,
#                                       and nextflow starts
#   VCF alone, a nextflow option
#     where the sex would be         -> the same, and the option reaches nextflow
#   FASTQ, no sex                    -> exit 2 before nextflow, DeepVariant named
#   BAM, no sex                      -> exit 2 before nextflow
#   VCF alone, sex 'Male'            -> runs as male (any case, as main.nf)
#   VCF alone, sex 'Mal'             -> exit 2: the sex is male or female
# With NEXTFLOW set to a real nextflow (the Nextflow workflow sets it), main.nf
# -stub runs on the samplesheet run-all.sh wrote for the first case: it ends
# well, publishes qc/<id>_sex.tsv, and HTML_REPORT stages it and reports the
# declared sex (none; then male for the same row with a sex); and on the same row as a FASTQ row
# without a sex it stops with the DeepVariant message, as run-all.sh does.
#
#   bash tests/test_sex_optional.sh [RUN_ALL]
#       RUN_ALL defaults to scripts/run-all.sh. The run-all.sh before this
#       change fails the first two cases (it refused any sample without a sex).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
REPO_ROOT=$REPO
# shellcheck source=fake-docker/variant-pair-fixture.bash
. "${REPO}/tests/fake-docker/variant-pair-fixture.bash"
RUN_ALL=${1:-${REPO}/scripts/run-all.sh}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
G="${WORK}/genome" LOG="${WORK}/docker.log" FAILS=0
mkdir -p "${G}/reference"
: > "${G}/reference/GRCh38_no_alt_analysis_set.fasta"

pass() { echo "PASS $1"; }
fail() { FAILS=$((FAILS + 1)); echo "FAIL $1"; [ -z "${2:-}" ] || tail -n 15 "$2" | sed 's/^/  | /'; }
# run SAMPLE [ARGS...]: run-all.sh SAMPLE ARGS; output in WORK/SAMPLE.out, exit code in RC.
run() {
  local s=$1; shift; : > "$LOG"; RC=0
  env -i PATH="${REPO}/scripts/ci/fake-docker:${PATH}" HOME="$WORK" \
    GENOME_DIR="$G" SKIP_VALIDATION=true FAKE_DOCKER_LOG="$LOG" \
    bash "$RUN_ALL" "$s" "$@" > "${WORK}/${s}.out" 2>&1 || RC=$?
}
sheet_sex() { awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "sex") c = i } NR == 2 { print "[" $c "]" }' "${G}/$1/nextflow/samplesheet.csv" 2>/dev/null || echo "(no samplesheet)"; }
started_nextflow() { grep -q '^nextflow :: .* run ' "$LOG"; }

# 1. VCF alone, no sex
seed_fixture_pair "$G" v1; rm -f "${G}/v1/vcf/v1.g.vcf.gz"*
run v1
if [ "$(sheet_sex v1)" = "[]" ] && started_nextflow && grep -q "NOTE: no sex given" "${WORK}/v1.out"; then
  pass "a VCF-only sample without a sex runs, with an empty sex in the samplesheet"
else fail "a VCF-only sample without a sex runs (rc ${RC}, sex $(sheet_sex v1))" "${WORK}/v1.out"; fi

# 2. VCF alone, a nextflow option where the sex would be
seed_fixture_pair "$G" v2; rm -f "${G}/v2/vcf/v2.g.vcf.gz"*
run v2 --max_memory 8.GB
if [ "$(sheet_sex v2)" = "[]" ] && grep -q -- '--max_memory 8.GB' "$LOG"; then
  pass "an option in place of the sex is passed to nextflow, with no sex"
else fail "an option in place of the sex is passed to nextflow (rc ${RC})" "${WORK}/v2.out"; fi

# 3. FASTQ, no sex
mkdir -p "${G}/f1/fastq"; printf '@r\nA\n+\nI\n' | gzip -nc > "${G}/f1/fastq/f1_R1.fastq.gz"; cp "${G}/f1/fastq/f1_R1.fastq.gz" "${G}/f1/fastq/f1_R2.fastq.gz"
run f1
if [ "$RC" -eq 2 ] && ! started_nextflow && grep -q "DeepVariant calls it and needs the sex" "${WORK}/f1.out"; then
  pass "a FASTQ sample without a sex stops before nextflow"
else fail "a FASTQ sample without a sex stops before nextflow (rc ${RC})" "${WORK}/f1.out"; fi

# 4. BAM, no sex
mkdir -p "${G}/b1/aligned"; printf 'bam\n' > "${G}/b1/aligned/b1_sorted.bam"; printf 'bai\n' > "${G}/b1/aligned/b1_sorted.bam.bai"
run b1
if [ "$RC" -eq 2 ] && ! started_nextflow && grep -q "starts from a BAM: DeepVariant calls it" "${WORK}/b1.out"; then
  pass "a BAM sample without a sex stops before nextflow"
else fail "a BAM sample without a sex stops before nextflow (rc ${RC})" "${WORK}/b1.out"; fi

# 5. The sex in any case, as main.nf reads it; a word that is no sex is refused
seed_fixture_pair "$G" v3; rm -f "${G}/v3/vcf/v3.g.vcf.gz"*
run v3 Male
if [ "$(sheet_sex v3)" = "[male]" ] && started_nextflow; then pass "'Male' is read as male, as main.nf reads it"
else fail "'Male' is read as male (rc ${RC}, sex $(sheet_sex v3))" "${WORK}/v3.out"; fi
run v3 Mal
if [ "$RC" -eq 2 ] && grep -q "sex must be 'male' or 'female'" "${WORK}/v3.out"; then pass "'Mal' is refused"
else fail "'Mal' is refused (rc ${RC})" "${WORK}/v3.out"; fi

# main.nf on the same rows, when a real nextflow is given
if [ -n "${NEXTFLOW:-}" ]; then
  sheet="${WORK}/vcf_only.csv"
  cp "${G}/v1/nextflow/samplesheet.csv" "$sheet"
  out="${WORK}/nf-out" nf_rc=0
  (cd "$REPO" && "$NEXTFLOW" run main.nf -profile test -stub -ansi-log false --input "$sheet" --outdir "$out" \
    -work-dir "${WORK}/nf-work") > "${WORK}/nf.out" 2>&1 || nf_rc=$?
  if [ "$nf_rc" -eq 0 ] && grep -qx $'sex_from\tunknown' "${out}/v1/qc/v1_sex.tsv" 2>/dev/null; then
    pass "main.nf runs the samplesheet run-all.sh wrote and publishes qc/v1_sex.tsv"
  else fail "main.nf runs the samplesheet run-all.sh wrote (rc ${nf_rc})" "${WORK}/nf.out"; fi
  # HTML_REPORT links the table where og summary collect reads it (qc/), and
  # hands og report render the declared sex, never the inferred one.
  if find "${WORK}/nf-work" -path '*/layout/v1/qc/v1_sex.tsv' 2>/dev/null | grep -q . \
    && grep -qx 'declared_sex=' "${out}/v1/v1_report.html" 2>/dev/null; then
    pass "HTML_REPORT stages qc/v1_sex.tsv and reports no declared sex"
  else fail "HTML_REPORT stages qc/v1_sex.tsv and reports no declared sex" "${WORK}/nf.out"; fi
  # A VCF-only row with a sex: the report's declared sex is the given one.
  given="${WORK}/vcf_male.csv" nf_rc=0
  awk -F, -v OFS=, 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "sex") c = i } NR == 2 { $c = "male" } 1' "$sheet" > "$given"
  (cd "$REPO" && "$NEXTFLOW" run main.nf -profile test -stub -ansi-log false --input "$given" --outdir "${WORK}/nf-out3" \
    -work-dir "${WORK}/nf-work3") > "${WORK}/nf3.out" 2>&1 || nf_rc=$?
  if [ "$nf_rc" -eq 0 ] && grep -qx $'declared_sex\tmale' "${WORK}/nf-out3/v1/qc/v1_sex.tsv" 2>/dev/null \
    && grep -qx 'declared_sex=male' "${WORK}/nf-out3/v1/v1_report.html" 2>/dev/null; then
    pass "a VCF-only row's given sex reaches SEX_INFER and the report as declared"
  else fail "a VCF-only row's given sex reaches the report as declared (rc ${nf_rc})" "${WORK}/nf3.out"; fi
  fq="${WORK}/fastq_no_sex.csv"
  printf 'sample,fastq_1,fastq_2,bam,bam_index,vcf,vcf_index,sex\nf1,%s,%s,,,,,\n' \
    "${G}/f1/fastq/f1_R1.fastq.gz" "${G}/f1/fastq/f1_R2.fastq.gz" > "$fq"
  nf_rc=0
  (cd "$REPO" && "$NEXTFLOW" run main.nf -profile test -stub -ansi-log false --input "$fq" --outdir "${WORK}/nf-out2" \
    -work-dir "${WORK}/nf-work2") > "${WORK}/nf2.out" 2>&1 || nf_rc=$?
  if [ "$nf_rc" -ne 0 ] && grep -q "DeepVariant calls this row and needs the sample's sex" "${WORK}/nf2.out"; then
    pass "main.nf stops a FASTQ row without a sex, as run-all.sh does"
  else fail "main.nf stops a FASTQ row without a sex (rc ${nf_rc})" "${WORK}/nf2.out"; fi
else
  echo "SKIP main.nf: set NEXTFLOW to a nextflow to run the stub cases"
fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} case(s) failed"; exit 1; }
echo "The sex is optional for a VCF-only sample, and run-all.sh and main.nf agree."
