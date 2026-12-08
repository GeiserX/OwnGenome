#!/usr/bin/env bash
# The sex is optional for every sample, and both ways of running OwnGenome
# treat it the same: run-all.sh passes an empty sex, and main.nf infers it,
# SEX_INFER from a VCF, SEX_FROM_COVERAGE from the BAM index of a FASTQ or
# BAM row it calls, before DeepVariant (docs/33-sample-qc.md).
#
# Cases, with run-all.sh under env -i and the fakes of scripts/ci/fake-docker
# first on PATH (no Docker, no Java):
#   VCF alone, no sex                -> runs: the samplesheet's sex is empty,
#                                       and nextflow starts
#   VCF alone, a nextflow option
#     where the sex would be         -> the same, and the option reaches nextflow
#   FASTQ, no sex                    -> runs: an empty sex, nextflow starts
#   BAM, no sex                      -> the same
#   VCF alone, sex 'Male'            -> runs as male (any case, as main.nf)
#   VCF alone, sex 'Mal'             -> exit 2: the sex is male or female
# With NEXTFLOW set to a real nextflow (the Nextflow workflow sets it), main.nf
# -stub runs on the samplesheet run-all.sh wrote for the first case: it ends
# well, publishes qc/<id>_sex.tsv, and HTML_REPORT stages it and reports the
# declared sex (none; then male for the same row with a sex). On the FASTQ
# and BAM samplesheets run-all.sh wrote, it ends well with the sex unknown
# (the stub's indexcov cannot tell): DeepVariant calls diploid, and
# qc/<id>_sex.tsv says the sex came from the BAM index. A BAM whose stub
# indexcov reads male (".stub-male." in its name) is called haploid on chrX
# and chrY, with the inferred sex in qc/<id>_sex.tsv.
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
if [ "$(sheet_sex f1)" = "[]" ] && started_nextflow && grep -q "NOTE: no sex given: the pipeline infers it from the BAM index" "${WORK}/f1.out"; then
  pass "a FASTQ sample without a sex runs, with an empty sex in the samplesheet"
else fail "a FASTQ sample without a sex runs (rc ${RC}, sex $(sheet_sex f1))" "${WORK}/f1.out"; fi

# 4. BAM, no sex
mkdir -p "${G}/b1/aligned"; printf 'bam\n' > "${G}/b1/aligned/b1_sorted.bam"; printf 'bai\n' > "${G}/b1/aligned/b1_sorted.bam.bai"
run b1
if [ "$(sheet_sex b1)" = "[]" ] && started_nextflow; then
  pass "a BAM sample without a sex runs, with an empty sex in the samplesheet"
else fail "a BAM sample without a sex runs (rc ${RC}, sex $(sheet_sex b1))" "${WORK}/b1.out"; fi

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
  # nfstub NAME SHEET: main.nf -stub on SHEET; output in WORK/NAME.out, results in WORK/NAME-out, rc in NF_RC.
  nfstub() {
    NF_RC=0
    (cd "$REPO" && "$NEXTFLOW" run main.nf -profile test -stub -ansi-log false --input "$2" --outdir "${WORK}/$1-out" \
      -work-dir "${WORK}/$1-work") > "${WORK}/$1.out" 2>&1 || NF_RC=$?
  }
  # ploidy NAME ID: the ploidy DeepVariant's stub printed for sample ID
  ploidy() {
    local f
    grep -rl 'run_deepvariant ploidy' --include=.command.sh "${WORK}/$1-work" 2>/dev/null | while IFS= read -r f; do
      if grep -q "> $2.vcf.gz" "$f"; then sed -n 's/.*run_deepvariant ploidy: \(.*\)"$/\1/p' "$f"; fi
    done
  }
  qc_sex() { awk -F'\t' -v k="$3" '$1 == k { print $2 }' "${WORK}/$1-out/$2/qc/$2_sex.tsv" 2>/dev/null; }
  for s in f1 b1; do
    nfstub "nf-$s" "${G}/${s}/nextflow/samplesheet.csv"
    if [ "$NF_RC" -eq 0 ] && [ "$(qc_sex "nf-$s" "$s" sex_evidence)" = bam_index ] \
      && [ "$(qc_sex "nf-$s" "$s" sex_from)" = unknown ] && [ "$(ploidy "nf-$s" "$s")" = diploid ]; then
      pass "main.nf runs the ${s} samplesheet run-all.sh wrote: sex unknown from the BAM index, DeepVariant diploid"
    else fail "main.nf runs the ${s} samplesheet run-all.sh wrote (rc ${NF_RC}, ploidy '$(ploidy "nf-$s" "$s")')" "${WORK}/nf-$s.out"; fi
  done
  mkdir -p "${G}/b2"; printf 'bam\n' > "${G}/b2/b2.stub-male.bam"; printf 'bai\n' > "${G}/b2/b2.stub-male.bam.bai"
  printf 'sample,fastq_1,fastq_2,bam,bam_index,vcf,vcf_index,sex\nb2,,,%s,%s,,,\n' \
    "${G}/b2/b2.stub-male.bam" "${G}/b2/b2.stub-male.bam.bai" > "${WORK}/b2.csv"
  nfstub nf-b2 "${WORK}/b2.csv"
  if [ "$NF_RC" -eq 0 ] && [ "$(qc_sex nf-b2 b2 sex)" = male ] && [ "$(qc_sex nf-b2 b2 sex_from)" = inferred ] \
    && [ "$(ploidy nf-b2 b2)" = "chrX and chrY haploid" ] && grep -qx 'declared_sex=' "${WORK}/nf-b2-out/b2/b2_report.html" \
    && find "${WORK}/nf-b2-work" -path '*/layout/b2/qc/b2_sex.tsv' | grep -q .; then
    pass "a BAM whose index reads male is called haploid on chrX and chrY, and the report shows no declared sex"
  else fail "a BAM whose index reads male is called as male (rc ${NF_RC}, ploidy '$(ploidy nf-b2 b2)')" "${WORK}/nf-b2.out"; fi
else
  echo "SKIP main.nf: set NEXTFLOW to a nextflow to run the stub cases"
fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} case(s) failed"; exit 1; }
echo "The sex is optional for every sample, and run-all.sh and main.nf agree."
