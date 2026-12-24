#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# scripts/16-indexcov.sh: the sex comes from the chrX and chrY copy numbers of
# the .ped (og qc infer-sex), and a declared sex they do not fit stops the step.
#
# goleft writes "#family_id sample_id paternal_id maternal_id sex phenotype
# CNchrX CNchrY ...". Its sex column is CNchrX rounded, so 45,X read as male and
# 47,XXY as female, and a slice of the genome read as either.
#
# A fake `docker` on PATH stands in for goleft and writes a synthetic .ped, so
# the real script runs end to end without containers. It runs the step's og
# with the host's bin/og, so the test needs og built (the og-musl job of
# guard.yml sets OG_REQUIRED) and is skipped otherwise.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! "${REPO}/bin/og" version > /dev/null 2>&1; then
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: og is not built (scripts/setup.sh --og)"; exit 1; fi
  echo "[SKIP] og is not built for this machine, and step 16 runs it (scripts/setup.sh --og): the og-musl job of guard.yml runs this test"
  exit 0
fi
export REPO
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# Fake docker: finds --directory /genome/<...> and writes $FAKE_PED there.
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
dir=""
args=("$@")
for i in "${!args[@]}"; do
  if [ "${args[i]}" = /pgp-bin/og ]; then
    args=("${args[@]:i + 1}")
    exec "${REPO}/bin/og" "${args[@]/#\/genome\//${GENOME_DIR}/}"
  fi
done
while [ $# -gt 0 ]; do
  if [ "$1" = "--directory" ]; then dir=$2; fi
  last=$1
  shift
done
[ -n "$dir" ] || { echo "fake docker: no --directory" >&2; exit 1; }
[ "$last" = "${EXPECT_BAM:-/genome/S1/aligned/S1_sorted.bam}" ] || { echo "fake docker: wrong BAM: $last" >&2; exit 1; }
host="${GENOME_DIR}${dir#/genome}"
mkdir -p "$host"
printf '%b' "$FAKE_PED" > "${host}/$(basename "$host")-indexcov.ped"
FAKE
chmod +x "${WORK}/bin/docker"

GD="${WORK}/genome"
mkdir -p "${GD}/S1/aligned"
: > "${GD}/S1/aligned/S1_sorted.bam"
: > "${GD}/S1/aligned/S1_sorted.bam.bai"

# Header and row shape as goleft 0.2.6 writes them for a single BAM (checked on HG002).
HEADER='#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.hi\tbins.in\tslope\tp.out\tmapped\tunmapped\n'
MALE_ROW='unknown\tS1_sorted\t-9\t-9\t1\t-9\t0.98\t0.90\t18602\t9291\t3053\t156808\t116.794\t0.12\t1233859871\t16089193\n'
FEMALE_ROW='unknown\tS1_sorted\t-9\t-9\t2\t-9\t1.97\t0.01\t18602\t9291\t3053\t156808\t116.794\t0.12\t1233859871\t16089193\n'

# run_case <ped content> [declared sex]; sets OUT and RC
run_case() {
  local ped=$1; shift
  set +e
  OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" FAKE_PED="$ped" bash "${REPO}/scripts/16-indexcov.sh" S1 "$@" 2>&1)
  RC=$?
  set -e
}

run_case "${HEADER}${MALE_ROW}"
if [ "$RC" -eq 0 ] && grep -q 'Predicted sex: male' <<<"$OUT"; then
  pass "one X and one Y print male"
else
  fail "one X and one Y did not print male (rc=${RC}): $(grep -i 'sex' <<<"$OUT" | tr '\n' '|')"
fi

run_case "${HEADER}${FEMALE_ROW}"
if [ "$RC" -eq 0 ] && grep -q 'Predicted sex: female' <<<"$OUT"; then
  pass "two X and no Y print female"
else
  fail "two X and no Y did not print female (rc=${RC}): $(grep -i 'sex' <<<"$OUT" | tr '\n' '|')"
fi

run_case "${HEADER}${MALE_ROW}" female
if [ "$RC" -ne 0 ] && grep -q 'declared female, inferred male' <<<"$OUT"; then
  pass "declared female vs inferred male exits non-zero naming both"
else
  fail "declared female vs inferred male: rc=${RC}, output: $(tail -3 <<<"$OUT" | tr '\n' '|')"
fi

run_case "${HEADER}${MALE_ROW}" male
if [ "$RC" -eq 0 ] && grep -q 'Sex check: OK' <<<"$OUT"; then
  pass "declared male vs inferred male passes"
else
  fail "declared male vs inferred male: rc=${RC}"
fi

# expect NAME WANT_RC REGEX: the last run_case exited WANT_RC and its output has REGEX.
expect() {
  if [ "$RC" -eq "$2" ] && grep -Eq "$3" <<<"$OUT"; then pass "$1"; else fail "$1: rc=${RC}, output: $(tail -8 <<<"$OUT" | tr '\n' '|')"; fi
}
# row GOLEFT_SEX CNX CNY [BINS]: a .ped with those copy numbers.
row() { printf '%s' "${HEADER}unknown\\tS1_sorted\\t-9\\t-9\\t$1\\t-9\\t$2\\t$3\\t${4:-18602\\t9291\\t3053\\t156808}\\t116.794\\t0.12\\t1\\t1\\n"; }
# goleft's own column says male for 45,X and female for 47,XXY.
run_case "$(row 1 1.01 0.00)" male
expect "45,X declared male stops, as unknown" 1 'declared male, inferred unknown'
run_case "$(row 1 1.01 0.00)" female
expect "45,X declared female stops, as unknown" 1 'declared female, inferred unknown'
run_case "$(row 2 1.98 0.97)" female
expect "47,XXY declared female stops, as unknown" 1 'declared female, inferred unknown'
run_case "$(row 2 1.98 0.97)"
expect "47,XXY with no declared sex is only reported" 0 'Predicted sex: unknown .*47,XXY'
run_case "$(row 1 1.00 1.95)" male
expect "47,XYY declared male passes" 0 'Sex check: OK'
expect "47,XYY prints the reason" 0 'Predicted sex: male \(one chrX and about two chrY: this fits 47,XYY, and only a karyotype can confirm it'
run_case "$(row 1 1.00 1.95)" female
expect "47,XYY declared female stops" 1 'declared female, inferred male'
run_case "$(row 2 2.00 2.00)" male
expect "48,XXYY declared male stops, as unknown" 1 'declared male, inferred unknown'
run_case "$(row 2 1.00 1.00)" male
expect "goleft's own sex column is not read" 0 'Sex check: OK'
run_case "$(row 2 1.95 1.90 '10\t5\t0\t900')" male
expect "a slice does not check the declared sex, and says so" 0 'WARNING: the declared sex \(male\) is not checked: the BAM is not a whole genome'
run_case "${HEADER}${MALE_ROW}${FEMALE_ROW}" male
expect "a .ped of two samples is refused" 1 'holds 2 samples \(S1_sorted, S1_sorted\)'

mkdir -p "${GD}/S1/aligned_longread"
: > "${GD}/S1/aligned_longread/S1_sorted.bam"
: > "${GD}/S1/aligned_longread/S1_sorted.bam.bai"
ALIGN_DIR=aligned_longread EXPECT_BAM=/genome/S1/aligned_longread/S1_sorted.bam run_case "${HEADER}${MALE_ROW}" male
if [ "$RC" -eq 0 ] && grep -q 'Sex check: OK' <<<"$OUT"; then
  pass "ALIGN_DIR sends the long-read BAM to indexcov"
else
  fail "ALIGN_DIR did not select the long-read BAM: rc=${RC}, output: ${OUT}"
fi

set +e
OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" FAKE_PED="${HEADER}${MALE_ROW}" SEX_CHECK=warn \
  bash "${REPO}/scripts/16-indexcov.sh" S1 female 2>&1)
RC=$?
set -e
if [ "$RC" -eq 0 ] && grep -q 'SEX CHECK MISMATCH' <<<"$OUT"; then
  pass "SEX_CHECK=warn prints the mismatch and exits 0"
else
  fail "SEX_CHECK=warn: rc=${RC}"
fi
# A real difference is named beside a swap: an aneuploidy, or a 46,XY or
# 46,XX difference of sex development, with a clinician and a karyotype.
if grep -q '46,XY or 46,XX difference' <<<"$OUT" && grep -q 'karyotype confirms it' <<<"$OUT"; then
  pass "the mismatch names a difference of sex development and a karyotype"
else
  fail "the mismatch does not name 46,XY or 46,XX differences: ${OUT}"
fi

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
