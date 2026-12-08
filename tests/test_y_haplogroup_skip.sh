#!/usr/bin/env bash
# Step 37 skips a sample that indexcov does not read as male. A Y haplogroup,
# Y-tree placement, private Y SNP list or chrY BAM left in its folder by an
# earlier run would reach the reports as this sample's result, so the skip
# removes them, as step 45 does for its Y-STR table:
#   ped sex 2 (female)  -> exit 0, "Step 37 skipped", no step 37 output left
#   ped sex 0 (unknown) -> the same
# A male run that its input checks reject leaves the earlier output alone:
#   ped sex 1, a compressed REF_FASTA -> exit 1, every earlier output kept
# No container runs: a fake `docker` on PATH fails the test if called.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
echo "docker called: $*" >&2
exit 99
FAKE
chmod +x "${WORK}/bin/docker"

. "${REPO}/versions.env"
GD="${WORK}/genome"
S="${GD}/S1"
YD="${GD}/reference/yleaf-${YLEAF_DATA_VERSION}/data"
mkdir -p "${S}/aligned" "${S}/indexcov" "${YD}/hg38" "${GD}/reference"
: > "${S}/aligned/S1_sorted.bam"
: > "${S}/aligned/S1_sorted.bam.bai"
: > "${GD}/reference/GRCh38_no_alt_analysis_set.fasta"
echo "chrY 2781480 A G" > "${YD}/hg38/new_positions.txt"

OUTPUTS=(S1_y_haplogroup.txt S1_y_tree.txt S1_y_tree_path.tsv S1_y_private_snps.tsv
  S1_chrY.bam S1_chrY.bam.bai yleaf/S1_sorted/S1_sorted.out)

# expect_cleared <ped sex code> <word the step prints>
expect_cleared() {
  local code=$1 word=$2 f left=()
  printf '#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\nS1\tS1\t-9\t-9\t%s\t-9\n' "$code" \
    > "${S}/indexcov/indexcov-indexcov.ped"
  for f in "${OUTPUTS[@]}"; do
    mkdir -p "$(dirname "${S}/y_haplogroup/${f}")"
    echo "an earlier run" > "${S}/y_haplogroup/${f}"
  done
  set +e
  OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" bash "${REPO}/scripts/37-y-haplogroup.sh" S1 2>&1)
  RC=$?
  set -e
  for f in "${OUTPUTS[@]}"; do
    [ -e "${S}/y_haplogroup/${f}" ] && left+=("$f")
  done
  if [ "$RC" -ne 0 ]; then
    fail "sex ${code}: the step exited ${RC}: $(tail -3 <<<"$OUT" | tr '\n' '|')"
  elif ! grep -q "Step 37 skipped: indexcov infers ${word}" <<<"$OUT"; then
    fail "sex ${code}: no skip line: $(tail -3 <<<"$OUT" | tr '\n' '|')"
  elif [ "${#left[@]}" -gt 0 ]; then
    fail "sex ${code}: an earlier run's output is left: ${left[*]}"
  else
    pass "sex ${code} (${word}): skipped, and no earlier step 37 output is left"
  fi
}

expect_cleared 2 female
expect_cleared 0 unknown

# A male sample whose run stops at the reference check keeps its results.
printf '#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\nS1\tS1\t-9\t-9\t1\t-9\n' \
  > "${S}/indexcov/indexcov-indexcov.ped"
for f in "${OUTPUTS[@]}"; do
  mkdir -p "$(dirname "${S}/y_haplogroup/${f}")"
  echo "an earlier run" > "${S}/y_haplogroup/${f}"
done
: > "${GD}/reference/GRCh38_no_alt_analysis_set.fasta.gz"
set +e
OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" REF_FASTA="${GD}/reference/GRCh38_no_alt_analysis_set.fasta.gz" \
  bash "${REPO}/scripts/37-y-haplogroup.sh" S1 2>&1)
RC=$?
set -e
gone=()
for f in "${OUTPUTS[@]}"; do
  [ -e "${S}/y_haplogroup/${f}" ] || gone+=("$f")
done
if [ "$RC" -ne 1 ] || ! grep -q "Yleaf needs a plain reference FASTA" <<<"$OUT"; then
  fail "male, compressed FASTA: expected the reference error (exit 1), got ${RC}: $(tail -3 <<<"$OUT" | tr '\n' '|')"
elif [ "${#gone[@]}" -gt 0 ]; then
  fail "male, compressed FASTA: the rejected run removed earlier output: ${gone[*]}"
else
  pass "male, compressed FASTA: rejected, and the earlier output is kept"
fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all checks passed"
