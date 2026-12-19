#!/usr/bin/env bash
# modules/local/vcf_precheck/main.nf: a VCF row that declares a sex has it
# read against the VCF. The share of heterozygous calls among the ALT SNV
# calls on chrX outside the PARs is near zero with one X and near half or
# more with two. A disagreement stops the run, or is logged with
# --sex_check warn; fewer than 100 such calls is not checked.
#
# Before this check a VCF-only row was never compared with its declared sex,
# so a swapped sex column silently picked the wrong PRS percentiles and the
# wrong chrX and chrY ploidy in the consumer export.
#
# The test cuts the marked block out of the module, fills in the Groovy
# values and runs it with a small bcftools stand-in, so no container runs.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
MODULE="${REPO}/modules/local/vcf_precheck/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

awk '/^    DECLARED_SEX=/{on=1} on{print} /^    fi  # the sex check$/{exit}' "$MODULE" > "${WORK}/block.groovy"
if ! grep -q 'the sex check' "${WORK}/block.groovy"; then
  echo "FAIL: no declared-sex check block in ${MODULE#"${REPO}"/}"
  exit 1
fi

# The stand-in for `bcftools view -H -f PASS,. -v snps -t chrX,chrY FILE`:
# the test VCF bodies are plain text, so filter them the same way.
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
for last in "$@"; do :; done
awk -F'\t' '($7 == "PASS" || $7 == ".") && ($1 == "chrX" || $1 == "chrY") && length($4) == 1 {
  n = split($5, alt, ","); snp = 0
  for (i = 1; i <= n; i++) if (length(alt[i]) == 1) snp = 1
  if (snp) print
}' "$last"
FAKE
chmod +x "${WORK}/bin/bcftools"

# run DECLARED CHECK BODY: runs the block on BODY; prints stdout+stderr and
# returns its exit status.
run() {
  local dir="${WORK}/run.$RANDOM"
  mkdir -p "${dir}/checked"
  cp "$3" "${dir}/checked/in.vcf.gz"
  # shellcheck disable=SC2016 # the Groovy names are matched, not expanded
  sed -e "s/\${declared_sex}/$1/g" -e "s/\${sex_check}/$2/g" \
      -e 's/\${meta\.id}/S1/g' -e 's/\${vcf\.name}/in.vcf.gz/g' \
      -e 's/\\\\/\\/g' -e 's/\\\$/$/g' "${WORK}/block.groovy" > "${dir}/block.sh"
  (cd "$dir" && PATH="${WORK}/bin:${PATH}" bash -euo pipefail block.sh 2>&1)
}

# body FILE N_HET N_HOM [GT_HOM]: N_HET 0/1 and N_HOM
# GT_HOM calls on non-PAR chrX, plus 150 het calls in PAR1 and 150 het calls
# that failed a filter, which must never count.
body() {
  local out=$1 het=$2 hom=$3 gthom=${4:-1/1} i
  : > "$out"
  for ((i = 0; i < het; i++)); do
    printf 'chrX\t%d\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' $((10000000 + i * 1000)) >> "$out"
  done
  for ((i = 0; i < hom; i++)); do
    printf 'chrX\t%d\t.\tC\tT\t50\t.\t.\tGT:DP\t%s:30\n' $((60000000 + i * 1000)) "$gthom" >> "$out"
  done
  for ((i = 0; i < 150; i++)); do
    printf 'chrX\t%d\t.\tA\tG\t50\tPASS\t.\tGT\t0|1\n' $((100000 + i * 1000)) >> "$out"
    printf 'chrX\t%d\t.\tA\tG\t5\tLowQual\t.\tGT\t0/1\n' $((90000000 + i * 1000)) >> "$out"
  done
  printf 'chrY\t%d\t.\tA\tG\t50\tPASS\t.\tGT\t1\n' 3000000 3001000 >> "$out"
}

body "${WORK}/one_x.vcf" 3 297            # 1% het: one X
body "${WORK}/one_x_haploid.vcf" 0 300 1  # haploid calls: one X
body "${WORK}/two_x.vcf" 140 160          # 47% het: two X
body "${WORK}/unclear.vcf" 75 225         # 25% het: not decided
body "${WORK}/sparse.vcf" 40 40           # 80 calls: too few
body "${WORK}/mixed_alt.vcf" 0 99         # 99 SNV calls plus an indel-selected mixed record
printf 'chrX\t70000000\t.\tA\tG,AT\t50\tPASS\t.\tGT:DP\t2/2:30\n' >> "${WORK}/mixed_alt.vcf"
: > "${WORK}/no_gt.vcf"
for ((i = 0; i < 150; i++)); do
  printf 'chrX\t%d\t.\tA\tG\t50\tPASS\t.\tDP:GQ\t30:50\n' $((10000000 + i * 1000)) >> "${WORK}/no_gt.vcf"
done
printf 'chrY\t%d\t.\tA\tG\t50\tPASS\t.\tDP:GQ\t30:50\n' 3000000 3001000 >> "${WORK}/no_gt.vcf"

check() {  # check NAME WANT_STATUS PATTERN DECLARED MODE BODY
  local name=$1 want=$2 pattern=$3 out status=0
  out=$(run "$4" "$5" "$6") || status=$?
  if [ "$status" -ne "$want" ]; then
    fail "${name}: exit ${status}, want ${want}: ${out}"
  elif ! grep -qE -- "$pattern" <<< "$out"; then
    fail "${name}: no /${pattern}/ in: ${out}"
  else
    pass "$name"
  fi
}

check "declared female, one X: stops" 1 \
  "^ERROR: Sample 'S1': the samplesheet declares female, but in.vcf.gz reads as male: 3 of 300 .*\(1\.0%\), and 2 chrY" \
  female fail "${WORK}/one_x.vcf"
check "declared female, one X, warn: logs and goes on" 0 \
  "^WARNING: .*declares female, but in.vcf.gz reads as male.*--sex_check warn is set: going on with female" \
  female warn "${WORK}/one_x.vcf"
check "declared female, haploid X calls: stops" 1 "reads as male: 0 of 300" \
  female fail "${WORK}/one_x_haploid.vcf"
check "declared male, two X: stops" 1 "declares male, but in.vcf.gz reads as female: 140 of 300" \
  male fail "${WORK}/two_x.vcf"
check "declared male, one X: goes on" 0 "reads as male, declared male" \
  male fail "${WORK}/one_x.vcf"
check "declared female, two X: goes on" 0 "reads as female, declared female" \
  female fail "${WORK}/two_x.vcf"
check "25% het: not decided, goes on" 0 "reads as undecided, declared male" \
  male fail "${WORK}/unclear.vcf"
check "80 calls: not checked" 0 "sex not checked against the VCF: 80 ALT SNV calls" \
  female fail "${WORK}/sparse.vcf"
check "mixed ALT counts only the selected SNV allele" 0 "sex not checked against the VCF: 99 ALT SNV calls" \
  female fail "${WORK}/mixed_alt.vcf"
check "no sex declared: not checked" 0 "no sex declared" \
  "" fail "${WORK}/one_x.vcf"
check "records without GT are skipped" 0 "sex not checked against the VCF: 0 ALT SNV calls" \
  female fail "${WORK}/no_gt.vcf"

if [ "$FAILS" -gt 0 ]; then
  echo "$FAILS failure(s)"
  exit 1
fi
echo "all declared-sex checks pass"
