#!/usr/bin/env bash
# DeepVariant's WGS and WES models are trained on short reads. A long-read BAM
# called with one writes a VCF of wrong calls and says nothing.
#
#   1. scripts/lib/input-validation.sh reads a header's long-read signs (@RG PL
#      with its aliases, the @RG DS words of a basecaller or of PacBio, and the
#      aligner or basecaller of the @PG lines) as the shared table
#      tests/fixtures/read_platform_cases.tsv says. og-steps' unit test reads
#      the same table, so steps 09 and 10 and this check cannot drift apart.
#   2. `alignment` with a short-read model refuses each long-read header, and
#      without a model, or on short reads, it goes on.
#   3. scripts/03-deepvariant.sh names its model to that check for WGS and WES
#      only: MODEL_TYPE=ONT_R104 and PACBIO are for long reads.
#   4. `alignment` refuses a file that samtools quickcheck refuses: a BAM cut
#      short still has a whole header, and every later step would read fewer reads.
#
# A fake samtools prints <file>.header, so no BAM or image is needed.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
CHECKER=${INPUT_VALIDATION:-${REPO}/scripts/lib/input-validation.sh}
STEP=${STEP_SCRIPT:-${REPO}/scripts/03-deepvariant.sh}
CASES="${REPO}/tests/fixtures/read_platform_cases.tsv"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/samtools" <<'FAKE'
#!/usr/bin/env bash
file=${*: -1}
case "$1" in
  view) cat "${file}.header" ;;
  head) : ;;
  faidx) cp "$4.fai" "$3" ;;
  dict) printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\tM5:%032d\n' 1 ;;
  quickcheck) [ ! -e "${file}.cut" ] || { echo "${file} was missing EOF block when one should be present." >&2; exit 16; } ;;
  *) echo "fake samtools: unexpected $*" >&2; exit 2 ;;
esac
FAKE
chmod +x "${WORK}/bin/samtools"
printf 'chr1\t248956422\t6\t60\t61\n' > "${WORK}/ref.fa.fai"
: > "${WORK}/ref.fa"

# check NAME MODEL: `alignment` on NAME's header; sets RC and OUT
check() {
  RC=0
  OUT=$(PATH="${WORK}/bin:${PATH}" bash "$CHECKER" "${3:-alignment}" "${WORK}/$1.bam" "${WORK}/ref.fa" "${WORK}/ref.fa.fai" "" "$2" 2>&1) || RC=$?
}

n=0
while IFS=$'\t' read -r name want header; do
  case "$name" in \#*|case|"") continue ;; esac
  n=$((n + 1))
  { printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n'; printf '%b' "$header" | sed '/^@HD/d'; } > "${WORK}/${name}.bam.header"
  check "$name" WGS
  if [ "$want" = - ]; then
    if [ "$RC" -eq 0 ]; then pass "${name}: short reads, called with the WGS model"
    else fail "${name}: a short-read header was refused: ${OUT}"; fi
    continue
  fi
  if [ "$RC" -ne 0 ] && grep -q 'long reads' <<<"$OUT" && grep -qE "${want// /|}" <<<"$OUT"; then
    pass "${name}: refused for the WGS model as ${want}"
  else
    fail "${name}: ${want} reads went to the WGS model (exit ${RC}): ${OUT}"
  fi
  check "$name" "" classify
  [ "$RC" -eq 0 ] && [ "$OUT" = match ] || fail "$name: classify with no model: $OUT"
  check "$name" ""
  if [ "$RC" -eq 0 ] && ! grep -q 'no duplicate marking' <<<"$OUT"; then pass "${name}: passes with no short-read model"
  else fail "${name}: with no short-read model: exit ${RC}, ${OUT}"; fi
done < "$CASES"
[ "$n" -ge 20 ] || fail "only ${n} cases read from ${CASES}"

for sort in "" $'\tSO:queryname'; do
  printf '@HD\tVN:1.6%s\n@SQ\tSN:chr1\tLN:248956422\n' "$sort" > "$WORK/unsorted.bam.header"
  for mode in classify alignment; do
    check unsorted WGS "$mode"
    if [ "$RC" -eq 0 ] || [[ $OUT != *SO:coordinate* ]]; then fail "$mode accepted sort order: $sort"; fi
  done
done

# --- a file samtools quickcheck refuses -------------------------------------------
: > "${WORK}/illumina.bam.cut"
check illumina WGS
if [ "$RC" -ne 0 ] && grep -q 'samtools quickcheck' <<<"$OUT"; then pass "a BAM cut short is refused, though its header is whole"
else fail "a BAM cut short: exit ${RC}, ${OUT}"; fi
rm -f "${WORK}/illumina.bam.cut"

check_verdict() {
  local expected=$1
  printf '%b' "$2" > "$WORK/route.bam.header"
  check route "" classify
  if [ "$expected" = error ]; then
    if [ "$RC" -eq 0 ]; then fail "classify accepted a broken header: $OUT"; fi
    [[ $OUT == *"${3:-}"* ]] || fail "expected the message '$3', got $OUT"
  elif [ "$RC" -ne 0 ] || [[ $OUT != "$expected"* ]]; then fail "expected $expected, got $OUT"; fi
}
sq=$'@SQ\tSN:chr1\tLN:248956422\n'
hd=$'@HD\tVN:1.6\tSO:coordinate\n'
check_verdict match "$hd$sq"$'@PG\tID:markdup\n'
check_verdict $'recover\tFirst difference: sequence 2' "$sq"$'@SQ\tSN:alt\tLN:7\n'
check_verdict $'recover\tFirst difference: sequence 1' $'@SQ\tSN:1\tLN:248956422\n'
check_verdict $'recover\tFirst difference: sequence 1' $'@SQ\tSN:chr1\tLN:7\n'
check_verdict error "$hd$sq$sq"
check_verdict error "$hd"$'@SQ\tSN:chr1\tLN:0\n'
check_verdict match "${hd}${sq%?}"$'\tM5:00000000000000000000000000000001\n@PG\tID:markdup\n'
check_verdict $'recover\tFirst difference: sequence chr1 has M5' "${hd}${sq%?}"$'\tM5:00000000000000000000000000000002\n'
check_verdict error "${hd}${sq%?}"$'\tM5:invalid\n' 'malformed @SQ'
check_verdict error "$hd$sq"$'@RG\tID:a\tSM:one\n@RG\tID:b\tSM:two\n'
check_verdict error "$hd$sq"$'@RG\tID:a\tLB:x\n@RG\tID:a\tLB:y\n'
check_verdict error $'@SQ\tSN:chr1\tLN:7\n@RG\tID:a\tPL:ONT\n'
check_verdict error "$hd"
[ "$FAILS" -ne 0 ] || pass "checked reference differences, malformed headers and long-read recovery"

# --- step 03: which model it names --------------------------------------------------
# A fake docker logs the validator's arguments and then stops the step.
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
  if (( i > 0 )) && [[ ${args[i-1]} == /pgp-input-validation.sh && ${args[i]} =~ ^(alignment|classify)$ ]]; then
    (( i + 5 < ${#args[@]} )) || exit 7
    [[ ${args[i]} != classify ]] || (( i + 6 < ${#args[@]} )) || exit 8
    printf '%s|%s|%s\n' "${args[i]}" "${args[i+5]}" "${args[i+6]-}" > "$FAKE_LOG"
    exit 9
  fi
done
exit 0
FAKE
chmod +x "${WORK}/bin/docker"
# Step 03 asks og whether a capture BED is on GRCh38; that check has its own test.
printf '#!/bin/sh\nexit 0\n' > "${WORK}/bin/og"
chmod +x "${WORK}/bin/og"
G="${WORK}/genome"
mkdir -p "${G}/s1/aligned" "${G}/reference"
for f in s1/aligned/s1_sorted.bam s1/aligned/s1_sorted.bam.bai reference/GRCh38_no_alt_analysis_set.fasta \
  reference/GRCh38_no_alt_analysis_set.fasta.fai; do printf 'x\n' > "${G}/${f}"; done
printf 'chr1\t1000\t2000\n' > "${G}/capture.bed"
for m in WGS WES ONT_R104 PACBIO; do
  : > "${WORK}/args"
  rc=0
  out=$(PATH="${WORK}/bin:${PATH}" OG="${WORK}/bin/og" FAKE_LOG="${WORK}/args" GENOME_DIR="$G" MODEL_TYPE="$m" CAPTURE_BED="${G}/capture.bed" \
    bash "$STEP" s1 female 2>&1) || rc=$?
  case "$m" in WGS|WES) want=$m ;; *) want="" ;; esac
  if [ ! -s "${WORK}/args" ]; then fail "step 03 MODEL_TYPE=${m}: the header check did not run (exit ${rc}): ${out}"
  elif [ "$rc" = 9 ] && [ "$(cat "${WORK}/args")" = "classify|$want|$m" ]; then pass "step 03 MODEL_TYPE=${m}: names '${want}' to the header check"
  else fail "step 03 MODEL_TYPE=${m}: names '$(cat "${WORK}/args")' to the header check, want '${want}'"; fi
done

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "all checks passed"
