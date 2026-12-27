#!/usr/bin/env bash
# shellcheck disable=SC2016 # the patterns name the scripts' literal ${...}
# An exome's on-target depth counts each capture base once.
#
# mosdepth --by adds each BED row's depth and length to its total_region
# line, so a base that two overlapping rows of a capture kit's BED share
# counted twice in the on-target mean the summary reports. Step 16b and the
# MOSDEPTH module now give mosdepth the merged regions (bin/merge-bed).
#   1. bin/merge-bed sorts the regions, merges overlapping and touching ones,
#      drops header lines and the name column, and reads a gzipped BED the same;
#   2. mosdepth's sum over rows (modelled here on one depth track) gives the
#      union's mean for the merged BED and not for the raw one;
#   3. step 16b's capture block hands mosdepth the merged file and stops on a
#      BED with no region;
#   4. the module merges the capture BED before mosdepth and measures the
#      merged file.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
MERGE="${ROOT}/bin/merge-bed"
SCRIPT="${ROOT}/scripts/16b-mosdepth.sh"
MOD="${ROOT}/modules/local/mosdepth/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# --- 1. the merge -----------------------------------------------------------------------
printf '# kit v2\ntrack name=targets\nchr2\t50\t60\tB\nchr1\t100\t200\tA\nchr1\t150\t250\tA2\nchr1\t250\t300\tC\nchr1\t400\t500\tD\nchr10\t5\t9\nchr1\t120\t130\n' \
  > "${WORK}/kit.bed"
want=$(printf 'chr1\t100\t300\nchr1\t400\t500\nchr10\t5\t9\nchr2\t50\t60')
[ "$("$MERGE" "${WORK}/kit.bed")" = "$want" ] || fail "merge-bed wrote: $("$MERGE" "${WORK}/kit.bed")"
gzip -c "${WORK}/kit.bed" > "${WORK}/kit.bed.gz"
[ "$("$MERGE" "${WORK}/kit.bed.gz")" = "$want" ] || fail "merge-bed reads a gzipped BED otherwise"

# --- 2. the on-target mean ---------------------------------------------------------------
# One chr1 depth track: 10x on [100,150), 40x on [150,200), 10x elsewhere.
# mean BED: total_region as mosdepth adds it, sum of depth over each row's
# bases divided by the sum of the rows' lengths.
mean() {
  awk -F'\t' '$1 == "chr1" {
      for (p = $2; p < $3; p++) { d += (p >= 150 && p < 200) ? 40 : 10; n++ }
    } END { printf "%.2f", d / n }' "$1"
}
printf 'chr1\t100\t200\nchr1\t150\t250\n' > "${WORK}/overlap.bed"
"$MERGE" "${WORK}/overlap.bed" > "${WORK}/overlap.merged.bed"
# The union [100,250): 50 bases at 40x and 100 at 10x.
[ "$(mean "${WORK}/overlap.merged.bed")" = "20.00" ] \
  || fail "the merged BED's mean is $(mean "${WORK}/overlap.merged.bed"), want the union's 20.00"
[ "$(mean "${WORK}/overlap.bed")" = "25.00" ] \
  || fail "the model no longer shows the double count ($(mean "${WORK}/overlap.bed"))"

# --- 3. step 16b -------------------------------------------------------------------------
BLOCK="${WORK}/capture-block.sh"
# Only the first such block: a later one (the run record) reads variables
# the capture block does not set.
awk '/^if \[ -n "\$\{CAPTURE_BED:-\}" \]; then$/ { on = 1 } on { print } on && /^fi$/ { exit }' "$SCRIPT" > "$BLOCK"
grep -q 'merge-bed' "$BLOCK" || fail "step 16b does not merge the capture BED"
# step16b BED: the capture block in a genome folder; prints BY_FLAG. The build
# check it calls first (og_setup) has its own test: test_capture_bed_grch38.sh.
step16b() {
  local g="${WORK}/genome"
  mkdir -p "${g}/s1/mosdepth"
  GENOME_DIR=$g PGP_ROOT=$ROOT SAMPLE=s1 OUTPUT_DIR="${g}/s1/mosdepth" CAPTURE_BED=$1 \
    bash -c 'set -euo pipefail; og_setup() { :; }; . "$1"; echo "BY_FLAG=$BY_FLAG"' _ "$BLOCK"
}
out=$(step16b "${WORK}/kit.bed")
by=$(sed -n 's/^BY_FLAG=//p' <<< "$out")
[[ "$by" == /genome/s1/mosdepth/s1.capture_merged.* ]] || fail "step 16b: ${out}"
merged="${WORK}/genome/s1/mosdepth/${by##*/}"
[ "$(cat "$merged")" = "$want" ] \
  || fail "step 16b: the merged BED is not merge-bed's"
# A capture BED already named <sample>.capture_merged.bed inside OUTPUT_DIR must not be truncated.
same="${WORK}/genome/s1/mosdepth/s1.capture_merged.bed"
cp "${WORK}/kit.bed" "$same"
out_same=$(step16b "$same")
by_same=$(sed -n 's/^BY_FLAG=//p' <<< "$out_same")
[ "$by_same" != "/genome/s1/mosdepth/s1.capture_merged.bed" ] \
  || fail "step 16b overwrote the capture input path: ${by_same}"
cmp -s "${WORK}/kit.bed" "$same" \
  || fail "step 16b modified the capture input file"
[ "$(cat "${WORK}/genome/s1/mosdepth/${by_same##*/}")" = "$want" ] \
  || fail "step 16b: the merged BED for the in-place input is not merge-bed's"
grep -q -- '--by "${BY_FLAG}"' "$SCRIPT" || fail "step 16b: mosdepth no longer takes --by \$BY_FLAG"
printf '# only a header\n' > "${WORK}/empty.bed"
if step16b "${WORK}/empty.bed" > /dev/null 2> "${WORK}/err"; then
  fail "step 16b: a capture BED with no region did not stop"
fi
grep -q 'holds no region' "${WORK}/err" || fail "step 16b: wrong error: $(cat "${WORK}/err")"

# --- 4. the module -----------------------------------------------------------------------
grep -Fq "return \"--by \${capture_bed ? 'og_capture/merged.bed' : 500}\"" "$MOD" \
  || fail "MOSDEPTH: mosdepth does not measure the merged capture BED"
grep -Fq 'return capture_bed ? "mkdir -p og_capture && merge-bed ${capture_bed} > og_capture/merged.bed" : '"''" "$MOD" \
  || fail "MOSDEPTH: the capture BED is not merged with merge-bed"
# In the script, the merge comes right before the first mosdepth.
awk '/^    script:/ { on = 1 } on && /mosdepth \\\\$/ { print prev; exit } on { prev = $0 }' "$MOD" \
  | grep -F '${capture_merge(capture_bed)}' > /dev/null || fail "MOSDEPTH: the merge does not run before mosdepth"

echo "OK: the on-target depth counts each capture base once (merge-bed in step 16b and MOSDEPTH)"
