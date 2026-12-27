#!/usr/bin/env bash
# The regions DeepVariant is limited to have one written form on both routes:
# INTERVALS (scripts/03-deepvariant.sh, run-all.sh) and --intervals (main.nf).
# region_list of scripts/lib/common.sh runs on each case below, and the two
# patterns of region_list() in modules/local/deepvariant/main.nf must be the
# script's, letter for letter.
# Before the fix each route passed any text on: a BED path or a list with commas
# reached DeepVariant after the alignment, a quote or a dollar sign changed the
# task's script, and spaces alone gave an empty --regions.
#
#   bash tests/test_region_list.sh    No Docker, no og, no Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
MODULE="${REPO}/modules/local/deepvariant/main.nf"
export GENOME_DIR=${TMPDIR:-/tmp}
FAILS=0
ok() { echo "PASS $*"; }
bad() { FAILS=$((FAILS + 1)); echo "FAIL $*"; }
# shellcheck source=../scripts/lib/common.sh
. "${REPO}/scripts/lib/common.sh"

# INPUT|WANTED, with REFUSED for an error
# shellcheck disable=SC2016  # text that no shell may read
CASES=(
  '|'
  '   |'
  'chr20|chr20'
  '20|20'
  '  chr20:1-100   chr22 |chr20:1-100 chr22'
  'chr1:1,000-2,000|chr1:1,000-2,000'
  'chr1:7-7|chr1:7-7'
  'chr1:007-08|chr1:007-08'
  'chr1:1,000,000-12,345,678|chr1:1,000,000-12,345,678'
  'chr1:900-1,000|chr1:900-1,000'
  'chrUn_KI270302v1:1-2274|chrUn_KI270302v1:1-2274'
  'HLA-A*01:01:01:01|HLA-A*01:01:01:01'
  'chr1:5-2|REFUSED'
  'chr1:0-9|REFUSED'
  'chr1:5|REFUSED'
  'chr1:5-|REFUSED'
  'chr1:1-2-3|REFUSED'
  'chr1,chr2|REFUSED'
  'chr20 /genome/targets.bed|REFUSED'
  'kit.bed|REFUSED'
  'targets.bed.gz|REFUSED'
  'chr20 KIT.BED|REFUSED'
  'kit.BED.GZ|REFUSED'
  'kit.bed.GZ|REFUSED'
  'kit.Bed.gZ|REFUSED'
  'kit.BED.BGZ|REFUSED'
  'kit.BED.GZ:1-100|REFUSED'
  'kit.bed:1-100|REFUSED'
  'chr1:1,,0-200|REFUSED'
  'chr1:1,00-200|REFUSED'
  'chr1:1000,000-2000,000|REFUSED'
  'chr1:1-2,|REFUSED'
  'chr1" --x "|REFUSED'
  'chr1$HOME|REFUSED'
  'chr1&|REFUSED'
  '--x|REFUSED'
  'true|REFUSED'
  'chr20 false|REFUSED'
  'chr1_true|chr1_true'
  'chr1.bedrock|chr1.bedrock'
  'chr1.bed.gzip|chr1.bed.gzip'
)
for c in "${CASES[@]}"; do
  in=${c%|*} want=${c##*|}
  got=$(region_list "$in" 2>/dev/null) || got=REFUSED
  if [ "$got" = "$want" ]; then ok "'${in}' -> '${got}'"; else bad "'${in}' -> '${got}', expected '${want}'"; fi
done
got=$(region_list $'chr1\tchr2\nchr3')
if [ "$got" = 'chr1 chr2 chr3' ]; then ok "tabs and line breaks become single spaces"; else bad "tabs and line breaks gave '${got}'"; fi

# same_pattern WHAT TEXT: both files have TEXT in their region_list
same_pattern() {
  if sed -n '/^region_list()/,/^}/p' "${REPO}/scripts/lib/common.sh" | grep -cF -- "$2" >/dev/null &&
    sed -n '/^def region_list(/,/^}/p' "$MODULE" | grep -cF -- "$2" >/dev/null; then ok "both routes have the same $1"
  else bad "the $1 is not the same on both routes: ${2}"; fi
}
same_pattern "pattern of a region" '^(HLA-[A-Z0-9]+\*[0-9A-Z:]+|[A-Za-z0-9_.][A-Za-z0-9_.-]*)(:([0-9]+|[0-9]{1,3}(,[0-9]{3})+)-([0-9]+|[0-9]{1,3}(,[0-9]{3})+))?$'
same_pattern "pattern of a range" '^.+:([0-9]+|[0-9]{1,3}(,[0-9]{3})+)-([0-9]+|[0-9]{1,3}(,[0-9]{3})+)$'
same_pattern "pattern of a BED's name" '\.[Bb][Ee][Dd](\.[Bb]?[Gg][Zz])?(:|$)'
same_pattern "words that are no region" '^(true|false)$'
others=$(grep -v '^ *//' "$MODULE" | grep 'params\.intervals' | grep -vF 'region_list(params.intervals)') || others=""
if [ -z "$others" ]; then ok "the module reads --intervals only through the check"; else bad "the module reads --intervals without the check: ${others}"; fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "Both routes take the same regions and refuse the same text."
