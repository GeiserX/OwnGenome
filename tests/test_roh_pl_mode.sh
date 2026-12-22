#!/usr/bin/env bash
# Step 11 and the Nextflow ROH module run bcftools roh in -G30 genotype-only
# mode when any called PASS record lacks FORMAT/PL (PL mode would skip it
# with no count), and write the mode into the table. Runs the "roh mode"
# block of each with a stub bcftools that returns N records without PL.
# Requires neither Docker, bcftools nor Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
STEP=${1:-${REPO}/scripts/11-roh-analysis.sh}
MODULE=${2:-${REPO}/modules/local/roh/main.nf}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# The block between the markers. In the module, Groovy turns \\ into \ and
# \$ into $; any other escape is refused, so it cannot be misread.
# shellcheck disable=SC2016  # the dollar signs are awk's
block() {
  awk -v groovy="$2" '
    { text = text $0 "\n" }
    END {
      begin = "# >>> roh mode"; end = "# <<< roh mode"
      b = index(text, begin)
      if (!b) { print "no roh mode block in " FILENAME > "/dev/stderr"; exit 1 }
      rest = substr(text, b + length(begin))
      e = index(rest, end)
      if (!e) { print "no roh mode block end in " FILENAME > "/dev/stderr"; exit 1 }
      block = substr(rest, 1, e - 1)
      nl = index(block, "\n")
      block = nl ? substr(block, nl + 1) : ""
      if (!groovy) { print block; exit }
      out = ""
      for (i = 1; i <= length(block); i++) {
        c = substr(block, i, 1)
        if (c == "\\") {
          nxt = substr(block, i + 1, 1)
          if (nxt != "\\" && nxt != "$") { print "unexpected Groovy escape \\" nxt > "/dev/stderr"; exit 1 }
          out = out nxt; i++
        } else out = out c
      }
      print out
    }' "$1"
}
block "$STEP" 0 > "${WORK}/step.sh"
block "$MODULE" 1 > "${WORK}/module.sh"

# bcftools prints ROWS records and logs its arguments; run_in runs what
# follows the image.
bcftools() {
  printf '%s\n' "$*" >> "${WORK}/args"
  local i=0
  while [ "$i" -lt "${ROWS:-0}" ]; do echo rec; i=$((i + 1)); done
}
run_in() { while [ "$1" != IMG ]; do shift; done; shift; "$@"; }
export -f bcftools run_in
export WORK

# The mode line and the -G30 flag a block chooses (its last line of output).
mode() { # mode step|module HAS_PL ROWS [HAS_GT]
  # shellcheck disable=SC2016  # $1, $MODE_LINE and $ROH_FLAGS belong to the inner bash
  local code='ROH_FLAGS=(--AF-dflt 0.4); source "$1"; printf "%s|%s" "$MODE_LINE" "${ROH_FLAGS[*]}"'
  if [ "$1" = step ]; then
    HAS_PL=$2 ROWS=$3 HAS_GT=${4:-1} BCFTOOLS_IMAGE=IMG GENOME_DIR=/g SAMPLE=S VCF_C=/data/S.vcf.gz bash -euo pipefail -c "$code" _ "${WORK}/step.sh" | tail -n 1
  else
    HAS_PL=$2 ROWS=$3 HAS_GT=${4:-1} vcf=S.vcf.gz bash -eu -o pipefail -c "$code" _ "${WORK}/module.sh" | tail -n 1
  fi
}

check() { # check NAME WANT GOT
  if [ "$2" = "$3" ]; then echo "ok:   $1"; else echo "FAIL: $1: want $2, got $3"; FAILS=$((FAILS + 1)); fi
}

# Header detection: each file reads HAS_PL and HAS_GT with the exact FORMAT ID,
# so GTR or PLX in the header is not GT or PL.
header_pat() { # header_pat FILE ID: the grep pattern the file's HAS_<ID> line uses
  sed -n "s/^ *HAS_$2=.*grep -c '\\([^']*\\)'.*/\\1/p" "$1"
}
HDR_GTR='##FORMAT=<ID=GTR,Number=1,Type=String,Description="x">'
HDR_PLX='##FORMAT=<ID=PLX,Number=G,Type=Integer,Description="x">'
HDR_GT='##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
HDR_PL='##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled likelihoods">'
for f in "$STEP" "$MODULE"; do
  name=$(basename "$f")
  for id in GT PL; do
    pat=$(header_pat "$f" "$id")
    [ -n "$pat" ] || { echo "FAIL: ${name}: no HAS_${id} grep line"; FAILS=$((FAILS + 1)); continue; }
    if [ "$id" = GT ]; then near=$HDR_GTR; exact=$HDR_GT; else near=$HDR_PLX; exact=$HDR_PL; fi
    check "${name}: HAS_${id} ignores a longer ID" 0 "$(grep -c "$pat" <<< "$near" || true)"
    check "${name}: HAS_${id} finds the ID" 1 "$(grep -c "$pat" <<< "$exact" || true)"
  done
done

for side in step module; do
  : > "${WORK}/args"
  check "$side: no FORMAT/PL in the header: -G30" \
    "# mode: GT-only (no FORMAT/PL in the header)|--AF-dflt 0.4 -G30" "$(mode "$side" 0 5 2>/dev/null)"
  check "$side: no FORMAT/PL in the header: nothing counted" "" "$(cat "${WORK}/args")"
  check "$side: PL declared, 3 called PASS records without it: -G30 for the file" \
    "# mode: GT-only (3 markers without PL)|--AF-dflt 0.4 -G30" "$(mode "$side" 1 3 2>/dev/null)"
  check "$side: PL on every called PASS record: PL mode" \
    "# mode: PL|--AF-dflt 0.4" "$(mode "$side" 1 0 2>/dev/null)"
  check "$side: each count reads called PASS records without PL" 2 \
    "$(grep -c -F -- '-f PASS,. -i GT!="mis" && FMT/PL="."' "${WORK}/args")"
  : > "${WORK}/args"
  check "$side: PL declared, no FORMAT/GT in the header: PL mode" \
    "# mode: PL (no FORMAT/GT in the header)|--AF-dflt 0.4" "$(mode "$side" 1 3 0 2>/dev/null)"
  check "$side: no FORMAT/GT in the header: nothing counted" "" "$(cat "${WORK}/args")"
done

# Both write the mode line into the table.
check "step: the table gets the mode line" 1 "$(grep -c 'printf .*MODE_LINE' "$STEP")"
check "module: the table gets the mode line" 1 "$(grep -c 'printf .*MODE_LINE' "$MODULE")"

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
