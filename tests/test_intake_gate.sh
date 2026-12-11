#!/usr/bin/env bash
# The intake gate holds: no Nextflow step reads a samplesheet file column
# but the gate, and every file the gate reads goes through INTAKE_FORMAT
# before any other task sees it (docs/design/sample-identity.md, main.nf
# "intake gate").
#
# The rules, checked on main.nf, modules/ and workflows/ (comments left
# out):
#   1. every file(row...) in main.nf lies between the gate's markers, and
#      is one of the gate's own reads: a file column or its index into
#      INTAKE_FORMAT, the FASTQ pair, or the gVCF's call-pair provenance;
#   2. after the gate's end marker, main.nf reads no file column of a row:
#      no row.bam, row.vcf, ... and no row[column], row[index] or
#      row['...'];
#   3. no module or workflow reads a file column of a row, or makes a file
#      from one;
#   4. og identity format, the format check of a column, runs in
#      INTAKE_FORMAT only;
#   5. the gate calls no process: INTAKE_FORMAT runs right after it, and
#      every later step gets the file with the role INTAKE_FORMAT read.
#
# guard ROOT prints one line per finding. The test runs it on the repo,
# where it must find nothing, then on copies with a planted read: each
# plant must turn it red, so a guard that cannot fail does not pass.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

COLUMNS='bam|cram|crai|vcf|gvcf|bam_index|vcf_index|gvcf_index|gvcf_provenance|fastq_1|fastq_2'
OPEN='// >>> intake gate'
CLOSE='// <<< intake gate'

# code FILE: FILE with each line numbered, comment lines blanked (//, /*,
# * and # lines), so a rule never trips on prose.
code() {
  awk '{ l = $0; sub(/^[ \t]+/, "", l)
         if (l ~ /^(\/\/|\/\*|\*|#)/) print NR ": "; else print NR ": " $0 }' "$1"
}

guard() {
  local root=$1 main="$1/main.nf" f opens closes
  opens=$(grep -c -- "$OPEN" "$main" || true)
  closes=$(grep -c -- "$CLOSE" "$main" || true)
  if [ "$opens" -ne 1 ] || [ "$closes" -ne 1 ]; then
    echo "main.nf: the gate needs one start and one end marker (found ${opens} and ${closes})"
    return
  fi
  # The markers are comments: find them in the raw file.
  local a b
  a=$(grep -n -- "$OPEN" "$main" | cut -d: -f1)
  b=$(grep -n -- "$CLOSE" "$main" | cut -d: -f1)
  code "$main" > "${WORK}/main.code"
  # 1. file(row...) only inside the gate, and only the gate's own reads.
  awk -v a="$a" -v b="$b" -F': ' '
    {
      n = $1 + 0; line = substr($0, length($1) + 3)
      if (line !~ /file\(row/) next
      if (n < a || n > b) { print "main.nf:" n ": file(row...) outside the intake gate"; next }
      rest = line
      while (match(rest, /file\(row[^,)]*/)) {
        call = substr(rest, RSTART, RLENGTH); rest = substr(rest, RSTART + RLENGTH)
        if (call !~ /^file\(row(\[column\]|\[index\]|\.fastq_[12]|\.gvcf_provenance)( |$)/)
          print "main.nf:" n ": the gate reads " call ", not a column into INTAKE_FORMAT"
      }
    }' "${WORK}/main.code"
  # 2. no file column read after the gate.
  awk -v b="$b" -F': ' -v cols="$COLUMNS" '
    BEGIN { dot = "(^|[^A-Za-z0-9_])row\\.(" cols ")([^A-Za-z0-9_]|$)" }
    {
      n = $1 + 0; line = substr($0, length($1) + 3)
      if (n <= b) next
      if (line ~ dot) print "main.nf:" n ": reads a samplesheet file column after the intake gate"
      if (line ~ /(^|[^A-Za-z0-9_])row\[(column|index|["\047])/) print "main.nf:" n ": reads a samplesheet column by name after the intake gate"
      if (line ~ /file\(row/) print "main.nf:" n ": makes a file from a samplesheet row after the intake gate"
    }' "${WORK}/main.code"
  # 3. no module or workflow reads a file column.
  for f in "$root"/modules/*/*/main.nf "$root"/modules/*/*.nf "$root"/workflows/*.nf; do
    [ -f "$f" ] || continue
    code "$f" | awk -F': ' -v cols="$COLUMNS" -v name="${f#"$root"/}" '
      BEGIN { dot = "(^|[^A-Za-z0-9_])row\\.(" cols ")([^A-Za-z0-9_]|$)" }
      {
        n = $1 + 0; line = substr($0, length($1) + 3)
        if (line ~ dot || line ~ /(^|[^A-Za-z0-9_])row\[(column|index|["\047])/ || line ~ /file\(row/)
          print name ":" n ": reads a samplesheet file column"
      }'
  done
  # 4. og identity format runs in INTAKE_FORMAT only.
  for f in "$main" "$root"/modules/*/*/main.nf "$root"/modules/*/*.nf "$root"/workflows/*.nf; do
    [ -f "$f" ] || continue
    code "$f" | awk -F': ' -v name="${f#"$root"/}" '
      { n = $1 + 0; line = substr($0, length($1) + 3) }
      line ~ /^process / { p = line; sub(/^process /, "", p); sub(/[ {].*/, "", p) }
      line ~ /og identity format/ && p != "INTAKE_FORMAT" {
        print name ":" n ": og identity format outside INTAKE_FORMAT" (p ? " (in " p ")" : "")
      }'
  done
  # 5. the gate calls no process.
  awk -v a="$a" -v b="$b" -F': ' '
    {
      n = $1 + 0; line = substr($0, length($1) + 3)
      if (n > a && n < b && line ~ /(^|[^A-Za-z0-9_.])[A-Z][A-Z0-9_]+\(/)
        print "main.nf:" n ": the intake gate calls a process"
    }' "${WORK}/main.code"
}

# --- the repo -----------------------------------------------------------------
found=$(guard "$REPO")
if [ -z "$found" ]; then
  pass "no Nextflow step reads a samplesheet file column but the intake gate"
else
  fail "the intake gate is broken:"$'\n'"${found}"
fi
# The gate is where main.nf says it is, and INTAKE_FORMAT runs right after it.
after=$(awk -v m="$CLOSE" 'index($0, m) { f = 1; next } f && NF { print; exit }' "${REPO}/main.nf")
if grep -q 'INTAKE_FORMAT(ch_intake)' <<<"$after"; then
  pass "INTAKE_FORMAT is the first call after the gate"
else
  fail "the first line after the gate is not INTAKE_FORMAT(ch_intake): ${after}"
fi

# --- planted reads: each must turn the guard red --------------------------------
# plant NAME FILE AWK_PROGRAM EXPECTED: a copy of the repo's Nextflow
# source with FILE changed by AWK_PROGRAM; the guard must print EXPECTED.
plant() {
  local name=$1 file=$2 prog=$3 expected=$4 root="${WORK}/plant-$1" out
  mkdir -p "$root"
  cp "${REPO}/main.nf" "$root/"
  cp -R "${REPO}/modules" "${REPO}/workflows" "$root/"
  awk "$prog" "${REPO}/${file}" > "${root}/${file}"
  if cmp -s "${root}/${file}" "${REPO}/${file}"; then
    fail "plant ${name}: nothing was planted in ${file}"
    return
  fi
  out=$(guard "$root")
  if grep -q -- "$expected" <<<"$out"; then
    pass "red control ${name}: ${out%%$'\n'*}"
  else
    fail "plant ${name}: the guard did not find it; it printed: ${out:-nothing}"
  fi
}
# A step reads the VCF column after the gate, bypassing INTAKE_FORMAT.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant after-gate main.nf \
  '{ print } index($0, "// <<< intake gate") { print "    ch_planted = ch_rows.map { meta, row -> [meta, file(row.vcf)] }" }' \
  'reads a samplesheet file column after the intake gate'
# A step branches on the column a row gave, after the gate.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant by-name main.nf \
  '{ print } index($0, "// <<< intake gate") { print "    ch_planted = ch_rows.filter { meta, row -> row[\"gvcf\"] }" }' \
  'reads a samplesheet column by name after the intake gate'
# The gate itself hands a column to another step.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant in-gate main.nf \
  'index($0, "// <<< intake gate") { print "    ch_planted = ch_rows.map { meta, row -> [meta, file(row.gvcf)] }" } { print }' \
  'the gate reads file(row.gvcf'
# A module reads a row's column.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant module modules/local/input_validation/main.nf \
  '{ print } /^process GVCF_PRECHECK / { print "    // planted"; print "    def planted = { row -> row.gvcf }" }' \
  'modules/local/input_validation/main.nf:.*reads a samplesheet file column'
# A precheck after the gate checks the format itself, on the column.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant format modules/local/input_validation/main.nf \
  '{ print } /^    bash "\$\{validator\}" alignment/ { print "    og identity format --role \"${role}\" --input \"${alignment}\"" }' \
  'og identity format outside INTAKE_FORMAT (in ALIGNMENT_PRECHECK)'
# The gate calls a process before INTAKE_FORMAT.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant process main.nf \
  'index($0, "// <<< intake gate") { print "    GVCF_PRECHECK(ch_intake, ch_reference_fai, ch_input_validator)" } { print }' \
  'the intake gate calls a process'

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
