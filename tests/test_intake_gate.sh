#!/usr/bin/env bash
# The intake gate holds: the samplesheet is parsed in workflows/intake.nf
# only (docs/design/sample-identity.md). That file checks each row, hands
# main.nf the rows' facts (sample, row, sex, the columns given; no path),
# and sends each BAM, CRAM, VCF and gVCF through INTAKE_FORMAT before any
# other task reads it. No row of the samplesheet leaves it, so no step
# elsewhere has a raw file column to read, by any name: to get one, a step
# would have to parse the samplesheet again.
#
# The rules, on every .nf file under main.nf, workflows/, subworkflows/ and
# modules/ (comment lines left out):
#   1. outside workflows/intake.nf, nothing reads --input (params.input,
#      params['input'], params.get('input')) or parses a samplesheet
#      (splitCsv, samplesheetToList, fromSamplesheet);
#   2. og identity format, the format check of a column, runs in
#      INTAKE_FORMAT only.
#
# guard ROOT prints one line per finding. The test runs it on the repo,
# where it must find nothing, then on copies with a planted parse: each
# plant must turn it red, so a guard that cannot fail does not pass.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

GATE=workflows/intake.nf
# A read of --input, or a samplesheet parser.
PARSE='params[?]?[.]input([^A-Za-z0-9_]|$)|params[?]?[.]["\047]input["\047]|params[[]["\047]input["\047][]]|params[?]?[.]get[(]["\047]input["\047]|splitCsv|samplesheetToList|fromSamplesheet'

# code FILE: FILE with each line numbered, comment lines blanked (//, /*,
# * and # lines), so a rule never trips on prose.
code() {
  awk '{ l = $0; sub(/^[ \t]+/, "", l)
         if (l ~ /^(\/\/|\/\*|\*|#)/) print NR ": "; else print NR ": " $0 }' "$1"
}

# sources ROOT: every Nextflow file the rules cover, relative to ROOT.
sources() {
  local d
  (cd "$1" && {
    [ ! -f main.nf ] || echo main.nf
    for d in workflows subworkflows modules; do
      [ ! -d "$d" ] || find "$d" -name '*.nf' -type f
    done
  } | LC_ALL=C sort)
}

guard() {
  local root=$1 f
  for f in $(sources "$root"); do
    # 1. the samplesheet is parsed in the gate only.
    if [ "$f" != "$GATE" ]; then
      code "${root}/${f}" | awk -F': ' -v name="$f" -v re="$PARSE" -v gate="$GATE" '
        { n = $1 + 0; line = substr($0, length($1) + 3) }
        line ~ re { print name ":" n ": reads the samplesheet outside the intake gate (" gate ")" }' ||
        echo "${f}: the scan failed"
    fi
    # 2. og identity format runs in INTAKE_FORMAT only.
    code "${root}/${f}" | awk -F': ' -v name="$f" '
      { n = $1 + 0; line = substr($0, length($1) + 3) }
      line ~ /^process / { p = line; sub(/^process /, "", p); sub(/[ {].*/, "", p) }
      line ~ /og identity format/ && p != "INTAKE_FORMAT" {
        print name ":" n ": og identity format outside INTAKE_FORMAT" (p ? " (in " p ")" : "")
      }' || echo "${f}: the scan failed"
  done
}

# --- the repo -----------------------------------------------------------------
found=$(guard "$REPO")
if [ -z "$found" ]; then
  pass "the samplesheet is parsed in ${GATE} only"
else
  fail "the intake gate is broken:"$'\n'"${found}"
fi
# The control that the scan reads what it must: the gate itself parses the
# samplesheet, and the files scanned include main.nf and every workflow.
gate_reads=$(code "${REPO}/${GATE}" | awk -v re="$PARSE" '$0 ~ re { k++ } END { print k + 0 }')
scanned=$(sources "$REPO" | wc -l | tr -d ' ')
workflows=$(find "${REPO}/workflows" -name '*.nf' -type f | wc -l | tr -d ' ')
if [ "$gate_reads" -ge 2 ] && [ "$scanned" -gt "$workflows" ] && sources "$REPO" | grep -qx main.nf; then
  pass "the scan sees the gate's own parse (${gate_reads} lines) in ${scanned} files"
else
  fail "the scan is blind: ${gate_reads} parse lines in ${GATE}, ${scanned} files scanned"
fi

# --- planted parses: each must turn the guard red --------------------------------
# plant NAME FILE AWK_PROGRAM EXPECTED: a copy of the repo's Nextflow
# source with FILE changed (or made) by AWK_PROGRAM; the guard must print
# EXPECTED.
plant() {
  local name=$1 file=$2 prog=$3 expected=$4 root="${WORK}/plant-$1" out
  mkdir -p "$root"
  cp "${REPO}/main.nf" "$root/"
  cp -R "${REPO}/modules" "${REPO}/workflows" "$root/"
  [ ! -d "${REPO}/subworkflows" ] || cp -R "${REPO}/subworkflows" "$root/"
  mkdir -p "$(dirname "${root}/${file}")"
  if [ -f "${REPO}/${file}" ]; then
    awk "$prog" "${REPO}/${file}" > "${root}/${file}"
  else
    awk "$prog" /dev/null > "${root}/${file}"
  fi
  if [ -f "${REPO}/${file}" ] && cmp -s "${root}/${file}" "${REPO}/${file}"; then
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
# main.nf parses the samplesheet again, beside the gate.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant main-parse main.nf \
  '{ print } /^    def sheet_facts = / { print "    def planted = file(params.input).splitCsv(header: true)" }' \
  'main.nf:.*reads the samplesheet outside the intake gate'
# A re-parse under another name, its rows read with Map.get, routed into
# VCF_PRECHECK: the route of a raw VCF past INTAKE_FORMAT.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant aliased-get main.nf \
  '/^    VCF_PRECHECK\(/ { print "    def raw = file(params[\"input\"]).splitCsv(header: true)"
                          print "    VCF_PRECHECK(channel.fromList(raw).map { r -> [[id: r.get(\"sample\")], \"x\", file(r.get(\"vcf\")), file(r.get(\"vcf_index\"))] }, ch_reference, ch_reference_fai, ch_input_validator)"
                          next } { print }' \
  'main.nf:.*reads the samplesheet outside the intake gate'
# A workflow reads --input with params.get and a samplesheet plugin's parser.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant workflow workflows/pgx.nf \
  '{ print } /^workflow PGX/ { print "    def planted = samplesheetToList(params.get(\"input\"), \"schema.json\")" }' \
  'workflows/pgx.nf:.*reads the samplesheet outside the intake gate'
# A new subworkflow parses it.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant subworkflow subworkflows/local/planted/main.nf \
  'BEGIN { print "workflow PLANTED {"; print "    main:"; print "    ch = channel.fromPath(params?.input).splitCsv(header: true)"; print "}" }' \
  'subworkflows/local/planted/main.nf:.*reads the samplesheet outside the intake gate'
# A module reads --input in a helper.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant module modules/local/input_validation/main.nf \
  '{ print } /^process GVCF_PRECHECK / { print "    // planted"; print "    def planted = file(params.input).text" }' \
  'modules/local/input_validation/main.nf:.*reads the samplesheet outside the intake gate'
# A precheck after the gate checks the format itself, on the column.
# shellcheck disable=SC2016  # the awk program and the planted Groovy are literal
plant format modules/local/input_validation/main.nf \
  '{ print } /^    bash "\$\{validator\}" alignment/ { print "    og identity format --role \"${role}\" --input \"${alignment}\"" }' \
  'og identity format outside INTAKE_FORMAT (in ALIGNMENT_PRECHECK)'

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
