#!/usr/bin/env bash
# The intake gate (workflows/intake.nf, docs/design/sample-identity.md)
# holds at run time: INTAKE_FORMAT writes a receipt for each file it checks
# (bin/og-intake-receipt), and every later intake task checks it before it
# reads the file. A file that reaches one by any other route stops the run,
# however the code that sent it read the samplesheet. The stub runs of
# .github/workflows/nextflow.yml plant such routes and must fail.
#
# This test checks what the gate exports, which a scan can know exactly:
#   1. the gate's functions are the allowlist below. Each returns facts with
#      no path (intake_rows, intake_check, intake_facts), a row's meta map
#      (intake_meta) or the column names (intake_columns); none returns a
#      row with its paths, so no other file can import one. A new function
#      fails here until it is reviewed and listed.
#   2. outside the gate, a read of --input or a samplesheet parser is only
#      warned about: the receipts, not this scan, keep such a read from
#      reaching an intake task.
# Red controls: a planted raw-row helper in the gate fails rule 1, and a
# planted parse in main.nf is warned about by rule 2.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

GATE=workflows/intake.nf
ALLOW='intake_check intake_columns intake_facts intake_meta intake_rows'
# A read of --input, or a samplesheet parser.
PARSE='params[?]?[.]input([^A-Za-z0-9_]|$)|params[?]?[.]["\047]input["\047]|params[[] *["\047]input["\047] *[]]|params[?]?[.](get|getAt)[(]["\047]input["\047]|splitCsv|samplesheetToList|fromSamplesheet'

# exports FILE: the names of FILE's top-level functions, sorted, one line.
exports() {
  awk '/^def [A-Za-z_][A-Za-z0-9_]*[ (]/ { n = $2; sub(/[(].*/, "", n); print n }' "$1" |
    LC_ALL=C sort | tr '\n' ' ' | sed 's/ $//'
}

# warnings ROOT: one line per read of --input or samplesheet parse outside
# the gate, in main.nf, workflows/, subworkflows/, modules/ and lib/.
warnings() {
  local root=$1 f
  (cd "$root" && {
    [ ! -f main.nf ] || echo main.nf
    for d in workflows subworkflows modules lib; do
      [ ! -d "$d" ] || find "$d" \( -name '*.nf' -o -name '*.groovy' \) -type f
    done
  } | LC_ALL=C sort) | while IFS= read -r f; do
    [ "$f" != "$GATE" ] || continue
    awk -v name="$f" -v re="$PARSE" '$0 ~ re { print name ":" NR ": reads the samplesheet outside the intake gate" }' "${root}/${f}"
  done
}

# --- 1. the gate exports only the allowlist ----------------------------------------
got=$(exports "${REPO}/${GATE}")
if [ "$got" = "$ALLOW" ]; then
  pass "the intake gate exports only: ${got}"
else
  fail "the intake gate exports '${got}', not the allowlist '${ALLOW}'"
fi
# Red control: a raw-row helper added to the gate.
cp "${REPO}/${GATE}" "${WORK}/intake.nf"
printf '\ndef intake_sheet() {\n    return file(params.input).splitCsv(header: true)\n}\n' >> "${WORK}/intake.nf"
planted=$(exports "${WORK}/intake.nf")
if [ "$planted" != "$ALLOW" ] && grep -q intake_sheet <<<"$planted"; then
  pass "red control: a planted intake_sheet() is not on the allowlist (${planted})"
else
  fail "red control: the planted intake_sheet() was not seen: ${planted}"
fi

# --- 2. reads of --input elsewhere: warnings only ------------------------------------
found=$(warnings "$REPO")
if [ -n "$found" ]; then
  echo "WARNING: these lines read the samplesheet outside the intake gate. A file they route into an intake task stops the run at its receipt check; check what they do with it:"
  echo "$found"
fi
pass "the scan for reads of --input outside the gate ran ($(printf '%s' "$found" | grep -c . || true) warning(s))"
# Red control: a planted parse in main.nf is warned about.
mkdir -p "${WORK}/plant"
cp "${REPO}/main.nf" "${WORK}/plant/"
cp -R "${REPO}/modules" "${REPO}/workflows" "${WORK}/plant/"
# shellcheck disable=SC2016  # the planted Groovy is literal
awk '{ print } /^    def sheet_facts = / { print "    def planted = file(params[ \"input\" ]).readLines()" }' \
  "${REPO}/main.nf" > "${WORK}/plant/main.nf"
if grep -q '^main.nf:.*reads the samplesheet outside the intake gate' <<<"$(warnings "${WORK}/plant")"; then
  pass "red control: a planted read of params[ \"input\" ] in main.nf is warned about"
else
  fail "red control: the planted read in main.nf was not warned about"
fi

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
