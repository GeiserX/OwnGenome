#!/usr/bin/env bash
# Guard's unit-test glob runs this on the entire pipeline. Intake checks
# receipts at run time (scripts/ci/intake-runtime.sh). Analysis consumes
# the resulting channels, so prevent an independent source of sheet paths
# anywhere in the wiring, including a newly added module or Groovy helper.
set -euo pipefail
export LC_ALL=C
repo=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
gate=workflows/intake.nf

# Check both names and producers. In particular, renaming ch_intake to
# "checked" or returning a raw row from intake_rows is not a checked export.
gate_api() {
    awk '
      /^[[:space:]]*def +[a-zA-Z_][a-zA-Z_0-9]* *[(]/ {
          name = $2; sub(/[(].*/, "", name); print "function", name
      }
      /^[[:space:]]*workflow / { print "workflow", $2 }
      /^[[:space:]]*emit:/ { outputs = 1; next }
      outputs && /^}/ { outputs = 0; next }
      {
          sub(/\/\/.*/, "")
          if (!NF) next
          if (outputs || /params[.]input|splitCsv/ || $1 == "return" || $1 == "[sample:" || $1 == "given:") {
              $1 = $1
              print
          }
      }
    ' "$1" > "$work/api"
    diff -u "$work/expected" "$work/api"
}
cat > "$work/expected" <<'API'
function intake_columns
return ['fastq_1', 'fastq_2', 'bam', 'bam_index', 'cram', 'crai', 'vcf', 'vcf_index',
function intake_check
return intake_facts(rows)
function intake_facts
return rows.withIndex().collect { row, i ->
[sample: row.sample, row: i + 1, sex: row.sex ? row.sex.toLowerCase() : null,
given: columns.findAll { c -> row[c] }]
function intake_rows
if (!params.input) {
return intake_check(file(params.input, checkIfExists: true).splitCsv(header: true, strip: true), tools_list)
function intake_meta
return [id: row.sample, sex: row.sex ? row.sex.toLowerCase() : null]
workflow INTAKE
def sheet = file(params.input, checkIfExists: true).splitCsv(header: true, strip: true)
checked = INTAKE_FORMAT.out.input
fastq = ch_fastq
proof = ch_proof
versions = INTAKE_FORMAT.out.versions
API

# Outside the gate the only permitted parameter reads are literal dotted
# fields other than input. Never pass the params map, index it dynamically
# or call a getter. Fail closed on unfamiliar syntax, including split lines.
# Keep strings and inline comments in the scan: Groovy interpolates strings
# and code can follow a block comment on the same line.
wiring() {
    (
        cd "$1"
        find . \( -path ./.git -o -path ./.nextflow -o -path ./work -o -path ./rust/target \) -prune -o \
            \( -name '*.nf' -o -name '*.groovy' -o -name '*.config' \) \
            ! -path "./$gate" -type f -exec awk '
                function reject() {
                    print FILENAME ":" FNR ": samplesheet access outside the intake gate"
                    bad = 1
                }
                /^[[:space:]]*\/\// { next }
                FILENAME ~ /[.]config$/ && /^[[:space:]]*params[[:space:]]*[{][[:space:]]*$/ { next }
                {
                    if (/splitCsv|samplesheetToList|fromSamplesheet|intake_sheet/) reject()
                    if (/workflows\/intake|from .*\/intake[^a-zA-Z_]/ &&
                        !(FILENAME == "./main.nf" && /^include [{] INTAKE; intake_rows [}] from /)) reject()
                    exports = $0
                    gsub(/INTAKE[.]out[.](checked|fastq|proof|versions)([^a-zA-Z_0-9]|$)/, " ", exports)
                    if (exports ~ /INTAKE[.]out/) reject()
                    line = $0
                    while (match(line, /(^|[^a-zA-Z_0-9])params([^a-zA-Z_0-9]|$)/)) {
                        line = substr(line, RSTART + RLENGTH - 1)
                        if (line ~ /^[.]keySet[(][)]/) continue
                        if (line !~ /^[.][a-zA-Z_][a-zA-Z_0-9]*/ ||
                            line ~ /^[.]input([^a-zA-Z_0-9]|$)/ ||
                            line ~ /^[.][a-zA-Z_0-9]+[[:space:]]*[(]/ ||
                            line ~ /^[.](get|getAt|property|properties|values|entrySet)([^a-zA-Z_0-9]|$)/) {
                            reject()
                            break
                        }
                    }
                }
                END { exit bad }
            ' {} +
    )
}

gate_api "$repo/$gate"
wiring "$repo"
echo 'ok: checked gate exports and no independent samplesheet access'

cp "$repo/$gate" "$work/raw.nf"
echo 'def intake_sheet() { return file(params.input).splitCsv(header: true) }' >> "$work/raw.nf"
if gate_api "$work/raw.nf" >/dev/null; then echo 'missed raw helper' >&2; exit 1; fi
sed 's/checked  = INTAKE_FORMAT.out.input/checked  = ch_intake/' "$repo/$gate" > "$work/raw.nf"
if gate_api "$work/raw.nf" >/dev/null; then echo 'missed raw channel export' >&2; exit 1; fi
echo 'ok: planted raw helper and unchecked channel rejected'

# Exercise the same scan on a main workflow, existing and new analysis
# modules, and a helper. Each route alone must turn the check red.
plant() {
    local file=$1 code=$2
    mkdir -p "$work/plant/$(dirname "$file")"
    printf '%s\n' "$code" > "$work/plant/$file"
    if wiring "$work/plant" > "$work/refusal" || ! grep -qF "./$file:" "$work/refusal"; then
        echo "missed samplesheet bypass in $file" >&2
        exit 1
    fi
    rm "$work/plant/$file"
    echo "ok: planted bypass in $file rejected"
}
plant main.nf "UPSTREAM(ch_fastq, channel.fromPath(params[ 'input' ]), ch_bam_given)"
plant main.nf "include { leak as paths } from './workflows/intake'"
plant modules/local/deepvariant/main.nf '/* x */ def raw = file(params.input).readLines()'
plant modules/local/work/main.nf 'def raw = file(params.input)'
plant modules/local/new_analysis/main.nf 'def raw = params.getAt("input")'
plant workflows/analysis.nf 'def p = params'
plant lib/RawSheet.groovy 'static pathOf() { file(params?.input) }'
plant subworkflows/analysis.nf 'def raw = INTAKE.out.unchecked'

# A conversion changes both hashes and the role, but keeps the source
# column. Even identical bytes from a different row, column or processing
# stage must not satisfy the converted file's receipt.
receipt=$repo/bin/og-intake-receipt
cd "$work"
printf 'converted\n' > data
printf 'index\n' > idx
"$receipt" write 2 bam:cram data idx converted
"$receipt" check 2 bam:cram data idx converted
grep -qx $'column\tcram' converted
grep -qx $'role\tbam' converted
for change in row column role file index; do
    case "$change" in
        row) "$receipt" write 1 bam:cram data idx wrong ;;
        column) "$receipt" write 2 bam data idx wrong ;;
        role) "$receipt" write 2 cram data idx wrong ;;
        file) "$receipt" write 2 bam:cram idx idx wrong ;;
        index) "$receipt" write 2 bam:cram data data wrong ;;
    esac
    if "$receipt" check 2 bam:cram data idx wrong 2> message; then
        echo "accepted wrong $change after conversion" >&2
        exit 1
    fi
    grep -q 'samplesheet row 2, column cram: .*receipt or sha256 mismatch' message
done
echo 'ok: converted BAM bound to source row and column, output role, file and index'
