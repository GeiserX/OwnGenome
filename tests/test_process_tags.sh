#!/usr/bin/env bash
# A process that takes a sample's meta has tag "$meta.id", or "$meta.id" and
# ":<part>". og run state and og live find a sample's tasks by that tag
# (is_sample, rust/crates/og-runlog/src/tasks.rs), so without it the tasks of
# a step are missing there and the step never looks done.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
# scan FILE...: "FILE PROCESS yes|no" for each process with a meta input
scan() {
  awk '
    FNR == 1 {name = ""}
    /^process [A-Z0-9_]+ *\{/ {name = $2; tag = "no"; meta = 0}
    name == "" {next}
    /^ *tag *("\$(\{meta\.id\}|meta\.id)(["]|[:])|\{ *("\$(\{meta\.id\}|meta\.id)(["]|[:])|meta\.id *\}))/ {tag = "yes"}
    /val\(meta\)/ {meta = 1}
    /^ *(script|shell|exec):/ {if (meta) print FILENAME, name, tag; name = ""}' "$@"
}
mapfile -t modules < <(find "$root/modules" -name '*.nf' | sort)
scan "${modules[@]}" > "$d/found"
n=$(grep -c . "$d/found")
[ "$n" -ge 100 ] || { echo "FAIL only $n processes with a meta were found" >&2; exit 1; }
if grep ' no$' "$d/found"; then echo "FAIL the processes above have a meta and no tag with meta.id" >&2; exit 1; fi
echo "PASS $n processes with a meta have its tag"
# The control: one process without its tag is reported.
sed '/^ *tag /d' "$root/modules/local/cyrius/main.nf" > "$d/planted.nf"
[ "$(scan "$d/planted.nf")" = "$d/planted.nf CYRIUS no" ] || { echo 'FAIL a process without a tag was not reported' >&2; exit 1; }
echo 'PASS control: a process without a tag is reported'
# A prefix before the sample ID hides the task from is_sample.
# shellcheck disable=SC2016 # literal Nextflow tag text
sed 's/^ *tag .*/    tag "CYRIUS:$meta.id"/' "$root/modules/local/cyrius/main.nf" > "$d/prefixed.nf"
[ "$(scan "$d/prefixed.nf")" = "$d/prefixed.nf CYRIUS no" ] || { echo 'FAIL a tag with a prefix before meta.id was not reported' >&2; exit 1; }
echo 'PASS control: a tag with a prefix before meta.id is reported'
