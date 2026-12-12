#!/usr/bin/env bash
# Step 21 alone, without a PyPGx check or step 36 consensus to explain it.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
og=${OG:-$root/bin/og}
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
mkdir -p "$d/X/cyrius"
printf 'Sample\tGenotype\tFilter\nX\tNone\tnot_run_long_reads\n' >"$d/X/cyrius/X_cyp2d6.tsv"
"$og" summary collect --sample X --sample-dir "$d/X" --out "$d/summary.json" --assets "$root/assets" >/dev/null
jq '.secondary_findings=false' "$d/summary.json" >"$d/input.json"
"$og" report render --summary "$d/input.json" -o "$d/report.txt" -o "$d/report.html" >/dev/null
"$og" live results "$d/input.json" --sample X >"$d/live.json"
rc=0
for surface in report.txt report.html live.json; do
    if grep -q 'not called: unsupported platform (long reads)' "$d/$surface"; then
        echo "PASS $surface"
    else
        echo "FAIL $surface missing Cyrius reason"
        rc=1
    fi
done
exit "$rc"
