#!/usr/bin/env bash
# scanner-red-control.sh: one red control of the personal-data scanner, as
# Guard's rust job runs it. The scanner's two files (personal_data.rs and
# lookaround.rs of og-dev) are put back to their state at a pinned pre-fix
# commit, the tests named by a filter run against them, and the control
# passes only when that run fails, with each named regression test FAILED
# and each named positive control ok. The fixed files come back on exit,
# whatever happens.
#
# Usage: scripts/ci/scanner-red-control.sh COMMIT FILTER TEST... [-- OK_TEST...]
#   COMMIT   the pinned commit that still has the scanner before the fix
#   FILTER   the cargo test name filter (round3_ etc.); each TEST is a name
#            after it, so the log must show "FILTER TEST ... FAILED"
#   OK_TEST  tests after "--" that must still pass ("FILTER OK_TEST ... ok")
#
# Run it from rust/ (Guard's working directory). Env: RUNNER_TEMP (scratch,
# default a new temp directory), CARGO (default cargo).
set -euo pipefail

usage() { echo "Usage: $0 COMMIT FILTER TEST... [-- OK_TEST...]" >&2; exit 2; }
[ $# -ge 3 ] || usage
before=$1 filter=$2
shift 2
red=() ok=()
while [ $# -gt 0 ] && [ "$1" != -- ]; do red+=("$1"); shift; done
if [ $# -gt 0 ]; then shift; ok=("$@"); fi
[ "${#red[@]}" -gt 0 ] || usage
[[ "$before" =~ ^[0-9a-f]{40}$ ]] || { echo "ERROR: COMMIT must be a full commit id, got '${before}'" >&2; exit 2; }
[[ "$filter" =~ ^[a-z0-9_]+$ ]] || { echo "ERROR: FILTER must be a test name prefix, got '${filter}'" >&2; exit 2; }

source=crates/og-dev/src/personal_data.rs
matcher=crates/og-dev/src/lookaround.rs
for f in "$source" "$matcher"; do
  [ -f "$f" ] || { echo "ERROR: ${f} not found; run this from rust/" >&2; exit 2; }
done

own_tmp=false tmp=${RUNNER_TEMP:-}
if [ -z "$tmp" ]; then tmp=$(mktemp -d); own_tmp=true; fi
saved_source="${tmp}/${filter}personal-fixed.rs"
saved_matcher="${tmp}/${filter}matcher-fixed.rs"
cp "$source" "$saved_source"
cp "$matcher" "$saved_matcher"
restore() {
  cp "$saved_source" "$source"
  cp "$saved_matcher" "$matcher"
  if "$own_tmp"; then rm -rf "$tmp"; fi
}
trap restore EXIT

git cat-file -e "${before}^{commit}" 2>/dev/null || git fetch --quiet --depth=1 origin "$before"
git show "${before}:rust/${source}" > "$source"
git show "${before}:rust/${matcher}" > "$matcher"

log="${tmp}/scanner-${filter}red.log"
rc=0
"${CARGO:-cargo}" test -p og-dev --locked --no-fail-fast "$filter" > "$log" 2>&1 || rc=$?
cat "$log"
[ "$rc" -ne 0 ] || { echo "ERROR: the pre-fix scanner passed the ${filter} tests"; exit 1; }
for test in "${red[@]}"; do
  grep -E "${filter}${test} .*FAILED" "$log" || { echo "ERROR: missing red control ${filter}${test}"; exit 1; }
done
for test in ${ok[@]+"${ok[@]}"}; do
  grep -E "${filter}${test} .*ok" "$log" || { echo "ERROR: positive control ${filter}${test} did not pass"; exit 1; }
done
echo "Control: ${#red[@]} ${filter} regression(s) failed against ${before:0:12}${ok[*]:+, and ${#ok[@]} positive control(s) passed}."
