#!/usr/bin/env bash
# scripts/ci/train-required.sh, the last step of train-ok on a train tip.
#   With no .github/train-only in the tree it passes without asking GitHub.
#   With the marker it passes only when the base branch's rules list train-ok
#   as a required check, exactly; a missing check, a look-alike name and an
#   unreadable rule list all fail. A failed read is retried.
set -uo pipefail

SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/scripts/ci/train-required.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# A stub gh: prints $T/answer, or fails while $T/fail-left counts down. Logs each call.
mkdir -p "$T/bin"
cat > "$T/bin/gh" <<'STUB'
#!/usr/bin/env bash
echo "$*" >> "$STUB_DIR/calls"
if [ -s "$STUB_DIR/fail-left" ]; then
  n=$(cat "$STUB_DIR/fail-left")
  if [ "$n" -gt 0 ]; then echo $((n - 1)) > "$STUB_DIR/fail-left"; echo "HTTP 502" >&2; exit 1; fi
fi
cat "$STUB_DIR/answer"
STUB
printf '#!/bin/sh\nexit 0\n' > "$T/bin/sleep"
chmod +x "$T/bin/gh" "$T/bin/sleep"

# run WANT LABEL MARKER ANSWER FAILS [CALLS]: one case in a fresh tree.
run() {
  local want=$1 label=$2 marker=$3 answer=$4 failn=$5 calls=${6:-}
  local d="$T/tree"
  rm -rf "$d" "$T/calls" "$T/fail-left"; mkdir -p "$d/.github"
  [ "$marker" = yes ] && echo marker > "$d/.github/train-only"
  printf '%s' "$answer" > "$T/answer"
  echo "$failn" > "$T/fail-left"
  (cd "$d" && PATH="$T/bin:$PATH" STUB_DIR="$T" REPO=o/r BASE_REF=main GH_TOKEN=x bash "$SCRIPT") > "$T/out" 2>&1
  local rc=$? n=0
  [ -f "$T/calls" ] && n=$(wc -l < "$T/calls" | tr -d ' ')
  if [ "$rc" -ne "$want" ]; then bad "$label: exit $rc, want $want"; sed 's/^/  /' "$T/out"; return; fi
  if [ -n "$calls" ] && [ "$n" -ne "$calls" ]; then bad "$label: $n gh call(s), want $calls"; return; fi
  if [ "$n" -gt 0 ] && ! grep -q 'repos/o/r/rules/branches/main' "$T/calls"; then bad "$label: asked the wrong endpoint"; return; fi
  ok "$label"
}

REQ=$'actionlint\nci-ok\ntrain-ok\ne2e\n'
run 0 "no marker: passes without asking GitHub" no "" 0 0
run 0 "marker, main requires train-ok" yes "$REQ" 0 1
run 1 "marker, main does not require train-ok" yes $'actionlint\nci-ok\ne2e\n' 0 1
run 1 "marker, no required checks at all" yes "" 0 1
run 1 "marker, only a look-alike check" yes $'train-ok-x\nmy train-ok\n' 0 1
run 0 "marker, one failed read is retried" yes "$REQ" 1 2
run 1 "marker, the rules stay unreadable" yes "$REQ" 3 3

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All train-required checks passed."
