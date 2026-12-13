#!/usr/bin/env bash
# tests/parity/known.tsv merges with git's union driver (.gitattributes), so two
# pull requests that each add rows at the same place land without a conflict:
# git keeps both sides' lines. Union merges line by line and never fails, so
# this test holds the file to the shape a union merge cannot quietly break:
#   - it ends with a newline (otherwise a row added after the last line by one
#     side and another by the other side can join into one line);
#   - every row that is not a comment or blank has exactly 4 tab-separated,
#     non-empty columns: tool, case, item, reason (a joined row has 7);
#   - no row appears twice (a union merge of the same row added twice).
# The same (tool, case, item) may repeat with a different reason: the file
# records each deliberate golden update, and nothing reads it as a lookup.
# Planted files show each check fails, then two branches that both append rows
# replay with git cherry-pick, as the lander does: clean with the attribute,
# a conflict without it.
set -uo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
KNOWN="${REPO}/tests/parity/known.tsv"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok() { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# check FILE: prints one line per problem, exits 1 when there is any.
check() {
  local f=$1 rc=0
  if [ -s "$f" ] && [ -n "$(tail -c 1 "$f")" ]; then echo "${f}: the last line has no newline"; rc=1; fi
  awk -F'\t' '
    /\r/ { printf "%s:%d: a carriage return (CRLF line end)\n", FILENAME, FNR; rc = 1; next }
    /^#/ || /^$/ { next }
    { bad = (NF != 4); for (i = 1; i <= NF; i++) if ($i !~ /[^ ]/) bad = 1
      if (bad) { printf "%s:%d: %d columns, want 4 non-empty (tool, case, item, reason)\n", FILENAME, FNR, NF; rc = 1 }
      if (seen[$0]++) { printf "%s:%d: the same row as line %d\n", FILENAME, FNR, first[$0]; rc = 1 } else first[$0] = FNR }
    END { exit rc }' "$f" || rc=1
  return "$rc"
}

# --- planted controls -------------------------------------------------------------
printf '# c\n\nt\tc\ti\treason one\nt\tc\ti\treason two\n' > "${T}/good.tsv"
if out=$(check "${T}/good.tsv"); then ok "a well-formed file passes, the same key with two reasons included"
else bad "a well-formed file failed: ${out}"; fi
printf 't\tc\ti\tr' > "${T}/nonl.tsv"
if out=$(check "${T}/nonl.tsv"); then bad "a file without a final newline passed"
elif grep -q 'no newline' <<< "$out"; then ok "no final newline fails: ${out}"
else bad "no final newline failed for another reason: ${out}"; fi
printf 't\tc\ti\tr\tt2\tc2\ti2\n' > "${T}/joined.tsv"
if out=$(check "${T}/joined.tsv"); then bad "a row with 7 columns (two joined rows) passed"
elif grep -q '7 columns' <<< "$out"; then ok "two joined rows fail: ${out}"
else bad "two joined rows failed for another reason: ${out}"; fi
printf 't\tc\ti\n' > "${T}/three.tsv"
if check "${T}/three.tsv" > /dev/null; then bad "a row with 3 columns passed"; else ok "a row with 3 columns fails"; fi
printf 't\tc\t\tr\n' > "${T}/empty.tsv"
if check "${T}/empty.tsv" > /dev/null; then bad "a row with an empty column passed"; else ok "a row with an empty column fails"; fi
printf 't\tc\t \tr\n' > "${T}/blank.tsv"
if check "${T}/blank.tsv" > /dev/null; then bad "a row with a column of spaces passed"; else ok "a row with a column of spaces fails"; fi
printf 't\tc\ti\tr\nt\tc\ti\tr\r\n' > "${T}/crlf.tsv"
if out=$(check "${T}/crlf.tsv"); then bad "a CRLF row (the same row again, or an empty last column) passed"
elif grep -q 'carriage return' <<< "$out"; then ok "a CRLF line end fails: ${out}"
else bad "a CRLF row failed for another reason: ${out}"; fi
printf 't\tc\ti\tr\nt\tc\ti\tr\n' > "${T}/dup.tsv"
if out=$(check "${T}/dup.tsv"); then bad "the same row twice passed"
elif grep -q 'same row as line 1' <<< "$out"; then ok "the same row twice fails: ${out}"
else bad "the same row twice failed for another reason: ${out}"; fi

# --- the real file and its attribute ------------------------------------------------
if out=$(check "$KNOWN"); then ok "tests/parity/known.tsv is well formed"
else bad "tests/parity/known.tsv:"; printf '%s\n' "$out" | sed 's/^/  /'; fi
attr=$(cd "$REPO" && git check-attr merge -- tests/parity/known.tsv 2>/dev/null)
if [ "$attr" = "tests/parity/known.tsv: merge: union" ]; then ok "known.tsv merges with the union driver"
else bad "known.tsv has no merge=union attribute (${attr:-git check-attr gave nothing})"; fi

# --- two branches that both append rows, replayed as the lander does -----------------
# replay WITH_ATTR: main, then branches a and b each append a row; b is cherry-picked
# onto a. Prints the result file. Exits 1 on a conflict.
replay() {
  local g="${T}/g-$1"
  rm -rf "$g"; mkdir -p "$g/tests/parity"
  git -C "$g" init -q
  git -C "$g" config user.name test; git -C "$g" config user.email test@example.invalid
  git -C "$g" config commit.gpgsign false; git -C "$g" config core.hooksPath /dev/null
  if [ "$1" = with ]; then cp "${REPO}/.gitattributes" "$g/.gitattributes"; else : > "$g/.gitattributes"; fi
  printf '# h\nt\tc\ti\tbase\n' > "$g/tests/parity/known.tsv"
  git -C "$g" add -A; git -C "$g" commit -qm base
  git -C "$g" checkout -qb a; printf 'ta\tca\tia\tfrom a\n' >> "$g/tests/parity/known.tsv"; git -C "$g" commit -qam a
  git -C "$g" checkout -q -b b HEAD~1; printf 'tb\tcb\tib\tfrom b\n' >> "$g/tests/parity/known.tsv"; git -C "$g" commit -qam b
  git -C "$g" checkout -q a
  git -C "$g" cherry-pick "$(git -C "$g" rev-parse b)" > /dev/null 2>&1 || return 1
}
# The result is checked as the file on disk: a captured copy would lose a missing final newline.
got="${T}/g-with/tests/parity/known.tsv"
if replay with && grep -q 'from a' "$got" && grep -q 'from b' "$got" && check "$got" > /dev/null; then
  ok "two branches that append rows replay with no conflict and keep both rows"
else bad "the replay with the attribute did not keep both rows cleanly: $(cat "$got" 2>/dev/null)"; fi
if replay without > /dev/null; then bad "the replay without the attribute did not conflict: the replay test proves nothing"
else ok "without the attribute the same replay conflicts (the control)"; fi

if [ "$fails" -gt 0 ]; then echo "${fails} check(s) failed"; exit 1; fi
echo "All known.tsv checks passed."
