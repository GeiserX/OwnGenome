#!/usr/bin/env bash
# The parity record of archived oracle differences and deliberate golden updates
# lives in tests/parity/known.tsv (frozen, no new rows) and in one fragment per
# pull request, tests/parity/known.d/<name>.tsv. Many open pull requests each
# added rows to the end of known.tsv, and GitHub reports every such pair as a
# conflict: its mergeability check ignores custom merge drivers such as union.
# A file per pull request never conflicts.
# This test holds every one of those files to the same shape:
#   - it ends with a newline;
#   - every row that is not a comment or blank has exactly 4 tab-separated,
#     non-empty columns: tool, case, item, reason;
#   - no CRLF line ends;
#   - no row appears twice, in one file or across all of them.
# And it holds known.tsv frozen: a row is identified by its (tool, case, item),
# and the frozen record (tests/parity/known.frozen.sha256) holds the sha256 of that
# identity for each row known.tsv held when it was frozen. A row whose identity is
# not in the record, or one more row than the record holds for an identity, fails,
# naming known.d/ as the place for it. Removing a row, or editing its reason, is
# fine. known.d/ holds only .tsv files.
# The same (tool, case, item) may repeat with a different reason: the record
# keeps each deliberate golden update, and nothing reads it as a lookup.
# Planted files and trees show each check fails, then the real tree passes.
set -uo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
PARITY="${REPO}/tests/parity"
# The sha256 of the (tool, case, item) of each data row known.tsv held when it was
# frozen, one per row. Never add to it: new rows go in known.d/. Removing a row from
# known.tsv needs no change here.
FROZEN="${PARITY}/known.frozen.sha256"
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

# row_ids FILE: one line per data row: its line number, a tab, the sha256 of its
# (tool, case, item).
row_ids() { perl -MDigest::SHA=sha256_hex -nle 'next if /^#/ || /^$/; my @c = split /\t/, $_, -1; print "$.\t", sha256_hex(join "\t", @c[0 .. 2])' "$1"; }

# check_tree DIR FROZEN: checks DIR/known.tsv and every DIR/known.d/*.tsv, and that
# every row of DIR/known.tsv is in the frozen record FROZEN.
# Prints one line per problem, exits 1 when there is any.
check_tree() {
  local dir=$1 frozen=$2 rc=0 f n
  local files=("${dir}/known.tsv")
  if [ -d "${dir}/known.d" ]; then
    for f in "${dir}/known.d"/* "${dir}/known.d"/.*; do
      case ${f##*/} in .|..) continue ;; esac
      [ -e "$f" ] || [ -L "$f" ] || continue
      case $f in
        *.tsv)
          if [ -f "$f" ]; then files+=("$f")
          else echo "${f}: not a regular file: known.d/ holds only regular .tsv fragments"; rc=1; fi ;;
        *) echo "${f}: known.d/ holds only .tsv fragments"; rc=1 ;;
      esac
    done
  fi
  for f in "${files[@]}"; do check "$f" || rc=1; done
  # Only rows across two files: check() already names a repeat inside one file.
  awk -F'\t' '
    /^#/ || /^$/ || /\r/ { next }
    $0 in file { if (file[$0] != FILENAME) { printf "%s:%d: the same row as %s:%d\n", FILENAME, FNR, file[$0], line[$0]; rc = 1 }; next }
    { file[$0] = FILENAME; line[$0] = FNR }
    END { exit rc }' "${files[@]}" || rc=1
  if [ ! -s "$frozen" ]; then echo "${frozen}: the frozen record is missing or empty"; return 1; fi
  for n in $(row_ids "${dir}/known.tsv" | awk -F'\t' 'NR == FNR { frozen[$1]++; next } ++seen[$2] > frozen[$2] { print $1 }' "$frozen" -); do
    echo "${dir}/known.tsv:${n}: a row whose (tool, case, item) is not in the frozen record ${frozen##*/}, or one more row for it than the record holds. known.tsv takes no new rows: put them in tests/parity/known.d/<pr-topic>.tsv instead, one file per pull request (same 4 columns), so pull requests do not conflict"
    rc=1
  done
  return "$rc"
}

# --- planted controls: one file -----------------------------------------------------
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

# --- planted controls: a tree with known.tsv and known.d/ ---------------------------
# tree NAME: a fresh tree with a 2-row known.tsv, its frozen record and one good fragment.
tree() {
  local d="${T}/tree-$1"
  mkdir -p "$d/known.d"
  printf '# h\nt\tc\ti\tbase\nt\tc\ti\tbase two\n' > "$d/known.tsv"
  row_ids "$d/known.tsv" | cut -f2 > "$d/known.frozen"
  printf '# fragment\nfa\tca\tia\tfrom a\n' > "$d/known.d/a.tsv"
  echo "$d"
}
d=$(tree good)
if out=$(check_tree "$d" "$d/known.frozen"); then ok "a well-formed tree passes"; else bad "a well-formed tree failed: ${out}"; fi
d=$(tree nodir); rm -rf "$d/known.d"
if out=$(check_tree "$d" "$d/known.frozen"); then ok "a tree with no known.d/ passes"; else bad "a tree with no known.d/ failed: ${out}"; fi
d=$(tree col); printf 'fb\tcb\tfrom b\n' > "$d/known.d/b.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a fragment with a missing column passed"
elif grep -q 'known.d/b.tsv:1: 3 columns' <<< "$out"; then ok "a fragment with a missing column fails: ${out}"
else bad "a fragment with a missing column failed for another reason: ${out}"; fi
d=$(tree nonl); printf 'fb\tcb\tib\tfrom b' > "$d/known.d/b.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a fragment without a final newline passed"
elif grep -q 'b.tsv: the last line has no newline' <<< "$out"; then ok "a fragment without a final newline fails"
else bad "a fragment without a final newline failed for another reason: ${out}"; fi
d=$(tree crossfrag); printf 'fa\tca\tia\tfrom a\n' > "$d/known.d/b.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "the same row in two fragments passed"
elif grep -q 'known.d/b.tsv:1: the same row as .*known.d/a.tsv:2' <<< "$out"; then ok "the same row in two fragments fails: ${out}"
else bad "the same row in two fragments failed for another reason: ${out}"; fi
d=$(tree crossknown); printf 't\tc\ti\tbase\n' > "$d/known.d/b.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a fragment row already in known.tsv passed"
elif grep -q 'known.d/b.tsv:1: the same row as .*known.tsv:2' <<< "$out"; then ok "a fragment row already in known.tsv fails: ${out}"
else bad "a fragment row already in known.tsv failed for another reason: ${out}"; fi
d=$(tree grow); printf 'tn\tcn\tin\tnew row\n' >> "$d/known.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a new row in known.tsv past the frozen count passed"
elif grep -q 'known.tsv takes no new rows: put them in tests/parity/known.d/' <<< "$out"; then ok "a new row in known.tsv fails: ${out}"
else bad "a new row in known.tsv failed for another reason: ${out}"; fi
d=$(tree shrink); printf '# h\nt\tc\ti\tbase\n' > "$d/known.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then ok "a row removed from known.tsv passes"; else bad "a row removed from known.tsv failed: ${out}"; fi
d=$(tree ext); printf 'fb\tcb\tib\tfrom b\n' > "$d/known.d/b.txt"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a fragment not named .tsv passed"
elif grep -q 'holds only .tsv fragments' <<< "$out"; then ok "a fragment not named .tsv fails"
else bad "a fragment not named .tsv failed for another reason: ${out}"; fi

d=$(tree twodot); printf 'fb\tcb\tfrom b\n' > "$d/known.d/..b.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a fragment whose name starts with two dots was not checked"
elif grep -q 'known.d/..b.tsv:1: 3 columns' <<< "$out"; then ok "a fragment whose name starts with two dots is checked: ${out}"
else bad "a fragment whose name starts with two dots failed for another reason: ${out}"; fi

d=$(tree notfile); mkdir "$d/known.d/b.tsv"; ln -s missing.tsv "$d/known.d/c.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a directory and a dangling symlink named .tsv passed"
elif grep -q 'known.d/b.tsv: not a regular file' <<< "$out" && grep -q 'known.d/c.tsv: not a regular file' <<< "$out"; then ok "a .tsv entry that is not a regular file fails: ${out}"
else bad "a .tsv entry that is not a regular file failed for another reason, or only one failed: ${out}"; fi

d=$(tree 'co:lon'); printf 'fa\tca\tia\tfrom a\n' > "$d/known.d/b.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "the same row in two fragments passed under a path with a colon"
elif grep -q 'known.d/b.tsv:1: the same row as .*known.d/a.tsv:2' <<< "$out"; then ok "the same row in two fragments fails under a path with a colon: ${out}"
else bad "the same row in two fragments failed for another reason under a path with a colon: ${out}"; fi

d=$(tree swap); printf '# h\nt\tc\ti\tbase\ntn\tcn\tin\tnew row\n' > "$d/known.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "a row removed from known.tsv and a new row added passed"
elif grep -q 'known.tsv:3: a row whose (tool, case, item) is not in the frozen record.*known.tsv takes no new rows: put them in tests/parity/known.d/' <<< "$out"; then ok "a row removed and a new row added in known.tsv fails: ${out}"
else bad "a row removed and a new row added in known.tsv failed for another reason: ${out}"; fi

d=$(tree reason); printf '# h\nt\tc\ti\tbase, reworded\nt\tc\ti\tbase two\n' > "$d/known.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then ok "a reworded reason in known.tsv passes"; else bad "a reworded reason in known.tsv failed: ${out}"; fi
d=$(tree third); printf 't\tc\ti\ta third reason\n' >> "$d/known.tsv"
if out=$(check_tree "$d" "$d/known.frozen"); then bad "one more row for a frozen (tool, case, item) passed"
elif grep -q 'known.tsv:4: a row whose (tool, case, item) is not in the frozen record' <<< "$out"; then ok "one more row for a frozen (tool, case, item) fails: ${out}"
else bad "one more row for a frozen (tool, case, item) failed for another reason: ${out}"; fi

# --- the real tree ------------------------------------------------------------------
if out=$(check_tree "$PARITY" "$FROZEN"); then ok "tests/parity/known.tsv and known.d/ are well formed, known.tsv holds no new rows"
else bad "tests/parity/known.tsv and known.d/:"; printf '%s\n' "$out" | sed 's/^/  /'; fi

if [ "$fails" -gt 0 ]; then echo "${fails} check(s) failed"; exit 1; fi
echo "All known.tsv and known.d/ checks passed."
