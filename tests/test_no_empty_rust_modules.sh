#!/usr/bin/env bash
# No tracked rust/**/*.rs file may be empty: every one needs something
# besides blank space, // comments and /* */ block comments (nested ones
# too). An empty placeholder
# module ("Empty until its unit lands") compiles, so clippy and the build
# never flag it, and it reads as code that exists. A file with any code line
# passes. First a planted tree: files holding only // comments, only a
# block comment, nested block comments, or a mix are flagged; a file with
# code after a block comment, or with a string holding /*, is not. Then the
# real tree.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
T="${W}/tree"
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# has_code FILE: true when FILE has a character outside blank space, //
# comments and /* */ comments (Rust nests these). The first such character
# ends the scan, so a comment marker inside a string literal is never read:
# the string's opening quote is already code.
has_code() {
  awk '{ s = s $0 "\n" }
    END {
      n = length(s); depth = 0
      for (i = 1; i <= n; i++) {
        d = substr(s, i, 2)
        if (depth > 0) {
          if (d == "/*") { depth++; i++ } else if (d == "*/") { depth--; i++ }
          continue
        }
        if (d == "//") { j = index(substr(s, i), "\n"); if (!j) break; i += j - 1; continue }
        if (d == "/*") { depth = 1; i++; continue }
        if (substr(s, i, 1) !~ /[[:space:]]/) exit 0
      }
      exit 1
    }' "$1"
}

# empty_modules ROOT: print each tracked rust/**/*.rs file of the git tree
# ROOT that holds nothing but blank space and comments. Sets
# scanned to the number of .rs files read, so call it outside $( ).
empty_modules() {
  local root=$1 f
  scanned=0
  while IFS= read -r -d '' f; do
    scanned=$((scanned + 1))
    has_code "${root}/${f}" || printf '%s\n' "$f"
  done < <(git -C "$root" ls-files -z -- 'rust/*.rs')
}

# --- planted tree ---------------------------------------------------------
mkdir -p "${T}/rust/crates/x/src"
git -C "$T" init -q
printf '//! The crossovers. Empty until its unit lands.\n\n    // indented\n' > "${T}/rust/crates/x/src/empty.rs"
printf '//! Real code.\n\npub fn x() {}\n' > "${T}/rust/crates/x/src/real.rs"
printf '/* placeholder */\n' > "${T}/rust/crates/x/src/block.rs"
printf '/* outer /* inner */ still a comment */\n// and a line\n' > "${T}/rust/crates/x/src/nested.rs"
printf '//! Doc.\n/*\n * placeholder\n */\n\n// more\n' > "${T}/rust/crates/x/src/mixed.rs"
printf '/* about */ pub fn y() {}\n' > "${T}/rust/crates/x/src/after.rs"
printf '// a comment\nconst S: &str = "/* not a comment";\n' > "${T}/rust/crates/x/src/string.rs"
git -C "$T" add rust

empty_modules "$T" > "${W}/out"
out=$(cat "${W}/out")
want=$(printf 'rust/crates/x/src/%s.rs\n' block empty mixed nested)
if [ "$(sort <<< "$out")" = "$want" ]; then ok "planted: exactly the comment-only files are flagged"
else bad "planted: expected $(tr '\n' ' ' <<< "$want")got: ${out:-nothing}"; fi
if [ "$scanned" -eq 7 ]; then ok "planted: all 7 files were read"
else bad "planted: expected 7 files read, got ${scanned}"; fi

# --- the real tree --------------------------------------------------------
empty_modules "$REPO" > "${W}/out"
out=$(cat "${W}/out")
if [ "$scanned" -gt 0 ]; then ok "this checkout: ${scanned} .rs files read"
else bad "this checkout: no tracked rust/**/*.rs file was read"; fi
if [ -z "$out" ]; then ok "this checkout: no empty .rs file"
else
  bad "this checkout: these .rs files hold only comments; delete each one and its mod line, or add its code:"
  sed 's/^/  /' "${W}/out"
fi

[ "$fails" -eq 0 ] || { echo "${fails} check(s) failed"; exit 1; }
echo "all checks passed"
