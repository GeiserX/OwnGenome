#!/usr/bin/env bash
# No tracked rust/**/*.rs file may be empty: every one needs at least one
# line that is not blank and not a // or //! comment. An empty placeholder
# module ("Empty until its unit lands") compiles, so clippy and the build
# never flag it, and it reads as code that exists. A file with any code line
# passes. First a planted tree: a comment-only file is flagged, a file with
# code is not. Then the real tree.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
T="${W}/tree"
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# empty_modules ROOT: print each tracked rust/**/*.rs file of the git tree
# ROOT that has no line other than blank lines and // or //! comments. Sets
# scanned to the number of .rs files read, so call it outside $( ).
empty_modules() {
  local root=$1 f
  scanned=0
  while IFS= read -r -d '' f; do
    scanned=$((scanned + 1))
    grep -qvE '^[[:space:]]*(//.*)?$' "${root}/${f}" || printf '%s\n' "$f"
  done < <(git -C "$root" ls-files -z -- 'rust/*.rs')
}

# --- planted tree ---------------------------------------------------------
mkdir -p "${T}/rust/crates/x/src"
git -C "$T" init -q
printf '//! The crossovers. Empty until its unit lands.\n\n    // indented\n' > "${T}/rust/crates/x/src/empty.rs"
printf '//! Real code.\n\npub fn x() {}\n' > "${T}/rust/crates/x/src/real.rs"
git -C "$T" add rust

empty_modules "$T" > "${W}/out"
out=$(cat "${W}/out")
if [ "$out" = "rust/crates/x/src/empty.rs" ]; then ok "planted: only the comment-only file is flagged"
else bad "planted: expected only rust/crates/x/src/empty.rs, got: ${out:-nothing}"; fi
if [ "$scanned" -eq 2 ]; then ok "planted: both files were read"
else bad "planted: expected 2 files read, got ${scanned}"; fi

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
