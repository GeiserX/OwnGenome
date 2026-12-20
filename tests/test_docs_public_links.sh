#!/usr/bin/env bash
# Two doc links that failed a reader in the 1.0 user test:
#   1. a GitHub stargazers page answers 404 to a visitor who is not signed
#      in, so no tracked Markdown page links one (the repository page answers);
#   2. the "Every upgrade" steps of UPGRADING.md name no fixed release in
#      their git checkout, or the steps go stale at the next release.
# Each check first runs on planted pages, so it can fail: a stargazers link,
# a fixed release, and an UPGRADING.md without the "Every upgrade" heading.
#
# Run: bash tests/test_docs_public_links.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# stargazers FILE...: the lines that link a stargazers page. A file grep
# cannot read is an error, never "no link".
stargazers() {
  local rc=0
  grep -Hn 'github\.com/[^/"]*/[^/"]*/stargazers' "$@" || rc=$?
  [ "$rc" -le 1 ] || return "$rc"
}
# fixed_checkout FILE: the "Every upgrade" lines that check out a fixed
# release; exit 3 when the file has no "## Every upgrade" heading.
fixed_checkout() {
  awk '/^## /{on = ($0 == "## Every upgrade"); if (on) seen = 1}
       on && /git checkout v[0-9]/ {print}
       END {exit seen ? 0 : 3}' "$1"
}

printf '<a href="https://github.com/o/r/stargazers">x</a>\n' > "$WORK/bad.md"
if [ -n "$(stargazers "$WORK/bad.md")" ]; then pass "control: a planted stargazers link is found"
else fail "control: a planted stargazers link is not found"; fi
if ! stargazers "$WORK/missing.md" > /dev/null 2>&1; then pass "control: an unreadable page is an error"
else fail "control: an unreadable page passes"; fi
printf '## Every upgrade\n    git checkout v1.0.0\n## Upgrading to 1.0\n' > "$WORK/UPGRADING.md"
if [ -n "$(fixed_checkout "$WORK/UPGRADING.md")" ]; then pass "control: a planted fixed release is found"
else fail "control: a planted fixed release is not found"; fi
printf '## Standard upgrade\n    git checkout v2.0.0\n' > "$WORK/renamed.md"
if ! fixed_checkout "$WORK/renamed.md" > /dev/null; then pass "control: a missing heading is an error"
else fail "control: a missing heading passes"; fi

listed=$(git -C "$REPO" ls-files '*.md') || { echo "FAIL: git ls-files"; exit 1; }
mapfile -t pages <<< "$listed"
case " ${pages[*]} " in
  *" README.md "*" docs/index.md "* | *" docs/index.md "*" README.md "*) pass "${#pages[@]} pages listed" ;;
  *) fail "README.md and docs/index.md are not among the listed pages"; exit 1 ;;
esac
if hits=$(cd "$REPO" && stargazers "${pages[@]}"); then
  if [ -z "$hits" ]; then pass "no tracked Markdown page links a stargazers page"
  else fail "stargazers links (404 when signed out): ${hits}"; fi
else fail "grep could not read the pages"; fi
if hits=$(fixed_checkout "$REPO/UPGRADING.md"); then
  if [ -z "$hits" ]; then pass "\"Every upgrade\" names no fixed release"
  else fail "\"Every upgrade\" checks out a fixed release: ${hits}"; fi
else fail "UPGRADING.md has no \"## Every upgrade\" heading"; fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
