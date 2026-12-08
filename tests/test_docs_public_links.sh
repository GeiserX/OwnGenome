#!/usr/bin/env bash
# Two doc links that failed a reader in the 1.0 user test:
#   1. a GitHub stargazers page answers 404 to a visitor who is not signed
#      in, so no README or docs page links one (the repository page answers);
#   2. the "Every upgrade" steps of UPGRADING.md name no fixed release in
#      their git checkout, or the steps go stale at the next release.
# Each check first runs on a planted bad page, so it can fail.
#
# Run: bash tests/test_docs_public_links.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# stargazers FILE...: the lines that link a stargazers page.
stargazers() { grep -Hn 'github\.com/[^/"]*/[^/"]*/stargazers' "$@" || true; }
# fixed_checkout FILE: the "Every upgrade" lines that check out a fixed release.
fixed_checkout() {
  awk '/^## /{on = ($0 == "## Every upgrade")} on && /git checkout v[0-9]/' "$1"
}

printf '<a href="https://github.com/o/r/stargazers">x</a>\n' > "$WORK/bad.md"
if [ -n "$(stargazers "$WORK/bad.md")" ]; then pass "control: a planted stargazers link is found"
else fail "control: a planted stargazers link is not found"; fi
printf '## Every upgrade\n    git checkout v1.0.0\n## Upgrading to 1.0\n' > "$WORK/UPGRADING.md"
if [ -n "$(fixed_checkout "$WORK/UPGRADING.md")" ]; then pass "control: a planted fixed release is found"
else fail "control: a planted fixed release is not found"; fi

mapfile -t pages < <(cd "$REPO" && git ls-files README.md 'docs/*.md' 'docs/**/*.md' | sed "s#^#${REPO}/#")
hits=$(stargazers "${pages[@]}")
if [ -z "$hits" ]; then pass "no README or docs page links a stargazers page"
else fail "stargazers links (404 when signed out): ${hits}"; fi
hits=$(fixed_checkout "$REPO/UPGRADING.md")
if [ -z "$hits" ]; then pass "\"Every upgrade\" names no fixed release"
else fail "\"Every upgrade\" checks out a fixed release: ${hits}"; fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
