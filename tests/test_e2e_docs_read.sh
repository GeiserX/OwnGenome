#!/usr/bin/env bash
# The E2E reuse rule (scripts/ci/e2e-scope.sh reuse) lets a batch tip skip
# its legs when only docs pages changed, but never for a page the cases read:
# DOCS_READ in e2e-scope.sh lists those, and they also run every case on a
# pull request. The list is only as good as `e2e-scope.sh docs-reads`, which
# check runs too. It must fail when a line of code in a file a leg runs names
# a page that is not listed, in any form a case could write; when such a file
# reaches the docs directory, a page through a variable or a glob, or
# changelog.d/; and when a listed page is no longer named. Each form is
# planted into a scratch copy of those files and must be refused for its own
# reason. A comment line and a Markdown note must pass, as must the real tree.
# shellcheck disable=SC2016  # the planted lines are case text, never expanded here
set -uo pipefail
export LC_ALL=C

REPO=$(cd "$(dirname "$0")/.." && pwd)
S="${REPO}/scripts/ci/e2e-scope.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; fails=$((fails + 1)); }

if out=$("$S" docs-reads 2>&1); then ok "the real tree: ${out}"; else bad "the real tree: ${out}"; fi
mapfile -t DOCS_READ_PAGES < <(sed -n 's/^DOCS_READ=(\(.*\))$/\1/p' "$S" | tr ' ' '\n')
[ "${#DOCS_READ_PAGES[@]}" -gt 0 ] || bad "no DOCS_READ=(...) line on one line in ${S}"

# A page on the list runs every case on a pull request, and is in the
# nightly scope; a page that is not runs none.
all=$("${REPO}/scripts/ci/e2e-shards.sh" plan 1 | cut -f2 | sort)
for page in "${DOCS_READ_PAGES[@]}"; do
  printf '%s\n' "$page" > "${T}/changed"
  got=$("$S" select "${T}/changed" 2> /dev/null | sort)
  if [ -n "$got" ] && [ "$got" = "$all" ]; then ok "a change to ${page} runs every case"
  else bad "a change to ${page} runs $(wc -l <<< "$got" | tr -d ' ') of $(wc -l <<< "$all" | tr -d ' ') cases"; fi
  if "$S" scope | grep -qxF "$page"; then ok "${page} is in the nightly scope"; else bad "${page} is not in the nightly scope"; fi
done
printf '%s\n' docs/accuracy.md > "${T}/changed"
got=$("$S" select "${T}/changed" 2> /dev/null)
if [ -z "$got" ]; then ok "a change to docs/accuracy.md, which no case reads, runs nothing"; else bad "docs/accuracy.md runs: ${got}"; fi

# A scratch checkout: the files a leg may run (all of tests/e2e and
# scripts/ci) as they are, and every tracked docs page as an empty file.
R="${T}/root"
mkdir -p "$R"
(cd "$REPO" && git ls-files -z -- tests/e2e scripts/ci | xargs -0 tar -cf -) | tar -xf - -C "$R"
(cd "$REPO" && git ls-files -- docs) | while IFS= read -r f; do mkdir -p "$(dirname "${R}/${f}")"; : > "${R}/${f}"; done
git -C "$R" init -q
git -C "$R" add -A
if out=$(E2E_DOCS_ROOT="$R" "$S" docs-reads 2>&1); then ok "the scratch copy passes as the tree does"; else bad "the scratch copy: ${out}"; fi

# plant NAME CAUSE LINE: a new case file holding LINE must be refused for CAUSE.
plant() {
  local name=$1 cause=$2 line=$3 out rc=0
  printf '#!/usr/bin/env bash\n%s\n' "$line" > "${R}/tests/e2e/zz-plant.sh"
  git -C "$R" add tests/e2e/zz-plant.sh
  out=$(E2E_DOCS_ROOT="$R" "$S" docs-reads 2>&1) || rc=$?
  if [ "$rc" -eq 0 ]; then bad "${name}: a planted read passed"
  elif ! grep -qF -- "$cause" <<< "$out"; then bad "${name}: refused, but not for '${cause}': ${out}"
  else ok "${name}: refused"; fi
  git -C "$R" rm -q --cached tests/e2e/zz-plant.sh; rm -f "${R}/tests/e2e/zz-plant.sh"
}
VAR='through a variable or a glob'
plant "an unlisted page by \${REPO}" "docs/updating.md: a file a leg runs names it" 'cat "${REPO}/docs/updating.md"'
plant "an unlisted page by an unbraced \$ROOT" "docs/accuracy.md: a file a leg runs names it" 'cat "$ROOT/docs/accuracy.md"'
plant "an unlisted page, relative after a cd" "docs/troubleshooting.md: a file a leg runs names it" 'cd "$REPO" && grep -q x docs/troubleshooting.md'
plant "an unlisted page after code on a line with a comment" "docs/updating.md: a file a leg runs names it" 'cat "$REPO/docs/updating.md" # the update steps'
plant "an unlisted page in a string" "docs/updating.md: a file a leg runs names it" 'check "the page" has "see docs/updating.md" "$OUT"'
plant "a page that is not tracked" "docs/nowhere-yet.md: a file a leg runs names it" 'cat "$REPO/docs/nowhere-yet.md"'
plant "a page through a variable" "$VAR" 'cat "docs/${page}.md"'
plant "a variable below a subdirectory" "$VAR" 'cat "${REPO}/docs/results/${page}.md"'
plant "a glob below a subdirectory" "$VAR" 'ls "${REPO}/docs/results/"*'
plant "the docs directory by \${REPO}" "$VAR" 'grep -rq x "$REPO/docs"'
plant "docs/ as an argument" "$VAR" 'grep -rq x docs/'
plant "the bare word docs as an argument" "$VAR" 'grep -rq x docs'
plant "find over the docs" "$VAR" 'find docs -name x'
plant "changelog.d" "name changelog.d" 'cat changelog.d/x.md'

# A line that is all comment reads nothing, and Markdown under tests/e2e is
# read by people, not run: neither counts.
passes() {
  local name=$1 file=$2 body=$3 out
  printf '%s\n' "$body" > "${R}/${file}"
  git -C "$R" add "$file"
  if out=$(E2E_DOCS_ROOT="$R" "$S" docs-reads 2>&1); then ok "${name}: passes"; else bad "${name}: ${out}"; fi
  git -C "$R" rm -q --cached "$file"; rm -f "${R:?}/${file}"
}
passes "the word docs in a comment" tests/e2e/zz-plant.sh $'#!/usr/bin/env bash\n# what the docs say'
passes "an unlisted page in a comment line" tests/e2e/zz-plant.sh $'#!/usr/bin/env bash\n  # as docs/updating.md says'
passes "an unlisted page in a Markdown file" tests/e2e/zz-notes.md 'See [the steps](../../docs/updating.md).'

# A listed page that no file names any more: the list is stale.
grep -rlF docs/35-paralogs.md "$R/tests/e2e" "$R/scripts/ci" | while IFS= read -r f; do
  sed 's#docs/35-paralogs\.md#a page#g' "$f" > "${f}.new" && mv "${f}.new" "$f"
done
git -C "$R" add -A
out=$(E2E_DOCS_ROOT="$R" "$S" docs-reads 2>&1) && rc=0 || rc=$?
if [ "$rc" -ne 0 ] && grep -qF "docs/35-paralogs.md: DOCS_READ lists it, but no file a leg runs names it" <<< "$out"; then
  ok "a listed page no file names: refused"
else
  bad "a listed page no file names: exit ${rc}: ${out}"
fi
# check runs docs-reads, so e2e-scope fails on a stale or short list too.
out=$(E2E_DOCS_ROOT="$R" "$S" check 2>&1) && rc=0 || rc=$?
if [ "$rc" -ne 0 ] && grep -qF "DOCS_READ" <<< "$out"; then ok "check runs docs-reads"; else bad "check passed a stale DOCS_READ: ${out}"; fi

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All DOCS_READ checks passed."
