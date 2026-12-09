#!/usr/bin/env bash
# scripts/ci/check-ci-keys.sh on the repository and on planted trees.
#   The repository passes. A tip key that drops 'review/', one that lets
#   fork pull requests in, a dependency key that drops 'deps/', a branch rule
#   on github.event.pull_request.head.ref, and a tree with no tip key all
#   fail, each naming its cause. Two exact keys on one line pass.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
CHECK="${REPO}/scripts/ci/check-ci-keys.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

SAME="github.event_name == 'pull_request' && github.event.pull_request.head.repo.full_name == github.repository"
TIP="${SAME} && (startsWith(github.head_ref, 'lander/') || startsWith(github.head_ref, 'review/'))"
DEP="${SAME} && (startsWith(github.head_ref, 'renovate/') || startsWith(github.head_ref, 'dependabot/') || startsWith(github.head_ref, 'deps/'))"

# plant NAME LINE...: a tree whose only workflow holds these lines.
plant() {
  local d="${T}/$1"; shift
  mkdir -p "${d}/.github/workflows"
  printf '%s\n' "name: x" "jobs:" "$@" > "${d}/.github/workflows/x.yml"
  echo "$d"
}
# expect WANT WHAT DIR [CAUSE]
expect() {
  local want=$1 what=$2 dir=$3 cause=${4:-} rc=0 out
  out=$(bash "$CHECK" "$dir" 2>&1) || rc=$?
  if { [ "$want" = 0 ] && [ "$rc" = 0 ]; } || { [ "$want" != 0 ] && [ "$rc" != 0 ]; }; then
    ok "$what"
  else
    bad "$what (exit ${rc}): ${out}"; return
  fi
  if [ -n "$cause" ] && ! grep -qF -- "$cause" <<< "$out"; then
    bad "$what: the output names its cause ('${cause}'): ${out}"
  fi
}

expect 0 "the repository's workflows pass" "$REPO"
expect 0 "an exact tip key passes" "$(plant good "    if: \${{ ${TIP} }}")"
expect 0 "a tip key and a dependency key on one line pass" \
  "$(plant both "    if: \${{ (${TIP}) || (${DEP}) }}")"
expect 1 "a tip key without review/ fails" \
  "$(plant noreview "    if: \${{ ${SAME} && startsWith(github.head_ref, 'lander/') }}")" "x.yml:3"
expect 1 "a tip key that lets fork pull requests in fails" \
  "$(plant fork "    if: \${{ github.event_name == 'pull_request' && (startsWith(github.head_ref, 'lander/') || startsWith(github.head_ref, 'review/')) }}")" \
  "not the tip key"
expect 1 "a dependency key without deps/ fails" \
  "$(plant nodeps "    if: \${{ ${TIP} }}" "    if: \${{ ${SAME} && (startsWith(github.head_ref, 'renovate/') || startsWith(github.head_ref, 'dependabot/')) }}")" "x.yml:4"
expect 1 "a branch rule on pull_request.head.ref fails" \
  "$(plant headref "    if: \${{ ${TIP} }}" "    if: \${{ startsWith(github.event.pull_request.head.ref, 'lander/') }}")" "x.yml:4"
expect 1 "a tree with no tip key fails" "$(plant none "    if: \${{ ${DEP} }}")" "no workflow holds the tip key"

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All CI key checks passed."
