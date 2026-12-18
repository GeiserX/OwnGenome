#!/usr/bin/env bash
# scripts/ci/check-ci-keys.sh on the repository and on planted trees.
#   The repository passes. A tip key that drops 'review/', one that lets
#   fork pull requests in, a dependency key that drops 'deps/', a branch rule
#   on github.event.pull_request.head.ref, and a tree with no tip key all
#   fail, each naming its cause, as do a run: step reading $GITHUB_HEAD_REF,
#   an upper-case context and a key that sits only in a comment. Two exact
#   keys on one line pass.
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
  if [[ "$d" == "$T/good" || "$d" == "$T/both" ]]; then
    cp "$REPO/.github/workflows/train.yml" "$d/.github/workflows/"
  fi
  printf '%s\n' "jobs:" "  x:" "$@" > "${d}/.github/workflows/x.yml"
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
# shellcheck disable=SC2016  # planted workflow text, never expanded here
expect 1 "a run: step that reads \$GITHUB_HEAD_REF fails" \
  "$(plant envref "    if: \${{ ${TIP} }}" '        run: case "$GITHUB_HEAD_REF" in lander/*) echo tip ;; esac')" "x.yml:4"
expect 1 "an upper-case context fails" \
  "$(plant upper "    if: \${{ ${TIP} }}" "    if: \${{ startsWith(github.HEAD_REF, 'lander/') }}")" "x.yml:4"
expect 1 "a key only in a comment does not count" "$(plant comment "    # if: \${{ ${TIP} }}")" "no workflow holds the tip key"
expect 1 "a tree with no tip key fails" "$(plant none "    if: \${{ ${DEP} }}")" "no workflow holds the tip key"

# Exercise the parsed job graph, including jobs that run after skipped needs.
d="$T/jobs"
w="$d/.github/workflows"
mkdir -p "$w"
cp "$REPO/.github/workflows/train.yml" "$w/"
gate="(github.event_name != 'pull_request' || (${TIP}))"
cat > "$w/jobs.yaml" <<YAML
on: [pull_request, push]
jobs:
  root:
    if: \${{ ${gate} }}
    runs-on: ubuntu-latest
    steps: [{run: 'true'}]
  child:
    needs: root
    runs-on: ubuntu-latest
    steps: [{run: 'true'}]
YAML
expect 0 "a child can inherit its guarded root" "$d"
cp "$w/jobs.yaml" "$T/jobs.orig"
cp "$w/train.yml" "$T/train.orig"
fault() {
  local file=$1 expr=$2 cause=$3 label=$4
  cp "$T/jobs.orig" "$w/jobs.yaml"
  cp "$T/train.orig" "$w/train.yml"
  yq -i "$expr" "$w/$file" || { bad "could not plant $label"; return; }
  expect 1 "$label" "$d" "$cause"
}
fault jobs.yaml 'del(.jobs.root.if)' 'job root' "ungated root"
fault jobs.yaml '.jobs.root.if |= sub(" }}$"; " || true }}")' 'job root' "gate OR true"
fault jobs.yaml '.jobs.root.if |= sub(" }}$"; " && (false) || (true) }}")' 'job root' "OR outside the group"
fault jobs.yaml '.jobs.child.if = "always()"' 'job child' "always after skipped needs"
fault jobs.yaml '.jobs.child.if = "!cancelled()"' 'job child' "uncancelled after skipped needs"
fault jobs.yaml '.jobs.child.name = "train-ok" | .on = "push"' 'duplicate' "duplicate check on push"
fault train.yml 'del(.jobs.train-ok)' 'unconditional train-ok' "missing check"
fault train.yml '.jobs.train-ok.if = "true"' 'unconditional train-ok' "conditional train-ok"
fault train.yml '.on.workflow_dispatch = null' 'unconditional train-ok' "manual train-ok"
fault train.yml '.on.pull_request.paths = ["docs/**"]' 'unconditional train-ok' "filtered train-ok"
fault train.yml '.jobs.train-ok.steps[0].run = "exit 0"' 'unconditional train-ok' "green on cars"
fault train.yml 'del(.jobs.train-ok.steps[3])' 'unconditional train-ok' "no ruleset check on tips"
fault train.yml '.jobs.train-ok.steps[3].if = "false"' 'unconditional train-ok' "skipped ruleset check"
fault train.yml '.jobs.train-ok.steps[3].continue-on-error = true' 'unconditional train-ok' "ruleset check allowed to fail"

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All CI key checks passed."
