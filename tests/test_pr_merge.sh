#!/usr/bin/env bash
# Exercise the real composite step on an ordinary and a depth-one checkout.
set -euo pipefail
cd "$(dirname "$0")/.."
action=./.github/actions/verify-pr-merge
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# Required PR workflows. Every checkout runs the check immediately, except
# the push-only Docs selector, non-PR jobs and the explicit fixture head.
for file in .github/workflows/*.yml; do
  grep -q '^  pull_request:' "$file" || continue
  workflow=$(basename "$file" .yml)
  # shellcheck disable=SC2016  # yq variables
  yq -r 'explode(.) | .jobs | to_entries[] | .key as $job | (.value.steps // []) as $steps |
    $steps | to_entries[] | select(.value.uses == "actions/checkout@*") |
    [$job, ($steps[.key + 1].uses // "-"), ($steps[.key + 1].if // "-"), (.value.if // "-")] | @tsv' "$file" > "$tmp/steps"
  grep -q '[^[:space:]]' "$tmp/steps"
  while IFS=$'\t' read -r job uses condition checkout_if; do
    [[ -n "$job" ]] || continue
    expected="github.event_name == 'pull_request'"
    # Docs scope: its push checkout reads one script; its PR checkout runs the check.
    [[ "$workflow/$job/$checkout_if" == "docs/scope/github.event_name == 'push'" ]] && continue
    case "$workflow/$job" in
      freshness/report|e2e/prs-memory|demo-pictures/retake|publish-release/validate) continue ;;
      e2e/build-fixture)
        yq -e '.jobs.build-fixture.needs == "e2e-scope" and (.jobs.build-fixture.if | contains("github.event_name == '\''pull_request'\'' && needs.e2e-scope.result == '\''success'\''"))' "$file" >/dev/null
        continue ;;
      nextflow/nextflow) expected+=" && env.RUN_LINE != 'false'" ;;
      e2e/e2e) expected+=" && steps.scope.outputs.skip != 'true'" ;;
    esac
    if [[ "$uses" != "$action" || "$condition" != "$expected" ]]; then
      echo "Missing PR merge check after checkout in $workflow/$job" >&2
      exit 1
    fi
  done < "$tmp/steps"
done

# The docs scope job runs first in a docs PR run, so it must run the check too.
yq -e '[.jobs.scope.steps[] | select(.uses == "./.github/actions/verify-pr-merge")] | length == 1' \
  .github/workflows/docs.yml >/dev/null || { echo "Missing PR merge check in docs/scope" >&2; exit 1; }

# The step's compare call reads with github.token, so every job that runs
# it needs contents: read, from its own permissions block or, when it has
# none, from the workflow's.
callers=0
for file in .github/workflows/*.yml; do
  # shellcheck disable=SC2016  # yq variables
  yq -r 'explode(.) | .permissions as $wp | .jobs | to_entries[] |
    select([(.value.steps // [])[] | .uses // ""] | any_c(. == "./.github/actions/verify-pr-merge")) |
    (.value.permissions // $wp) as $p |
    [.key, ((($p | tag) == "!!str" and ($p == "read-all" or $p == "write-all")) or
      (($p | tag) == "!!map" and ($p.contents == "read" or $p.contents == "write")))] | @tsv' "$file" > "$tmp/perms"
  while IFS=$'\t' read -r job ok; do
    [[ -n "$job" ]] || continue
    callers=$((callers + 1))
    if [[ "$ok" != true ]]; then
      echo "No contents: read for the PR merge check in $(basename "$file" .yml)/$job" >&2
      exit 1
    fi
  done < "$tmp/perms"
done
test "$callers" -gt 0

# The step reads the token from github.token, so it works in every caller
# with contents: read and needs no pull-requests permission.
# shellcheck disable=SC2016  # a literal workflow expression
yq -e '.runs.steps[0].env.GH_TOKEN == "${{ github.token }}"' "$action/action.yml" >/dev/null
yq -er '.runs.steps[0].run' "$action/action.yml" > "$tmp/check"
git init -q "$tmp/repo"
cd "$tmp/repo"
git config user.name Test
git config user.email test@example.invalid
tree=$(git mktree </dev/null)
old=$(git commit-tree "$tree" -m old)
base=$(git commit-tree "$tree" -p "$old" -m base)
head=$(git commit-tree "$tree" -p "$old" -m head)
side=$(git commit-tree "$tree" -p "$old" -m side)
export EXPECTED_HEAD="$head" BASE_REF=target PR_NUMBER=7 REPO=owner/repo GH_TOKEN=token
merge() { git commit-tree "$tree" -p "$1" -p "$2" -m merge; }
expect_fail() {
  if bash -e -o pipefail "$tmp/check" > "$tmp/out" 2>&1; then
    echo "Unexpectedly accepted: $1" >&2
    exit 1
  fi
  # The tested_base notice is checked on its own below.
  grep -Ev '^::notice title=tested_base::[0-9a-f]{40}$' "$tmp/out" > "$tmp/error" || true
  test "$(wc -l < "$tmp/error")" -eq 1
  if ! grep -Fxq "$1" "$tmp/error"; then
    echo "Expected '$1', got '$(cat "$tmp/error")'" >&2
    exit 1
  fi
}
git remote add origin "$PWD"
git update-ref refs/heads/target "$base"
git update-ref refs/pull/7/head "$head"

# Answer the compare API from this repository's real history, and count
# calls. GH_FAILURES makes the first calls fail like an API outage.
export REAL_GIT COUNT GH_COUNT ORIGIN="$PWD"
REAL_GIT=$(command -v git)
COUNT=$tmp/count GH_COUNT=$tmp/gh-count
: > "$COUNT"
: > "$GH_COUNT"
mkdir "$tmp/bin"
cat > "$tmp/bin/gh" <<'SH'
#!/usr/bin/env bash
echo call >> "$GH_COUNT"
if [[ $(wc -l < "$GH_COUNT") -le ${GH_FAILURES:-0} ]]; then exit 1; fi
[[ $1 == api && $3 == --jq && $4 == .status && $GH_TOKEN == token ]] || exit 2
[[ $2 =~ ^repos/owner/repo/compare/([0-9a-f]{40})\.\.\.([0-9a-f]{40})$ ]] || exit 2
a=${BASH_REMATCH[1]} b=${BASH_REMATCH[2]}
cd "$ORIGIN"
if [[ $a == "$b" ]]; then echo identical
elif "$REAL_GIT" merge-base --is-ancestor "$a" "$b"; then echo ahead
elif "$REAL_GIT" merge-base --is-ancestor "$b" "$a"; then echo behind
else echo diverged
fi
SH
# Only intercept the network operation. A third attempt may recover.
cat > "$tmp/bin/git" <<'SH'
#!/usr/bin/env bash
if [[ $1 == ls-remote ]]; then
  echo attempt >> "$COUNT"
  if [[ $(wc -l < "$COUNT") -le ${FAILURES:-0} ]]; then exit 128; fi
fi
exec "$REAL_GIT" "$@"
SH
chmod +x "$tmp/bin/gh" "$tmp/bin/git"
export PATH="$tmp/bin:$PATH"
calls() {
  if [[ $(wc -l < "$GH_COUNT") -ne $1 ]]; then
    echo "Expected $1 compare API calls, got $(wc -l < "$GH_COUNT")" >&2
    exit 1
  fi
  : > "$GH_COUNT"
  : > "$COUNT"
}

# Control: tested base equal to live main passes, full and depth one, with
# no API call.
git update-ref HEAD "$(git commit-tree "$tree" -p "$base" -p "$head" -m "parent $old")"
bash -e -o pipefail "$tmp/check"
git clone -q --depth 1 "file://$PWD" "$tmp/fresh"
(cd "$tmp/fresh" && bash -e -o pipefail "$tmp/check")
calls 0

# Control: main moved past the tested base. The base is an ancestor of
# live main, so the run still counts, full and depth one.
next=$(git commit-tree "$tree" -p "$base" -m next)
git update-ref refs/heads/target "$next"
bash -e -o pipefail "$tmp/check"
(cd "$tmp/fresh" && bash -e -o pipefail "$tmp/check")
calls 2
# A merge on an older base (a reopened PR's stale merge) is also on main.
git update-ref HEAD "$(merge "$old" "$head")"
bash -e -o pipefail "$tmp/check"
calls 1

# Control: the tested base is not on main (a side branch, or a rewritten
# main that dropped it).
git update-ref HEAD "$(merge "$side" "$head")"
expect_fail "stale merge: HEAD^1=$side is not on live refs/heads/target=$next (compare: diverged)"
git clone -q --depth 1 "file://$PWD" "$tmp/shallow"
(cd "$tmp/shallow" && expect_fail "stale merge: HEAD^1=$side is not on live refs/heads/target=$next (compare: diverged)")
git update-ref HEAD "$(merge "$next" "$head")"
git update-ref refs/heads/target "$base"
expect_fail "stale merge: HEAD^1=$next is not on live refs/heads/target=$base (compare: behind)"
calls 3

# Control: the merge tested another head than the event's.
git update-ref HEAD "$(merge "$base" "$old")"
expect_fail "stale merge ref: HEAD^2=$old expected head $head"
git update-ref HEAD "$head"
expect_fail "stale merge ref: HEAD^2=missing expected head $head"
git update-ref HEAD "$(git commit-tree "$tree" -p "$base" -p "$head" -p "$old" -m octopus)"
expect_fail "stale merge ref: expected exactly two parents"
git update-ref HEAD "$(git commit-tree "$tree" -m root)"
expect_fail "stale merge ref: HEAD^1=missing is not a commit ID"

# Control: the PR's live head moved since the event, so the run tested a
# head that is no longer the PR's. A missing pull ref cannot be verified.
git update-ref HEAD "$(merge "$base" "$head")"
moved=$(git commit-tree "$tree" -p "$head" -m moved)
git update-ref refs/pull/7/head "$moved"
expect_fail "stale merge: live refs/pull/7/head=$moved tested head $head"
(cd "$tmp/fresh" && expect_fail "stale merge: live refs/pull/7/head=$moved tested head $head")
git update-ref -d refs/pull/7/head
expect_fail 'stale merge: cannot verify live refs/heads/target and refs/pull/7/head'
git update-ref refs/pull/7/head "$head"
calls 0

# Control: ls-remote and the compare API fail closed after three attempts,
# and a third attempt may recover.
FAILURES=3 expect_fail 'stale merge: cannot verify live refs/heads/target and refs/pull/7/head'
test "$(wc -l < "$COUNT")" -eq 3
: > "$COUNT"
FAILURES=2 bash -e -o pipefail "$tmp/check"
test "$(wc -l < "$COUNT")" -eq 3
git update-ref refs/heads/target "$next"
GH_FAILURES=3 expect_fail "stale merge: cannot verify HEAD^1=$base is on live refs/heads/target=$next"
calls 3
GH_FAILURES=2 bash -e -o pipefail "$tmp/check"
calls 3

# The step records the base it tested, once, as a notice annotation: on a
# pass, on a later failure, and never for a merge with no valid first parent.
git update-ref HEAD "$(merge "$base" "$head")"
bash -e -o pipefail "$tmp/check" > "$tmp/out"
test "$(grep -c '^::notice title=tested_base::' "$tmp/out")" -eq 1
grep -Fxq "::notice title=tested_base::$base" "$tmp/out"
git update-ref HEAD "$(merge "$side" "$head")"
if bash -e -o pipefail "$tmp/check" > "$tmp/out" 2>/dev/null; then
  echo "Unexpectedly accepted a base that is not on main" >&2
  exit 1
fi
grep -Fxq "::notice title=tested_base::$side" "$tmp/out"
git update-ref HEAD "$(git commit-tree "$tree" -m root)"
if bash -e -o pipefail "$tmp/check" > "$tmp/out" 2>/dev/null; then
  echo "Unexpectedly accepted a merge with no valid first parent" >&2
  exit 1
fi
if grep -q tested_base "$tmp/out"; then
  echo "A notice for a merge with no valid first parent" >&2
  exit 1
fi
calls 2
echo 'PR merge checks passed.'
