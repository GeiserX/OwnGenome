#!/usr/bin/env bash
# Exercise the real composite step on an ordinary and a depth-one checkout.
set -euo pipefail
cd "$(dirname "$0")/.."
action=./.github/actions/verify-pr-merge
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# Required PR workflows. Every checkout runs the check immediately, except
# the push-only Docs selector, non-PR jobs and the explicit fixture head.
for workflow in container-test docs e2e freshness guard lint nextflow personal-data; do
  file=.github/workflows/$workflow.yml
  # shellcheck disable=SC2016  # yq variables
  yq -r 'explode(.) | .jobs | to_entries[] | .key as $job | (.value.steps // []) as $steps |
    $steps | to_entries[] | select(.value.uses == "actions/checkout@*") |
    [$job, ($steps[.key + 1].uses // "-"), ($steps[.key + 1].if // "-")] | @tsv' "$file" > "$tmp/steps"
  grep -q '[^[:space:]]' "$tmp/steps"
  while IFS=$'\t' read -r job uses condition; do
    [[ -n "$job" ]] || continue
    expected="github.event_name == 'pull_request'"
    case "$workflow/$job" in
      docs/scope|freshness/report|e2e/prs-memory) continue ;;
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

yq -er '.runs.steps[0].run' "$action/action.yml" > "$tmp/check"
git init -q "$tmp/repo"
cd "$tmp/repo"
git config user.name Test
git config user.email test@example.invalid
tree=$(git mktree </dev/null)
old=$(git commit-tree "$tree" -m old)
base=$(git commit-tree "$tree" -p "$old" -m base)
head=$(git commit-tree "$tree" -p "$old" -m head)
export EXPECTED_BASE="$base" EXPECTED_HEAD="$head"
merge() { git commit-tree "$tree" -p "$1" -p "$2" -m merge; }
reject() {
  if bash -e -o pipefail "$tmp/check" > "$tmp/error" 2>&1; then
    echo 'Unexpectedly accepted a stale merge' >&2
    exit 1
  fi
  test "$(wc -l < "$tmp/error")" -eq 1
  grep -Fxq "stale merge ref: $1" "$tmp/error"
}
git update-ref HEAD "$(merge "$old" "$head")"
reject "HEAD^1=$old expected base $base"
git clone -q --depth 1 "file://$PWD" "$tmp/shallow"
(cd "$tmp/shallow" && reject "HEAD^1=$old expected base $base")
git update-ref HEAD "$(merge "$base" "$old")"
reject "HEAD^2=$old expected head $head"
git update-ref HEAD "$head"
reject "HEAD^1=$old expected base $base"
git update-ref HEAD "$base"
EXPECTED_BASE="$old" reject "HEAD^2=missing expected head $head"
git update-ref HEAD "$(git commit-tree "$tree" -p "$base" -p "$head" -p "$old" -m octopus)"
reject "expected exactly two parents"
git update-ref HEAD "$(git commit-tree "$tree" -p "$base" -p "$head" -m "parent $old")"
bash -e -o pipefail "$tmp/check"
git clone -q --depth 1 "file://$PWD" "$tmp/fresh"
(cd "$tmp/fresh" && bash -e -o pipefail "$tmp/check")
echo 'PR merge checks passed.'
