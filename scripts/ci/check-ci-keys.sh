#!/usr/bin/env bash
# Every workflow decides "is this run a batch tip" and "is this run a
# dependency update" with the same two expressions. A copy that drifts (a
# missing prefix, a fork PR let in) would skip a check on a real tip or run
# one on a fork, and nothing else would notice. So:
#   - every mention of the pull request's branch (github.head_ref,
#     github.event.pull_request.head.ref, $GITHUB_HEAD_REF in a run: step;
#     contexts are case-insensitive, so any case) in .github/workflows must
#     sit inside one of the two expressions below, written exactly so;
#   - a comment line is not a rule: it is skipped, and it never counts as a
#     copy of a key;
#   - at least one tip key exists, so a rename cannot make this check vacuous.
# Usage: check-ci-keys.sh [REPO_DIR]
set -euo pipefail

REPO=${1:-$(cd "$(dirname "$0")/../.." && pwd)}
SAME="github.event_name == 'pull_request' && github.event.pull_request.head.repo.full_name == github.repository"
TIP_KEY="${SAME} && (startsWith(github.head_ref, 'lander/') || startsWith(github.head_ref, 'review/'))"
DEP_KEY="${SAME} && (startsWith(github.head_ref, 'renovate/') || startsWith(github.head_ref, 'dependabot/') || startsWith(github.head_ref, 'deps/'))"

shopt -s nullglob
files=("$REPO"/.github/workflows/*.yml "$REPO"/.github/workflows/*.yaml)
[ "${#files[@]}" -gt 0 ] || { echo "ERROR: no workflow files under ${REPO}/.github/workflows"; exit 1; }

fail=0 tips=0 deps=0
for f in "${files[@]}"; do
  n=0
  while IFS= read -r line || [ -n "$line" ]; do
    n=$((n + 1))
    [[ "$line" =~ ^[[:space:]]*# ]] && continue
    lower=${line,,}
    case "$lower" in *head_ref*|*pull_request.head.ref*) ;; *) continue ;; esac
    rest=$line
    while [[ "$rest" == *"$TIP_KEY"* ]]; do rest=${rest/"$TIP_KEY"/}; tips=$((tips + 1)); done
    while [[ "$rest" == *"$DEP_KEY"* ]]; do rest=${rest/"$DEP_KEY"/}; deps=$((deps + 1)); done
    case "${rest,,}" in
      *head_ref*|*pull_request.head.ref*)
        echo "ERROR: ${f#"$REPO"/}:${n}: a branch rule that is not the tip key or the dependency key, written exactly:"
        echo "  ${line}"
        fail=1 ;;
    esac
  done < "$f"
done
if [ "$tips" -eq 0 ]; then
  echo "ERROR: no workflow holds the tip key; expected at least one copy of:"
  echo "  ${TIP_KEY}"
  fail=1
fi
[ "$fail" -eq 0 ] || exit 1
echo "OK: ${tips} tip key(s) and ${deps} dependency key(s), every branch rule is one of them."

# Pin the failure path too. A green or skipped train-ok would allow a
# direct car merge when the other required jobs all skip.
gate="(github.event_name != 'pull_request' || (${TIP_KEY}))"
verdict=$(cat <<'VERDICT'
if [ "$TIP" != true ]; then
  echo "::notice::this PR lands as a car of a train; its CI runs on the train's tip"
  exit 1
fi
VERDICT
)
# shellcheck disable=SC2016  # yq expression
yq -o=json -I=0 '{"file": filename, "wf": explode(.)}' "${files[@]}" |
  jq -s --arg gate "$gate" --arg tip "$TIP_KEY" --arg verdict "$verdict"$'\n' \
    -f "$(dirname "$0")/train-jobs.jq"
echo "OK: train-ok and pull request job gates"
