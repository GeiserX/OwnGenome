#!/usr/bin/env bash
# The last step of train-ok, run only on a train tip, in the checked-out merge.
# Once main carries .github/train-only, a lane PR runs no job but train-ok, and
# GitHub counts its skipped jobs as passes. So train-ok must be a required check
# of the base branch, or a lane PR reads as green. A tree that holds the marker
# fails here until the base branch requires train-ok. That also keeps the
# marker from landing before the ruleset requires train-ok.
# Usage: train-required.sh   (env REPO, BASE_REF and GH_TOKEN; reads ./.github/train-only)
set -euo pipefail
: "${REPO:?}" "${BASE_REF:?}"

if [ ! -e .github/train-only ]; then
  echo "No .github/train-only in this tree: lane PRs still run their own CI."
  exit 0
fi
for attempt in 1 2 3; do
  if checks=$(timeout 30 gh api "repos/${REPO}/rules/branches/${BASE_REF}" --paginate \
      --jq '.[] | select(.type == "required_status_checks") | .parameters.required_status_checks[].context'); then
    break
  fi
  if [ "$attempt" -eq 3 ]; then
    echo "::error::cannot read the branch rules of ${BASE_REF}"
    exit 1
  fi
  sleep "$attempt"
done
if grep -qxF train-ok <<< "$checks"; then
  echo "${BASE_REF} requires train-ok."
  exit 0
fi
echo "::error::this tree holds .github/train-only, but ${BASE_REF} does not require train-ok. Add train-ok to the required checks of ${BASE_REF} first. Without it a lane PR, whose other jobs all skip, reads as green."
exit 1
