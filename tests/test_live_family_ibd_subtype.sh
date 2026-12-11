#!/usr/bin/env bash
# The family page draws step 38's open first-degree subtype as step 38 wrote
# it: tests/live/family_ibd_subtype.js runs assets/live/core.js and
# family-page.js under node on the shared-segment table of the related-parent
# case, with its own controls. No node is a failure, never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/family_ibd_subtype.js" "$REPO"
