#!/usr/bin/env bash
# The family page says that its relationship flag and its "match" come from
# somalier's check alone, and shows the IBD degree as an estimate to compare
# with the declared relation: tests/live/family_ibd_flag.js runs
# assets/live/core.js and family-page.js under node on an invented family
# whose IBD estimate contradicts the declared relation while somalier says ok.
# No node is a failure, never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/family_ibd_flag.js" "$REPO"
