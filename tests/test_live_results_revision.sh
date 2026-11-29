#!/usr/bin/env bash
# A trace-only update refreshes the results on a person page that is already open.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/results_revision.js" "$REPO"
