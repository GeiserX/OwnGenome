#!/usr/bin/env bash
# The home page's person tiles count a data-quality finding: tests/live/home_counts.js
# runs assets/live/core.js and home.js under node on invented runs, with its own
# control (home.js with the quality count cut out must fail). No node is a
# failure, never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/home_counts.js" "$REPO"
