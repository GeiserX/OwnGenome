#!/usr/bin/env bash
# The live pages show times in the reader's zone and name it: tests/live/local_times.js
# runs assets/live/core.js and home.js under node in four zones, with its own
# control (a core.js that reads the UTC clock must fail). No node is a failure,
# never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/local_times.js" "$REPO"
