#!/usr/bin/env bash
# The ledger tiles of a person's page name each gene once, with a count:
# tests/live/finding_names.js runs assets/live/core.js under node on invented
# findings and checks that person.js uses it. No node is a failure, never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/finding_names.js" "$REPO"
