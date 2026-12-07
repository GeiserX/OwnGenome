#!/usr/bin/env bash
# An empty section 1 to 4 of the person page says "No finding in what these
# steps assessed" only when a card that can add a finding there ran; with none
# it says the section was not assessed in this run, and names a failed step:
# tests/live/person_unrun_section.js runs assets/live/core.js and person.js
# under node on an invented run. No node is a failure, never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/person_unrun_section.js" "$REPO"
