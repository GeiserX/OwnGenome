#!/usr/bin/env bash
# A couple report kept without its gene table reads the same on the family
# page and on the family card of a person's page: the gene table is missing,
# the findings are not counted, and the couple report is linked.
# tests/live/family_couple_table.js runs assets/live/core.js, family-page.js
# and plugins/family.js under node on an invented couple, with its own
# controls (each display without that branch must fail). No node is a
# failure, never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
exec node "${REPO}/tests/live/family_couple_table.js" "$REPO"
