#!/usr/bin/env bash
# Run the report search focus regression in the shell unit-test suite.
set -euo pipefail
exec node "$(dirname "$0")/live/search_focus.js"
