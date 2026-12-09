#!/usr/bin/env bash
# Setup entry points may dispatch to og. Source consumers read the source table.
set -euo pipefail
cd "$(dirname "$0")/.."

failed=0
# Code lines only: comments, blank lines and the text of a heredoc (the short
# help printed when og is not installed yet) do not count.
for script in scripts/setup.sh scripts/validate-setup.sh; do
  code=$(awk 'body { if ($0 == end) body = 0; next }
    /<<[A-Z]+$/ { end = $0; sub(/.*<</, "", end); body = 1 }
    !/^[[:space:]]*(#|$)/ { n++ } END { print n + 0 }' "$script")
  if [ "$code" -gt 22 ]; then
    echo "FAIL: $script contains more than wrapper logic" >&2
    failed=1
  fi
done

# Keep the matching code here so a new source reader is visible in CI.
# Lines that invoke the wrapper or replace it in a test fixture are allowed.
reader='(^|[^[:alnum:]_-])(sed|awk|grep|rg|cat|source|head|tail|cut|perl|read_to_string)([^[:alnum:]_-]|$).*(/|")((validate-)?setup)\.sh(["\)]|[[:space:]]*($|[|;><]))|<[[:space:]]*"*[^[:space:]]*/(validate-)?setup\.sh(["\)]|[[:space:]]|$)'
matches=$(git grep -nIE "$reader" -- '*.sh' '*.rs' '*.yml' '*.yaml' ':!tests/test_setup_wrappers.sh' || [ "$?" -eq 1 ])
matches=$(printf '%s\n' "$matches" | grep -Ev ':[0-9]+:[[:space:]]*cat[[:space:]]+>' || true)
if [ -n "$matches" ]; then
  echo 'FAIL: read setup data from assets/data-sources.tsv or versions.env' >&2
  printf '%s\n' "$matches" >&2
  failed=1
fi
exit "$failed"
