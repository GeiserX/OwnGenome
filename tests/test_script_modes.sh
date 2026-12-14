#!/usr/bin/env bash
# Every top-level scripts/*.sh is an entry point that the pipeline, the
# wrappers or a user runs directly, so each must stay executable: tracked as
# 100755 in git and with the x bit on disk. A commit that drops the bit
# (a copy through a tool that loses modes) fails here instead of at run time.
set -euo pipefail
cd "$(dirname "$0")/.."

fail=0
n=0
for f in scripts/*.sh; do
  n=$((n + 1))
  if [ ! -x "$f" ]; then
    echo "FAIL: ${f} is not executable on disk (chmod +x ${f})"
    fail=1
  fi
done
[ "$n" -gt 0 ] || { echo "ERROR: no scripts/*.sh found"; exit 1; }

if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
  while read -r mode _ _ path; do
    if [ "$mode" != 100755 ]; then
      echo "FAIL: ${path} is tracked as ${mode}, not 100755 (git update-index --chmod=+x ${path})"
      fail=1
    fi
  done < <(git ls-files -s -- 'scripts/*.sh' | awk -F'\t' '$2 ~ /^scripts\/[^\/]*\.sh$/')
fi

[ "$fail" -eq 0 ] || exit 1
echo "PASS: all ${n} scripts/*.sh are executable"
