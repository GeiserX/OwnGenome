#!/usr/bin/env bash
# Run from rust/. Keep the long demo, gate and map targets together. Discover
# the complement from Cargo, including tests outside the crate directory.
set -euo pipefail
case ${1:-} in
  demo|rest) shard=$1 ;;
  *) echo "Usage: $0 demo|rest" >&2; exit 2 ;;
esac
repo=$(cd "$(dirname "$0")/../.." && pwd)

# Selecting integration tests explicitly suppresses unit tests and doctests.
# Run those on rest. Refuse changes in target shape or feature requirements
# until we can account for them, rather than silently losing Cargo coverage.
targets=$(cargo metadata --locked --no-deps --format-version 1 |
  jq -er '
    [.packages[] | select(.name == "og-browser")] | if length != 1 then error("expected og-browser") else .[0].targets end
    | if (map(select(.kind == ["lib"] and .test and .doctest)) | length) != 1
        or any(.[]; (.kind != ["lib"] and .kind != ["test"]) or (."required-features" | length) > 0)
      then error("update og-browser shard selection for the new Cargo targets") else .[] end
    | select(.kind == ["test"] and .test) | .name')
args=()
while IFS= read -r target; do
  case $target in
    live_demo|live_gate|live_map) group=demo ;;
    *) group=rest ;;
  esac
  if [ "$group" = "$shard" ]; then args+=(--test "$target"); fi
done <<< "$targets"
[ "${#args[@]}" -gt 0 ] || { echo "ERROR: empty og-browser shard $shard" >&2; exit 1; }

if [ "$shard" = demo ]; then
  # Reuse the demo and Chrome that live_map already starts. Playwright is
  # test-only. Its browser download and package lifecycle scripts stay off.
  explorer_dir="$repo/tests/explorer"
  shopt -s nullglob
  explorer_tests=("$explorer_dir"/*.test.cjs)
  shopt -u nullglob
  [ "${#explorer_tests[@]}" -gt 0 ] || { echo "ERROR: no explorer tests under $explorer_dir" >&2; exit 1; }
  node --test "${explorer_tests[@]}"
  npm ci --prefix "$explorer_dir" --ignore-scripts --no-audit --no-fund --prefer-offline
  export OG_EXPLORER_CHECKS=1
fi
if [ "$shard" = rest ]; then
  args+=(--lib)
  cargo test --locked --no-fail-fast -p og-browser --doc
fi
cargo test --locked --no-fail-fast -p og-browser "${args[@]}"
