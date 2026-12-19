#!/usr/bin/env bash
# tests/bench/ancestry-engines.sh allows short BENCH_CHROMS (e.g. BENCH_CHROMS=chr9).
# og ancestry-fine project defaults --min-autosomes to 3, so the benchmark must
# pass a --min-autosomes floor capped at the selected chromosome count (at most 3).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${REPO}/tests/bench/ancestry-engines.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

awk '/^  if ! finished "\$\{d\}\/project"; then$/{on=1} on{print} on && /^  fi$/{exit}' "$SCRIPT" > "${WORK}/block.sh"
if ! grep -q 'ancestry-fine project' "${WORK}/block.sh"; then
  echo "FAIL: no ancestry-fine project block in ${SCRIPT#"${REPO}"/}" >&2
  exit 1
fi

run_case() {
  local label=$1 chroms=$2 want=$3 got
  : > "${WORK}/args"
  (
    # shellcheck disable=SC2034,SC2329  # read and called by the sourced block
    CHROMS=$chroms n=S0_g1 d=g/S0_g1 OG_IMAGE=og THREADS=2
    # shellcheck disable=SC2329
    finished() { return 1; }
    # shellcheck disable=SC2329
    mark() { :; }
    # shellcheck disable=SC2329
    run() { printf '%s\n' "$*" > "${WORK}/args"; }
    # shellcheck disable=SC1091
    . "${WORK}/block.sh"
  )
  got=$(cat "${WORK}/args")
  if grep -qE -- "--min-autosomes ${want}( |$)" <<<"$got"; then
    echo "ok:   ${label} (--min-autosomes ${want})"
  else
    echo "FAIL: ${label}: want --min-autosomes ${want}, got: ${got}"
    FAILS=$((FAILS + 1))
  fi
}

run_case "one chromosome (BENCH_CHROMS=chr9)" "chr9" 1
run_case "two chromosomes (BENCH_CHROMS=chr9 chr15)" "chr9 chr15" 2
run_case "four chromosomes (default)" "chr9 chr15 chr16 chr21" 3

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} failure(s)"
  exit 1
fi
echo "All checks passed."
