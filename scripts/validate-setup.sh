#!/usr/bin/env bash
# Compatibility entry point for bin/og setup check.
set -euo pipefail

# CDPATH would make cd print the folder too; the sentinel keeps a trailing newline.
root=$(CDPATH='' cd -- "$(dirname -- "$0")/.." >/dev/null && pwd && echo .) && root=${root%$'\n.'}
og=${OG:-${root}/bin/og}
if [ ! -x "$og" ]; then
  echo "[FAIL] bin/og is missing or not executable. Restore it from the checkout and run scripts/setup.sh --og." >&2
  exit 1
fi
if [ -z "${OG:-}" ] && ! "$og" version >/dev/null 2>&1; then
  echo "[FAIL] og is not built. Run scripts/setup.sh --og." >&2
  exit 1
fi
PGP_ROOT=${PGP_ROOT:-$root} exec "$og" setup check "$@"
