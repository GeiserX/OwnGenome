#!/usr/bin/env bash
# Compatibility entry point for bin/og setup check.
set -euo pipefail

# CDPATH would make cd print the folder too; the sentinel keeps a trailing newline.
root=$(CDPATH='' cd -- "$(dirname -- "$0")/.." >/dev/null && pwd && echo .) && root=${root%$'\n.'}
og=${OG:-${root}/bin/og}
# A help flag answers without og: a working og prints its full help, else this short one.
for arg in "$@"; do
  case $arg in
    --) break ;;
    -h | --help)
      if [ ! -x "$og" ] || { [ -z "${OG:-}" ] && ! "$og" version >/dev/null 2>&1; }; then
        cat <<USAGE
Usage: $0 [SAMPLE]

Checks the setup before a run: the system, GENOME_DIR, the reference
data, the Docker images and og. With SAMPLE it also checks that sample's
reads, BAM or VCF. Fix each [FAIL] line before a run.

og is not installed yet, so this is the short help. Run
scripts/setup.sh --og, then bin/og setup check --help for every option.
USAGE
        exit 0
      fi ;;
  esac
done
if [ ! -x "$og" ]; then
  echo "[FAIL] bin/og is missing or not executable. Restore it from the checkout and run scripts/setup.sh --og." >&2
  exit 1
fi
if [ -z "${OG:-}" ] && ! "$og" version >/dev/null 2>&1; then
  echo "[FAIL] og is not built. Run scripts/setup.sh --og." >&2
  exit 1
fi
PGP_ROOT=${PGP_ROOT:-$root} exec "$og" setup check "$@"
