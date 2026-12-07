#!/usr/bin/env bash
# Compatibility entry point for OwnGenome setup. Use bin/og setup install once installed.
set -euo pipefail

root=$(cd -- "$(dirname -- "$0")/.." && pwd)
if [ "${1:-}" = --og ]; then
  exec "${root}/rust/og.sh" install
fi

og=${OG:-${root}/bin/og}
# A help flag never installs og: a working og prints its full help, else this short one.
case "$#:${1:-}" in
  1:-h | 1:--help)
    if [ -x "$og" ] && { [ -n "${OG:-}" ] || "$og" version >/dev/null 2>&1; }; then
      PGP_ROOT=$root exec "$og" setup install "$@"
    fi
    cat <<USAGE
Usage: $0 <genome_dir>
       $0 --og

Installs what a run needs, once: the GRCh38 reference, ClinVar,
the clinical data, the Docker images and og.

  <genome_dir>        Where reference data and sample outputs go.
  --og                Install only og into bin/.og and exit. On a release
                      tag it downloads that release's og; on main it builds og.
  --no-clinical-data  Skip the VEP caches and the PCGR/CPSR bundle.
  --clinical-data     Add or retry only those clinical data later.
  --everything        Run the full setup and every optional installer.

og is not installed yet, so this is the short help. For every option,
run $0 --og, then bin/og setup install --help.
USAGE
    exit 0 ;;
esac
if [ -n "${OG:-}" ]; then
  [ -x "$og" ] || { echo "ERROR: OG=${og} is not an executable og" >&2; exit 1; }
elif ! "${root}/rust/og.sh" check >/dev/null 2>&1 || ! "$og" version >/dev/null 2>&1; then
  "${root}/rust/og.sh" install
fi
PGP_ROOT=$root exec "$og" setup install "$@"
