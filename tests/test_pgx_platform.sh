#!/usr/bin/env bash
# Guard has no Nextflow. Exercise the installation check and ensure the
# runtime job treats unavailable tools as failures.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../scripts/lib/cyrius.sh
. "$root/scripts/lib/cyrius.sh"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
if cyrius_installed "$d/stamp" image lock; then exit 1; fi
printf 'python=image lock=old\n' >"$d/stamp"
if cyrius_installed "$d/stamp" image lock; then exit 1; fi
printf 'python=image lock=lock\n' >"$d/stamp"
cyrius_installed "$d/stamp" image lock
cyrius_not_installed X "$d/call.tsv" >"$d/reason"
grep -Fxq $'X\tNone\tnot_installed' "$d/call.tsv"
grep -Fq 'setup.sh --cyrius' "$d/reason"
echo 'PASS missing, stale and valid stamps and setup hint'

runtime="$root/scripts/ci/cyrius-runtime.sh"
for file in "$runtime" "$root/tests/nextflow/"{pgx_platform,cyrius_launcher}.sh; do bash -n "$file"; done
shell=$(command -v bash)
mkdir "$d/bin"
if PATH="$d/bin" "$shell" "$runtime" >"$d/log" 2>&1; then exit 1; fi
grep -Fq 'FAIL: nextflow is required' "$d/log"
ln -s "$shell" "$d/bin/nextflow"
if PATH="$d/bin" "$shell" "$runtime" >"$d/log" 2>&1; then exit 1; fi
grep -Fq 'FAIL: need samtools or Docker' "$d/log"
echo 'PASS runtime fails with missing Nextflow or missing samtools and Docker'
