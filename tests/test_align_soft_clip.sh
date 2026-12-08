#!/usr/bin/env bash
# Short-read alignment keeps the whole read in a supplementary record:
# minimap2 and bwa-mem2 hard-clip supplementary records (flag 0x800) unless
# given -Y, which drops the clipped bases and qualities from that record.
# Step 02b (long reads) already passes -Y; steps 02 and 02a, the Nextflow
# task ALIGN_MINIMAP2 and the plain commands in docs/02-alignment.md must too,
# so the BAMs of every aligner look alike.
#
# The e2e cases check the real BAMs (no supplementary record with H in its
# CIGAR); the fake-docker case checks the logged commands of steps 02 and 02a.
# This test reads the four command sites, so it runs without containers.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# has_y FILE PATTERN LABEL: the first line matching PATTERN (the aligner's
# command) has -Y as a word.
has_y() {
  local line
  line=$(grep -m1 -E "$2" "${REPO}/$1" || true)
  if [ -z "$line" ]; then
    fail "$3: no line matching '$2' in $1"
  elif grep -qE '(^|[[:space:]])-Y([[:space:]]|$)' <<<"$line"; then
    pass "$3 passes -Y"
  else
    fail "$3 does not pass -Y ($1: ${line#"${line%%[![:space:]]*}"})"
  fi
}

has_y modules/local/align_minimap2/main.nf 'minimap2 -t \$\{task\.cpus\} -a -x sr' "ALIGN_MINIMAP2 (Nextflow)"
has_y scripts/02-alignment.sh 'minimap2 -t "\$\{THREADS\}" -a -x sr' "step 02 (minimap2)"
has_y scripts/02a-alignment-bwamem2.sh 'bwa-mem2 mem -t' "step 02a (bwa-mem2)"
has_y docs/02-alignment.md '^minimap2 -a -x sr' "docs/02-alignment.md plain command"
has_y scripts/02b-alignment-longread.sh '^ *--MD' "step 02b (long reads)"

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all supplementary soft-clip checks passed"
