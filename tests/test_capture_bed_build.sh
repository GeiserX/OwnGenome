#!/usr/bin/env bash
# The capture-BED check in main.nf reads contig names only. Names do not tell
# a build: GRCh37 and GRCh38 both have chromosomes 1..22, X and Y, and adding
# 'chr' to a GRCh37 BED leaves its GRCh37 coordinates in place. So the error
# the check prints, and the WES guide that repeats it, must not offer 'add chr'
# as a way to make any BED fit. Renaming fixes only a GRCh38 BED named like
# '1'; a GRCh37/hg19 BED must be lifted over.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# The error block: from its first line to the closing quote of its last.
ERR=$(awk '/--capture_bed \$\{params.capture_bed\}: none of its contigs/{on=1} on{print} on&&/"\)?$/&&!/\+ *$/{exit}' "${REPO}/main.nf")
if [ -z "$ERR" ]; then
  fail "the capture-BED contig error was not found in main.nf"
else
  if grep -q "or add chr" <<<"$ERR"; then
    fail "main.nf: the error offers 'add chr' as an alternative to a GRCh38 BED"
  else
    pass "main.nf: the error does not offer renaming as an alternative"
  fi
  if grep -q "liftOver" <<<"$ERR" && grep -q "GRCh37" <<<"$ERR"; then
    pass "main.nf: the error says a GRCh37 BED must be lifted over"
  else
    fail "main.nf: the error does not say a GRCh37 BED must be lifted over"
  fi
fi

GUIDE="${REPO}/docs/wes-guide.md"
LINE=$(grep -F 'a capture BED none of whose contigs is in the reference' "$GUIDE" || true)
if [ -z "$LINE" ]; then
  fail "docs/wes-guide.md: the capture-BED check paragraph was not found"
elif grep -qF "or add \`chr\` to the names." <<<"$LINE"; then
  fail "docs/wes-guide.md: the guide offers 'add chr' as an alternative to a GRCh38 BED"
elif ! grep -q 'GRCh37' <<<"$LINE"; then
  fail "docs/wes-guide.md: the guide does not say renaming leaves a GRCh37 BED unconverted"
else
  pass "docs/wes-guide.md: renaming is limited to a GRCh38 BED"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all checks passed"
