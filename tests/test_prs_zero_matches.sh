#!/usr/bin/env bash
# The PRS process counts the records of its input before it runs pgsc_calc:
# none means "no score position in the input" (ZERO_MATCHES). A truncated or
# corrupt input must fail the task, never pass as zero records. This runs the
# counting block of modules/local/prs/main.nf under the task's shell
# (bash -euo pipefail, conf/base.config). Requires neither Docker nor
# Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
MODULE=${1:-${REPO}/modules/local/prs/main.nf}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# The block between the markers, as bash sees it: Groovy turns \\ into \ and
# \$ into $; any other escape in the block is refused, so it cannot be misread.
# shellcheck disable=SC2016  # the dollar signs are awk's and the block's
if ! awk '
  { text = text $0 "\n" }
  END {
    begin = "# >>> score positions in the input"; end = "# <<< score positions in the input"
    b = index(text, begin)
    if (!b) { print "no '\''" begin "'\'' ... '\''" end "'\'' block in " FILENAME > "/dev/stderr"; exit 1 }
    rest = substr(text, b + length(begin))
    e = index(rest, end)
    if (!e) { print "no '\''" begin "'\'' ... '\''" end "'\'' block in " FILENAME > "/dev/stderr"; exit 1 }
    block = substr(rest, 1, e - 1)
    nl = index(block, "\n")
    block = nl ? substr(block, nl + 1) : ""
    out = ""
    for (i = 1; i <= length(block); i++) {
      c = substr(block, i, 1)
      if (c == "\\") {
        nxt = substr(block, i + 1, 1)
        if (nxt != "\\" && nxt != "$") { print "unexpected Groovy escape \\" nxt " in the block" > "/dev/stderr"; exit 1 }
        out = out nxt; i++
      } else out = out c
    }
    print out
  }' "$MODULE" > "${WORK}/block.sh"
then
  echo "FAIL: the score positions block of ${MODULE} could not be read"
  exit 1
fi
# shellcheck disable=SC2016  # $N is the block's
printf 'echo "N=$N"\n' >> "${WORK}/block.sh"

# Runs the block on $1 as the task would; prints the count, or fails.
count() {
  VCF=$1 bash -euo pipefail "${WORK}/block.sh" 2> "${WORK}/block.err"
}

check() {
  local name=$1 want=$2 got
  shift 2
  if got=$("$@"); [ "$got" = "$want" ]; then
    echo "ok:   $name"
  else
    echo "FAIL: $name (wanted '${want}', got '${got}')"
    FAILS=$((FAILS + 1))
  fi
}

HEADER='##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S'
printf '%s\n' "$HEADER" | gzip -c > "${WORK}/header.vcf.gz"
{
  printf '%s\n' "$HEADER"
  for i in $(seq 1 20000); do
    printf 'chr1\t%s\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' "$((1000 + i))"
  done
} | gzip -c > "${WORK}/records.vcf.gz"
# The same file cut short: gzip reads its first records, then stops with an
# error ("unexpected end of file").
SIZE=$(wc -c < "${WORK}/records.vcf.gz")
head -c "$((SIZE / 2))" "${WORK}/records.vcf.gz" > "${WORK}/truncated.vcf.gz"
printf 'not gzip at all\n' > "${WORK}/corrupt.vcf.gz"

check "a header-only input counts 0 records (ZERO_MATCHES)" "N=0" count "${WORK}/header.vcf.gz"
check "an input with records counts them" "N=20000" count "${WORK}/records.vcf.gz"
# shellcheck disable=SC2016  # $1 and $2 belong to the inner bash
check "a truncated input fails the task" "failed" \
  bash -c 'VCF=$1 bash -euo pipefail "$2" >/dev/null 2>&1 && echo passed || echo failed' _ "${WORK}/truncated.vcf.gz" "${WORK}/block.sh"
# shellcheck disable=SC2016  # $1 and $2 belong to the inner bash
check "an input that is not gzip fails the task" "failed" \
  bash -c 'VCF=$1 bash -euo pipefail "$2" >/dev/null 2>&1 && echo passed || echo failed' _ "${WORK}/corrupt.vcf.gz" "${WORK}/block.sh"

# The bash step (scripts/25-prs.sh) counts its input the same way, and its
# zero count writes --zero-matches too.
STEP=${2:-${REPO}/scripts/25-prs.sh}
if ! grep -m1 '^N_TARGET=' "$STEP" > "${WORK}/step.sh"; then
  echo "FAIL: no N_TARGET line in ${STEP}"
  exit 1
fi
# shellcheck disable=SC2016  # $N_TARGET is the step's
printf 'echo "N=$N_TARGET"\n' >> "${WORK}/step.sh"
step_count() {
  TARGET=$1 bash -euo pipefail "${WORK}/step.sh" 2> "${WORK}/step.err"
}
check "step 25: a header-only input counts 0 records" "N=0" step_count "${WORK}/header.vcf.gz"
check "step 25: an input with records counts them" "N=20000" step_count "${WORK}/records.vcf.gz"
# shellcheck disable=SC2016  # $1 and $2 belong to the inner bash
check "step 25: a truncated input stops the step" "failed" \
  bash -c 'TARGET=$1 bash -euo pipefail "$2" >/dev/null 2>&1 && echo passed || echo failed' _ "${WORK}/truncated.vcf.gz" "${WORK}/step.sh"
# shellcheck disable=SC2016  # $1 and $2 belong to the inner bash
check "step 25: an input that is not gzip stops the step" "failed" \
  bash -c 'TARGET=$1 bash -euo pipefail "$2" >/dev/null 2>&1 && echo passed || echo failed' _ "${WORK}/corrupt.vcf.gz" "${WORK}/step.sh"

# Control: the old line, which passed a read error as a count.
# shellcheck disable=SC2016  # $N is the old line's
printf '%s\n' "N=\$(gzip -dc \"\$VCF\" | grep -vc '^#' || true)" 'echo "N=$N"' > "${WORK}/old.sh"
old=$(VCF="${WORK}/corrupt.vcf.gz" bash -euo pipefail "${WORK}/old.sh" 2>/dev/null || echo failed)
if [ "$old" = "N=0" ]; then
  echo "ok:   control: the old count reads a corrupt input as 0 records"
else
  echo "FAIL: control: the old count no longer shows the bug (got '${old}')"
  FAILS=$((FAILS + 1))
fi

# A grep that is killed (exit 137 here, from a fake grep first on PATH) keeps
# its status: the task exits 137, which Nextflow retries with more memory.
# Only grep's own exit 1 means zero records.
mkdir -p "${WORK}/killbin"
printf '#!/bin/sh\ncat >/dev/null\nexit 137\n' > "${WORK}/killbin/grep"
chmod +x "${WORK}/killbin/grep"
# killed SCRIPT VAR: the exit status of SCRIPT with grep killed.
killed() {
  local rc=0
  env "$2=${WORK}/records.vcf.gz" PATH="${WORK}/killbin:${PATH}" bash -euo pipefail "$1" >/dev/null 2>&1 || rc=$?
  echo "$rc"
}
check "a killed grep keeps its status: the task exits 137" "137" killed "${WORK}/block.sh" VCF
check "step 25: a killed grep keeps its status: the step exits 137" "137" killed "${WORK}/step.sh" TARGET
# Control: the previous line turned the kill into exit 1.
# shellcheck disable=SC2016  # $N is the previous line's
printf '%s\n' "N=\$(gzip -dc \"\$VCF\" | { grep -vc '^#' || [ \$? -eq 1 ]; })" 'echo "N=$N"' > "${WORK}/prev.sh"
check "control: the previous count turns a killed grep into exit 1" "1" killed "${WORK}/prev.sh" VCF

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed."
