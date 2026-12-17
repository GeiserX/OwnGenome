#!/usr/bin/env bash
# Step 35's depth checks leave CIGAR deletions out of the depth: every
# `samtools bedcov` of the Bash step (scripts/35-paralogs.sh) and of its
# Nextflow process PARASCOPY (modules/local/parascopy/main.nf) passes -j, and
# both runners make the same number of bedcov calls. Without -j a read with a
# deletion over the region counts as depth there, which can hide a deletion
# (samtools bedcov, https://www.htslib.org/doc/samtools-bedcov.html). The
# fake-docker suite checks the Bash step's calls at run time; this checks the
# Nextflow script's text, which runs only in CI, and that the two match. A
# planted copy without -j must be reported.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
STEP="${REPO}/scripts/35-paralogs.sh"
MODULE="${REPO}/modules/local/parascopy/main.nf"

FAILS=0
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

# The bedcov calls of a file, comments left out (# and // lines, /* */
# blocks): how many, and how many lack -j right after `bedcov`. Prints
# "<calls> <without -j>".
calls() {
  awk '{
    if (in_block) { if (index($0, "*/")) in_block = 0; next }
    if ($0 ~ /^[[:space:]]*\/\*/) { if (!index($0, "*/")) in_block = 1; next }
    if ($0 ~ /^[[:space:]]*(#|\/\/)/) next
    line = $0
    while ((i = index(line, "samtools bedcov")) > 0) {
      n++
      rest = substr(line, i + length("samtools bedcov"))
      if (rest !~ /^ -j( |$)/) miss++
      line = rest
    }
  } END { print n + 0, miss + 0 }' "$1"
}

read -r step_n step_miss <<< "$(calls "$STEP")"
read -r mod_n mod_miss <<< "$(calls "$MODULE")"
[ "$step_n" -gt 0 ] || bad "scripts/35-paralogs.sh has no samtools bedcov call"
[ "$mod_n" -gt 0 ] || bad "modules/local/parascopy/main.nf has no samtools bedcov call"
[ "$step_miss" -eq 0 ] || bad "scripts/35-paralogs.sh: ${step_miss} of ${step_n} samtools bedcov calls lack -j"
[ "$mod_miss" -eq 0 ] || bad "modules/local/parascopy/main.nf (PARASCOPY): ${mod_miss} of ${mod_n} samtools bedcov calls lack -j"
[ "$step_n" -eq "$mod_n" ] || bad "the Bash step makes ${step_n} samtools bedcov calls, PARASCOPY ${mod_n}"

# Control: a copy of the module with one -j removed is reported.
awk '!done && sub(/samtools bedcov -j /, "samtools bedcov ") { done = 1 } { print }' "$MODULE" > "${WORK}/planted.nf"
read -r _ planted_miss <<< "$(calls "${WORK}/planted.nf")"
[ "$planted_miss" -eq 1 ] || bad "the planted module without one -j reads ${planted_miss} missing, want 1"

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} failure(s)"
  exit 1
fi
echo "ok: ${step_n} bedcov calls in each runner, all with -j"
