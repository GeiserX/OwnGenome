#!/usr/bin/env bash
# shellcheck disable=SC2016 # the backticks are Markdown code spans, not commands
# docs/chip-data-guide.md describes how step 27 treats a PharmCAT gene called
# with unread defining positions, and where step 7's missing-position file is.
# Both must match the code:
#   - og-pgx (rust/crates/og-pgx/src/report.rs) adds "[incomplete: positions
#     not read: ...]" to every such call, but only a call that is not
#     non-normal gets the status incomplete; a non-normal call keeps its
#     status and its drug list;
#   - the Nextflow PHARMCAT_PREPROCESS process (modules/local/pharmcat/main.nf)
#     publishes <sample>.missing_pgx_var.vcf to <outdir>/<sample>/pharmcat/,
#     so the guide must name that folder for a Nextflow user.
#
# Checks:
#   1. the code still behaves as the guide says (mark string, status rule,
#      file published to the pharmcat folder);
#   2. the guide says a non-normal call keeps its drug list, has no blanket
#      "marked incomplete" claim, and names the Nextflow location;
#   3. a planted blanket claim fails;
#   4. a copy without the Nextflow location fails.
#
# Run: bash tests/test_chip_pgx_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
GUIDE="${REPO}/docs/chip-data-guide.md"
REPORT_RS="${REPO}/rust/crates/og-pgx/src/report.rs"
MODULE="${REPO}/modules/local/pharmcat/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# 1. The code the guide describes.
if grep -qF '" [incomplete: positions not read: {names}]"' "$REPORT_RS" \
  && grep -qF 'self.incomplete() && !is_non_normal(&self.phenotype)' "$REPORT_RS"; then
  pass "og-pgx marks every unread call and sets incomplete only on a call that is not non-normal"
else
  fail "og-pgx no longer marks unread calls as the guide says; update docs/chip-data-guide.md"
fi
preprocess=$(awk '/^process PHARMCAT_PREPROCESS/,/^}/' "$MODULE")
if [ -z "$preprocess" ]; then
  fail "modules/local/pharmcat/main.nf has no PHARMCAT_PREPROCESS process"
elif printf '%s\n' "$preprocess" | grep 'publishDir' | grep 'pharmcat' | grep 'missing_pgx_var' > /dev/null; then
  pass "PHARMCAT_PREPROCESS publishes missing_pgx_var.vcf to <outdir>/<sample>/pharmcat/"
else
  fail "PHARMCAT_PREPROCESS no longer publishes missing_pgx_var.vcf to the pharmcat folder: update the guide's Nextflow location"
fi

# check_guide FILE: prints each problem; returns 1 when there is one.
check_guide() {
  local f=$1 rc=0
  if ! grep -q 'missing_pgx_var' "$f" 2>/dev/null; then
    echo "${f}: missing, or not the chip guide"
    return 1
  fi
  if grep -niE 'unread defining positions (is marked|`incomplete`)|marks a gene with unread defining positions `incomplete`' "$f"; then
    rc=1
  fi
  if [ "$(grep -cE 'non-normal call keeps its non-normal status and its drug list' "$f")" -lt 2 ]; then
    echo "${f}: the step 27 row and limitation 3 must both say a non-normal call keeps its drug list"
    rc=1
  fi
  if ! grep -qF 'PHARMCAT_PREPROCESS` task copies it to `<outdir>/<sample>/pharmcat/`' "$f"; then
    echo "${f}: no Nextflow location for missing_pgx_var.vcf"
    rc=1
  fi
  return "$rc"
}

if out=$(check_guide "$GUIDE"); then
  pass "docs/chip-data-guide.md separates the incomplete status from the unread mark and names the Nextflow location"
else
  fail "docs/chip-data-guide.md: ${out}"
fi

cp "$GUIDE" "${WORK}/guide.md"
printf '\nStep 27 marks a gene with unread defining positions `incomplete`.\n' >> "${WORK}/guide.md"
if out=$(check_guide "${WORK}/guide.md"); then
  fail "control: a planted blanket incomplete claim passed"
else
  pass "control: a planted blanket incomplete claim fails: ${out}"
fi

sed 's|PHARMCAT_PREPROCESS` task copies it to `<outdir>/<sample>/pharmcat/`|PHARMCAT_PREPROCESS` task leaves it in its work directory|' "$GUIDE" > "${WORK}/guide.md"
if out=$(check_guide "${WORK}/guide.md"); then
  fail "control: a guide without the Nextflow location passed"
else
  pass "control: a guide without the Nextflow location fails: ${out}"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All chip PGx doc checks passed."
