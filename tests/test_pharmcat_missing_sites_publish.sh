#!/usr/bin/env bash
# PharmCAT's preprocessor writes <sample>.missing_pgx_var.vcf, the PGx
# positions it could not read from the input. Step 07 leaves it in the
# sample's vcf folder, and the CPIC report and the step 07 and WES pages send
# the reader to it. The Nextflow PHARMCAT_PREPROCESS task left it in its work
# directory: it declared no such output and published nothing. This checks
# the process block of modules/local/pharmcat/main.nf declares the file as an
# optional output (a complete input writes none) and publishes it to the
# sample's pharmcat folder.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
NF="${REPO}/modules/local/pharmcat/main.nf"

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# The PHARMCAT_PREPROCESS process, up to the next process.
block=$(awk '/^process PHARMCAT_PREPROCESS /{on=1} on && /^process / && !/PHARMCAT_PREPROCESS/{exit} on' "$NF")
[ -n "$block" ] || { echo "FAIL: no PHARMCAT_PREPROCESS process in ${NF}"; exit 1; }

if grep -Eq "path[[:space:]]*\(?[\"']\*\.missing_pgx_var\.vcf[\"']\)?[[:space:]]*,[[:space:]]*(optional:[[:space:]]*true.*emit:|emit:.*optional:[[:space:]]*true)" <<< "$block"; then
  pass "PHARMCAT_PREPROCESS declares *.missing_pgx_var.vcf as an optional output"
else
  fail "PHARMCAT_PREPROCESS declares no optional *.missing_pgx_var.vcf output"
fi

publish=$(grep -E '^[[:space:]]*publishDir' <<< "$block" || true)
# shellcheck disable=SC2016  # the Groovy text, not a shell expansion
if grep -q 'params.outdir}/${meta.id}/pharmcat' <<< "$publish" && grep -q 'missing_pgx_var' <<< "$publish"; then
  pass "PHARMCAT_PREPROCESS publishes it to <outdir>/<sample>/pharmcat"
else
  fail "PHARMCAT_PREPROCESS does not publish *.missing_pgx_var.vcf to <outdir>/<sample>/pharmcat: ${publish:-no publishDir}"
fi

if grep -q 'preprocessed' <<< "$publish"; then
  fail "the publishDir pattern also takes the preprocessed VCF: ${publish}"
else
  pass "only the missing-site VCF is published from the preprocessor"
fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
