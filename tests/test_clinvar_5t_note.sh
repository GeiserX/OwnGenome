#!/usr/bin/env bash
# Step 06 and its Nextflow process print a NOTE on a CFTR 5T hit (c.1210-12T[5], ClinVar 242535).
#
# 5T is a variable-penetrance allele: its effect depends on the TG repeat on
# the same copy and on the other copy (ACMG CFTR technical standard, PMID
# 32404922). ClinVar classifies it Pathogenic/Likely pathogenic, so a carried
# 5T is a hit, and the step printed it like any other. The step's own check, and
# the CLINVAR_SCREEN module's copy of it, run here on synthetic hit tables:
#   1. a CFTR row with ClinVar id 242535, alone or among other ids, prints
#      the NOTE, which names the TG repeat on the same copy and step 09;
#   2. another CFTR id, a longer id that contains 242535, and 242535 on
#      another gene print nothing;
#   3. a table with only its header prints nothing.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${ROOT}/scripts/06-clinvar-screen.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

MODULE="${ROOT}/modules/local/clinvar_screen/main.nf"
# block FILE: FILE's 5T block, from its comment through its closing fi.
block() { awk '/^ *# CFTR 5T \(c\.1210-12T\[5\], ClinVar 242535\)/ { p = 1 } p { print } p && /^ *fi$/ { exit }' "$1"; }
block "$SCRIPT" > "${WORK}/step.sh"
# The module's block as the task's shell gets it: Nextflow takes one
# backslash of each escape and fills in the sample's name.
# shellcheck disable=SC2016  # $HITS_TSV belongs to the block that sed writes
block "$MODULE" | sed -e 's/\\\([\\$]\)/\1/g' -e 's/\${meta\.id}_clinvar_hits\.tsv/"$HITS_TSV"/' > "${WORK}/module.sh"
for f in step module; do
  [ -s "${WORK}/${f}.sh" ] || fail "no CFTR 5T block in the ${f}"
done

HEAD=$'chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat'
# note ROW...: the NOTE the block prints for a hit table with these rows.
note() {
  printf '%s\n' "$HEAD" "$@" > "${WORK}/hits.tsv"
  HITS_TSV="${WORK}/hits.tsv" bash "${WORK}/${runner}.sh"
}
row() { printf 'chr7\t117548628\tATT\tA\t0/1\t%s\t%s\tPathogenic/Likely_pathogenic\tcriteria_provided' "$1" "$2"; }

for runner in step module; do
  for id in 242535 "7105;242535"; do
    out=$(note "$(row "$id" CFTR:1080)")
    case "$out" in
      NOTE:*"TG repeat on the same copy"*"Step 09"*) ;;
      *) fail "${runner}: a CFTR 5T hit (id ${id}) printed no TG note: ${out:-nothing}" ;;
    esac
  done
  for r in "$(row 7105 CFTR:1080)" "$(row 2425350 CFTR:1080)" "$(row 242535 BRCA2:675)"; do
    out=$(note "$r")
    [ -z "$out" ] || fail "${runner}: a hit that is not CFTR 5T printed: ${out}"
  done
  out=$(note)
  [ -z "$out" ] || fail "${runner}: an empty hit table printed: ${out}"
done
echo "PASS: step 06 and CLINVAR_SCREEN note a CFTR 5T hit's TG context"
