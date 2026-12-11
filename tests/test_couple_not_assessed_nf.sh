#!/usr/bin/env bash
# COUPLE_CARRIER (modules/local/couple/main.nf) on a single couple where one
# partner's ClinVar screen was not assessed: that partner has only step 06's
# status file ("not assessed: ..."), no hits. The module's real script runs
# through a two-line pipeline (no -stub, no Docker) with og on the task PATH.
#   1. The task ends without an error; couple_A_B.md, published under the
#      family folder, says the couple is not assessed and why; no couple
#      table and no partner copy is published.
#   2. Control: both partners assessed, the table and both partner copies
#      are published.
#   3. Red control: a copy of the module whose tables are required fails the
#      not-assessed couple.
# Needs nextflow and og (OG, else bin/og) on PATH; skips cleanly when either
# is absent unless COUPLE_NF_REQUIRE=1.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
OG=${OG:-${REPO}/bin/og}
skip() {
  if [ "${COUPLE_NF_REQUIRE:-}" = 1 ]; then
    echo "FAIL: $1 and COUPLE_NF_REQUIRE=1" >&2
    exit 1
  fi
  echo "SKIP: $1"
  exit 0
}
command -v nextflow > /dev/null 2>&1 || skip "nextflow is not on PATH"
"$OG" --tree-hash > /dev/null 2>&1 || skip "og ($OG) does not run"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0
ok() { echo "PASS $*"; }
bad() {
  echo "FAIL $*" >&2
  fails=$((fails + 1))
}

REASON="not assessed: the VCF has no called genotype on the contigs it shares with ClinVar (no GT, or GT ./. throughout)"
hits() { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$1"; }

# run NAME MODULE A_ASSESSED: runs the module on a couple A and B; B is
# assessed, A only when A_ASSESSED is yes. Sets RC; the outputs are in
# $WORK/NAME/out.
run() {
  local module=$2 assessed=$3 d="${WORK}/$1"
  mkdir -p "${d}/project/bin" "${d}/in"
  ln -s "$OG" "${d}/project/bin/og"
  printf 'sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\n' > "${d}/pedigree.tsv"
  hits B > "${d}/in/B_clinvar_hits.vcf"
  echo assessed > "${d}/in/B_clinvar_screen_status.txt"
  if [ "$assessed" = yes ]; then
    hits A > "${d}/in/A_clinvar_hits.vcf"
    echo assessed > "${d}/in/A_clinvar_screen_status.txt"
  else
    echo "$REASON" > "${d}/in/A_clinvar_screen_status.txt"
  fi
  cat > "${d}/project/main.nf" <<NF
include { COUPLE_CARRIER } from '${module}'
workflow {
    COUPLE_CARRIER(
        Channel.value(file(params.pedigree)), Channel.value(['A', 'B']), Channel.value(['female', 'male']),
        Channel.fromPath("\${params.inputs}/*").collect(sort: true), Channel.value(file(params.genes)),
        Channel.value([]), Channel.value([]), Channel.value(file(params.par)))
}
NF
  # A container name for versions.yml; no container engine is enabled.
  cat > "${d}/project/nextflow.config" <<'NF'
process.container = 'ubuntu:24.04'
params.publish_dir_mode = 'copy'
params.family_name = 'family'
NF
  RC=0
  (cd "${d}/project" && nextflow -q run main.nf -ansi-log false -work-dir "${d}/work" \
    --outdir "${d}/out" --pedigree "${d}/pedigree.tsv" --inputs "${d}/in" \
    --genes "${REPO}/assets/carrier_genes.tsv" --par "${REPO}/assets/par_grch38.bed") \
    > "${d}/nextflow.log" 2>&1 || RC=$?
}

MODULE="${REPO}/modules/local/couple/main.nf"

# 1. One partner not assessed.
run not-assessed "$MODULE" no
O="${WORK}/not-assessed/out"
if [ "$RC" -eq 0 ]; then ok "a couple with a partner not assessed ends without an error"; else
  bad "the couple with a partner not assessed failed (exit ${RC}): $(tail -20 "${WORK}/not-assessed/nextflow.log")"; fi
if grep -qF "Not assessed: A's ClinVar screen (step 06) was not assessed, because the VCF has no called genotype" \
  "${O}/family/couple_A_B.md" 2> /dev/null; then
  ok "couple_A_B.md says the couple is not assessed and why"
else
  bad "couple_A_B.md does not say the couple is not assessed: $(cat "${O}/family/couple_A_B.md" 2> /dev/null)"
fi
for t in family/couple_A_B.tsv A/couple/A_couple_carrier.tsv B/couple/B_couple_carrier.tsv; do
  if [ -e "${O}/${t}" ]; then bad "a table is published for a couple not assessed: ${t}"; else ok "no ${t}"; fi
done

# 2. Control: both partners assessed.
run assessed "$MODULE" yes
O="${WORK}/assessed/out"
if [ "$RC" -eq 0 ]; then ok "control: a couple both assessed ends without an error"; else
  bad "control: the assessed couple failed (exit ${RC}): $(tail -20 "${WORK}/assessed/nextflow.log")"; fi
for t in family/couple_A_B.tsv A/couple/A_couple_carrier.tsv B/couple/B_couple_carrier.tsv; do
  if [ -f "${O}/${t}" ]; then ok "control: ${t} published"; else bad "control: ${t} not published"; fi
done
if grep -qF "Not assessed" "${O}/family/couple_A_B.md" 2> /dev/null; then
  bad "control: the assessed couple's report says not assessed"
fi

# 3. Red control: the tables required.
RED="${WORK}/red-module/main.nf"
mkdir -p "${WORK}/red-module"
sed 's/, optional: true//' "$MODULE" > "$RED"
if cmp -s "$MODULE" "$RED"; then bad "red control: the module has no optional output to take out"; fi
run red "$RED" no
if [ "$RC" -ne 0 ]; then ok "red control: with the tables required the couple not assessed fails"; else
  bad "red control: the module with required tables passed"; fi

if [ "$fails" -gt 0 ]; then
  echo "${fails} check(s) failed"
  exit 1
fi
echo "All checks passed."
