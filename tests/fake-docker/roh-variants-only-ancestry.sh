#!/usr/bin/env bash
# Step 11 picks a continental allele-frequency group from step 26's ancestry
# table at a probability of 0.8 or more, but not from a table og prs table
# flagged `variants_only True` (step 26 ran on a VCF without its gVCF, so
# the projection is biased): then it uses the panel's global AF.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

ROH_VCF="${GENOME_DIR}/sample1/vcf/sample1.vcf.gz"
{
  printf '##fileformat=VCFv4.2\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsynthetic_donor\n'
} | gzip -c > "$ROH_VCF"
cat > "${CASE_WORK}/hook-roh-header" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -eq 5 ] && [ "$2 $3 $4" = 'bcftools view -h' ]; then
  . "${CASE_WORK}/host-path.sh"
  gzip -dc "$(host_path "$5")" | awk '/^#/'
else
  exec "${CASE_WORK}/hook-outputs" "$@"
fi
HOOK
chmod +x "${CASE_WORK}/hook-roh-header"

PANEL_URL=$(sed -n 's/^ROH_AF_PANEL_URL="\(.*\)"$/\1/p' "${REPO_ROOT}/versions.env")
[ -n "$PANEL_URL" ] || fail "versions.env has no ROH_AF_PANEL_URL"
mkdir -p "${GENOME_DIR}/roh_af" "${GENOME_DIR}/sample1/ancestry"
printf 'panel\n' > "${GENOME_DIR}/roh_af/${PANEL_URL##*/}"
printf 'index\n' > "${GENOME_DIR}/roh_af/${PANEL_URL##*/}.tbi"
ANC="${GENOME_DIR}/sample1/ancestry/sample1_ancestry.tsv"

printf 'key\tvalue\npopulation\tEUR\npopulation_low_confidence\tTrue\nvariants_only\tTrue\nprobability_EUR\t0.9\n' > "$ANC"
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-roh-header" run_expect 0 roh-variants-only "${SCRIPTS}/11-roh-analysis.sh" sample1
output_has roh-variants-only 'Allele frequencies: global \(panel [^)]*\); step 26 ancestry came from a variant-only input, so no group is picked from it'
if grep -q 'og roh af-file' "$FAKE_DOCKER_LOG"; then
  fail "step 11 cut a group allele-frequency file from a variant-only ancestry table"
fi

# The Nextflow ROH module reads the same flag (no nextflow here: the text).
# shellcheck disable=SC2016  # the dollar signs are the module's text
if ! grep -qF '== "variants_only" && \$2 == "True"' "${REPO_ROOT}/modules/local/roh/main.nf" \
  || ! grep -qF '[ -n "\${VONLY}" ] || awk' "${REPO_ROOT}/modules/local/roh/main.nf"; then
  fail "modules/local/roh/main.nf does not check the ancestry table's variants_only flag"
fi
