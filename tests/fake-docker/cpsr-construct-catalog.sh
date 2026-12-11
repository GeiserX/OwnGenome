#!/usr/bin/env bash
# Step 17's cDNA read check of CPSR's P/LP rows gets step 6's construct
# catalog, so a row at a known lab-construct site is named in the table and
# the reports give it the site caveat (and the hold when flagged):
#   - the bash step mounts assets/ and passes --construct
#     /pgp-assets/construct_variants.tsv to og cdna check --cpsr;
#   - the Nextflow CLINICAL workflow passes the same catalog to
#     CPSR_CDNA_CHECK, not [].
# Control: with no classification table the check does not run at all.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "${GENOME_DIR}/vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38" "${GENOME_DIR}/pcgr_data/${PCGR_DATA_BUNDLE}/data"
echo "species homo_sapiens" > "${GENOME_DIR}/vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38/info.txt"

# CPSR writes a classification table with one P/LP row; og cdna check writes
# its table where the step asks (its working directory is cpsr/).
cat > "${CASE_WORK}/cpsr-hook" <<'HOOK'
#!/usr/bin/env bash
out=$(sed -n 's|^\(.*\):/mnt/outputs$|\1|p' <<<"${FAKE_DOCKER_VOLUMES:-}") sid="" prev="" part=""
for a in "$@"; do
  [ "$prev" != --sample_id ] || sid=$a
  [ "$prev" != --out ] || part=$a
  prev=$a
done
if [ -n "$out" ] && [ -n "$sid" ]; then
  : > "${out}/report/${sid}.cpsr.grch38.html"
  printf 'VAR_ID\tSYMBOL\tCLASSIFICATION\n13_32340300_G_A\tBRCA2\tPathogenic\n' | gzip > "${out}/report/${sid}.cpsr.grch38.classification.tsv.gz"
fi
[ -z "$part" ] || : > "${GENOME_DIR}/sample1/cpsr/${part}"
HOOK
chmod +x "${CASE_WORK}/cpsr-hook"
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/cpsr-hook" run_expect 0 cpsr "${SCRIPTS}/17-cpsr.sh" sample1
grep '^run ' "$FAKE_DOCKER_LOG"
docker_log_has "^run image=[^ ]* :: .* -v [^ ]*/assets:/pgp-assets:ro .*/og cdna check --cpsr .* --construct /pgp-assets/construct_variants\.tsv" \
  "step 17's read check did not get the construct catalog"
[ -e "${GENOME_DIR}/sample1/cpsr/sample1_cpsr_cdna_check.tsv" ] || fail "step 17 left no read-check table"

# Control: no classification table, no read check.
cat > "${CASE_WORK}/no-table-hook" <<'HOOK'
#!/usr/bin/env bash
exit 0
HOOK
chmod +x "${CASE_WORK}/no-table-hook"
rm -f "${GENOME_DIR}/sample1/cpsr/"*
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/no-table-hook" run_expect 0 no-table "${SCRIPTS}/17-cpsr.sh" sample1
output_has no-table "cDNA read check: skipped, CPSR wrote no classification table"
if grep -q 'og cdna check' "$FAKE_DOCKER_LOG"; then fail "step 17 ran the read check with no classification table"; fi

# Nextflow: CPSR_CDNA_CHECK gets the catalog file, not [].
call=$(awk '/CPSR_CDNA_CHECK\(/,/^[[:space:]]*\)$/' "${REPO_ROOT}/workflows/clinical.nf")
[ -n "$call" ] || fail "no CPSR_CDNA_CHECK call in workflows/clinical.nf"
grep -q 'assets/construct_variants\.tsv' <<<"$call" || fail "the Nextflow CPSR_CDNA_CHECK call passes no construct catalog: ${call}"

echo "PASS: step 17's read check gets the construct catalog in bash and Nextflow"
