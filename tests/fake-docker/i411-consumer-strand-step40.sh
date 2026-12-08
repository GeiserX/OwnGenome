#!/usr/bin/env bash
# Step 40 never exports from a site table built before table format 3. A
# table built before og took each site's strand from the liftover chain has no
# "## table_format:" line and the wrong bases at sites on inverted blocks; a
# format 2 table can hold a site on another copy of a duplicated region. Its
# file name is the same as the new table's, so an upgraded install still has it.
#   1. scripts/40-export-consumer.sh refuses it, names the rebuild with this
#      install's folder, and starts no export;
#   2. og consumer export, which the Nextflow module calls directly, refuses
#      it too (exit 2) and names the rebuild;
#  2b. a format 2 table is refused by both, the same way;
#   3. a companion with stale pair provenance is refused;
#   4. with the format line and matching input pair, the same table exports.
# Before the fix, case 1 exported the old table.
# og runs on the host for the host's arch (bin/og, which Guard's fake-docker
# job builds).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

A=$(uname -m)
[ -x "${REPO_ROOT}/bin/.og/og-linux-${A}" ] || fail "bin/.og/og-linux-${A} is not built: this case runs og"
# The step's og check asks for the host's arch only; the fake docker runs og here.
export OG_ARCHES=$A

# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
G="${CASE_WORK}/genome" P="${REPO_ROOT}/tests/parity/inputs/consumer"
export GENOME_DIR="$G"
SITES="${G}/reference/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz"
OUT="${G}/S/consumer_export"
seed_reference "$G"
seed_fixture_pair "$G" S
mkdir -p "$(dirname "$SITES")"
cp "${P}/unit.g.vcf.gz" "${G}/S/vcf/S.g.vcf.gz"
record_fixture_pair "${G}/S/vcf/S.vcf.gz" "${G}/S/vcf/S.g.vcf.gz"
# old-sites.tsv.gz is the unit table as og wrote it before the format line;
# unit-sites.tsv.gz is the same table with it.
cp "${P}/old-sites.tsv.gz" "$SITES"
if gzip -dc "$SITES" | grep -q '^## table_format:'; then fail "the planted old table has a format line"; fi
[ "$(gzip -dc "${P}/unit-sites.tsv.gz" | grep -v '^## table_format: 3 ')" = "$(gzip -dc "$SITES")" ] \
  || fail "unit-sites.tsv.gz is not old-sites.tsv.gz with one format line"

use_output_hook
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
if [ "${2:-}" = bash ] && [ "${3:-}" = /pgp-input-validation.sh ]; then
  shift 3
  fake_input_check "$@"
  exit
fi
shift  # the image
map() {
  case "$1" in
    /pgp-bin/*) printf '%s' "${REPO_ROOT}/bin/${1#/pgp-bin/}" ;;
    /pgp-assets/*) printf '%s' "${REPO_ROOT}/assets/${1#/pgp-assets/}" ;;
    /genome*) host_path "$1" ;;
    *) printf '%s' "$1" ;;
  esac
}
case "$*" in
  "/pgp-bin/og "*) args=(); for a in "$@"; do args+=("$(map "$a")"); done; exec "${args[@]}" ;;
esac
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

# 1. The step refuses the old table and starts no export.
run_expect 1 old "${SCRIPTS}/40-export-consumer.sh" S
output_has old "the site table ${SITES} was built by an older og \\(before table format 3\\)"
output_has old "run scripts/setup.sh --consumer-sites ${G},"
[ ! -e "${OUT}/S_23andme_v5.zip" ] || fail "step 40 wrote a raw-data file from the old table"
if grep -q 'og consumer export' "$FAKE_DOCKER_LOG"; then fail "step 40 started og consumer export on the old table"; fi

# 2. og alone refuses it, as the Nextflow module runs it.
run_expect 2 og-old "${REPO_ROOT}/bin/og" consumer export --gvcf "${G}/S/vcf/S.g.vcf.gz" --sites "$SITES" \
  --sample S --sex male --par "${REPO_ROOT}/assets/par_grch38.bed" --out-dir "${CASE_WORK}/og-old"
output_has og-old "has no '## table_format: 3' line"
output_has og-old 'rebuild it with \./scripts/setup\.sh --consumer-sites <genome_dir>'
[ ! -e "${CASE_WORK}/og-old/S_23andme_v5.zip" ] || fail "og consumer export wrote a raw-data file from the old table"

# 2b. A format 2 table, built before og dropped the sites the chain places at
# another GRCh38 position than dbSNP's, is refused the same way.
gzip -dc "${P}/unit-sites.tsv.gz" \
  | sed 's/^## table_format: 3 .*/## table_format: 2 (each site'"'"'s strand from UCSC'"'"'s hg19ToHg38 liftover chain)/' \
  | gzip -c > "$SITES"
gzip -dc "$SITES" | grep -q '^## table_format: 2 ' || fail "the planted format 2 table has no format 2 line"
run_expect 1 format2 "${SCRIPTS}/40-export-consumer.sh" S
output_has format2 "the site table ${SITES} was built by an older og \\(before table format 3\\)"
if grep -q 'og consumer export' "$FAKE_DOCKER_LOG"; then fail "step 40 started og consumer export on the format 2 table"; fi
run_expect 2 og-format2 "${REPO_ROOT}/bin/og" consumer export --gvcf "${G}/S/vcf/S.g.vcf.gz" --sites "$SITES" \
  --sample S --sex male --par "${REPO_ROOT}/assets/par_grch38.bed" --out-dir "${CASE_WORK}/og-format2"
output_has og-format2 'site table format 2, and this og reads format 3'
[ ! -e "${CASE_WORK}/og-format2/S_23andme_v5.zip" ] || fail "og consumer export wrote a raw-data file from the format 2 table"

# 3. A changed index no longer matches the pair record.
cp "${P}/unit-sites.tsv.gz" "$SITES"
index="${G}/S/vcf/S.g.vcf.gz.tbi"
cp "$index" "${CASE_WORK}/unit.tbi"
printf 'replacement index\n' > "$index"
run_expect 1 stale-pair "${SCRIPTS}/40-export-consumer.sh" S
output_has stale-pair 'fixture companion provenance does not bind these files'
[ ! -e "${OUT}/S_23andme_v5.zip" ] || fail "step 40 exported a gVCF with stale provenance"
mv "${CASE_WORK}/unit.tbi" "$index"

# 4. With the format line and validated companion, the same table exports.
run_expect 0 new "${SCRIPTS}/40-export-consumer.sh" S
[ -s "${OUT}/S_23andme_v5.zip" ] || fail "step 40 wrote no raw-data file from the table with the format line"
grep -q 'og consumer export' "$FAKE_DOCKER_LOG" || fail "step 40 did not run og consumer export"
echo "PASS step 40 and og consumer export refuse a site table built before format 3"
