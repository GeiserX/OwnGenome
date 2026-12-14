#!/usr/bin/env bash
# Step 49 (CHIP) splits each multi-allelic Mutect2 site into one line per
# allele, and a split allele keeps the site's FILTER. FilterMutectCalls
# passes a site when any one of its alleles passes, and writes each allele's
# own result in INFO/AS_FilterStatus. Both paths (the bash step and the
# Nextflow CHIP_ANNOTATE) must hand og chip report that field whole (its
# header says Number=., so norm does not cut it at the commas inside one
# allele's list) and the allele's index from norm --old-rec-tag OG_SPLIT.
# og chip report reads them (rust/crates/og-chip/tests/chip_allele_filter.rs).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
GFF="${G}/reference/ensembl/Homo_sapiens.GRCh38.${ENSEMBL_GFF_RELEASE}.chr.gff3.gz"
mkdir -p "$(dirname "$GFF")"
printf 'placeholder\n' > "$GFF"

use_output_hook
cat > "${CASE_WORK}/hook-chip" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" $* "
arg() { sed -E "s/.* $1 ([^ ]+) .*/\\1/" <<<"$args"; }
case "$args" in
  *"/og chip prepare "*) printf 'chr2\t25234268\t25234430\tDNMT3A\n' > "$(host_path "$(arg --out-bed)")" ;;
  *"/og chip report "*) : > "$(host_path "$(arg --out)")" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-chip"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-chip"

# The query's columns after DP, in the step and in the module; -u lets a VCF
# without the AS_FilterStatus header through to og chip report's fallback.
QUERY_TAIL='bcftools query -u -f [^ ]*\[%DP\][^%]*%INFO/AS_FilterStatus[^%]*%INFO/OG_SPLIT'
NUMBER_DOT='s/<ID=AS_FilterStatus,Number=A,/<ID=AS_FilterStatus,Number=\.,/'

: > "$FAKE_DOCKER_LOG"
run_expect 0 chip-allele-status "${SCRIPTS}/49-chip.sh" sample1
docker_log_has "^run image=[^ ]*bcftools.*bcftools view -h .*${NUMBER_DOT}.*bcftools reheader -h .*bcftools norm -m -any --old-rec-tag OG_SPLIT .*${QUERY_TAIL}" \
  "step 49 does not hand og chip report each allele's own FilterMutectCalls status"

MOD="${REPO_ROOT}/modules/local/chip/main.nf"
BLOCK=$(awk '/^process CHIP_ANNOTATE/ { p = 1 } p && /^}/ { exit } p' "$MOD")
grep -qE "bcftools view -h .*${NUMBER_DOT}" <<<"$BLOCK" \
  || fail "CHIP_ANNOTATE does not read AS_FilterStatus whole, as step 49 does"
grep -qF 'bcftools norm -m -any --old-rec-tag OG_SPLIT ' <<<"$BLOCK" \
  || fail "CHIP_ANNOTATE does not tag each split allele with its index"
grep -qE "$QUERY_TAIL" <<<"$BLOCK" \
  || fail "CHIP_ANNOTATE's query does not end with AS_FilterStatus and OG_SPLIT, as step 49's does"
echo "Step 49 and CHIP_ANNOTATE hand og chip report each allele's own FilterMutectCalls status."
