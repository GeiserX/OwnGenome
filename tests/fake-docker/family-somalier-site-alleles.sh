#!/usr/bin/env bash
# Step 38: before somalier extract, each member's gVCF goes through
# scripts/lib/somalier-gvcf-sites.awk (reference blocks and records with a
# site's own two alleles only), and somalier extracts from that copy, not
# from the gVCF: somalier reads the first two AD values of any record with
# <*> at a site, and DeepVariant writes <*> on its calls of another ALT too.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS GLNEXUS_MEM=8
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/reference/somalier" "${GENOME_DIR}/family"
printf 'sites\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
printf 'sample\tsex\nparent1\tfemale\nparent2\tmale\nchild\tfemale\n' > "${GENOME_DIR}/family/pedigree.tsv"
for member in parent1 parent2 child; do
  seed_sample "$GENOME_DIR" "$member"
  seed_fixture_pair "$GENOME_DIR" "$member"
done
use_output_hook
cat > "${CASE_WORK}/family-hook" <<'HOOK'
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
case "$*" in
  *" glnexus_cli "*) printf 'BCF\n'; exit 0 ;;
  *"bcftools view -Oz -o /genome/family/family.vcf.gz "*)
    # A finished family VCF: a header and the BGZF end-of-file block.
    { printf '##fileformat=VCFv4.2\n' | gzip -c
      printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
    } > "$(host_path /genome/family/family.vcf.gz)"
    exit 0 ;;
  *"/somalier-gvcf-sites.awk"*)
    # The filtered gVCF ($3 after the _) and its index.
    while [ "$1" != _ ]; do shift; done
    printf '##fileformat=VCFv4.2\n' | gzip -c > "$(host_path "$4")"
    : > "$(host_path "$4").tbi"
    exit 0 ;;
  # Stop after the extracts: only their inputs matter here.
  *" somalier relate "*) exit 33 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/family-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/family-hook"

: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=33252012032 run_expect 33 family-somalier "${SCRIPTS}/38-family.sh" family
for member in parent1 parent2 child; do
  docker_log_has "/somalier-gvcf-sites\\.awk:ro .* _ /genome/reference/somalier/sites\\.hg38\\.vcf\\.gz /genome/[^ ]*/${member}\\.g\\.vcf\\.gz /genome/family/somalier/gvcf/${member}\\.g\\.vcf\\.gz" \
    "step 38 did not keep only reference blocks and site-allele records of ${member}'s gVCF for somalier"
  docker_log_has "somalier extract .* /genome/family/somalier/gvcf/${member}\\.g\\.vcf\\.gz *\$" \
    "step 38 ran somalier extract on ${member}'s gVCF instead of the filtered copy"
done
if awk '/somalier extract / && !/ \/genome\/family\/somalier\/gvcf\/[a-z0-9]+\.g\.vcf\.gz *$/ { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "step 38 ran somalier extract on a member's gVCF as it came"
fi
