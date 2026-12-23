#!/usr/bin/env bash
# Cheaper and quieter steps:
#   - step 14 writes one private indexed copy, validates the VCF once and prepares every chromosome, chrX
#     included, in one more container and one bcftools view per chromosome;
#   - benchmark-variants.sh normalises each caller's VCF once: five callers,
#     five normalisations (it ran two per pair, twenty, before);
#   - MultiQC (script and module) does not ask its server for a new version, and
#     the script leaves out the results of an earlier run in previous/;
#   - CPSR passes --secondary_findings unless CPSR_SECONDARY_FINDINGS=false;
#   - the lookup names the sample whose genotype og reads, and a provider's id
#     only from LOOKUP_VCF_SAMPLE.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

# --- step 14 ---------------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 imputation "${SCRIPTS}/14-imputation-prep.sh" sample1
n=$(grep -c '^run ' "$FAKE_DOCKER_LOG" || true)
[ "$n" -eq 3 ] || fail "step 14 started ${n} containers, want one private copy, one validator and one chromosome pass"
docker_log_has '^run .* bcftools view --no-version -Oz -o .*/raw/vcf/sample1[.]vcf[.]gz --write-index=tbi .*/raw/vcf/source/sample1[.]vcf[.]gz ' \
  "step 14 did not write a private indexed copy of its VCF"
docker_log_has '^run .* bash /pgp-input-validation.sh normalize .*/raw/vcf/sample1.vcf.gz .*\.fai VCF .+ tbi ' \
  "step 14 did not validate the VCF against the reference index with tabix output"
docker_log_has '^run .* chr22 chrX( |$)' "step 14 did not prepare chrX"
docker_log_has '^run .*bcftools view --no-version -f PASS,\. -r ' "step 14 does not select PASS records per chromosome in one bcftools view"
# The upload hints: TOPMed r3 on its own server, the 20-sample minimum, and no
# fixed population.
output_has imputation 'TOPMed r3 on https://imputation\.biodatacatalyst\.nhlbi\.nih\.gov'
output_has imputation 'at least 20 samples per job'
output_lacks imputation 'population=eur|TOPMed r2'

missing_sites="${GENOME_DIR}/missing-panel-sites.tsv"
: > "$FAKE_DOCKER_LOG"
IMPUTATION_SITES="$missing_sites" run_expect 1 imputation-missing-sites "${SCRIPTS}/14-imputation-prep.sh" sample1
output_has imputation-missing-sites 'IMPUTATION_SITES needs.*missing-panel-sites.tsv'
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then fail "step 14 ran container validation before checking the panel sites"; fi

printf 'chr1\t20\n' > "${GENOME_DIR}/panel-sites.tsv"
IMPUTATION_SITES="${GENOME_DIR}/panel-sites.tsv" run_expect 1 imputation-no-companion "${SCRIPTS}/14-imputation-prep.sh" sample1
output_has imputation-no-companion 'a validated companion gVCF and index are required.*Step 03 writes the gVCF'

# Lookup validates read-only results using the caller's scratch directory.
if [ "$(id -u)" -ne 0 ]; then
  lookup_tmp="${CASE_WORK}/lookup-tmp"
  vcf_dir="${GENOME_DIR}/sample1/vcf"
  mkdir -p "$lookup_tmp"
  : > "$FAKE_DOCKER_LOG"
  trap 'chmod u+w "$vcf_dir"' EXIT
  chmod a-w "$vcf_dir"
  run_expect 0 imputation-read-only "${SCRIPTS}/14-imputation-prep.sh" sample1
  TMPDIR="$lookup_tmp" run_rc lookup-read-only "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
  chmod u+w "$vcf_dir"
  trap - EXIT
  expect_rc lookup-read-only 0
  docker_log_has ' lookup query ' "lookup did not query the read-only callset"
  [ -z "$(find "$lookup_tmp" -mindepth 1 -print)" ] || fail "lookup left validation scratch behind"
fi

external_ref="${CASE_WORK}/lookup-reference"
mkdir -p "$external_ref"
cp "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai" "$external_ref/"
: > "$FAKE_DOCKER_LOG"
REF_DIR="$external_ref" run_expect 0 lookup-external-reference "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
docker_log_has ':/pgp-reference[.]fai:ro .*normalize .* /pgp-reference[.]fai VCF ' \
  'lookup validation did not mount the external reference index'
# og lookup reads the genotype file's one sample and must know whose it is:
# the launcher names the sample, and a provider's id only when it is given.
docker_log_has ' lookup query .* --sample sample1 -- chr1:100' 'lookup did not name the sample whose genotype it reads'
if grep -q -- '--sample-alias' "$FAKE_DOCKER_LOG"; then fail 'lookup accepted another sample id nobody gave'; fi
: > "$FAKE_DOCKER_LOG"
LOOKUP_VCF_SAMPLE=VENDOR-1 run_expect 0 lookup-vendor-id "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
docker_log_has ' lookup query .* --sample sample1 --sample-alias VENDOR-1 -- chr1:100' 'lookup did not pass the provider sample id'

index="${GENOME_DIR}/sample1/vcf/sample1.vcf.gz.tbi"
mv "$index" "${CASE_WORK}/saved-call-index"
: > "$FAKE_DOCKER_LOG"
run_rc lookup-unindexed "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
mv "${CASE_WORK}/saved-call-index" "$index"
expect_rc lookup-unindexed 0
docker_log_has ' lookup query .*sample1[.]vcf[.]gz' 'lookup did not stream the unindexed variant callset'
if grep -q 'pgp-input-validation.sh normalize' "$FAKE_DOCKER_LOG"; then fail 'lookup tried to normalize an unindexed VCF'; fi

companion="${GENOME_DIR}/sample1/vcf/sample1.g.vcf.gz"
printf 'synthetic companion\n' > "$companion"
printf 'synthetic CSI\n' > "${companion}.csi"
printf 'synthetic pair record\n' > "${companion}.pair.tsv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 lookup-csi "${SCRIPTS}/owngenome-lookup.sh" sample1 chr1:100
docker_log_has ' check-pair .*supplied/gvcf/sample1[.]g[.]vcf[.]gz[.]csi ' 'lookup validation did not use the companion CSI index'
docker_log_has ' lookup query .*raw/gvcf/sample1[.]g[.]vcf[.]gz' 'lookup did not query the verified companion'
rm -f "$companion" "${companion}.csi" "${companion}.pair.tsv"

# --- benchmark: one normalisation per caller --------------------------------------------
S="${GENOME_DIR}/sample1"
mkdir -p "${S}/vcf_gatk" "${S}/vcf_freebayes" "${S}/vcf_strelka2/results/variants" "${S}/vcf_octopus"
for f in vcf_gatk/sample1.vcf.gz vcf_freebayes/sample1.vcf.gz vcf_strelka2/results/variants/variants.vcf.gz vcf_octopus/sample1.vcf.gz; do
  printf 'placeholder\n' > "${S}/${f}"
  printf 'placeholder\n' > "${S}/${f}.tbi"
done
: > "$FAKE_DOCKER_LOG"
run_expect 0 benchmark "${SCRIPTS}/benchmark-variants.sh" sample1
# The normalisation runs in `bash -c`, which the log shows with escaped spaces.
n=$(grep -cE '^run .*bcftools(\\)? norm' "$FAKE_DOCKER_LOG" || true)
[ "$n" -eq 5 ] || fail "benchmark-variants.sh ran ${n} normalisations for 5 callers, want 5"
# A split record whose GT does not carry its ALT (0/0 after A>C,G at 0/1 is
# split) must not reach isec, or an uncalled ALT counts as shared.
# shellcheck disable=SC2016  # the logged command's own text, dollar signs included
n=$(grep -E '^run .*bcftools(\\)? norm' "$FAKE_DOCKER_LOG" | tr -d "\\" \
  | grep -F '| bcftools view -i "$4" ' | grep -cF 'ALT!="." && GT~"[1-9]"' || true)
[ "$n" -eq 5 ] || fail "benchmark-variants.sh kept ALTs the sample does not carry in ${n} of 5 normalisations: $(grep -E '^run .*bcftools(\\)? norm' "$FAKE_DOCKER_LOG" | head -1)"
n=$(grep -c '^run .*bcftools isec ' "$FAKE_DOCKER_LOG" || true)
[ "$n" -eq 10 ] || fail "benchmark-variants.sh ran ${n} comparisons for 5 callers, want 10"
[ -z "$(find "${S}/benchmark" -name '.norm_*')" ] || fail "benchmark-variants.sh left its normalised copies behind"

# --- MultiQC ---------------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 multiqc "${SCRIPTS}/28-multiqc.sh" sample1
docker_log_has '^run image=[^ ]*multiqc.* multiqc .*--no-version-check ' "MultiQC ran without --no-version-check"
# It reads the whole sample folder, and a previous/ there holds results of an earlier run. The options name the full
# path: a plain "previous" would leave out the folder of a sample with that name.
for x in /genome/sample1/previous '/genome/sample1/\\?\*/previous'; do
  docker_log_has "^run image=[^ ]*multiqc.* multiqc /genome/sample1 .*--ignore ${x} " "MultiQC reads the files in ${x}"
done
grep -q -- '--no-version-check' "${REPO_ROOT}/modules/local/multiqc/main.nf" \
  || fail "the Nextflow MultiQC module runs without --no-version-check"

# --- CPSR secondary findings -------------------------------------------------------------
mkdir -p "${GENOME_DIR}/vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38" "${GENOME_DIR}/pcgr_data/${PCGR_DATA_BUNDLE}/data"
echo "species homo_sapiens" > "${GENOME_DIR}/vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38/info.txt"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpsr "${SCRIPTS}/17-cpsr.sh" sample1
docker_log_has '^run .* cpsr .*--secondary_findings ' "CPSR ran without --secondary_findings by default"
: > "$FAKE_DOCKER_LOG"
CPSR_SECONDARY_FINDINGS=false run_expect 0 cpsr-off "${SCRIPTS}/17-cpsr.sh" sample1
if grep -q -- '--secondary_findings' "$FAKE_DOCKER_LOG"; then fail "CPSR_SECONDARY_FINDINGS=false still passed --secondary_findings"; fi
PREFERENCE="$GENOME_DIR/sample1/.owngenome-secondary-findings"
grep -qx false "$PREFERENCE" || fail "Standalone CPSR did not save the opt-out"
rm -f "$GENOME_DIR/sample1/logs/run_status.tsv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpsr-partial "${SCRIPTS}/17-cpsr.sh" sample1
if grep -q -- '--secondary_findings' "$FAKE_DOCKER_LOG"; then fail "Standalone CPSR forgot the saved opt-out"; fi
CPSR_SECONDARY_FINDINGS=no run_expect 1 cpsr-bad "${SCRIPTS}/17-cpsr.sh" sample1
output_has cpsr-bad 'CPSR_SECONDARY_FINDINGS must be true or false'
