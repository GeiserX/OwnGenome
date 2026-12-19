#!/usr/bin/env bash
# Step 25 on a VCF with no gVCF beside it: a record whose genotype has a
# missing allele (./., ./1) adds nothing to a score, but pgsc_calc matches on
# the variant table alone, so the record would count toward the score's
# overlap. The step keeps only fully called records for pgsc_calc.
# The fake bcftools returns two called records (0/1, 1|1) and three with a
# missing allele (./., ./1, .); the step must hand pgsc_calc the two.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

G="${CASE_WORK}/genome"
mkdir -p "$G"
export GENOME_DIR="$G" NXF_HOME="${CASE_WORK}/nxf"
seed_reference "$G"
seed_sample "$G" sample1
mkdir -p "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}" "${NXF_HOME}/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}" "${G}/prs_scores"
: > "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}/main.nf"
while read -r id; do
  printf '#HmPOS_build=GRCh38\nhm_chr\thm_pos\teffect_allele\teffect_weight\n20\t100\tA\t1\n' | gzip -c > "${G}/prs_scores/${id}.txt.gz"
done < <(awk -F'\t' '$1 ~ /^PGS[0-9]+$/ {print $1}' "${REPO_ROOT}/assets/pgs_scores.tsv")
# A one-sample VCF and no gVCF: step 25 takes the variant-only path.
seed_fixture_pair "$G" sample1
rm -f "${G}/sample1/vcf/sample1.g.vcf.gz" "${G}/sample1/vcf/sample1.g.vcf.gz.tbi" "${G}/sample1/vcf/sample1.g.vcf.gz.pair.tsv"

use_output_hook
cat > "${CASE_WORK}/hook-prs" <<'HOOK'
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
shift   # the image
# The private copy of the unpaired VCF is written, not printed.
if fake_private_copy "$@"; then exit 0; fi
args=("$@")
val() { local i; for ((i = 0; i < ${#args[@]} - 1; i++)); do [ "${args[i]}" = "$1" ] && { host_path "${args[i + 1]}"; return; }; done; return 1; }
case " $* " in
  *" prs format "*)
    out=$(val --out); alleles=$(val --alleles)
    mkdir -p "$out"; : > "${out}/PGS000018.txt.gz"
    printf 'chr20\t100\tA\tG\nchr20\t200\tC\tT\nchr20\t300\tG\tA\nchr20\t400\tT\tC\nchr20\t500\tA\tC\n' > "$alleles" ;;
  *" prs table "*)
    out=$(val --out)
    printf 'Condition\tPGS_ID\tScore_SUM\tVariants_Matched\tVariants_Total\tMatched_Pct\tPercentile\tAncestry_Group\tChrX\tAmbiguous\tApplies_To\tSex_Check\tInput\n' > "$out"
    printf 'Coronary artery disease\tPGS000018\t1\t2\t5\t40.0\tNA\tNA\t0\t0\t\t\tvcf\n' >> "$out" ;;
  *" bcftools view "*)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
    printf 'chr20\t100\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0/1:40\n'
    printf 'chr20\t200\t.\tC\tT\t.\tPASS\t.\tGT:GQ\t./.:0\n'
    printf 'chr20\t300\t.\tG\tA\t.\tPASS\t.\tGQ:GT\t30:1|1\n'
    printf 'chr20\t400\t.\tT\tC\t.\tPASS\t.\tGT\t./1\n'
    printf 'chr20\t500\t.\tA\tC\t.\t.\t.\tGT\t.\n' ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-prs"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-prs"

: > "$FAKE_DOCKER_LOG"
run_expect 0 vcf-only "${SCRIPTS}/25-prs.sh" sample1
output_has vcf-only 'No gVCF beside the VCF: scoring the eligible calls the VCF holds'
output_has vcf-only '^  2 genotype records for pgsc_calc$'
output_lacks vcf-only '^  [345] genotype records for pgsc_calc$'
# The Nextflow task (PRS_SCORE_SITES) runs the same helper on its VCF branch.
# shellcheck disable=SC2016  # the Groovy expression is the text searched for
grep -q 'file("${helpers}/prs-called-gt.awk"' "${REPO_ROOT}/modules/local/prs/main.nf" \
  || fail "modules/local/prs/main.nf does not read scripts/lib/prs-called-gt.awk"
grep -q 'awk -F .* -f prs-called-gt.awk' "${REPO_ROOT}/modules/local/prs/main.nf" \
  || fail "the VCF branch of PRS_SCORE_SITES does not run prs-called-gt.awk"
