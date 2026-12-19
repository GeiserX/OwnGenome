#!/usr/bin/env bash
# Step 25 chooses GT or DS once before filtering (scripts/lib/prs-genotype-field.awk)
# and carries that choice through to samplesheet.csv and the summary input label.
# Regression (#2219): a DS-declaring VCF whose only multiallelic record has GT ./.
# picks GT before filtering; dropping ./. removes the multiallelic record, so a
# second check on the filtered VCF would wrongly switch scoring to DS.
# Positive control: a DS-declaring VCF with no multiallelic records picks DS and
# keeps a record with missing GT and usable DS.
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
# A one-sample VCF and no gVCF: step 25 takes the VCF path.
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
case " $* " in
  *" bcftools view "*" -o "*) exec "${CASE_WORK}/hook-outputs" "$@" ;;
esac
shift   # the image
args=("$@")
raw_val() { local i; for ((i = 0; i < ${#args[@]} - 1; i++)); do [ "${args[i]}" = "$1" ] && { printf '%s' "${args[i + 1]}"; return; }; done; return 1; }
val() { local v; v=$(raw_val "$1") && host_path "$v"; }
case " $* " in
  *" prs format "*)
    out=$(val --out); alleles=$(val --alleles)
    mkdir -p "$out"; : > "${out}/PGS000018.txt.gz"
    printf 'chr20\t100\tA\tG\nchr20\t200\tC\tT\n' > "$alleles" ;;
  *" prs table "*)
    out=$(val --out)
    scores=$(val --scores)
    cp "$(dirname "$scores")/samplesheet.csv" "${CASE_WORK}/samplesheet.csv"
    raw_val --input-kind > "${CASE_WORK}/input-kind.txt"
    printf 'Condition\tPGS_ID\tScore_SUM\tVariants_Matched\tVariants_Total\tMatched_Pct\tPercentile\tAncestry_Group\tChrX\tAmbiguous\tApplies_To\tSex_Check\tInput\n' > "$out"
    printf 'Coronary artery disease\tPGS000018\t1\t1\t2\t50.0\tNA\tNA\t0\t0\t\t\tvcf\n' >> "$out" ;;
  *" bcftools view "*)
    printf '##fileformat=VCFv4.2\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
    printf 'chr20\t100\t.\tA\tG\t.\tPASS\t.\tGT:DS\t0/1:0.65\n'
    if [ "$(cat "${CASE_WORK}/mode.txt")" = multi-missing-gt ]; then
      printf 'chr20\t200\t.\tC\tT,A\t.\tPASS\t.\tGT:DS\t./.:0.5,0.2\n'
    else
      printf 'chr20\t200\t.\tC\tT\t.\tPASS\t.\tGT:DS\t./.:0.80\n'
    fi ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-prs"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-prs"

# Case 1 (regression): DS-declaring VCF whose only multiallelic record has GT ./.
echo multi-missing-gt > "${CASE_WORK}/mode.txt"
: > "$FAKE_DOCKER_LOG"
run_expect 0 multi-missing-gt "${SCRIPTS}/25-prs.sh" sample1
output_has multi-missing-gt '^  1 genotype records for pgsc_calc$'
output_lacks multi-missing-gt 'pgsc_calc scores the dosages'
got_field=$(awk -F, 'NR == 2 {print $5}' "${CASE_WORK}/samplesheet.csv")
[ "$got_field" = GT ] || fail "multi-missing-gt: samplesheet vcf_genotype_field: want GT, got ${got_field}"
got_kind=$(cat "${CASE_WORK}/input-kind.txt")
[ "$got_kind" = vcf ] || fail "multi-missing-gt: --input-kind: want vcf, got ${got_kind}"

# Case 2 (positive control): DS-declaring VCF with no multiallelic records
echo ds-biallelic > "${CASE_WORK}/mode.txt"
: > "$FAKE_DOCKER_LOG"
run_expect 0 ds-biallelic "${SCRIPTS}/25-prs.sh" sample1
output_has ds-biallelic '^  2 genotype records for pgsc_calc$'
output_has ds-biallelic 'pgsc_calc scores the dosages'
got_field=$(awk -F, 'NR == 2 {print $5}' "${CASE_WORK}/samplesheet.csv")
[ "$got_field" = DS ] || fail "ds-biallelic: samplesheet vcf_genotype_field: want DS, got ${got_field}"
got_kind=$(cat "${CASE_WORK}/input-kind.txt")
[ "$got_kind" = "vcf (DS dosages)" ] || fail "ds-biallelic: --input-kind: want 'vcf (DS dosages)', got ${got_kind}"
