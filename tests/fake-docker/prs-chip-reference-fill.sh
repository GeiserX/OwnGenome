#!/usr/bin/env bash
# Step 25 on a chip VCF (no gVCF): scripts/chip-to-vcf.sh writes a probe
# where both alleles match the reference as 0/0 with ALT '.'. pgsc_calc
# cannot match such a record to a two-allele score row, so the probe was
# lost and the site read as missing. The step now gives it the score's other
# allele, as the gVCF path does (scripts/lib/prs-reference-alleles.awk).
# The fake bcftools returns a 0/0 probe with ALT '.' at a score position, a
# 0/1 call, and a 0/0 probe at a position no score pair names. target.vcf.gz
# must hold the first as A>G 0/0, the second unchanged, and not the third.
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
# A one-sample VCF and no gVCF: step 25 takes the VCF path, as for chip data.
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
# A bcftools view that writes a file (step 25 copies the input before its
# check) gets that file from the shared output hook; only a view to stdout
# returns the chip's records below.
case " $* " in
  *" bcftools view "*" -o "*) exec "${CASE_WORK}/hook-outputs" "$@" ;;
esac
shift   # the image
args=("$@")
val() { local i; for ((i = 0; i < ${#args[@]} - 1; i++)); do [ "${args[i]}" = "$1" ] && { host_path "${args[i + 1]}"; return; }; done; return 1; }
case " $* " in
  *" prs format "*)
    out=$(val --out); alleles=$(val --alleles)
    mkdir -p "$out"; : > "${out}/PGS000018.txt.gz"
    printf 'chr20\t100\tA\tG\nchr20\t200\tC\tT\n' > "$alleles" ;;
  *" prs table "*)
    out=$(val --out)
    printf 'Condition\tPGS_ID\tScore_SUM\tVariants_Matched\tVariants_Total\tMatched_Pct\tPercentile\tAncestry_Group\tChrX\tAmbiguous\tApplies_To\tSex_Check\tInput\n' > "$out"
    printf 'Coronary artery disease\tPGS000018\t1\t2\t2\t100.0\tNA\tNA\t0\t0\t\t\tvcf\n' >> "$out" ;;
  *" bcftools view "*)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
    printf 'chr20\t100\trs1\tA\t.\t.\tPASS\t.\tGT\t0/0\n'
    printf 'chr20\t200\trs2\tC\tT\t.\tPASS\t.\tGT\t0/1\n'
    printf 'chr20\t300\trs3\tG\t.\t.\tPASS\t.\tGT\t0/0\n' ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-prs"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-prs"

: > "$FAKE_DOCKER_LOG"
run_expect 0 chip "${SCRIPTS}/25-prs.sh" sample1
output_has chip 'No gVCF beside the VCF'
# The message says the score uses the calls the VCF holds, the chip's 0/0
# probes among them, never that every reference site is missing.
output_has chip 'scoring the eligible calls the VCF holds \(a site where you match the reference counts only when the VCF writes it'
output_lacks chip 'sites where you match the reference are missing'
T="${G}/sample1/prs/pgsc_calc/target.vcf.gz"
[ -s "$T" ] || fail "no target.vcf.gz"
body=$(gzip -dc "$T" | grep -v '^#' | cut -f1,2,4,5,10)
echo "target.vcf.gz records:"; echo "$body"
grep -qx $'chr20\t100\tA\tG\t0/0' <<< "$body" || fail "the 0/0 probe with ALT '.' did not get the score's other allele"
grep -qx $'chr20\t200\tC\tT\t0/1' <<< "$body" || fail "the 0/1 call did not pass unchanged"
if grep -q $'^chr20\t300\t' <<< "$body"; then fail "a 0/0 probe no score pair names reached pgsc_calc"; fi
if awk -F'\t' '$4 == "." {f = 1} END {exit !f}' <<< "$body"; then
  fail "a record with ALT '.' reached pgsc_calc"
fi
# The Nextflow task (PRS_SCORE_SITES) runs the same helper on its VCF branch
# (up to the outer else; the branch has its own GT/DS else inside).
awk '/if \[ "\$\{input_kind\}" = vcf \]; then/ {v = 1} v && /^    else$/ {exit} v && /prs-reference-alleles.awk/ {f = 1} END {exit !f}' \
  "${REPO_ROOT}/modules/local/prs/main.nf" \
  || fail "the VCF branch of PRS_SCORE_SITES does not run prs-reference-alleles.awk"
