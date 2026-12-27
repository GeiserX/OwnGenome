#!/usr/bin/env bash
# Step 06 (scripts/06-clinvar-screen.sh) screens one person's VCF, with or
# without a companion gVCF. Its hit filter keeps a site where any sample
# column carries an ALT, and the summary reads the first column's genotype,
# so a two-sample VCF would count the second person's allele for the first.
#   - a VCF whose header names two samples (no companion gVCF) stops the
#     step before it screens, with the count and the bcftools view -s hint,
#     and no hits file is written;
#   - a header with no sample column stops it the same way;
#   - a one-sample VCF still runs to its summary.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
# Step 06 reads the whole reference for its key; 3 GB each time would take minutes.
truncate -s 4096 "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

# The answers step 06 reads from bcftools. The sample columns of the header
# come from ${CASE_WORK}/samples (tab-separated, may be empty).
cat > "${CASE_WORK}/hook-step06" <<'HOOK'
#!/usr/bin/env bash
"${CASE_WORK:?}/hook-outputs" "$@" || exit $?
shift
out="${CASE_WORK}/genome/sample1/clinvar"
case "$*" in
  *"query -f '%CHROM"*) echo chr1 ;;
  *"index -s "*) printf 'chr1\t248956422\t3\n' ;;
  *"index -n "*) echo 3 ;;
  *"view -H -f PASS "*) echo 1 ;;
  *"view --no-version -h "*)
    cols=$(cat "${CASE_WORK}/samples")
    printf '##fileformat=VCFv4.2\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO%s\n' "${cols:+	FORMAT	${cols}}" ;;
  *"cdna check "*) : > "${out}/sample1_clinvar_cdna_check.tsv.part" ;;
  *"cdna scan "*) : > "${out}/sample1_clinvar_cdna_scan.tsv.part" ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-step06"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-step06"

HITS="${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf"

# --- two samples, no companion gVCF: refused -----------------------------------
printf 'sample1\tsample2' > "${CASE_WORK}/samples"
: > "$FAKE_DOCKER_LOG"
run_rc step06-two "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc step06-two 1
output_has step06-two 'ERROR: .*sample1\.vcf\.gz holds 2 samples; step 06 screens one person'"'"'s VCF\.'
output_has step06-two 'bcftools view --no-version -s <sample> -a -c 1 '
[ ! -e "$HITS" ] || fail "step 06 wrote ${HITS} for a two-sample VCF"
! grep -q 'bcftools norm ' "$FAKE_DOCKER_LOG" || fail "step 06 screened a two-sample VCF before it refused it"

# --- no sample column: refused -------------------------------------------------
: > "${CASE_WORK}/samples"
rm -rf "${GENOME_DIR}/sample1/clinvar"
run_rc step06-none "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc step06-none 1
output_has step06-none 'holds 0 samples; step 06 screens one person'
[ ! -e "$HITS" ] || fail "step 06 wrote ${HITS} for a VCF with no sample column"

# --- one sample: screened ------------------------------------------------------
printf 'sample1' > "${CASE_WORK}/samples"
rm -rf "${GENOME_DIR}/sample1/clinvar"
run_rc step06-one "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc step06-one 0
output_lacks step06-one 'samples; step 06 screens one person'
[ -e "$HITS" ] || fail "step 06 wrote no ${HITS} for a one-sample VCF"
