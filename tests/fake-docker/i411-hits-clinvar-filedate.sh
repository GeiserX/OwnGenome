#!/usr/bin/env bash
# Step 06 stamps the ##fileDate of the ClinVar file it matched against into
# the hits VCF (##PGP_CLINVAR_FILEDATE), so the reports name the release
# behind the hits and not the one installed when they are built:
#   - scripts/06-clinvar-screen.sh reads it from the normalised ClinVar
#     file's header and writes it before #CHROM;
#   - a ClinVar file without a ##fileDate gives no stamp;
#   - modules/local/clinvar_screen/main.nf reads and writes it the same way.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
# Step 06 reads the whole reference for its key; 3 GB each time would take minutes.
truncate -s 4096 "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

# The answers step 06 reads from bcftools: a header with a ##fileDate when
# ${CASE_WORK}/dated exists, a hits VCF with its #CHROM line, and the two
# cDNA tables og writes relative to its -w directory.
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
  *"view --no-version -h "*clinvar_pathogenic_chr.norm.vcf.gz*|*"view -h "*clinvar_pathogenic_chr.norm.vcf.gz*)
    printf '##fileformat=VCFv4.2\n'
    if [ -e "${CASE_WORK}/dated" ]; then printf '##fileDate=2026-06-01\n'; fi
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' ;;
  *"view --no-version -h "*|*"view -h "*)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  *"join-adjacent --mode tag"*)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' \
      > "${out}/sample1_clinvar_hits.vcf.part" ;;
  *"cdna check "*) : > "${out}/sample1_clinvar_cdna_check.tsv.part" ;;
  *"cdna scan "*) : > "${out}/sample1_clinvar_cdna_scan.tsv.part" ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-step06"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-step06"
HITS="${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf"

# --- scripts/06: a dated ClinVar file -----------------------------------------------
touch "${CASE_WORK}/dated"
run_expect 0 step06-dated "${SCRIPTS}/06-clinvar-screen.sh" sample1
if [ "$(grep -c '^##PGP_CLINVAR_FILEDATE=' "$HITS")" != 1 ] || ! grep -qx '##PGP_CLINVAR_FILEDATE=2026-06-01' "$HITS"; then
  fail "the hits VCF does not carry the ClinVar file's date once: $(grep '^##' "$HITS" | tr '\n' ' ')"
fi
awk '/^##PGP_CLINVAR_FILEDATE=/ { d = NR } /^#CHROM/ { exit !(d && d < NR) }' "$HITS" \
  || fail "the ClinVar date is not a header line before #CHROM"

# --- scripts/06: no ##fileDate, no stamp ---------------------------------------------
rm -f "${CASE_WORK}/dated"
rm -rf "${GENOME_DIR}/sample1/clinvar"
run_expect 0 step06-undated "${SCRIPTS}/06-clinvar-screen.sh" sample1
if grep -q '^##PGP_CLINVAR_FILEDATE' "$HITS"; then
  fail "the hits VCF has a ClinVar date although the ClinVar file has none"
fi

# --- the module: the same lines ------------------------------------------------------
MOD="${REPO_ROOT}/modules/local/clinvar_screen/main.nf"
# shellcheck disable=SC2016  # the module's own text, dollar signs included
grep -qF -- "clinvar_filedate=\\\$(bcftools view -h \"\\\${CLINVAR_NORM}\" | awk -F= '/^##fileDate=/ && d == \"\" { d = \\\$2 } END { print d }')" "$MOD" \
  || fail "the module does not read the ClinVar file's ##fileDate"
grep -qF -- 'if (fd != "") print "##PGP_CLINVAR_FILEDATE=" fd' "$MOD" \
  || fail "the module does not stamp the ClinVar date into the hits VCF"
echo "both mirrors stamp the ClinVar file's date into the hits VCF: PASS"
