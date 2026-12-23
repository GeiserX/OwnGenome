#!/usr/bin/env bash
# Step 31 on a VCF whose sample name is not the folder's:
#   - the PED slivar reads names the VCF's sample, as the Nextflow module's
#     does; with the folder's name slivar finds no sample and the step stops;
#   - the closing summary's ClinVar lines follow the ClinVar tier: the count
#     whenever a source was read, the file only when it was written. VEP's
#     CLIN_SIG field alone decided both.
# The hook answers the bcftools reads, and as slivar fails unless the PED
# names the VCF's sample.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G="${GENOME_DIR}/folder1"
seed_reference "$GENOME_DIR"
mkdir -p "${G}/vep" "${G}/clinvar"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${G}/vep/folder1_vep.vcf.gz"
: > "${G}/vep/folder1_vep.vcf.gz.tbi"
use_output_hook

cat > "${CASE_WORK}/slivar-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
case " $* " in
  *" slivar compound-hets "*)
    ped="${GENOME_DIR:?}/folder1/slivar/folder1.ped"
    if [ "$(cut -f2 "$ped")" != "vcf name" ]; then echo "no samples of the PED are in the VCF (fake)" >&2; exit 1; fi
    exit 0 ;;
  *" +split-vep -l "*)
    printf '0\tAllele\n1\tConsequence\n2\tIMPACT\n3\tSYMBOL\n4\tMAX_AF\n'
    if [ "${WITH_CLIN_SIG:-}" = 1 ]; then printf '5\tCLIN_SIG\n'; fi
    exit 0 ;;
  *"/og comphet phase "*)
    out="${GENOME_DIR:?}/folder1/slivar/folder1_compound_het"
    printf 'GENE\n' | tee "${out}_pairs.tsv.part" > "${out}s.tsv.part"
    exit 0 ;;
  *" query -l "*) echo "vcf name"; exit 0 ;;
  *_clinvar_targets.tsv*) printf '##fileformat=VCFv4.2\nchr1\t100\t.\tA\tG\t.\tPASS\t.\n'; exit 0 ;;
esac
exec "${CASE_WORK:?}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/slivar-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/slivar-hook"
hits="${G}/clinvar/folder1_clinvar_hits.vcf"

# Step 6 found a hit, and VEP wrote no CLIN_SIG: count and file are both shown.
printf '##fileformat=VCFv4.2\nchr1\t100\t.\tA\tG\t.\tPASS\t.\n' > "$hits"
run_expect 0 hit "${SCRIPTS}/31-slivar.sh" folder1
[ "$(cat "${G}/slivar/folder1.ped")" = "$(printf 'vcf name\tvcf name\t0\t0\t0\t-9')" ] || fail "the PED does not name the VCF's sample"
output_has hit '^    clinvar_pathogenic: '
output_has hit 'folder1_clinvar_path\.vcf\.gz .*ClinVar P/LP'

# Step 6 found none, and VEP wrote CLIN_SIG: the count, and no file line.
printf '##fileformat=VCFv4.2\n' > "$hits"
export WITH_CLIN_SIG=1
run_expect 0 nohit "${SCRIPTS}/31-slivar.sh" folder1
output_has nohit '^    clinvar_pathogenic: +0$'
[ ! -e "${G}/slivar/folder1_clinvar_path.vcf.gz" ] || fail "a ClinVar tier file is there without a hit"
output_lacks nohit 'folder1_clinvar_path\.vcf\.gz'

# No ClinVar source at all: neither line.
rm -f "$hits"
unset WITH_CLIN_SIG
run_expect 0 nosource "${SCRIPTS}/31-slivar.sh" folder1
output_lacks nosource '^    clinvar_pathogenic: '
output_lacks nosource 'folder1_clinvar_path\.vcf\.gz'
echo "the PED names the VCF's sample and the ClinVar lines follow the tier: PASS"
