#!/usr/bin/env bash
# scripts/chip-to-vcf.sh and the insertion and deletion probes of a chip file.
# 23andMe and AncestryDNA write a called indel as I and D letters (II, DI, DD).
# bcftools' two-letter genotype reader skips those rows, and the letters do not
# give the inserted or deleted bases, so the converter cannot place them. Each
# I/D row goes to raw/<sample>_unsupported_indels.tsv (rsid, chrom, pos, call),
# never reaches the TSV bcftools reads (its position is on the chip site list,
# since the chip does probe it), and the log warns and counts it as not
# assessed. A no-call (--) and the SNP rows go on to bcftools as before. A file
# with no I/D row gets an empty list (its header only) and a count of 0.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

G="${CASE_WORK}/genome"
export GENOME_DIR="$G"
export REF_FASTA="${G}/reference/test38.fasta"
mkdir -p "${G}/reference_hg19" "${G}/reference" "${G}/liftover"
for f in reference_hg19/human_g1k_v37.fasta reference_hg19/human_g1k_v37.fasta.fai \
  reference/test38.fasta reference/test38.fasta.fai reference/test38.dict; do
  printf 'placeholder\n' > "${G}/${f}"
done
# The chrM chain has a one-base gap: hg19 chrM 301 has no rCRS position, and
# every hg19 chrM position above it moves down by one.
printf 'chain 3000 chrM 3000 + 0 3000 chrM 2999 + 0 2999 1\n300\t1\t0\n2699\n\n' | gzip -c > "${G}/liftover/hg19ToHg38.over.chain.gz"

# bcftools convert prints its counts to stderr, which the script reads for the
# build check, and bcftools stats its SN lines for the summary; the other calls
# write their outputs.
use_output_hook
cat > "${CASE_WORK}/hook-chip" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
case " $* " in
  *"##source=OwnGenome-chip-sites"*)
    . "${CASE_WORK:?}/host-path.sh"; echo SITES | tee "$(host_path "${!#}")" > "$(host_path "${!#}").tbi" ;;
  *" convert --tsv2vcf "*) printf 'Rows total: \t0\nHet RA:\t0\nHet AA:\t0\n' >&2 ;;
  *" stats "*) printf 'SN\t0\tnumber of records:\t0\n' ;;
  *"bcftools annotate -x FILTER"*) [ -z "${FAIL_SORT:-}" ] || exit 5
    . "${CASE_WORK:?}/host-path.sh"; echo VCF | tee "$(host_path "${!#}")" > "$(host_path "${!#}").tbi" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-chip"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-chip"

# --- 23andMe: a deletion carrier (DI), a normal deletion probe (II), a
# homozygous insertion probe (DD), a hemizygous X call (D) and two MT deletion
# probes (D), beside SNPs and a no-call. The I/D rows leave before the MT remap:
# the MT probe in the chain gap (301) is listed, not dropped, and the one past
# the gap (400) keeps its vendor position, while the MT SNP at 350 moves to 349.
# Each file's header names build 37: the hook reports no heterozygous calls,
# so the build check on the data cannot settle the build by itself.
mkdir -p "${G}/S1/raw"
{
  printf '# We are using reference human assembly build 37.\n'
  printf '# rsid\tchromosome\tposition\tgenotype\n'
} > "${G}/S1/raw/S1_raw.txt"
printf '%s\t%s\t%s\t%s\n' \
  rs9000001 1 101 AG \
  i9000002 1 202 DI \
  i9000003 1 303 II \
  rs9000004 1 404 -- \
  i9000005 2 505 DD \
  rs9000006 2 606 CT \
  i9000007 X 707 D \
  i9000008 MT 301 D \
  rs9000009 MT 350 A \
  i9000010 MT 400 D >> "${G}/S1/raw/S1_raw.txt"
run_expect 0 23andme "${SCRIPTS}/chip-to-vcf.sh" S1 23andme

want=$(printf 'rsid\tchrom\tpos\tcall\ni9000002\t1\t202\tDI\ni9000003\t1\t303\tII\ni9000005\t2\t505\tDD\ni9000007\tX\t707\tD\ni9000008\tMT\t301\tD\ni9000010\tMT\t400\tD')
[ -f "${G}/S1/raw/S1_unsupported_indels.tsv" ] || fail "23andme: no raw/S1_unsupported_indels.tsv"
got=$(cat "${G}/S1/raw/S1_unsupported_indels.tsv")
[ "$got" = "$want" ] || fail "23andme: the indel list differs (want, then got):
${want}
---
${got}"
if grep -qE $'\t[^\t]*[ID][^\t]*$' "${G}/S1/raw/S1_tsv2vcf.tsv"; then
  fail "23andme: an I/D row reached the TSV bcftools reads: $(cat "${G}/S1/raw/S1_tsv2vcf.tsv")"
fi
[ "$(cut -f1 "${G}/S1/raw/S1_tsv2vcf.tsv" | paste -sd' ' -)" = "rs9000001 rs9000004 rs9000006 rs9000009" ] \
  || fail "23andme: the TSV bcftools reads should keep the SNP rows and the no-call: $(cat "${G}/S1/raw/S1_tsv2vcf.tsv")"
grep -qx $'rs9000009\tMT\t349\tA' "${G}/S1/raw/S1_tsv2vcf.tsv" \
  || fail "23andme: the MT SNP should move from hg19 chrM 350 to rCRS 349: $(cat "${G}/S1/raw/S1_tsv2vcf.tsv")"
# The site list starts from every probe of the file, the I/D ones included. MT
# probes sit on the rCRS (400 becomes 399), and the one in the chain gap has no
# rCRS position.
[ "$(cut -f2,3 "${G}/S1/raw/S1_sites_hg19.tsv" | tr '\t' ':' | paste -sd' ' -)" = "1:101 1:202 1:303 1:404 2:505 2:606 MT:349 MT:399 X:707" ] \
  || fail "23andme: the probed positions differ: $(cat "${G}/S1/raw/S1_sites_hg19.tsv")"
[ -s "${G}/S1/vcf/S1_chip_sites.vcf.gz" ] && [ -s "${G}/S1/vcf/S1_chip_sites.vcf.gz.tbi" ] || fail "23andme: no chip site list with its index in vcf/"
output_has 23andme '^WARNING: 6 indel probe\(s\) with I/D genotypes cannot be converted and are NOT assessed'
output_has 23andme 'Input: 4 genotyped positions'
output_has 23andme '^  23andMe MT: 1 site\(s\) moved from hg19 chrM to rCRS positions, 0 in a chain gap dropped'
output_has 23andme '^  Indel probes \(I/D genotypes\): 6 not assessed, listed in .*/S1/raw/S1_unsupported_indels\.tsv$'

# --- AncestryDNA: the I and D allele columns are joined (D + I = DI) and go to
# the same list.
mkdir -p "${G}/S2/raw"
{
  printf '#AncestryDNA raw data download\n'
  printf '#Genotypes use human reference build 37.1 coordinates.\n'
  printf 'rsid\tchromosome\tposition\tallele1\tallele2\n'
  printf '%s\t%s\t%s\t%s\t%s\n' \
    rs9100001 1 101 A G \
    i9100002 1 202 D I \
    rs9100003 1 303 0 0
} > "${G}/S2/raw/S2_raw.txt"
run_expect 0 ancestrydna "${SCRIPTS}/chip-to-vcf.sh" S2 ancestrydna
got=$(cat "${G}/S2/raw/S2_unsupported_indels.tsv" 2>/dev/null || true)
[ "$got" = "$(printf 'rsid\tchrom\tpos\tcall\ni9100002\t1\t202\tDI')" ] \
  || fail "ancestrydna: the indel list should hold i9100002 as DI, got: ${got}"
output_has ancestrydna '^  Indel probes \(I/D genotypes\): 1 not assessed'

# --- No I/D row: an empty list, a count of 0 and no warning. A list left by an
# earlier run of the same sample is replaced.
printf '# We are using reference human assembly build 37.\n# rsid\tchromosome\tposition\tgenotype\nrs9000001\t1\t101\tAG\n' > "${G}/S1/raw/S1_raw.txt"
run_expect 0 no-indels "${SCRIPTS}/chip-to-vcf.sh" S1 23andme
[ "$(cat "${G}/S1/raw/S1_unsupported_indels.tsv")" = "$(printf 'rsid\tchrom\tpos\tcall')" ] \
  || fail "no-indels: the list should hold its header only, got: $(cat "${G}/S1/raw/S1_unsupported_indels.tsv")"
output_has no-indels '^  Indel probes \(I/D genotypes\): 0 not assessed'
output_lacks no-indels 'WARNING: .* indel probe'

# --- A conversion that fails at its last step deletes no file it did not make, and leaves nothing of its own.
before=$(ls -A "${G}/S1/vcf")
echo 'MY NOTES' > "${G}/S1/vcf/.S1.new.vcf.gz"
run_expect 5 fails-late env FAIL_SORT=1 "${SCRIPTS}/chip-to-vcf.sh" S1 23andme
[ "$(cat "${G}/S1/vcf/.S1.new.vcf.gz" 2>/dev/null)" = 'MY NOTES' ] || fail "fails-late: a file of the user with a temporary name is gone"
run_expect 0 fails-late-again "${SCRIPTS}/chip-to-vcf.sh" S1 23andme
[ "$(cat "${G}/S1/vcf/.S1.new.vcf.gz" 2>/dev/null)" = 'MY NOTES' ] || fail "a good run replaced a file of the user with a temporary name"
rm "${G}/S1/vcf/.S1.new.vcf.gz"
[ "$(ls -A "${G}/S1/vcf")" = "$before" ] || fail "fails-late: vcf/ holds $(ls -A "${G}/S1/vcf")"
echo "chip-indel-probes: all checks passed"
