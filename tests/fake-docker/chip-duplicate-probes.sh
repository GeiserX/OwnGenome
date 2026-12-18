#!/usr/bin/env bash
# chip-to-vcf.sh on a 23andMe file with two probes at some positions. bcftools
# writes one record per row, so each pair must reach it as one row:
#   - two probes that agree (the same genotype, alleles in another order, or
#     a haploid call and its homozygous form): their genotype, IDs joined;
#   - two that disagree (reference and ALT, or opposite strands): no
#     genotype ("--"), so the ALT call never stands alone;
#   - one probe called and one not: the called genotype;
#   - neither called: no genotype.
# Indel probes (D and I) go to the unsupported-indel sidecar before grouping, and the log counts the pairs.
# The hook keeps the TSV that bcftools convert reads and fails Picard
# LiftoverVcf with exit 7, after the conversion. Rows at one position come in
# sort order, so an i-probe's ID comes first.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
mkdir -p "${G}/reference_hg19" "${G}/liftover" "${G}/chip1/raw"
printf 'placeholder\n' > "${G}/reference_hg19/human_g1k_v37.fasta"
printf '1\t1000\t0\t50\t51\n' > "${G}/reference_hg19/human_g1k_v37.fasta.fai"
printf 'chain\n' | gzip -c > "${G}/liftover/hg19ToHg38.over.chain.gz"

use_output_hook
cat > "${CASE_WORK}/hook-chip" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "$*" in
  *"bcftools convert --tsv2vcf"*)
    cp "$(host_path /genome/chip1/raw/chip1_tsv2vcf.tsv)" "${CASE_WORK}/converted.tsv"
    printf 'Hom RR: \t500\nHet RA: \t250\nHom AA: \t100\nHet AA: \t0\n' >&2
    exit 0 ;;
  *LiftoverVcf*) exit 7 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-chip"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-chip"

{
  printf '# We are using reference human assembly build 37 (also known as Annotation Release 104).\n'
  printf '# rsid\tchromosome\tposition\tgenotype\n'
  printf 'rs10\t1\t100\tAG\ni10\t1\t100\tGA\n'
  printf 'rs20\t1\t200\tAG\ni20\t1\t200\tAA\n'
  printf 'rs30\t1\t300\t--\ni30\t1\t300\tCC\n'
  printf 'rs40\t1\t400\t--\ni40\t1\t400\t--\n'
  printf 'rs50\t1\t500\tTT\n'
  printf 'rs60\t1\t600\tAG\ni60\t1\t600\tTC\n'
  printf 'i70\t1\t700\tDI\n'
  printf 'rs80\tX\t800\tA\ni80\tX\t800\tAA\n'
} > "${G}/chip1/raw/chip1_raw.txt"

: > "$FAKE_DOCKER_LOG"
run_rc dup-probes "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
expect_rc dup-probes 7
[ -s "${CASE_WORK}/converted.tsv" ] || fail "bcftools convert did not run"
want=$(printf '%s\n' \
  'i10;rs10 1 100 GA' \
  'i20;rs20 1 200 --' \
  'i30 1 300 CC' \
  'i40;rs40 1 400 --' \
  'rs50 1 500 TT' \
  'i60;rs60 1 600 --' \
  'i80;rs80 X 800 AA')
got=$(tr '\t' ' ' < "${CASE_WORK}/converted.tsv")
if [ "$got" != "$want" ]; then
  fail "the rows bcftools reads differ (want, then got):
${want}
---
${got}"
fi
output_has dup-probes 'Duplicate probes: 6 position\(s\) with more than one probe: 3 agree \(one record, IDs joined\), 2 disagree \(no genotype\), 1 not called'
output_has dup-probes 'Input: 7 genotyped positions'
want_indels=$(printf '%s\n' 'rsid chrom pos call' 'i70 1 700 DI')
got_indels=$(tr '\t' ' ' < "${G}/chip1/raw/chip1_unsupported_indels.tsv")
if [ "$got_indels" != "$want_indels" ]; then
  fail "the unsupported-indel sidecar differs (want, then got):
${want_indels}
---
${got_indels}"
fi
