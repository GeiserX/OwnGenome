#!/usr/bin/env bash
# chip-to-vcf.sh on a file with fewer than 200 heterozygous calls, too few for
# the heterozygous build check. It must never take such a file as GRCh37
# without a reason:
#   - at least half of at least 200 homozygous calls on the GRCh37 base: the
#     positions fit GRCh37 and the conversion goes on;
#   - under a third of them on it, as positions from another build give: the
#     conversion stops, even under a header that names build 37;
#   - too few homozygous calls too: it goes on only when the header names
#     build 37 or CHIP_BUILD=GRCh37 is set, and says the build is unchecked;
#     otherwise it stops and names CHIP_BUILD.
# The hook answers bcftools convert with the counts in COUNTS and fails
# Picard LiftoverVcf with exit 7, so a run that passed the build check exits 7
# and a run the check stopped exits 1 with no LiftoverVcf call.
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
RAW="${G}/chip1/raw/chip1_raw.txt"

use_output_hook
cat > "${CASE_WORK}/hook-chip" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
case "$*" in
  *"bcftools convert --tsv2vcf"*)
    # COUNTS: Hom RR, Het RA, Hom AA, Het AA, as bcftools prints them.
    read -r rr ra hh aa <<< "${COUNTS:?}"
    printf 'Rows total: \t1\nHom RR: \t%s\nHet RA: \t%s\nHom AA: \t%s\nHet AA: \t%s\n' "$rr" "$ra" "$hh" "$aa" >&2
    exit 0 ;;
  *LiftoverVcf*) exit 7 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-chip"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-chip"

B37='# We are using reference human assembly build 37 (also known as Annotation Release 104).'
# raw HEADER: a one-row 23andMe file under HEADER (empty: no header line).
raw() { { [ -z "$1" ] || printf '%s\n' "$1"; printf 'rs1\t1\t100\tAG\n'; } > "$RAW"; }

# converts NAME: the last run passed the build check (Picard ran, exit 7).
converts() {
  expect_rc "$1" 7
  docker_log_has ' LiftoverVcf ' "$1: the build check stopped a file it should pass"
}
# stopped NAME: the last run stopped at the build check, before Picard.
stopped() {
  expect_rc "$1" 1
  if grep -q ' LiftoverVcf ' "$FAKE_DOCKER_LOG"; then fail "$1: the file went on to the liftover"; fi
}

# 1. 3 heterozygous and 6 homozygous calls, no build in the header: stops.
raw ''
: > "$FAKE_DOCKER_LOG"
COUNTS='4 2 2 1' run_rc sparse-no-header "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
stopped sparse-no-header
output_has sparse-no-header 'header names no genome build'
output_has sparse-no-header 'CHIP_BUILD=GRCh37'

# 2. The same with CHIP_BUILD=GRCh37: goes on, and says the build is unchecked.
: > "$FAKE_DOCKER_LOG"
CHIP_BUILD=GRCh37 COUNTS='4 2 2 1' run_rc sparse-declared "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
converts sparse-declared
output_has sparse-declared 'CHIP_BUILD=GRCh37 is set: the positions are read as GRCh37, unchecked'

# 3. Another value of CHIP_BUILD stops before anything runs.
: > "$FAKE_DOCKER_LOG"
CHIP_BUILD=GRCh38 COUNTS='4 2 2 1' run_rc sparse-other-declared "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
stopped sparse-other-declared
output_has sparse-other-declared 'CHIP_BUILD=GRCh38: chip-to-vcf.sh reads GRCh37'

# 4. A header that names build 37: goes on, and says the build is unchecked.
raw "$B37"
: > "$FAKE_DOCKER_LOG"
COUNTS='4 2 2 1' run_rc sparse-header37 "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
converts sparse-header37
output_has sparse-header37 'The header names build 37: the positions are read as GRCh37, unchecked'

# 5. 50 heterozygous calls, 300 of 400 homozygous calls on the GRCh37 base, no
# header: the homozygous calls fit GRCh37.
raw ''
: > "$FAKE_DOCKER_LOG"
COUNTS='300 48 100 2' run_rc sparse-hom-fit "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
converts sparse-hom-fit
output_has sparse-hom-fit '300 of 400 homozygous calls'
output_has sparse-hom-fit 'the positions fit GRCh37'

# 6. 100 of 400 homozygous calls on the GRCh37 base, as GRCh38 positions give:
# stops, under a header that names build 37 and with CHIP_BUILD=GRCh37 too.
raw "$B37"
: > "$FAKE_DOCKER_LOG"
CHIP_BUILD=GRCh37 COUNTS='100 30 300 20' run_rc sparse-hom-miss "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
stopped sparse-hom-miss
output_has sparse-hom-miss '100 of 400 homozygous calls carry the GRCh37 base'

# 7. 170 of 400 (42%): neither fits nor misses; no header, so it stops.
raw ''
: > "$FAKE_DOCKER_LOG"
COUNTS='170 30 230 20' run_rc sparse-hom-unsure "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
stopped sparse-hom-unsure
output_has sparse-hom-unsure 'the data cannot settle the build'

# 8. 250 heterozygous calls, all on the GRCh37 base: the heterozygous check
# decides, as before.
: > "$FAKE_DOCKER_LOG"
COUNTS='10 250 10 0' run_rc het-fit "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
converts het-fit
output_has het-fit '250 of 250 heterozygous calls carry the GRCh37 base'
