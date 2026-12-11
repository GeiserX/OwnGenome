#!/usr/bin/env bash
# Step 03 with MODEL_TYPE=WES calls an exome on its capture regions, as the
# Nextflow route does with --capture_bed:
#   CAPTURE_BED set     the BED is mounted read-only by its absolute path (a
#                       relative name too) and passed to --regions (a .bed.gz
#                       keeps its suffix, which DeepVariant reads)
#   CAPTURE_BED unset   refused (exit 2) before DeepVariant runs, with or
#                       without INTERVALS, as main.nf refuses WES without
#                       --capture_bed
#   with INTERVALS      refused (exit 2): both set the regions
#   missing BED         refused (exit 1) before DeepVariant runs
#   another build       a chr-named BED with an interval past chr1's end in
#                       the reference, or a track line declaring db=hg19:
#                       refused (exit 1) before any container starts
#   few bases on exons  with GENCODE's exons installed, a BED that fits the
#                       contigs but lies off the exons (an hg19 BED) gets a
#                       WARNING and is still called; CAPTURE_BED_PANEL=1 (a
#                       non-coding panel) skips the warning; a BED on the
#                       exons gets none
#   MODEL_TYPE=WGS      CAPTURE_BED is not read
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
args=" $* "
eq() { sed -n "s/.* --$1=\([^ ]*\) .*/\1/p" <<<"$args"; }
bgzf() {
  mkdir -p "$(dirname "$1")"
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
  printf 'TBI\001' > "${1}.tbi"
}
case "$args" in
  *"/opt/deepvariant/bin/run_deepvariant "*)
    bgzf "$(host_path "$(eq output_vcf)")"
    bgzf "$(host_path "$(eq output_gvcf)")" ;;
  *" bcftools stats "*)
    printf 'SN\t0\tnumber of records:\t1\n' ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

dv_line() { awk '/run_deepvariant/' "$FAKE_DOCKER_LOG" | tail -n 1; }
BED="${GENOME_DIR}/reference/capture_regions.bed"
printf 'chr1\t1000\t2000\n' > "$BED"

# --- WES with a capture BED: called on its regions --------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes-bed env MODEL_TYPE=WES CAPTURE_BED="$BED" "${SCRIPTS}/03-deepvariant.sh" sample1 female
L=$(dv_line)
for want in '--model_type=WES ' '--regions /pgp/capture.bed ' "${BED}:/pgp/capture.bed:ro "; do
  grep -qF -- "$want" <<<"$L" || fail "WES with CAPTURE_BED: DeepVariant call lacks '${want}': ${L}"
done
output_lacks wes-bed 'WARNING'

# --- a BED named relative to the current folder: mounted by its absolute path ---
# docker run -v takes a source without a slash as a named volume.
: > "$FAKE_DOCKER_LOG"
cd "$(dirname "$BED")"
run_expect 0 wes-relbed env MODEL_TYPE=WES CAPTURE_BED="$(basename "$BED")" "${SCRIPTS}/03-deepvariant.sh" sample1 female
ABS="${PWD}/$(basename "$BED")"
cd - > /dev/null
L=$(dv_line)
grep -qF -- " ${ABS}:/pgp/capture.bed:ro " <<<"$L" || fail "a relative CAPTURE_BED is not mounted by its absolute path: ${L}"
if grep -qE -- '-v capture_regions\.bed:' <<<"$L"; then fail "a relative CAPTURE_BED is mounted as a named volume: ${L}"; fi

# --- a bgzipped BED keeps its suffix --------------------------------------------
gzip -c "$BED" > "${BED}.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes-bedgz env MODEL_TYPE=WES CAPTURE_BED="${BED}.gz" "${SCRIPTS}/03-deepvariant.sh" sample1 female
L=$(dv_line)
grep -qF -- '--regions /pgp/capture.bed.gz ' <<<"$L" || fail "a .bed.gz is not passed as one: ${L}"

# --- WES without a BED, with or without INTERVALS: refused, nothing called ------
for c in nobed intervals; do
  : > "$FAKE_DOCKER_LOG"
  rm -f "${GENOME_DIR}/sample1/vcf/sample1.vcf.gz"
  if [ "$c" = nobed ]; then
    run_expect 2 "wes-$c" env MODEL_TYPE=WES "${SCRIPTS}/03-deepvariant.sh" sample1 female
  else
    run_expect 2 "wes-$c" env MODEL_TYPE=WES INTERVALS=chr1:1-5000 "${SCRIPTS}/03-deepvariant.sh" sample1 female
  fi
  output_has "wes-$c" 'MODEL_TYPE=WES needs CAPTURE_BED'
  [ -z "$(dv_line)" ] || fail "DeepVariant ran for WES without CAPTURE_BED ($c): $(dv_line)"
  [ ! -e "${GENOME_DIR}/sample1/vcf/sample1.vcf.gz" ] || fail "WES without CAPTURE_BED ($c) left a VCF"
done

# --- refused: INTERVALS with CAPTURE_BED, a missing BED --------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 2 wes-both env MODEL_TYPE=WES CAPTURE_BED="$BED" INTERVALS=chr1:1-5000 "${SCRIPTS}/03-deepvariant.sh" sample1 female
output_has wes-both 'INTERVALS and CAPTURE_BED both set'
run_expect 1 wes-missing env MODEL_TYPE=WES CAPTURE_BED="${GENOME_DIR}/reference/none.bed" "${SCRIPTS}/03-deepvariant.sh" sample1 female
output_has wes-missing 'CAPTURE_BED not found'
[ -z "$(dv_line)" ] || fail "DeepVariant ran after a refused CAPTURE_BED: $(dv_line)"

# --- a BED of another build: refused before any container starts --------------
# chr-named, as hg19 kit BEDs are: an interval past chr1's end in the reference,
# or a track line that declares hg19
HG19="${GENOME_DIR}/reference/kit_hg19.bed"
printf 'chr1\t1000\t2000\nchr1\t249200000\t249200200\n' > "$HG19"
TAGGED="${GENOME_DIR}/reference/kit_db_hg19.bed"
printf 'track name=kit db=hg19\nchr1\t1000\t2000\n' > "$TAGGED"
for c in hg19 db-hg19; do
  : > "$FAKE_DOCKER_LOG"
  rm -f "${GENOME_DIR}/sample1/vcf/sample1.vcf.gz"
  if [ "$c" = hg19 ]; then
    run_expect 1 "wes-$c" env MODEL_TYPE=WES CAPTURE_BED="$HG19" "${SCRIPTS}/03-deepvariant.sh" sample1 female
    output_has "wes-$c" 'ERROR: capture BED .*end past the end of their contig in the reference, the first chr1:249200000-249200200'
  else
    run_expect 1 "wes-$c" env MODEL_TYPE=WES CAPTURE_BED_PANEL=1 CAPTURE_BED="$TAGGED" "${SCRIPTS}/03-deepvariant.sh" sample1 female
    output_has "wes-$c" 'ERROR: capture BED .*its header declares another build'
  fi
  if grep -q '^run ' "$FAKE_DOCKER_LOG"; then
    fail "a container started for a CAPTURE_BED of another build ($c): $(grep '^run ' "$FAKE_DOCKER_LOG" | head -2)"
  fi
  [ ! -e "${GENOME_DIR}/sample1/vcf/sample1.vcf.gz" ] || fail "a CAPTURE_BED of another build ($c) left a VCF"
done

# --- the share of the BED on GENCODE's exons ------------------------------------
# Not installed (the runs above): a NOTE says it is not checked.
output_has wes-bed "NOTE: GENCODE's exons .* are not installed"
GENCODE_RELEASE=$(sed -n 's/^GENCODE_RELEASE=//p' "${REPO_ROOT}/versions.env" | tr -d '"')
printf 'chr1\t900\t2100\tEXON1\n' > "${GENOME_DIR}/reference/gencode.v${GENCODE_RELEASE}.basic.exons.bed"
# Inside chr1 in GRCh38, header without a build, but off the exons: warned of,
# and still called on its regions
FITS="${GENOME_DIR}/reference/kit_hg19_fits.bed"
printf 'chr1\t5000000\t5001000\n' > "$FITS"
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes-fits env MODEL_TYPE=WES CAPTURE_BED="$FITS" "${SCRIPTS}/03-deepvariant.sh" sample1 female
output_has wes-fits "WARNING: capture BED ${FITS}: only 0.0% of its bases \(0 of 1000 bp"
grep -qF -- '--regions /pgp/capture.bed ' <<<"$(dv_line)" || fail "a BED off the exons was not called on its regions: $(dv_line)"
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes-panel env MODEL_TYPE=WES CAPTURE_BED_PANEL=1 CAPTURE_BED="$FITS" "${SCRIPTS}/03-deepvariant.sh" sample1 female
output_lacks wes-panel "GENCODE"
[ -n "$(dv_line)" ] || fail "CAPTURE_BED_PANEL=1: DeepVariant did not run"
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes-on-exons env MODEL_TYPE=WES CAPTURE_BED="$BED" "${SCRIPTS}/03-deepvariant.sh" sample1 female
output_lacks wes-on-exons 'WARNING|NOTE: GENCODE'

# --- a whole genome does not read CAPTURE_BED ------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 wgs-bed env CAPTURE_BED="$BED" "${SCRIPTS}/03-deepvariant.sh" sample1 female
L=$(dv_line)
if grep -q -- '--regions' <<<"$L"; then fail "WGS read CAPTURE_BED: ${L}"; fi
