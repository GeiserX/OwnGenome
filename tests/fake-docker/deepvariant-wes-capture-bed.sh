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
#   MODEL_TYPE=WGS      CAPTURE_BED is not read
# The step's count of VCF records is not called a count of variants.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
rm -f "${GENOME_DIR}/sample1/vcf/"*   # step 03 refuses a VCF it did not write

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
# DeepVariant's VCF holds RefCall (0/0) and filtered records: its record count
# is not a count of variants.
output_has wes-bed 'VCF records \(PASS and filtered\): 1$'
output_has wes-bed 'Not every record is a variant'
output_lacks wes-bed 'Total variants'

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

# --- a whole genome does not read CAPTURE_BED ------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 wgs-bed env CAPTURE_BED="$BED" "${SCRIPTS}/03-deepvariant.sh" sample1 female
L=$(dv_line)
if grep -q -- '--regions' <<<"$L"; then fail "WGS read CAPTURE_BED: ${L}"; fi
