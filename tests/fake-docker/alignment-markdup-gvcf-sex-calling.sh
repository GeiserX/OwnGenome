#!/usr/bin/env bash
# Steps 03 and 03e take the sample's sex:
#   03 male    DeepVariant gets --haploid_contigs=chrX,chrY and the PAR BED;
#              female and no sex do not; any other value stops with exit 2.
#   03         writes a VCF and a gVCF with their indexes and pair provenance under temporary
#              names, honours THREADS, DV_MEM, VCF_OUT_DIR and keeps its
#              intermediate files in the sample directory, removed after; a
#              run that leaves no gVCF fails and keeps the earlier VCF.
#   03e male   Clair3 gets --gender=male and the PAR BED; CLAIR3_MODEL wins.
#   03e ont    the model comes from the BAM's @RG DS basecall_model= or from
#              BASECALL_MODEL (which must not differ from a model the read
#              groups name), through og longread clair3-model run for real
#              (bin/og) against a fake /opt/models; no basecaller, one Clair3
#              has no model for, or a model the image lacks stops the step
#              with the image's models listed, before Clair3 runs.
#   03e hifi   the model follows the BAM's @RG PM (REVIO: hifi_revio,
#              SEQUELII: hifi_sequel2); no instrument stops the step unless
#              CLAIR3_MODEL names the model.
#   02b ont    the basecaller model (BASECALL_MODEL, or the unaligned BAM's
#              own @RG DS) goes into the aligned BAM's @RG as DS; a
#              BASECALL_MODEL that differs from the unaligned BAM's stops,
#              and so do read groups of two models, also with CLAIR3_MODEL;
#              the DeepVariant next step is offered for R10.4 reads, not R9.4.1;
#              for HiFi an unaligned BAM's PM goes in as PM.
#   03 ONT_R104 an R9.4.1 basecall_model= in the BAM's @RG DS stops the step
#              before DeepVariant runs (it has no R9 model); R10.4.1 runs; no
#              basecaller recorded runs with a warning.
#   02b hifi   an unaligned BAM whose read group says READTYPE=SUBREAD (CLR)
#              stops the step; only reads with rq >= 0.99 or no rq reach
#              minimap2, the kept and dropped counts are printed, and a BAM
#              with no such read stops the step.
#   02b, 03e   a BAM whose read groups name the other platform than PLATFORM
#              (PL:ONT or basecall_model= against hifi, PL:PACBIO or READTYPE=
#              against ont) stops the step before minimap2 or Clair3 runs,
#              through og longread platform-check run for real; in 03e
#              CLAIR3_MODEL skips the check.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
rm -f "${GENOME_DIR}/sample1/vcf/"*   # step 03 refuses a VCF it did not write
mkdir -p "${GENOME_DIR}/sample1/aligned_longread"
cp "${GENOME_DIR}/sample1/aligned/"* "${GENOME_DIR}/sample1/aligned_longread/"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
args=" $* "
# eq NAME: the value of --NAME=value in the command.
eq() { sed -n "s/.* --$1=\([^ ]*\) .*/\1/p" <<<"$args"; }
bgzf() {
  mkdir -p "$(dirname "$1")"
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n# %s\n' "${FAKE_TAG:-1}" | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
  printf 'TBI\001' > "${1}.tbi"
}
case "$args" in
  *"/opt/deepvariant/bin/run_deepvariant "*)
    [ "${FAKE_DV:-ok}" = fail ] && exit 1
    v=$(host_path "$(eq output_vcf)")
    bgzf "$v"
    [ -d "$(host_path "$(eq intermediate_results_dir)")" ] || { echo "fake DeepVariant: no intermediate directory" >&2; exit 1; }
    : > "$(host_path "$(eq intermediate_results_dir)")/make_examples.tfrecord.gz"
    [ "${FAKE_DV:-ok}" = nogvcf ] || bgzf "$(host_path "$(eq output_gvcf)")" ;;
  *"/opt/bin/run_clair3.sh "*)
    bgzf "$(host_path "$(eq output)")/merge_output.vcf.gz" ;;
  " /pgp-bin/og longread clair3-model "*|" /pgp-bin/og longread platform-check "*)
    if [ "${FAKE_OLD_OG:-0}" = 1 ]; then
      echo "og longread clair3-model: error: unrecognized arguments: --all-basecallers" >&2
      exit 2
    fi

    # The real og, with the image's /opt/models played by CASE_WORK/models.
    run=()
    for a in "$@"; do
      case "$a" in
        /pgp-bin/*) run+=("${REPO_ROOT}/bin/${a#/pgp-bin/}") ;;
        /genome*) run+=("$(host_path "$a")") ;;
        /opt/models*) run+=("${CASE_WORK}/models${a#/opt/models}") ;;
        *) run+=("$a") ;;
      esac
    done
    "${run[@]}" | sed "s#^${CASE_WORK}/models#/opt/models#" ;;
  *" samtools index "*)
    for a in "$@"; do last=$a; done
    : > "$(host_path "$last").bai" ;;
  *" samtools view -H "*)
    # The header text of a BAM mkbam wrote: after the magic and the length.
    for a in "$@"; do last=$a; done
    gzip -dc "$(host_path "$last")" | tail -c +9 | tr -d '\000' ;;
  *" samtools view -c "*" -e "*)
    echo "${FAKE_HIFI_READS:-3}" ;;
  *" samtools view -c "*)
    echo "${FAKE_TOTAL_READS:-3}" ;;
  *" bcftools stats "*)
    printf 'SN\t0\tnumber of records:\t1\n' ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

V="${GENOME_DIR}/sample1/vcf"
leftovers() { find "${GENOME_DIR}/sample1" -mindepth 1 \( -name '*.part.*' -o -name deepvariant_tmp \) 2>/dev/null; }
dv_line() { awk '/run_deepvariant/' "$FAKE_DOCKER_LOG" | tail -n 1; }

# --- 03 male, THREADS, DV_MEM ----------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-male env THREADS=2 DV_MEM=20g "${SCRIPTS}/03-deepvariant.sh" sample1 male
L=$(dv_line)
# The docker log quotes each word with printf %q, which writes the comma as \,
grep -qE -- '--haploid_contigs=chrX\\?,chrY ' <<<"$L" || fail "DeepVariant call lacks --haploid_contigs=chrX,chrY: ${L}"
for want in '--cpus 2 ' '--memory 20g ' '--num_shards=2 ' \
            '--par_regions_bed=/pgp/par_grch38.bed ' '/assets/par_grch38.bed:/pgp/par_grch38.bed:ro ' \
            '--output_vcf=/genome/sample1/vcf/sample1.part.vcf.gz ' \
            '--output_gvcf=/genome/sample1/vcf/sample1.part.g.vcf.gz ' \
            '--intermediate_results_dir=/genome/sample1/vcf/deepvariant_tmp '; do
  grep -qF -- "$want" <<<"$L" || fail "DeepVariant call lacks '${want}': ${L}"
done
for f in sample1.vcf.gz sample1.vcf.gz.tbi sample1.g.vcf.gz.tbi sample1.g.vcf.gz sample1.g.vcf.gz.pair.tsv; do
  [ -f "${V}/${f}" ] || fail "no ${V}/${f} after step 03"
done
bgzf_complete() { [ "$(tail -c 28 "$1" | od -An -v -tx1 | tr -d ' \n')" = 1f8b08040000000000ff0600424302001b0003000000000000000000 ]; }
bgzf_complete "${V}/sample1.g.vcf.gz" || fail "the gVCF is not the file DeepVariant wrote"
[ -z "$(leftovers)" ] || fail "files left after step 03: $(leftovers)"
output_has dv-male 'chrX and chrY haploid outside the PARs'

# --- 03 female, no sex, a wrong sex ---------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-female "${SCRIPTS}/03-deepvariant.sh" sample1 female
L=$(dv_line)
if grep -q -- '--haploid_contigs' <<<"$L"; then fail "female: DeepVariant got --haploid_contigs"; fi
grep -qF -- '--cpus 8 ' <<<"$L" || fail "the default THREADS is not 8: ${L}"
grep -qF -- '--memory 32g ' <<<"$L" || fail "the default DV_MEM is not 32g: ${L}"
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-nosex "${SCRIPTS}/03-deepvariant.sh" sample1
L=$(dv_line)
if grep -q -- '--haploid_contigs' <<<"$L"; then fail "no sex: DeepVariant got --haploid_contigs"; fi
output_has dv-nosex 'chrX and chrY are called diploid'
run_expect 2 dv-badsex "${SCRIPTS}/03-deepvariant.sh" sample1 m
# With no sex given, the sex run-all.sh recorded for the sample counts, as in
# steps 03a to 03e.
mkdir -p "${GENOME_DIR}/sample1/logs"
printf 'meta\tdeclared_sex\tmale\n' > "${GENOME_DIR}/sample1/logs/run_status.tsv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-recorded-male "${SCRIPTS}/03-deepvariant.sh" sample1
L=$(dv_line)
grep -qE -- '--haploid_contigs=chrX\\?,chrY ' <<<"$L" || fail "recorded male: DeepVariant call lacks --haploid_contigs=chrX,chrY: ${L}"
grep -qF -- '--par_regions_bed=/pgp/par_grch38.bed ' <<<"$L" || fail "recorded male: DeepVariant call lacks --par_regions_bed: ${L}"
output_has dv-recorded-male 'chrX and chrY haploid outside the PARs'
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-recorded-male-female "${SCRIPTS}/03-deepvariant.sh" sample1 female
if grep -q -- '--haploid_contigs' <<<"$(dv_line)"; then fail "an explicit female lost to the recorded sex"; fi
rm -f "${GENOME_DIR}/sample1/logs/run_status.tsv"

# --- VCF_OUT_DIR keeps the primary VCF ------------------------------------------
before=$(od -An -tx1 < "${V}/sample1.vcf.gz" | tr -d ' \n')
run_expect 0 dv-outdir env ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_longread FAKE_TAG=lr "${SCRIPTS}/03-deepvariant.sh" sample1
[ -f "${GENOME_DIR}/sample1/vcf_longread/sample1.g.vcf.gz" ] || fail "VCF_OUT_DIR: no gVCF in vcf_longread/"
[ "$(od -An -tx1 < "${V}/sample1.vcf.gz" | tr -d ' \n')" = "$before" ] || fail "VCF_OUT_DIR: the primary VCF changed"
run_expect 2 dv-outdir-bad env VCF_OUT_DIR=../x "${SCRIPTS}/03-deepvariant.sh" sample1

# --- DeepVariant leaves no gVCF: the step fails, the old VCF stays ---------------
before=$(od -An -tx1 < "${V}/sample1.vcf.gz" | tr -d ' \n')
cp "${V}/sample1.g.vcf.gz.pair.tsv" "${CASE_WORK}/before.pair.tsv"
run_rc dv-nogvcf env FAKE_DV=nogvcf FAKE_TAG=new "${SCRIPTS}/03-deepvariant.sh" sample1
expect_rc dv-nogvcf 1
[ "$(od -An -tx1 < "${V}/sample1.vcf.gz" | tr -d ' \n')" = "$before" ] || fail "a run without a gVCF replaced the VCF"
cmp -s "${CASE_WORK}/before.pair.tsv" "${V}/sample1.g.vcf.gz.pair.tsv" \
  || fail "a run without a gVCF replaced the pair provenance"
[ -z "$(leftovers)" ] || fail "files left after the failed run: $(leftovers)"

# --- 03e Clair3 ---------------------------------------------------------------------
"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"
for m in r1041_e82_400bps_sup_v500 r1041_e82_400bps_sup_v520 r1041_e82_400bps_hac_v410 r941_prom_sup_g5014 hifi_revio hifi_sequel2; do
  mkdir -p "${CASE_WORK}/models/${m}"
done
# mkbam FILE HEADER: a BAM that holds only HEADER (gzip reads as BGZF here).
mkbam() {
  local n=${#2}
  { printf 'BAM\001'
    # shellcheck disable=SC2059  # the format is the four length bytes
    printf "$(printf '\\x%02x\\x%02x\\x%02x\\x%02x' $((n & 255)) $((n >> 8 & 255)) $((n >> 16 & 255)) $((n >> 24 & 255)))"
    printf '%s' "$2"
    printf '\000\000\000\000'; } | gzip -c > "$1"
}
LRBAM="${GENOME_DIR}/sample1/aligned_longread/sample1_sorted.bam"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:ONT\n'
clair3_ran() { grep -q 'run_clair3' "$FAKE_DOCKER_LOG"; }
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-male env PLATFORM=ont CLAIR3_MODEL=/opt/models/r1041_e82_400bps_sup_v520 "${SCRIPTS}/03e-clair3.sh" sample1 male
docker_log_has 'run_clair3\.sh .*--model_path=/opt/models/r1041_e82_400bps_sup_v520 .*--gender=male --par_regions_bed=/pgp/par_grch38_clair3\.bed' \
  "Clair3 did not get the model override, --gender=male and the PAR BED"
# Clair3 v2.0.6 looks up one-based VCF positions in the PAR BED: it gets
# assets/par_grch38_clair3.bed, the standard BED with every start and end one
# higher, so the last base of each PAR stays diploid.
docker_log_has '/assets/par_grch38_clair3\.bed:/pgp/par_grch38_clair3\.bed:ro .*run_clair3\.sh' \
  "Clair3 did not get the PAR BED shifted for its one-based lookup"
shifted=$(awk -F'\t' -v OFS='\t' '{ print $1, $2 + 1, $3 + 1 }' "${REPO_ROOT}/assets/par_grch38.bed")
[ "$shifted" = "$(cat "${REPO_ROOT}/assets/par_grch38_clair3.bed" 2>/dev/null)" ] \
  || fail "assets/par_grch38_clair3.bed is not assets/par_grch38.bed plus one on every row"

# --- 03e: the BAM's read groups must name PLATFORM's reads --------------------------
# This BAM says PL:ONT: HiFi calling on it stops before Clair3 runs, unless
# CLAIR3_MODEL names the model outright.
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-hifi-on-ont env PLATFORM=hifi "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-hifi-on-ont 'PLATFORM is hifi, but read group sample1 says PL:ONT'
! clair3_ran || fail "Clair3 ran its HiFi model on a BAM whose read group says PL:ONT"
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-hifi-on-ont-override env PLATFORM=hifi CLAIR3_MODEL=/opt/models/hifi_revio "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-hifi-on-ont-override 'CLAIR3_MODEL is set, so the BAM.s read groups are not checked'
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:m84\tSM:sample1\tPL:PACBIO\tDS:READTYPE=CCS;BINDINGKIT=x\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-ont-on-pacbio env PLATFORM=ont BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_sup@v5.0.0 "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-ont-on-pacbio 'PLATFORM is ont, but read group m84 says PL:PACBIO and READTYPE=CCS'
! clair3_ran || fail "Clair3 ran an ONT model on a BAM whose read group says PL:PACBIO"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:PACBIO\tPM:REVIO\n'

: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-nosex env PLATFORM=hifi "${SCRIPTS}/03e-clair3.sh" sample1
if awk '/run_clair3/ && /--gender/ { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "Clair3 got --gender with no sex given"
fi
docker_log_has 'run_clair3\.sh .*--model_path=/opt/models/hifi_revio ' "Clair3 HiFi model path changed"
run_expect 2 clair3-badsex env PLATFORM=ont "${SCRIPTS}/03e-clair3.sh" sample1 M
# A header that names no platform: the step goes on and says so.
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPM:REVIO\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-no-platform env PLATFORM=hifi "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-no-platform 'no read group names its platform'
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:PACBIO\tPM:REVIO\n'

status="${GENOME_DIR}/sample1/logs/run_status.tsv"
mkdir -p "$(dirname "$status")"
printf 'meta\tdeclared_sex\tmale\n' > "$status"
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-saved-sex env PLATFORM=hifi "${SCRIPTS}/03e-clair3.sh" sample1
docker_log_has 'run_clair3\.sh .*--gender=male --par_regions_bed=/pgp/par_grch38_clair3\.bed' \
  "Clair3 did not use the recorded male ploidy settings"
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-explicit-sex env PLATFORM=hifi "${SCRIPTS}/03e-clair3.sh" sample1 female
docker_log_has 'run_clair3\.sh .*--gender=female( |$)' "Explicit sex did not override the recorded sex"
mv "$status" "${CASE_WORK}/clair3-run-status.tsv"

# --- 03e HiFi: the model follows the instrument ------------------------------------
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:PACBIO\tPM:SEQUELII\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-sequel2 env PLATFORM=hifi "${SCRIPTS}/03e-clair3.sh" sample1
docker_log_has 'run_clair3\.sh .*--model_path=/opt/models/hifi_sequel2 ' \
  "Clair3 did not get the Sequel II model for a Sequel II BAM"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:PACBIO\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-hifi-no-instrument env PLATFORM=hifi "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-hifi-no-instrument 'names no PacBio instrument.*CLAIR3_MODEL'
! clair3_ran || fail "Clair3 ran on HiFi reads with no instrument known"
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-hifi-override env PLATFORM=hifi CLAIR3_MODEL=/opt/models/hifi_sequel2 "${SCRIPTS}/03e-clair3.sh" sample1
docker_log_has 'run_clair3\.sh .*--model_path=/opt/models/hifi_sequel2 ' "CLAIR3_MODEL did not choose the HiFi model"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:PACBIO\tPM:REVIO\n'

# --- 03e ONT: the model follows the basecaller -------------------------------------
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_hac@v4.1.0\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-from-rg env PLATFORM=ont "${SCRIPTS}/03e-clair3.sh" sample1
docker_log_has 'run_clair3\.sh .*--model_path=/opt/models/r1041_e82_400bps_hac_v410 ' \
  "Clair3 did not get the model of the BAM's basecaller (hac v4.1.0)"
: > "$FAKE_DOCKER_LOG"
# BASECALL_MODEL cannot overrule the model the BAM's read group names.
run_expect 1 clair3-basecall-env env PLATFORM=ont BASECALL_MODEL=dna_r9.4.1_e8_sup@v3.3 "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-basecall-env 'name the basecaller model dna_r10\.4\.1_e8\.2_400bps_hac@v4\.1\.0, but BASECALL_MODEL is dna_r9\.4\.1_e8_sup@v3\.3'
! clair3_ran || fail "Clair3 ran with a BASECALL_MODEL that differs from the BAM's read group"
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-basecall-same env PLATFORM=ont BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_hac@v4.1.0 "${SCRIPTS}/03e-clair3.sh" sample1
docker_log_has 'run_clair3\.sh .*--model_path=/opt/models/r1041_e82_400bps_hac_v410 ' \
  "a BASECALL_MODEL equal to the BAM's read group did not choose its model"
# Read groups from two basecallers: BASECALL_MODEL cannot stand for them.
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:a\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_hac@v4.1.0\n@RG\tID:b\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.0.0\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-mixed-basecall-env env PLATFORM=ont BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_sup@v5.0.0 "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-mixed-basecall-env 'more than one basecaller model.*split the read groups'
! clair3_ran || fail "Clair3 ran on read groups from two basecallers"
# Nor can CLAIR3_MODEL: one model directory for reads from two basecallers.
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-mixed-override env PLATFORM=ont CLAIR3_MODEL=/opt/models/r1041_e82_400bps_sup_v500 "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-mixed-override 'more than one basecaller model.*CLAIR3_MODEL, one Clair3 model for every read, cannot fit them all'
! clair3_ran || fail "Clair3 ran with CLAIR3_MODEL on read groups from two basecallers"
# CLAIR3_MODEL still fits read groups of which one names a model and one none.
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:a\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.0.0\n@RG\tID:b\tSM:sample1\tPL:ONT\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 clair3-part-override env PLATFORM=ont CLAIR3_MODEL=/opt/models/r1041_e82_400bps_sup_v500 "${SCRIPTS}/03e-clair3.sh" sample1
docker_log_has 'run_clair3\.sh .*--model_path=/opt/models/r1041_e82_400bps_sup_v500 ' \
  "CLAIR3_MODEL did not choose the model for read groups of one model and none"

# No basecaller anywhere, a fast basecaller, a model the image lacks, a
# CLAIR3_MODEL the image lacks: each stops before Clair3 runs.
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:ONT\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-no-basecaller env PLATFORM=ont "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-no-basecaller 'names no basecaller model.*BASECALL_MODEL.*CLAIR3_MODEL'
output_has clair3-no-basecaller 'models in .*: hifi_revio hifi_sequel2 r1041_e82_400bps_hac_v410 r1041_e82_400bps_sup_v500 r1041_e82_400bps_sup_v520 r941_prom_sup_g5014'
! clair3_ran || fail "Clair3 ran with no basecaller model known"
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-fast env PLATFORM=ont BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_fast@v5.0.0 "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-fast 'Clair3 has no model for the basecaller model dna_r10\.4\.1_e8\.2_400bps_fast@v5\.0\.0'
! clair3_ran || fail "Clair3 ran on a fast basecaller"
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-not-in-image env PLATFORM=ont BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_sup@v4.3.0 "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-not-in-image 'r1041_e82_400bps_sup_v430 .*is not in the image'
! clair3_ran || fail "Clair3 ran with a model the image lacks"
: > "$FAKE_DOCKER_LOG"
run_expect 1 clair3-bad-override env PLATFORM=ont CLAIR3_MODEL=/opt/models/no_such_model "${SCRIPTS}/03e-clair3.sh" sample1
output_has clair3-bad-override 'no_such_model \(set by CLAIR3_MODEL\) is not in the image'
! clair3_ran || fail "Clair3 ran with a CLAIR3_MODEL the image lacks"

# --- 03 ONT_R104: DeepVariant has no model for R9.4.1 reads --------------------------
dv_ran() { grep -q 'run_deepvariant' "$FAKE_DOCKER_LOG"; }
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r9.4.1_e8_hac@v3.3\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 dv-ont-r941 env ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_dvont MODEL_TYPE=ONT_R104 "${SCRIPTS}/03-deepvariant.sh" sample1
output_has dv-ont-r941 'dna_r9\.4\.1_e8_hac@v3\.3, an R9 nanopore model\. DeepVariant has no model for R9 reads'
! dv_ran || fail "DeepVariant ran ONT_R104 on R9.4.1 reads"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:r1\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r9.4.1_e8_hac@v3.3\n@RG\tID:r2\tSM:sample1\tPL:ONT\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 dv-ont-r941-partial env ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_dvont MODEL_TYPE=ONT_R104 "${SCRIPTS}/03-deepvariant.sh" sample1
output_has dv-ont-r941-partial 'dna_r9\.4\.1_e8_hac@v3\.3, an R9 nanopore model\. DeepVariant has no model for R9 reads'
! dv_ran || fail "DeepVariant ran ONT_R104 on partial R9.4.1 read-group metadata"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:r1\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r9.4.1_e8_hac@v3.3\n@RG\tID:r2\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r9.4.1_e8_sup@v3.6\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 dv-ont-r941-multi env ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_dvont MODEL_TYPE=ONT_R104 "${SCRIPTS}/03-deepvariant.sh" sample1
output_has dv-ont-r941-multi 'dna_r9\.4\.1_e8_hac@v3\.3, an R9 nanopore model\. DeepVariant has no model for R9 reads'
! dv_ran || fail "DeepVariant ran ONT_R104 on multiple R9.4.1 models"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v4.2.0\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-ont-r1041 env ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_dvont MODEL_TYPE=ONT_R104 "${SCRIPTS}/03-deepvariant.sh" sample1
output_has dv-ont-r1041 'Basecaller model: dna_r10\.4\.1_e8\.2_400bps_sup@v4\.2\.0'
output_lacks dv-ont-r1041 'WARNING|ERROR'
docker_log_has 'run_deepvariant .*--model_type=ONT_R104 ' "DeepVariant did not run ONT_R104 on R10.4.1 reads"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:sample1\tSM:sample1\tPL:ONT\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-ont-none env ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_dvont MODEL_TYPE=ONT_R104 "${SCRIPTS}/03-deepvariant.sh" sample1
output_has dv-ont-none 'WARNING: the BAM names no basecaller model.*Go on only if the reads are R10\.4\.1'
dv_ran || fail "DeepVariant did not run ONT_R104 on a BAM that names no basecaller"
mkbam "$LRBAM" $'@HD\tVN:1.6\n@RG\tID:r1\tSM:sample1\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v4.2.0\n@RG\tID:r2\tSM:sample1\tPL:ONT\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 dv-ont-r1041-partial env ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_dvont MODEL_TYPE=ONT_R104 "${SCRIPTS}/03-deepvariant.sh" sample1
output_has dv-ont-r1041-partial 'Basecaller model: dna_r10\.4\.1_e8\.2_400bps_sup@v4\.2\.0'
output_has dv-ont-r1041-partial 'WARNING: 1 read group\(s\) in the BAM name no basecaller model'
dv_ran || fail "DeepVariant did not run ONT_R104 on partial R10.4.1 read-group metadata"
: > "$FAKE_DOCKER_LOG"
run_expect 1 dv-ont-old-og env FAKE_OLD_OG=1 ALIGN_DIR=aligned_longread VCF_OUT_DIR=vcf_dvont MODEL_TYPE=ONT_R104 "${SCRIPTS}/03-deepvariant.sh" sample1
output_has dv-ont-old-og 'ERROR:.*longread clair3-model --all-basecallers'
! dv_ran || fail "DeepVariant ran ONT_R104 when bin/og lacked --all-basecallers"

# --- 02b ONT carries the basecaller model into the aligned BAM ----------------------
mkdir -p "${GENOME_DIR}/sample1/fastq"
printf 'placeholder\n' | gzip -c > "${GENOME_DIR}/sample1/fastq/sample1.fastq.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-basecall-env env PLATFORM=ont BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_sup@v5.0.0 "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'minimap2 .*LB:sample1[^ ]*tDS:basecall_model=dna_r10\.4\.1_e8\.2_400bps_sup@v5\.0\.0 ' \
  "step 02b did not put BASECALL_MODEL into the read group"
output_has longread-basecall-env 'Or DeepVariant: ALIGN_DIR=aligned_longread MODEL_TYPE=ONT_R104 '
run_expect 0 longread-r941 env PLATFORM=ont BASECALL_MODEL=dna_r9.4.1_e8_hac@v3.3 "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-r941 'Not DeepVariant: it has no model for R9 reads \(dna_r9\.4\.1_e8_hac@v3\.3\)'
output_lacks longread-r941 'MODEL_TYPE=ONT_R104'
mkbam "${GENOME_DIR}/sample1/fastq/sample1.bam" $'@HD\tVN:1.6\n@RG\tID:run1\tPL:ONT\tDS:runid=r1 basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.2.0 modbase_models=x\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-ubam env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/sample1.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'minimap2 .*LB:sample1[^ ]*tDS:basecall_model=dna_r10\.4\.1_e8\.2_400bps_sup@v5\.2\.0 ' \
  "step 02b did not carry the unaligned BAM's basecaller model into the read group"
# A BASECALL_MODEL that differs from the unaligned BAM's stops before minimap2.
: > "$FAKE_DOCKER_LOG"
run_expect 2 longread-ubam-other-basecaller env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/sample1.bam" BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_sup@v5.0.0 "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-ubam-other-basecaller 'BASECALL_MODEL does not fit the unaligned BAM'
if grep -q 'minimap2' "$FAKE_DOCKER_LOG"; then fail "step 02b aligned with a BASECALL_MODEL that differs from the unaligned BAM's"; fi
# Read groups from two basecallers stop before minimap2, also when
# CLAIR3_MODEL forces step 03e's model.
mkbam "${GENOME_DIR}/sample1/fastq/mixed.bam" $'@HD\tVN:1.6\n@RG\tID:a\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.2.0\n@RG\tID:b\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_hac@v4.1.0\n'
: > "$FAKE_DOCKER_LOG"
run_expect 2 longread-ubam-mixed env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/mixed.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-ubam-mixed 'do not name one basecaller model'
if grep -q 'minimap2' "$FAKE_DOCKER_LOG"; then fail "step 02b aligned read groups from two basecallers"; fi
: > "$FAKE_DOCKER_LOG"
run_expect 2 longread-ubam-mixed-forced env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/mixed.bam" CLAIR3_MODEL=/opt/models/r1041_e82_400bps_sup_v520 "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-ubam-mixed-forced 'name more than one basecaller model.*CLAIR3_MODEL cannot stand for them all'
if grep -q 'minimap2' "$FAKE_DOCKER_LOG"; then fail "step 02b aligned read groups from two basecallers with CLAIR3_MODEL set"; fi
rm -f "${GENOME_DIR}/sample1/fastq/mixed.bam"
# Read groups of one model and none: CLAIR3_MODEL lets them through, and the
# aligned BAM names no basecaller model, since not every read's is known.
mkbam "${GENOME_DIR}/sample1/fastq/part.bam" $'@HD\tVN:1.6\n@RG\tID:a\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.2.0\n@RG\tID:b\tPL:ONT\n'
: > "$FAKE_DOCKER_LOG"
run_expect 2 longread-ubam-part env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/part.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-ubam-part 'do not name one basecaller model'
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-ubam-part-forced env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/part.bam" CLAIR3_MODEL=/opt/models/r1041_e82_400bps_sup_v520 "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'minimap2 ' "step 02b did not align read groups of one model and none with CLAIR3_MODEL set"
if grep -q 'DS:basecall_model' "$FAKE_DOCKER_LOG"; then fail "step 02b wrote one basecaller model for read groups that do not all name it"; fi
rm -f "${GENOME_DIR}/sample1/fastq/part.bam"
# An INPUT with no .bam in its name that links to the unaligned BAM.
ln -s sample1.bam "${GENOME_DIR}/sample1/fastq/reads-link"
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-ubam-link env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/reads-link" "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'minimap2 .*LB:sample1[^ ]*tDS:basecall_model=dna_r10\.4\.1_e8\.2_400bps_sup@v5\.2\.0 ' \
  "step 02b did not read the basecaller model of an unaligned BAM reached through a link"
: > "$FAKE_DOCKER_LOG"
# PLATFORM=hifi on this Dorado BAM (PL:ONT, basecall_model=): no alignment.
run_expect 1 longread-hifi-on-ont env PLATFORM=hifi INPUT="${GENOME_DIR}/sample1/fastq/sample1.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-hifi-on-ont 'PLATFORM is hifi, but read group run1 says PL:ONT and basecall_model=dna_r10\.4\.1_e8\.2_400bps_sup@v5\.2\.0'
if grep -q 'minimap2' "$FAKE_DOCKER_LOG"; then fail "step 02b aligned a nanopore BAM with PLATFORM=hifi"; fi
mkbam "${GENOME_DIR}/sample1/fastq/pacbio.bam" $'@HD\tVN:1.6\n@RG\tID:m84\tPL:PACBIO\tDS:READTYPE=CCS;BINDINGKIT=x\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 longread-ont-on-pacbio env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/pacbio.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-ont-on-pacbio 'PLATFORM is ont, but read group m84 says PL:PACBIO'
if grep -q 'minimap2' "$FAKE_DOCKER_LOG"; then fail "step 02b aligned a PacBio BAM with PLATFORM=ont"; fi
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-hifi env PLATFORM=hifi INPUT="${GENOME_DIR}/sample1/fastq/pacbio.bam" BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_sup@v5.0.0 "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'minimap2 .*-x map-hifi ' "step 02b did not align the PacBio BAM with map-hifi"
if grep -q 'DS:basecall_model' "$FAKE_DOCKER_LOG"; then fail "step 02b wrote a basecaller model for HiFi reads"; fi
# A HiFi uBAM: only reads with rq >= 0.99, or no rq, reach minimap2, and the
# step says how many it dropped.
mkbam "${GENOME_DIR}/sample1/fastq/hifi.bam" $'@HD\tVN:1.6\n@RG\tID:m1/ccs\tPL:PACBIO\tDS:READTYPE=CCS;Ipd:CodecV1=ip;PulseWidth:CodecV1=pw\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-hifi-rq env PLATFORM=hifi INPUT="${GENOME_DIR}/sample1/fastq/hifi.bam" FAKE_TOTAL_READS=3 FAKE_HIFI_READS=2 "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-hifi-rq 'HiFi reads \(rq >= 0\.99 or no rq tag\): 2 of 3 kept, 1 dropped\.'
docker_log_has 'samtools view -u -e [^ ]*exists.*rq.*0\.99 /genome/sample1/fastq/hifi\.bam' \
  "step 02b did not keep only the HiFi reads of the unaligned BAM"
docker_log_has 'samtools fastq -T MM\\?,ML\\?,MN - ' "step 02b did not convert the kept reads to FASTQ"
if grep -qE 'samtools fastq -T MM\\?,ML\\?,MN /genome' "$FAKE_DOCKER_LOG"; then fail "step 02b converted the whole HiFi BAM, not the kept reads"; fi
# Every read under Q20: nothing to align.
: > "$FAKE_DOCKER_LOG"
run_expect 1 longread-hifi-none env PLATFORM=hifi INPUT="${GENOME_DIR}/sample1/fastq/hifi.bam" FAKE_TOTAL_READS=3 FAKE_HIFI_READS=0 "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-hifi-none 'no HiFi read is left'
if grep -q 'minimap2' "$FAKE_DOCKER_LOG"; then fail "step 02b aligned a BAM with no HiFi read"; fi
# A CLR subreads.bam is not HiFi.
mkbam "${GENOME_DIR}/sample1/fastq/clr.bam" $'@HD\tVN:1.6\n@RG\tID:m1\tPL:PACBIO\tDS:READTYPE=SUBREAD;Ipd:CodecV1=ip\n'
: > "$FAKE_DOCKER_LOG"
run_expect 1 longread-hifi-clr env PLATFORM=hifi INPUT="${GENOME_DIR}/sample1/fastq/clr.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-hifi-clr 'READTYPE=SUBREAD: these are not HiFi \(CCS\) reads'
if grep -q 'minimap2' "$FAKE_DOCKER_LOG"; then fail "step 02b aligned CLR subreads as HiFi"; fi

mkbam "${GENOME_DIR}/sample1/fastq/sample1.bam" $'@HD\tVN:1.6\n@RG\tID:m84011\tPL:PACBIO\tPM:REVIO\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-hifi-pm env PLATFORM=hifi INPUT="${GENOME_DIR}/sample1/fastq/sample1.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'minimap2 .*LB:sample1[^ ]*tPM:REVIO' "step 02b did not carry the unaligned BAM's instrument into the read group"
run_expect 2 longread-bad-basecaller env PLATFORM=ont BASECALL_MODEL=$'sup\tx' "${SCRIPTS}/02b-alignment-longread.sh" sample1
# A basecall_model in the uBAM header that holds a backslash: minimap2 would
# expand it inside -R, so step 02b warns and leaves DS out instead.
mkbam "${GENOME_DIR}/sample1/fastq/sample1.bam" $'@HD\tVN:1.6\n@RG\tID:run1\tPL:ONT\tDS:basecall_model=sup\\tx@v5.0.0\n'
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-ubam-bad-basecaller env PLATFORM=ont INPUT="${GENOME_DIR}/sample1/fastq/sample1.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
output_has longread-ubam-bad-basecaller 'ignoring a basecall_model in the BAM header'
if grep -q 'DS:basecall_model' "$FAKE_DOCKER_LOG"; then fail "step 02b put a basecall_model with a backslash into the read group"; fi
