#!/usr/bin/env bash
# INTERVALS of run-all.sh reaches two steps. DeepVariant takes contigs and
# regions, not a BED. Step 29 (SOMATIC=true) also takes a BED below /genome.
#   somatic   SOMATIC=true with such a BED   -> Mutect2 gets it, and DeepVariant
#             and a caller of EXTRA_CALLERS call the whole genome
#   refused   the BED without SOMATIC=true, a BED in --intervals, a relative or
#             gzip-compressed BED, a BED that is not there, commas that make no
#             number                          -> exit 2 before Nextflow
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true TOOLS=pharmcat
G=$GENOME_DIR
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
rm -f "${G}/sample1/vcf/sample1.vcf.gz" "${G}/sample1/vcf/sample1.vcf.gz.tbi"
use_output_hook
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"   # GATK's
printf 'chr1\t100\t200\n' > "${G}/panel.bed"

# refused NAME MESSAGE INTERVALS SOMATIC [OPTION...]
refused() {
  run_expect 2 "$1" env INTERVALS="$3" SOMATIC="$4" "${SCRIPTS}/run-all.sh" sample1 male "${@:5}"
  output_has "$1" "$2"
}
refused germline "'/genome/panel.bed' is a BED" /genome/panel.bed false
refused option "'kit.bed' is a BED" /genome/panel.bed true --intervals kit.bed
refused relative "'panel.bed' is a BED" panel.bed true
refused compressed "'targets.bed.gz' is a BED" targets.bed.gz false
refused capitals "'KIT.BED.GZ' is a BED" KIT.BED.GZ false
refused capitals-option "'kit.BED.gz' is a BED" /genome/panel.bed true --intervals kit.BED.gz
refused missing "there is no ${G}/none.bed" /genome/none.bed true
refused commas "'chr1:1,,0-200' is not a region" chr1:1,,0-200 false
if grep -q '^nextflow :: .* run ' "$FAKE_DOCKER_LOG"; then fail "Nextflow started with an INTERVALS that was refused"; fi

run_rc somatic env SOMATIC=true EXTRA_CALLERS=gatk INTERVALS=/genome/panel.bed "${SCRIPTS}/run-all.sh" sample1 male
[ "$RC" -ne 2 ] || fail "SOMATIC=true refused the BED that step 29 takes"
call=$(grep '^nextflow :: .* run ' "$FAKE_DOCKER_LOG") || fail "Nextflow did not start"
if grep -qF -- ' --intervals ' <<<"$call"; then fail "DeepVariant got the BED of step 29: ${call}"; fi
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .*--intervals /genome/panel\.bed ' "step 29 did not get the BED of INTERVALS"
docker_log_has '^run image=[^ ]*gatk.* HaplotypeCaller ' "step 03a did not call the whole genome: $(tail -n 3 "${G}/sample1/logs/03a-gatk-haplotypecaller.log")"
echo "A BED in INTERVALS goes to step 29 alone, and DeepVariant never gets one."
