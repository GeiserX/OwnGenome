#!/usr/bin/env bash
# run-all.sh asks nothing about the files of its own earlier runs, and does not move them.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/keep-files.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/keep-files.sh"

# The pipeline's own files bring no question and are not moved.
for mode in link copy; do
  sample "q${mode}" fq
  printf 'q%s_sorted.bam\nq%s_sorted.bam.bai\nq%s.vcf.gz\n' "$mode" "$mode" "$mode" > "${CASE_WORK}/publish-only"
  run_rc "stopped-${mode}" "${SCRIPTS}/run-all.sh" "q${mode}" male --publish_dir_mode "$mode"
  [ -f "$V" ] && [ ! -e "${V}.tbi" ] || fail "the stopped run did not leave a part of its files"
  : > "${CASE_WORK}/publish-only"
  run_expect 0 "resume-${mode}" "${SCRIPTS}/run-all.sh" "q${mode}" male --publish_dir_mode "$mode"; quiet "resume-${mode}"
  run_expect 0 "again-${mode}" "${SCRIPTS}/run-all.sh" "q${mode}" male --publish_dir_mode "$mode"; quiet "again-${mode}"
  run_expect 0 "fastq-${mode}" env INPUT=fastq "${SCRIPTS}/run-all.sh" "q${mode}" male --publish_dir_mode "$mode"; quiet "fastq-${mode}"
done
# A name that ends in .g: its VCF is ABC.g.vcf.gz, and that is not a gVCF.
sample ABC.g fq
run_expect 0 first-g "${SCRIPTS}/run-all.sh" ABC.g male
for input in fastq bam; do run_expect 0 "again-g-${input}" env INPUT="$input" "${SCRIPTS}/run-all.sh" ABC.g male; quiet "again-g-${input}"; done
# INPUT=fastq twice over a finished folder: the first run aligned, the second finds our BAM and aligns nothing.
for mode in link copy; do
  sample "t${mode}" fq; : > "${CASE_WORK}/tasks.run"
  run_expect 0 "once-${mode}" env INPUT=fastq "${SCRIPTS}/run-all.sh" "t${mode}" male --publish_dir_mode "$mode"
  [ "$(grep -c ALIGN_MINIMAP2 "${CASE_WORK}/tasks.run")" -eq 1 ] || fail "the first run did not align: $(cat "${CASE_WORK}/tasks.run")"
  run_expect 0 "twice-${mode}" env INPUT=fastq "${SCRIPTS}/run-all.sh" "t${mode}" male --publish_dir_mode "$mode"; quiet "twice-${mode}"
  [ "$(grep -c ALIGN_MINIMAP2 "${CASE_WORK}/tasks.run")" -eq 1 ] || fail "the second run aligned again"
done
S1="${G}/qcopy" B="${G}/qcopy/aligned/qcopy_sorted.bam"
rm -rf "$B" "${B}.bai" "${S1}/nextflow/work"   # as after 34-cram-archive.sh --delete-bam, with work/ removed
run_expect 0 after-cram "${SCRIPTS}/run-all.sh" qcopy male; quiet after-cram
sample q3 bam bai vcf tbi; run_expect 0 both-indexed "${SCRIPTS}/run-all.sh" q3 male; quiet both-indexed
sample q4 gvcf; run_expect 1 gvcf-only "${SCRIPTS}/run-all.sh" q4 male; quiet gvcf-only
echo "The pipeline's own files bring no question."
