#!/usr/bin/env bash
# When run-all.sh moves a file that is not its own to previous/, it deletes no data file, in the results or in work/,
# and the task whose copy is the same file runs again instead of publishing that file from the cache.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/keep-files.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/keep-files.sh"

# -w can be the folder of the results, and that folder and a sample can have the names of a task's folder.
G="${CASE_WORK}/ab" GENOME_DIR="${CASE_WORK}/ab"
seed_reference "$G"
seed_clinvar "$G"
s=s12345678901234567890123456789
sample "$s" fq bam bai vcf tbi
run_rc same-names env INPUT=fastq "${SCRIPTS}/run-all.sh" "$s" male -w "$G"
for f in "$B" "$V"; do
  was='lab BAM'; [ "$f" = "$B" ] || was='lab VCF'
  holds "$f" "$was" || holds "$(aside "$f" | head -1)" "$was" || fail "the run deleted the lab's ${f##*/}"
done
output_has same-names 'moved to .*previous'

# A lab file written over ours goes through the link into work/. Its bytes stay there and in previous/, and the BAM and
# the calls are made again.
for mode in link symlink; do
  sample "w${mode}" fq
  run_expect 0 "first-${mode}" "${SCRIPTS}/run-all.sh" "w${mode}" male --publish_dir_mode "$mode"
  sleep 0.1; echo 'lab BAM 2' > "$B"; echo 'lab VCF 2' > "$V"
  : > "${CASE_WORK}/tasks.run"
  run_expect 0 "over-${mode}" env INPUT=fastq "${SCRIPTS}/run-all.sh" "w${mode}" male --publish_dir_mode "$mode"
  moved "over-${mode}" "$B" 'lab BAM 2' 1; moved "over-${mode}" "$V" 'lab VCF 2' 1
  holds "$B" 'BAM of the pipeline' || fail "${mode}: the BAM is not the pipeline's: $(cat "$B")"
  holds "$V" "pipeline w${mode}.vcf.gz" || fail "${mode}: the VCF is not the pipeline's: $(cat "$V")"
  [ "$(sort "${CASE_WORK}/tasks.run" | paste -sd, -)" = ALIGN_MINIMAP2,DEEPVARIANT ] || fail "${mode}: not one new task for each file: $(cat "${CASE_WORK}/tasks.run")"
  holds "${S1}/nextflow/work/aa/000000000000000000000000000000/w${mode}_sorted.bam" 'lab BAM 2' || fail "${mode}: a data file in work/ was removed"
  output_has "over-${mode}" 'is the same file on disk, so the task that made it runs again'
  # and the new files are ours: the next run asks nothing and makes nothing
  : > "${CASE_WORK}/tasks.run"
  run_expect 0 "after-${mode}" env INPUT=fastq "${SCRIPTS}/run-all.sh" "w${mode}" male --publish_dir_mode "$mode"
  output_lacks "after-${mode}" 'moved to'
  [ ! -s "${CASE_WORK}/tasks.run" ] || fail "${mode}: the run after it made the files again"
done
echo "No data file is deleted when a file is moved."
