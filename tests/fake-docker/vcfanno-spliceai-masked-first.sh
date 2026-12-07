#!/usr/bin/env bash
# Step 30 and run-all.sh prefer SpliceAI's masked scores, the ones Illumina
# recommends for interpretation:
#   both sets  step 30 uses the masked SNV and indel files, with no warning
#   raw only   step 30 uses the raw files and warns
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook
mkdir -p "${G}/sample1/vep" "${G}/annotations"
printf 'placeholder\n' > "${G}/sample1/vep/sample1_vep.vcf.gz"
printf 'placeholder\n' > "${G}/sample1/vep/sample1_vep.vcf.gz.tbi"
for set in raw masked; do
  for kind in snv indel; do
    printf 'placeholder\n' > "${G}/annotations/spliceai_scores.${set}.${kind}.hg38.vcf.gz"
    printf 'placeholder\n' > "${G}/annotations/spliceai_scores.${set}.${kind}.hg38.vcf.gz.tbi"
  done
done

run_rc both "${SCRIPTS}/30-vcfanno.sh" sample1
output_has both 'Found: SpliceAI SNVs \(spliceai_scores\.masked\.snv\.hg38\.vcf\.gz\)'
output_has both 'Found: SpliceAI indels \(spliceai_scores\.masked\.indel\.hg38\.vcf\.gz\)'
output_lacks both 'raw SpliceAI'

rm -f "${G}"/annotations/spliceai_scores.masked.* "${G}"/sample1/vep/sample1_annotated.vcf.gz*
run_rc raw-only "${SCRIPTS}/30-vcfanno.sh" sample1
output_has raw-only 'Found: SpliceAI SNVs \(spliceai_scores\.raw\.snv\.hg38\.vcf\.gz\)'
output_has raw-only 'WARNING: using raw SpliceAI scores \(spliceai_scores\.raw\.snv\.hg38\.vcf\.gz\)'
