#!/usr/bin/env bash
# Strelka2 (03c), Manta (04) and GRIDSS (04b) work in a run folder that they can
# go on from. They skip a finished result as the other callers do, so they run the
# loop of cache-keys-step-skips.sh. cache-keys-resume.sh tests how they go on.
REPO_ROOT=${REPO_ROOT:?}
# The records of main before receipts: the settings and the BAM's stamp, and for
# 04 the stamp of the finished calls.
stamp() { bash -c '. "$1/scripts/lib/common.sh"; input_stamp "$2"' _ "$REPO_ROOT" "$1"; }
image() { bash -c '. "$1/versions.env"; printf %s "${!2}"' _ "$REPO_ROOT" "$1"; }
old_manta() {
  local v="${G}/sample1/manta/results/variants/diploidSV.vcf.gz"
  rm -f "${G}/sample1/manta/workflow.finished"
  { echo "bam=${BAM} reference=${REF}.fasta regions=all image=$(image MANTA_IMAGE)"; stamp "$BAM"; stamp "$v"; } > "$RUN"
}
old_gridss() { { echo "bam=${BAM} reference=${REF}.fasta image=$(image GRIDSS_IMAGE)"; stamp "$BAM"; } > "$RUN"; }
# shellcheck disable=SC2034  # the loop reads it
SPECS=(
  '03c-strelka2-germline|/vcf_strelka2/runWorkflow.py |vcf_strelka2/results/variants/variants|vcf_strelka2/sample1.run|'
  '04-manta|/manta/runWorkflow.py |manta/results/variants/diploidSV.raw|manta/sample1.done|old_manta'
  '04b-gridss| gridss -r |sv_gridss/sample1_gridss|sv_gridss/sample1.run|old_gridss')
export GRIDSS_MIN_MEM_GB=8
seed_classic_index() { local e; for e in amb ann bwt pac sa; do : > "$1/reference/GRCh38_no_alt_analysis_set.fasta.${e}"; done; }
# The dictionary of the loop's reference lists its four contigs.
seed_run_folders() {
  seed_classic_index "$G"
  { printf '@HD\tVN:1.6\n'; awk -F'\t' '{ print "@SQ\tSN:" $1 "\tLN:" $2 }' "${REF}.fasta.fai"; } > "${REF}.dict"
  printf 'chr1\t0\t10\n' > "${G}/reference/ENCFF356LFX.bed"
}
# shellcheck source=cache-keys-step-skips.sh
. "${REPO_ROOT}/tests/fake-docker/cache-keys-step-skips.sh"

echo "03c, 04 and 04b skip on a receipt, keep an old result with a note, and call again after a change."
