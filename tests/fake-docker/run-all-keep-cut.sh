#!/usr/bin/env bash
# A run stopped while it copied its results is finished without a question, and a BAM kept in previous/ needs room.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/keep-files.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/keep-files.sh"

# A disk with less room than the BAM that would stay: the run stops, and nothing is moved.
# shellcheck disable=SC2016  # the $ signs are for the fake df
printf '#!/bin/sh\n[ ! -e "%s/disk-full" ] || [ "$1" != -Pk ] || { printf "h\\nd 1 1 0 100%%%% /\\n"; exit 0; }\nexec %s "$@"\n' "$CASE_WORK" "$(command -v df)" > "${CASE_WORK}/publish/df"
chmod +x "${CASE_WORK}/publish/df"
sample d1 fq bam vcf; : > "${CASE_WORK}/disk-full"; n=$(calls)
run_expect 2 disk-full env INPUT=fastq "${SCRIPTS}/run-all.sh" d1 male
output_has disk-full 'd1_sorted\.bam \([0-9.]+ GB\) would be kept in previous/, and that disk has [0-9.]+ GB free'
holds "$B" 'lab BAM' && holds "$V" 'lab VCF' && [ "$(calls)" -eq "$n" ] && [ -z "$(find "$S1" -name previous)" ] || fail "a full disk: something changed"
rm -f "${CASE_WORK}/disk-full"
run_expect 0 disk-room env INPUT=fastq "${SCRIPTS}/run-all.sh" d1 male; moved disk-room "$B" 'lab BAM' 1

# Stopped while it copied its BAM, or its VCF before the index: the next run asks nothing, also when work/ is gone or the
# disk is full, and the results are whole.
for cut in _sorted.bam .vcf.gz; do
  for work in kept gone; do
    s="k${cut//[!a-z]/}${work}"; sample "$s" fq; echo "${s}${cut}" > "${CASE_WORK}/publish-cut"
    run_rc "cut-${s}" "${SCRIPTS}/run-all.sh" "$s" male --publish_dir_mode copy
    f=$B; [ "$cut" = _sorted.bam ] || f=$V
    [ -s "$f" ] && [ ! -e "${f}.bai" ] && [ ! -e "${f}.tbi" ] || fail "cut-${s}: no half file there"
    rm -f "${CASE_WORK}/publish-cut"; [ "$work" = kept ] || rm -rf "${S1}/nextflow/work"
    [ "$work" = gone ] || : > "${CASE_WORK}/disk-full"
    run_expect 0 "after-${s}" "${SCRIPTS}/run-all.sh" "$s" male --publish_dir_mode copy
    rm -f "${CASE_WORK}/disk-full"
    holds "$B" 'BAM of the pipeline' && holds "$V" "pipeline ${s}.vcf.gz" && [ -e "${V}.tbi" ] || fail "after-${s}: the results are not whole"
  done
done
echo "Half copies are replaced without a question."
