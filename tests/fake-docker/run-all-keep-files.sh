#!/usr/bin/env bash
# run-all.sh does not write over a BAM, VCF or gVCF it did not make: it stops, or with INPUT set moves it to previous/.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/keep-files.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/keep-files.sh"

bad=""
sample o1 bam bai vcf;            stops bam-vcf-noindex o1 "$V" 'lab VCF'
sample o2 bam bai gvcf gtbi;      stops bam-gvcf o2 "$GV" 'lab gVCF'
sample o3 bam bai gvcf;           stops bam-gvcf-noindex o3 "$GV" 'lab gVCF'
sample o4 fq bam vcf gvcf;        stops fastq-bam-noindex o4 "$B" 'lab BAM' "$V" 'lab VCF' "$GV" 'lab gVCF'
sample o5 fq vcf tbi;             stops fastq-vcf o5 "$V" 'lab VCF'
[ -z "$bad" ] || fail "a run writes over files it did not make:"$'\n'"$bad"

# INPUT is the user's answer: the lab files go to previous/ with their index, and the run goes on.
run_expect 0 choose-fastq env INPUT=fastq "${SCRIPTS}/run-all.sh" o4 male
B="${G}/o4/aligned/o4_sorted.bam" V="${G}/o4/vcf/o4.vcf.gz" GV="${G}/o4/vcf/o4.g.vcf.gz"
moved choose-fastq "$B" 'lab BAM' 1; moved choose-fastq "$V" 'lab VCF' 1; moved choose-fastq "$GV" 'lab gVCF' 1
[ "$(grep -c '^NOTE: .*moved to .*previous' "${CASE_WORK}/choose-fastq.out")" -eq 3 ] || fail "not one line for each moved file"
V="${G}/o1/vcf/o1.vcf.gz"
run_expect 0 choose-bam env INPUT=bam "${SCRIPTS}/run-all.sh" o1 male
moved choose-bam "$V" 'lab VCF' 1; holds "${G}/o1/aligned/o1_sorted.bam" 'lab BAM' || fail "INPUT=bam changed the BAM it reads"
# a lab file put where the pipeline's was, by cp through the hard link, in the same folder and with its record beside it
echo 'lab VCF 2' > "$V"; echo 'lab tbi' > "${V}.tbi"
run_expect 0 replaced env INPUT=bam "${SCRIPTS}/run-all.sh" o1 male
moved replaced "$V" 'lab VCF 2' 2; holds "$(aside "$V" | head -1)" 'lab VCF' || fail "previous/ lost its older file"
holds "$V" 'pipeline o1.vcf.gz' || fail "the VCF is not the pipeline's: $(cat "$V")"
B="${G}/o4/aligned/o4_sorted.bam"; sleep 0.1; echo 'lab BAM 2' > "$B"
run_expect 0 replaced-bam env INPUT=fastq "${SCRIPTS}/run-all.sh" o4 male
moved replaced-bam "$B" 'lab BAM 2' 2; holds "$B" 'BAM of the pipeline' || fail "the BAM is not the pipeline's: $(cat "$B")"
output_has replaced-bam '_sorted\.bam is not known .* It takes 0\.0 GB; delete it when you no longer need it\.$'
# Nothing takes a file in previous/ as input: with the VCF gone, the row has the BAM alone.
rm -f "$V" "${V}.tbi"; run_expect 0 no-return "${SCRIPTS}/run-all.sh" o1 male
[ "$(row o1)" = "o1,,,${G}/o1/aligned/o1_sorted.bam,${G}/o1/aligned/o1_sorted.bam.bai,,,male" ] || fail "a file of previous/ came back: $(row o1)"

# Links: the file outside keeps its bytes, and a moved relative link still points at it. A broken link counts as a file.
sample l1 bam bai; mkdir -p "${G}/lab"; echo 'lab VCF' > "${G}/lab/x.vcf.gz"; ln -s ../../lab/x.vcf.gz "$V"
stops link l1 "$V" 'lab VCF'; [ -z "$bad" ] || fail "$bad"
run_expect 0 link-bam env INPUT=bam "${SCRIPTS}/run-all.sh" l1 male
holds "${G}/lab/x.vcf.gz" 'lab VCF' || fail "the run wrote through a link"
moved link-bam "$V" 'lab VCF' 1
sample l2 bam bai; ln -s /nowhere/x.vcf.gz "$V"
run_expect 2 broken-link "${SCRIPTS}/run-all.sh" l2 male
[ -L "$V" ] || fail "a broken link was removed"
# previous/ that cannot be made: the run does not start
sample f1 bam bai vcf; echo file > "${S1}/vcf/previous"; n=$(calls)
run_expect 2 no-previous env INPUT=bam "${SCRIPTS}/run-all.sh" f1 male
holds "$V" 'lab VCF' && [ "$(calls)" -eq "$n" ] || fail "the run started although previous/ could not be made"
echo "No run writes over a file it did not make."
