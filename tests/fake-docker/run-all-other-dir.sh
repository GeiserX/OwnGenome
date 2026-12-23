#!/usr/bin/env bash
# With another ALIGN_DIR the BAM is another alignment, so other bytes are expected and only its sample name counts: the
# same name goes on with a line that names the BAM; another name, or none in either BAM, stops before Nextflow.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/other-input.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/other-input.sh"

goes first
mkdir -p "${S}/aligned_bwamem2"; B2="${S}/aligned_bwamem2/s1_sorted.bam"
other_dir() { cp -p "$B" "${CASE_WORK}/keep.bam"; bam "$1" "$2"; mv -f "$B" "$B2"; mv -f "${CASE_WORK}/keep.bam" "$B"; printf 'bai\n' > "${B2}.bai"; }
other_dir bob 'reads of input B'
stops other-dir-other-name ALIGN_DIR=aligned_bwamem2
output_has other-dir-other-name "now 'bob'; it was 's1'"
stops other-dir-other-name-forced ALIGN_DIR=aligned_bwamem2 SAME_PERSON=true
other_dir s1 'reads of input A, aligned by another program'
goes other-dir-same-name ALIGN_DIR=aligned_bwamem2
output_has other-dir-same-name "NOTE: this run reads the BAM .*/aligned_bwamem2/s1_sorted\.bam\. The calls were made with the one in aligned/, another file with the same sample name 's1'"
goes other-dir-again ALIGN_DIR=aligned_bwamem2
output_lacks other-dir-again 'NOTE: this run reads the BAM'
goes back-to-aligned
# without a sample name in either BAM nothing says whose it is
printf 'no header\n' | gzip -nc > "$B"; printf 'a third VCF\n' > "$V"; goes no-name
printf 'no header, other reads\n' | gzip -nc > "$B2"
stops other-dir-no-name ALIGN_DIR=aligned_bwamem2
goes other-dir-no-name-same ALIGN_DIR=aligned_bwamem2 SAME_PERSON=true

# INPUT=fastq aligns into aligned/, whatever ALIGN_DIR names, so the record names that BAM and not the other one
mkdir "${CASE_WORK}/calls"
cat > "${CASE_WORK}/calls/nextflow" <<NF
#!/usr/bin/env bash
[ "\${1:-}" = -version ] || { cp "${CASE_WORK}/A.bam" "$B"; echo bai > "${B}.bai"; echo "calls of the reads" > "$V"; echo index > "${V}.tbi"; }
exec "$(command -v nextflow)" "\$@"
NF
chmod +x "${CASE_WORK}/calls/nextflow"
other_dir bob 'reads of input B'
goes reads-again INPUT=fastq ALIGN_DIR=aligned_bwamem2 PATH="${CASE_WORK}/calls:${PATH}"
[ "$(awk -F'\t' '$1 == "bam" { print $6, $7 }' "$R")" = "s1 aligned" ] || fail "the record does not name the BAM the run made: $(grep ^bam "$R")"
stops reads-again-other-name ALIGN_DIR=aligned_bwamem2
output_has reads-again-other-name "now 'bob'; it was 's1'"
