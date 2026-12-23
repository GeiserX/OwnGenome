#!/usr/bin/env bash
# run-all.sh with INPUT=auto uses the calls that are there again. When the BAM or
# the reads beside them are another file, the run must stop before Nextflow, or
# the calls do not belong to them.
#   - with the record nextflow/called_from.tsv: by size, partial checksum and the
#     sample name in the BAM header, whatever the file time;
#   - without it (a folder of an earlier version): a BAM or reads that came after
#     the last run ended, beside a VCF that did not;
#   - SAME_PERSON=true goes on and records the file, but not with another name;
#   - no stop: nothing changed; chmod, chown or touch of the same file with a
#     record; the VCF replaced too; INPUT=bam; a folder whose files all changed.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/other-input.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/other-input.sh"

# --- with the record -----------------------------------------------------------------
goes first
[ -s "$R" ] || fail "the run wrote no nextflow/called_from.tsv"
goes again
output_lacks again 'NOTE: no record of the files'
chmod 640 "$B"; touch "$B" "${S}/fastq/s1_R1.fastq.gz"
goes same-file-touched
bam s1 'reads of input B'
stops other-bam
output_has other-bam 's1_sorted\.bam'
output_has other-bam 'SAME_PERSON=true'
stops other-bam-again
goes same-person SAME_PERSON=true
goes same-person-after
bam other 'reads of input C'
stops other-name
output_has other-name "now 'other'; it was 's1'"
stops other-name-forced SAME_PERSON=true
goes called-again INPUT=bam
goes called-again-after
cp -p "${CASE_WORK}/A.bam" "$B"; printf 'another VCF\n' > "$V"; printf 'its index\n' > "${V}.tbi"
goes both-replaced
printf 'reads B\n' > "${S}/fastq/s1_R1.fastq.gz"; touch -t 202001010000 "${S}/fastq/s1_R1.fastq.gz"
stops other-reads
output_has other-reads 's1_R1\.fastq\.gz'
goes other-reads-same SAME_PERSON=true

# --- a folder of an earlier version: no record -----------------------------------------
# old_folder: what a run of an earlier version leaves, ended now
old_folder() { rm -f "$R"; ended; }
old_folder
goes old-folder
output_lacks old-folder 'not checked'
output_lacks old-folder 'ERROR'
[ -s "$R" ] || fail "the run in a folder of an earlier version wrote no record"
old_folder
bam s1 'reads of input B'
stops old-folder-other-bam
output_has old-folder-other-bam "the sample name in s1_sorted\.bam is 's1'"
goes old-folder-same-person SAME_PERSON=true
goes old-folder-same-person-after
old_folder
printf 'reads A\n' > "${S}/fastq/s1_R1.fastq.gz"
stops old-folder-other-reads
# A chmod of the whole folder changes the time of every file: nothing can be told.
chmod -R u+rwX,go-w "$S"; chmod 600 "$V"
goes old-folder-all-changed
output_has old-folder-all-changed 'not checked'

# --- the files change while the run goes on, or the VCF alone is another file ---------------
rm -rf "${S:?}/nextflow" "${S}/logs"; cp -p "${CASE_WORK}/A.bam" "$B"
goes start-again
# The calls are of the BAM the run started with, so the record keeps that one and the next run stops.
mkdir "${CASE_WORK}/calls"
bam s1 'reads of input B'; mv "$B" "${CASE_WORK}/B.bam"; cp -p "${CASE_WORK}/A.bam" "$B"
cat > "${CASE_WORK}/calls/nextflow" <<NF
#!/usr/bin/env bash
[ "\${1:-}" = -version ] || { cp "${CASE_WORK}/B.bam" "$B"; [ -f "$V" ] || { echo "calls of input A" > "$V"; echo index > "${V}.tbi"; }; }
exec "$(command -v nextflow)" "\$@"
NF
chmod +x "${CASE_WORK}/calls/nextflow"
goes changed-in-the-run INPUT=bam PATH="${CASE_WORK}/calls:${PATH}"
output_has changed-in-the-run 'NOTE: .* changed while the run went on'
stops changed-in-the-run-after
output_has changed-in-the-run-after 's1_sorted\.bam'
cp -p "${CASE_WORK}/A.bam" "$B"
goes changed-in-an-auto-run PATH="${CASE_WORK}/calls:${PATH}"
stops changed-in-an-auto-run-after
goes changed-same-person SAME_PERSON=true
output_lacks changed-same-person 'changed while the run went on|not checked'
printf 'a VCF from elsewhere\n' > "$V"
goes other-vcf
output_has other-vcf 'NOTE: the VCF is another file .*not checked'
goes other-vcf-after   # the record keeps that nobody checked it, until the calls are made again
output_has other-vcf-after 'NOTE: nothing says which BAM .*not checked'
bam s1 'reads of input C'
stops other-vcf-other-bam
cp "$B" "${CASE_WORK}/B.bam"
goes other-vcf-called-again INPUT=bam PATH="${CASE_WORK}/calls:${PATH}"
goes other-vcf-settled
output_lacks other-vcf-settled 'not checked'
