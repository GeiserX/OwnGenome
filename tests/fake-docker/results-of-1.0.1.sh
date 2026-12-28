#!/usr/bin/env bash
# The first run of the alternative callers (03a-03d) on a result folder the
# release 1.0.1 left behind. The scripts of its tag
# (tests/fixtures/results-1.0.1) make the folder here, with the fake docker,
# and the steps of this checkout run on it. 1.0.1 did not record the content
# of the reference, and calling again takes hours. So:
# - with nothing changed, every caller keeps its result, starts no container
#   and says that the inputs are unknown, in this run and in the next one;
# - what the file can prove is checked: another contig length, one contig
#   more, another reference name, another sample, another BAM, a reference
#   newer than the result, other pseudoautosomal regions for a male sample.
#   Any of these calls again;
# - a copied folder, whose files all have new times, is kept;
# - a reference changed after that run calls again, and the note is gone;
# - the command in the note makes that step again and leaves the others, run
#   by hand or under run-all.sh, which shows the note too.
# Step 16b, which takes minutes, measures again and says why.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

# shellcheck source=../fixtures/results-1.0.1/folder.sh
. "${REPO_ROOT}/tests/fixtures/results-1.0.1/folder.sh"

NOTE='^NOTE: kept, inputs unknown: step 03'
# kept NAME / again NAME WHY: the four callers on the folder as it is now.
kept() {
  local i n
  for i in 0 1 2 3; do
    n="$1-${CALLERS[i]%%-*}"
    : > "$FAKE_DOCKER_LOG"
    run_expect 0 "$n" "${SCRIPTS}/${CALLERS[i]}.sh" sample1 "$SEX"
    ! ran '^run ' || fail "$n: a container ran"
    output_has "$n" "$NOTE"
  done
}
again() {
  local i n
  for i in 0 1 2 3; do
    n="$1-${CALLERS[i]%%-*}"
    : > "$FAKE_DOCKER_LOG"
    run_expect 0 "$n" "${SCRIPTS}/${CALLERS[i]}.sh" sample1 "$SEX"
    ran "${CALLS[i]}" || fail "$n: the result of 1.0.1 was kept"
    output_lacks "$n" "$NOTE"
    output_has "$n" "$2"
    # A real run leaves a record without the mark.
    ! grep -q 'inputs unknown' "${S1}/${FOLDERS[i]}/sample1.run" || fail "$n: the new result is marked as unknown"
  done
}
# edit SED: change every VCF's header, and keep the files' times.
edit() {
  local v
  for v in "${VCFS[@]}"; do
    touch -r "${S1}/${v}" "${CASE_WORK}/time"
    { gzip -cd "${S1}/${v}" | sed "$1" | gzip -nc; tail -c 28 "${S1}/${v}"; } > "${CASE_WORK}/edited"
    cat "${CASE_WORK}/edited" > "${S1}/${v}"
    touch -r "${CASE_WORK}/time" "${S1}/${v}"
  done
}

kept same
kept next
# After the upgrade the reference is known: its first byte, size and time kept.
touch -r "${REF}.fasta" "${CASE_WORK}/time"
printf '>' | dd of="${REF}.fasta" bs=1 conv=notrunc 2> /dev/null
touch -r "${CASE_WORK}/time" "${REF}.fasta"
again later-reference '.'

restore
sed 's/^chr1\t248956422/chr1\t248956421/' "${REF}.fasta.fai" > "${CASE_WORK}/fai"; cat "${CASE_WORK}/fai" > "${REF}.fasta.fai"
again length 'its header has chr1 with 248956422 bases, the reference in use has 248956421'
restore
printf 'chr2\t1000\t480000000\t60\t61\n' >> "${REF}.fasta.fai"
again more-contigs 'the reference in use has the contig chr2, which its header does not have'
restore
edit '/^##\(reference\|GATKCommandLine\)/s/GRCh38_no_alt_analysis_set/hg38/'
again reference-name 'its header names another reference file'
restore
edit '/^#CHROM/s/sample1$/another/'
again sample 'it holds another sample than the BAM'
restore
touch -r "$BAM" "${CASE_WORK}/time"
printf 'BAM\001\100\000\000\000@HD\tVN:1.6\n@RG\tID:lane9\tSM:sample1\tPL:ILLUMINA\n' | gzip -nc > "$BAM"
touch -r "${CASE_WORK}/time" "$BAM"
again bam 'the BAM is not the one it was called from'
restore
touch -d '+1 hour' "${REF}.fasta" 2> /dev/null || touch -A 010000 "${REF}.fasta"
again newer-reference 'the reference is newer than it'
restore
find "$G" -type f -exec touch -t 203001010000 {} +
kept copied

# The pseudoautosomal regions of 1.0.0 and 1.0.1 are the ones the step knows,
# and other ones call a male sample again.
. "${SCRIPTS}/lib/common.sh"
# shellcheck source=../../scripts/lib/kept-result.sh
. "${SCRIPTS}/lib/kept-result.sh"
released_asset par_grch38.bed "${OLD}/assets/par_grch38.bed" || fail "assets/released_assets.tsv does not have the pseudoautosomal regions of 1.0.1"
OTHER="${CASE_WORK}/checkout"
mkdir -p "$OTHER"
cp -R "${REPO_ROOT}/scripts" "${REPO_ROOT}/versions.env" "$OTHER/"
cp -R "${REPO_ROOT}/assets" "${REPO_ROOT}/bin" "$OTHER/"
printf 'chrX\t10000\t2781478\n' > "${OTHER}/assets/par_grch38.bed"
restore
: > "$FAKE_DOCKER_LOG"
run_expect 0 par "${OTHER}/scripts/03a-gatk-haplotypecaller.sh" sample1 male
ran "${CALLS[0]}" || fail "par: a result cut at other pseudoautosomal regions was kept"
output_has par 'the pseudoautosomal regions .* are not those of 1.0'

# The note's command, by hand: this step again, no other.
restore
kept by-hand
cmd=$(sed -n 's/^NOTE: kept.*(it can take hours): //p' "${CASE_WORK}/by-hand-03b.out")
[ -n "$cmd" ] || fail "the note of 03b has no command"
: > "$FAKE_DOCKER_LOG"
run_expect 0 command env -u GENOME_DIR bash -c "$cmd"
ran "${CALLS[1]}" || fail "the command did not make 03b again"
for i in 0 2 3; do
  ! ran "${CALLS[i]}" || fail "the command of 03b also ran ${CALLERS[i]}"
  grep -q 'inputs unknown' "${S1}/${FOLDERS[i]}/sample1.run" || fail "${CALLERS[i]} lost its mark"
done
run_expect 0 after-command "${SCRIPTS}/03b-freebayes.sh" sample1 male
output_lacks after-command "$NOTE"

# Under run-all.sh: both notes are on the screen, and the command in one of
# them is this run again, with only that caller called.
restore
: > "$FAKE_DOCKER_LOG"
run_rc run-all env SKIP_VALIDATION=true EXTRA_CALLERS=gatk,freebayes "${SCRIPTS}/run-all.sh" sample1 male
output_has run-all '^  NOTE: kept, inputs unknown: step 03a '
output_has run-all '^  NOTE: kept, inputs unknown: step 03b '
for i in 0 1; do ! ran "${CALLS[i]}" || fail "run-all.sh called again"; done
cmd=$(sed -n 's/^  NOTE: kept.*step 03a .*(it can take hours): //p' "${CASE_WORK}/run-all.out")
[[ "$cmd" == *run-all.sh* ]] || fail "the note under run-all.sh does not name its command: ${cmd}"
: > "$FAKE_DOCKER_LOG"
run_rc run-all-again bash -c "$cmd"
ran "${CALLS[0]}" || fail "the command did not make 03a again"
! ran "${CALLS[1]}" || fail "the command of 03a also ran 03b"
output_lacks run-all-again 'inputs unknown: step 03a '
output_has run-all-again 'inputs unknown: step 03b '

# 03d for a female sample: 1.0.1 called chrY, this release does not.
restore
rm -rf "${S1}/vcf_octopus"
run_expect 0 old-female "${OLD}/scripts/03d-octopus.sh" sample1 female
: > "$FAKE_DOCKER_LOG"
run_expect 0 female "${SCRIPTS}/03d-octopus.sh" sample1 female
ran "${CALLS[3]}" || fail "female: the calls of 1.0.1 on chrY were kept"
output_has female 'For a female sample this release leaves chrY out'

# 16b takes minutes: it measures again, and says why.
restore
: > "$FAKE_DOCKER_LOG"
run_expect 0 mosdepth "${SCRIPTS}/16b-mosdepth.sh" sample1
ran ' mosdepth ' || fail "16b kept a coverage with no record of its BAM"
output_has mosdepth '^Measuring again \(a few minutes\): .* has no record of its BAM'

echo "Results of 1.0.1 are kept with a note, called again when the file shows a difference, and made again by the note's command."
