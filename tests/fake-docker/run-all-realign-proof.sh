#!/usr/bin/env bash
# What run-all.sh ties to a recovered alignment: linked inputs and published calls, a failed optional step,
# an interrupted reuse, and a CRAM in the place of the BAM the calls were made from.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
export GENOME_DIR="$CASE_WORK/genome" SKIP_VALIDATION=true
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
use_output_hook
launch=$SCRIPTS/run-all.sh
calls() { grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG" || true; }
header() { printf '@HD\tVN:1.6\n@RG\tID:1\tSM:%s\n%s\n' "$1" "$2"; }
vendor() {
  id=$1
  sample=$GENOME_DIR/$id
  bam=$sample/aligned/${id}_sorted.bam
  cram=${bam%.bam}.cram
  sheet=$sample/nextflow/samplesheet.csv
  proof=$sample/nextflow/realigned-calls.tsv
  mkdir -p "$sample/aligned"
  header "$id" vendor | gzip -nc > "$bam"
  echo index > "$bam.bai"
}
# A CRAM here is its header as text, which samtools prints.
cat > "$CASE_WORK/samtools" <<'SH'
#!/usr/bin/env bash
set -eu
[[ ${*:2} == 'samtools view -H /source/input.cram' ]] || exec "$CASE_WORK/hook-outputs" "$@"
. "$CASE_WORK/host-path.sh"
cat "$(host_path /source/input.cram)"
SH
# A pipeline that ended well, though it ignored a failure of Delly.
mkdir "$CASE_WORK/optional"
cat > "$CASE_WORK/optional/nextflow" <<SH
#!/usr/bin/env bash
"$(command -v nextflow)" "\$@" || exit
[ "\${1:-}" = run ] || exit 0
awk -F'\t' -v OFS='\t' '\$1 == "DELLY" {\$2 = 0; \$5 = 1} {print}' process_status.tsv > status.new
mv status.new process_status.tsv
printf 'process\tstatus\nDELLY\tignored\n' > failed_tasks.tsv
SH
chmod +x "$CASE_WORK/samtools" "$CASE_WORK/optional/nextflow"
export FAKE_DOCKER_RUN_HOOK="$CASE_WORK/samtools"

# --- symbolic links as the publish mode ------------------------------------------------
vendor published
n=$(calls)
checked=(env -u SKIP_VALIDATION INPUT=bam)
run_expect 2 link-recover "${checked[@]}" FAKE_CLASSIFY=recover "$launch" "$id" male --publish_dir_mode=copy --publish_dir_mode=rellink
output_has link-recover 'publish_dir_mode rellink .*recovered alignment'
run_expect 2 link-deferred env INPUT=bam "$launch" "$id" male --publish_dir_mode symlink
output_has link-deferred 'has not checked whether the alignment matches'
[ "$(calls)" = "$n" ] || fail "started a recovery whose calls cannot be tied to it"
run_expect 0 link-match "${checked[@]}" "$launch" "$id" male --publish_dir_mode symlink
[ "$(calls)" = "$((n + 1))" ] || fail "a matching alignment needs no such stop"

# The receipt hashes the reference. No need for a sparse 3 GB fixture from here on.
printf '>chr1\nA\n' > "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"

# --- an optional step that failed --------------------------------------------------------
vendor optional
run_expect 1 optional env "PATH=$CASE_WORK/optional:$PATH" FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
grep -qx $'step\t19\tfailed' "$sample/logs/run_status.tsv" || fail "the failure of step 19 is not reported"
output_lacks optional 'cannot bind the recovered alignment'
[ -s "$proof" ] || fail "a failed optional step took the proof of the calls away"
run_expect 0 optional-again env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has optional-again 'Using verified calls from'

# --- a reuse that was cut off ----------------------------------------------------------
grep -q '/aligned/realigned/' "$sheet" || fail "did not submit the verified BAM"
cut_off() { echo 'Nextflow run old may have left incomplete outputs. Rerun without -resume.' > "$sample/.owngenome-incomplete"; }
cut_off
cp "$sheet" "$CASE_WORK/sheet"
run_expect 0 cut-off env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has cut-off 'Using verified calls from .*'
cmp "$sheet" "$CASE_WORK/sheet" || fail "the restart changed the input"
[ ! -e "$sample/.owngenome-incomplete" ] || fail "the restart left the mark"
cut_off
n=$(calls)
cp "$bam" "$CASE_WORK/original"
header "$id" replaced | gzip -nc > "$bam"
run_expect 1 cut-off-changed env SAME_PERSON=true "$launch" "$id" male
output_has cut-off-changed 'unverified alignment'
mv "$CASE_WORK/original" "$bam"
mv "$proof" "$proof.away"
run_expect 2 cut-off-no-proof "$launch" "$id" male
output_has cut-off-no-proof 'No original inputs'
[ "$(calls)" = "$n" ] || fail "restarted without a proof that holds"

# --- a linked input ----------------------------------------------------------------------
vendor linked
mkdir "$CASE_WORK/store"
mv "$bam" "$CASE_WORK/store/reads.bam"
mv "$bam.bai" "$CASE_WORK/store/reads.bai"
ln -s "$CASE_WORK/store/reads.bam" "$bam"
ln -s "$CASE_WORK/store/reads.bai" "$bam.bai"
run_expect 0 linked env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
[ -s "$proof" ] || fail "no proof for a linked input"
run_expect 0 linked-again env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has linked-again 'Using verified calls from'
n=$(calls)
# What the run made must be files, also with the right bytes behind the link.
mv "$sample/vcf/$id.vcf.gz.tbi" "$CASE_WORK/store/calls.tbi"
ln -s "$CASE_WORK/store/calls.tbi" "$sample/vcf/$id.vcf.gz.tbi"
run_expect 1 linked-calls "$launch" "$id" male
output_has linked-calls 'unverified alignment'
rm "$sample/vcf/$id.vcf.gz.tbi"
mv "$CASE_WORK/store/calls.tbi" "$sample/vcf/$id.vcf.gz.tbi"
echo changed >> "$CASE_WORK/store/reads.bai"
run_expect 1 linked-changed env SAME_PERSON=true "$launch" "$id" male
output_has linked-changed 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "used calls whose files changed"

# --- a CRAM in the place of the BAM, and the reverse ---------------------------------------
vendor format
seed_sample "$GENOME_DIR" "$id"
header "$id" vendor | gzip -nc > "$bam"
run_expect 0 format "$launch" "$id" male
grep -q $'^bam\t' "$sample/nextflow/called_from.tsv" || fail "no record of the BAM"
mkdir "$CASE_WORK/bam"
mv "$bam" "$bam.bai" "$CASE_WORK/bam"
echo index > "$cram.crai"
n=$(calls)
header other converted > "$cram"
for same in false true; do
  run_expect 2 "other-cram-$same" env SAME_PERSON="$same" FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
  output_has "other-cram-$same" "sample name in the CRAM is now 'other'; it was 'format'"
done
header "$id" converted > "$cram"
run_expect 2 same-cram env FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
output_has same-cram 'SAME_PERSON=true'
[ "$(calls)" = "$n" ] || fail "took another alignment for the one of the calls"
run_expect 0 converted env SAME_PERSON=true FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
grep -q $'^cram\t.*\tformat\taligned$' "$sample/nextflow/called_from.tsv" || fail "no sample name for the CRAM"
run_expect 0 converted-again env FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
rm "$cram" "$cram.crai"
mv "$CASE_WORK/bam/"* "$sample/aligned/"
header other vendor | gzip -nc > "$bam"
run_expect 2 other-bam env SAME_PERSON=true "$launch" "$id" male
output_has other-bam "sample name in the BAM is now 'other'; it was 'format'"
echo "Recovered calls: links, optional failures, a restart and a change of format passed"
