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
header_nosm() { printf '@HD\tVN:1.6\n@RG\tID:1\n%s\n' "$1"; }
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
if [ -n "${FAKE_SAMTOOLS_H_FAIL:-}" ]; then printf '@HD\tVN:1.6\n@RG\tID:1\tSM:partial\n'; exit 1; fi
cat "$(host_path /source/input.cram)"
SH
# A pipeline that ended well, though it ignored a failure of Delly (or of IGNORED).
mkdir "$CASE_WORK/optional"
cat > "$CASE_WORK/optional/nextflow" <<SH
#!/usr/bin/env bash
"$(command -v nextflow)" "\$@" || exit
[ "\${1:-}" = run ] || exit 0
awk -F'\t' -v OFS='\t' -v p="\${IGNORED:-DELLY}" '\$1 == p {\$2 = 0; \$5 = 1} {print}' process_status.tsv > status.new
mv status.new process_status.tsv
printf 'process\tstatus\n%s\tignored\n' "\${IGNORED:-DELLY}" > failed_tasks.tsv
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

# --- recovery retry with proven calls from the same generation ----------------------------
sha() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | awk '{print $1}'
  else shasum -a 256 "$1" | awk '{print $1}'; fi
}
seed_proven_recovery_calls() {
  local target=${1:-$sample}
  local key gen gen_dir bam_sha bai_sha cnt_sha man_sha src_sha f
  key=$(printf '%064d' 1)
  gen=g.12345678
  gen_dir=$target/aligned/realigned/$key/$gen
  mkdir -p "$gen_dir" "$target/vcf"
  printf 'recovered-bam\n' > "$gen_dir/${id}_sorted.bam"
  printf 'recovered-bai\n' > "$gen_dir/${id}_sorted.bam.bai"
  printf 'read_count_check\tok\n' > "$gen_dir/${id}_read_count.tsv"
  bam_sha=$(sha "$gen_dir/${id}_sorted.bam")
  bai_sha=$(sha "$gen_dir/${id}_sorted.bam.bai")
  cnt_sha=$(sha "$gen_dir/${id}_read_count.tsv")
  printf '{"version":1,"key":"%s","sample":"%s","aligner":"minimap2","index":"%s","bam":"%s","bai":"%s","counts":"%s"}\n' \
    "$key" "$id" "$key" "$bam_sha" "$bai_sha" "$cnt_sha" > "$gen_dir/manifest.json"
  man_sha=$(sha "$gen_dir/manifest.json")
  printf '%s\t%s\t%s\n' "$gen" "$man_sha" "$key" > "$target/aligned/realigned/$key/.pending-$gen"
  for f in "${id}.vcf.gz" "${id}.vcf.gz.tbi" "${id}.g.vcf.gz" "${id}.g.vcf.gz.tbi" "${id}.g.vcf.gz.pair.tsv"; do
    printf 'call-%s\n' "$f" > "$target/vcf/$f"
  done
  src_sha=$(sha "$bam")
  {
    printf 'v1\t%s\t%s\t%s\t%s\t%s\n' "$key" "$gen" "$bam_sha" "$bai_sha" "$src_sha"
    for f in "${id}.vcf.gz" "${id}.vcf.gz.tbi" "${id}.g.vcf.gz" "${id}.g.vcf.gz.tbi" "${id}.g.vcf.gz.pair.tsv"; do
      printf '%s\t%s\n' "$f" "$(sha "$target/vcf/$f")"
    done
  } > "$target/aligned/realigned/$key/.calls-$gen.tsv"
}
vendor retrycall
seed_proven_recovery_calls
run_expect 0 retry-proven-bam env -u SKIP_VALIDATION FAKE_CLASSIFY=recover FAKE_ALIGNMENT_ROUTE=hit INPUT=bam "$launch" "$id" male
[ ! -d "$sample/vcf/previous" ] || fail "moved proven recovery calls aside"
rm -f "$proof" "$sheet"
vendor retryauto
seed_proven_recovery_calls
run_expect 0 retry-proven-auto env -u SKIP_VALIDATION FAKE_CLASSIFY=recover FAKE_ALIGNMENT_ROUTE=hit "$launch" "$id" male
awk -F, 'NR == 2 { exit !($4 != "" && $6 == "") }' "$sheet" || fail "auto retry with proven recovery calls kept VCF column in samplesheet"
vendor retrybad
seed_proven_recovery_calls
n=$(calls)
cp "$sample/vcf/$id.vcf.gz" "$CASE_WORK/retrybad.vcf.gz"
printf 'tampered' >> "$sample/vcf/$id.vcf.gz"
run_expect 1 retry-tampered env -u SKIP_VALIDATION FAKE_CLASSIFY=recover INPUT=bam "$launch" "$id" male
output_has retry-tampered 'unverified alignment'
mv "$CASE_WORK/retrybad.vcf.gz" "$sample/vcf/$id.vcf.gz"
printf 'extra\n' > "$sample/vcf/stray.vcf.gz"
run_expect 1 retry-extra env -u SKIP_VALIDATION FAKE_CLASSIFY=recover INPUT=bam "$launch" "$id" male
output_has retry-extra 'unverified alignment'
rm -f "$sample/vcf/stray.vcf.gz"
header "$id" swapped | gzip -nc > "$bam"
run_expect 1 retry-swapped env -u SKIP_VALIDATION FAKE_CLASSIFY=recover INPUT=bam "$launch" "$id" male
output_has retry-swapped 'unverified alignment'
vendor retryvendor
mkdir -p "$sample/vcf"
printf 'vendor-vcf\n' > "$sample/vcf/$id.vcf.gz"
printf 'vendor-tbi\n' > "$sample/vcf/$id.vcf.gz.tbi"
run_expect 1 retry-unrelated env -u SKIP_VALIDATION FAKE_CLASSIFY=recover INPUT=bam "$launch" "$id" male
output_has retry-unrelated 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "launched recovery with tampered, extra, swapped or unrelated calls"

# A separate --outdir holding proven calls for the same BAM must never clear a primary vendor VCF.
vendor tworoot
mkdir -p "$sample/vcf"
printf 'primary-vendor-vcf\n' > "$sample/vcf/$id.vcf.gz"
printf 'primary-vendor-tbi\n' > "$sample/vcf/$id.vcf.gz.tbi"
other_out=$CASE_WORK/other-outdir
seed_proven_recovery_calls "$other_out/$id"
n=$(calls)
run_expect 1 retry-two-root env -u SKIP_VALIDATION FAKE_CLASSIFY=recover FAKE_ALIGNMENT_ROUTE=hit "$launch" "$id" male --outdir "$other_out"
output_has retry-two-root 'unverified alignment'
[ ! -e "$sheet" ] || fail "two-root refusal created a samplesheet"
[ "$(cat "$sample/vcf/$id.vcf.gz")" = primary-vendor-vcf ] || fail "two-root refusal modified the primary VCF"
[ "$(calls)" = "$n" ] || fail "two-root refusal launched Nextflow"

# The receipt hashes the reference. No need for a sparse 3 GB fixture from here on.
printf '>chr1\nA\n' > "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"

# --- an optional step that failed --------------------------------------------------------
# The follow-up scripts read the alignment, so only a failure of step 02 stops them.
vendor followup
run_expect 1 followup env "PATH=$CASE_WORK/optional:$PATH" TIDDIT=true FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
grep -qx $'step\t02\tok' "$sample/logs/run_status.tsv" || fail "step 02 did not finish"
output_has followup '^\[04a-tiddit\] log: '
# With another --outdir no proof is issued here, so the result of step 02 alone stops them.
vendor nofollowup
run_expect 1 nofollowup env TIDDIT=true FAKE_ALIGNMENT_ROUTE=miss FAKE_ROUTE_ERROR=VERIFY_REALIGN "$launch" "$id" male --outdir "$CASE_WORK/nofollowup-results"
grep -qx $'step\t02\tnot finished' "$sample/logs/run_status.tsv" || fail "step 02 counts as finished without its check"
compgen -G "$sample/aligned/realigned/*/*/${id}_sorted.bam.bai" >/dev/null || fail "the recovered pair was not imported"
output_lacks nofollowup 'alignment route|cannot bind|private alignment'
output_lacks nofollowup '^\[04a-tiddit\] log: '
# From reads: an alignment that failed, or that no table shows, leaves the BAM of an earlier run.
vendor reads
mkdir -p "$sample/fastq"
for r in R1 R2; do printf 'placeholder\n' > "$sample/fastq/${id}_$r.fastq.gz"; done
from_reads=(env INPUT=fastq TIDDIT=true "PATH=$CASE_WORK/optional:$PATH")
run_expect 1 reads-delly "${from_reads[@]}" "$launch" "$id" male --outdir "$CASE_WORK/reads-results"
grep -qx $'step\t02\tok' "$sample/logs/run_status.tsv" || fail "step 02 from reads did not finish"
output_has reads-delly '^\[04a-tiddit\] log: '
run_expect 1 reads-align "${from_reads[@]}" IGNORED=ALIGN_MINIMAP2 "$launch" "$id" male --outdir "$CASE_WORK/reads-results"
grep -qx $'step\t02\tfailed' "$sample/logs/run_status.tsv" || fail "the failure of step 02 is not reported"
output_lacks reads-align '^\[04a-tiddit\] log: '
run_expect 1 reads-no-table env INPUT=fastq TIDDIT=true FAKE_NEXTFLOW_NO_TABLE=1 "$launch" "$id" male --outdir "$CASE_WORK/reads-results"
grep -qx $'step\t02\tnot finished' "$sample/logs/run_status.tsv" || fail "step 02 counts as finished without a table"
output_lacks reads-no-table '^\[04a-tiddit\] log: '
[ -s "$bam" ] || fail "the BAM of the earlier run is gone"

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
# Replacing the entire vcf directory with a symlink must also be refused.
mv "$sample/vcf" "$CASE_WORK/store/vcf_dir"
ln -s "$CASE_WORK/store/vcf_dir" "$sample/vcf"
run_expect 1 linked-vcf-dir "$launch" "$id" male
output_has linked-vcf-dir 'unverified alignment'
rm "$sample/vcf"
mv "$CASE_WORK/store/vcf_dir" "$sample/vcf"
# Moving the whole sample directory behind a symlink must also be refused before Nextflow starts.
mv "$sample" "$CASE_WORK/store/sample_dir"
ln -s "$CASE_WORK/store/sample_dir" "$sample"
n=$(calls)
run_expect 1 linked-sample-dir "$launch" "$id" male
output_has linked-sample-dir 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused calls through a symlinked sample directory"
rm "$sample"
mv "$CASE_WORK/store/sample_dir" "$sample"
# Aligner binding: explicit minimap2 matches unset default, switching to bwamem2 refuses.
run_expect 0 linked-explicit-minimap2 env REALIGN_ALIGNER=minimap2 FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has linked-explicit-minimap2 'Using verified calls from'
# Execution-only resource and resume options (both separated and = forms) must not invalidate a completed recovery proof.
run_expect 0 linked-max-cpus env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male --max_cpus 4 --max_memory 8.GB --max_time 12.h
output_has linked-max-cpus 'Using verified calls from'
run_expect 0 linked-eq-and-resume env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male --max_cpus=4 --max_memory=8.GB --max_time=12.h -resume=abc
output_has linked-eq-and-resume 'Using verified calls from'
# Changing calling/recovery policy options must still invalidate the proof.
n=$(calls)
run_expect 1 linked-change-model env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male --model_type WES
output_has linked-change-model 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused WGS recovery calls with --model_type WES"
n=$(calls)
run_expect 1 linked-switch-bwamem2 env REALIGN_ALIGNER=bwamem2 FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has linked-switch-bwamem2 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused minimap2 calls after switching to bwamem2"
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
# --- aligner binding reverse direction (bwamem2 -> unset / minimap2) ----------------------
vendor bwaalign
run_expect 0 bwaalign-init env REALIGN_ALIGNER=bwamem2 FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
[ -s "$proof" ] || fail "no proof for bwamem2 recovery"
run_expect 0 bwaalign-same env REALIGN_ALIGNER=bwamem2 FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has bwaalign-same 'Using verified calls from'
n=$(calls)
run_expect 1 bwaalign-to-unset env -u REALIGN_ALIGNER FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has bwaalign-to-unset 'unverified alignment'
run_expect 1 bwaalign-to-minimap2 env REALIGN_ALIGNER=minimap2 FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has bwaalign-to-minimap2 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused bwamem2 calls after switching to minimap2"

# --- format change with missing sample names or failed header extraction -----------------
vendor nosmbam
seed_sample "$GENOME_DIR" "$id"
header_nosm vendor | gzip -nc > "$bam"
run_expect 0 nosm-bam-init "$launch" "$id" male
grep -q $'^bam\t.*\t-\taligned$' "$sample/nextflow/called_from.tsv" || fail "expected placeholder SM for nameless BAM"
rm "$bam" "$bam.bai"
header_nosm converted > "$cram"
echo index > "$cram.crai"
n=$(calls)
run_expect 2 nosm-bam-to-cram env SAME_PERSON=true FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
output_has nosm-bam-to-cram 'known, matching sample name'
[ "$(calls)" = "$n" ] || fail "accepted nameless BAM->CRAM switch under SAME_PERSON=true"

vendor nosmcram
seed_sample "$GENOME_DIR" "$id"
rm "$bam" "$bam.bai"
header_nosm vendor > "$cram"
echo index > "$cram.crai"
run_expect 0 nosm-cram-init env FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
grep -q $'^cram\t.*\t-\taligned$' "$sample/nextflow/called_from.tsv" || fail "expected placeholder SM for nameless CRAM"
rm "$cram" "$cram.crai"
header_nosm converted | gzip -nc > "$bam"
echo index > "$bam.bai"
n=$(calls)
run_expect 2 nosm-cram-to-bam env SAME_PERSON=true "$launch" "$id" male
output_has nosm-cram-to-bam 'known, matching sample name'
[ "$(calls)" = "$n" ] || fail "accepted nameless CRAM->BAM switch under SAME_PERSON=true"

# Failed CRAM header extraction must also be refused even if it emits partial output before failing.
vendor failhdr
seed_sample "$GENOME_DIR" "$id"
header partial vendor | gzip -nc > "$bam"
run_expect 0 failhdr-init "$launch" "$id" male
rm "$bam" "$bam.bai"
header partial converted > "$cram"
echo index > "$cram.crai"
n=$(calls)
run_expect 2 failhdr-cram env SAME_PERSON=true FAKE_SAMTOOLS_H_FAIL=1 FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
output_has failhdr-cram 'known, matching sample name'
[ "$(calls)" = "$n" ] || fail "accepted failed CRAM header extraction under SAME_PERSON=true"

# @CO comment containing an embedded @RG SM must not pass as a real @RG SM on format switch.
vendor comsm
seed_sample "$GENOME_DIR" "$id"
header A vendor | gzip -nc > "$bam"
run_expect 0 comsm-init "$launch" "$id" male
rm "$bam" "$bam.bai"
printf '@HD\tVN:1.6\n@RG\tID:current\n@CO\tprevious header @RG\tID:old\tSM:A\n' > "$cram"
echo index > "$cram.crai"
n=$(calls)
run_expect 2 comsm-cram env SAME_PERSON=true FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
output_has comsm-cram 'known, matching sample name'
[ "$(calls)" = "$n" ] || fail "accepted @CO-embedded @RG SM on BAM->CRAM switch"

# A header spanning the 4 MiB boundary (byte 4194304 on A of SM:A2) must read the full SM (A2, not A).
pad_line=$(printf '@CO\t%01000d' 0)
make_boundary_header() {
  local sm=$1 extra=${2:-410} i
  printf '@HD\tVN:1.6\n'
  for ((i = 0; i < 4173; i++)); do printf '%s\n' "$pad_line"; done
  printf '@CO\t%0*d\n' "$extra" 0
  printf '@RG\tID:1\tSM:%s\n' "$sm"
}
vendor bigcram
seed_sample "$GENOME_DIR" "$id"
header A vendor | gzip -nc > "$bam"
run_expect 0 bigcram-init "$launch" "$id" male
rm "$bam" "$bam.bai"
make_boundary_header A2 > "$cram"
echo index > "$cram.crai"
n=$(calls)
run_expect 2 bigcram-boundary env SAME_PERSON=true FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
output_has bigcram-boundary "sample name in the CRAM is now 'A2'; it was 'A'"
[ "$(calls)" = "$n" ] || fail "truncated 4 MiB CRAM header SM:A2 to A"

# Same 4 MiB boundary test on a binary BAM header (BAM\x01 + little-endian l_text + header + n_ref=0).
vendor bigbam
seed_sample "$GENOME_DIR" "$id"
rm "$bam" "$bam.bai"
header A vendor > "$cram"
echo index > "$cram.crai"
run_expect 0 bigbam-init env FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
rm "$cram" "$cram.crai"
make_boundary_header A2 402 > "$CASE_WORK/bigbam.hdr"
hdr_len=$(wc -c < "$CASE_WORK/bigbam.hdr" | tr -d ' ')
b0=$((hdr_len & 255))
b1=$(((hdr_len >> 8) & 255))
b2=$(((hdr_len >> 16) & 255))
b3=$(((hdr_len >> 24) & 255))
len_esc=$(printf '\%03o\%03o\%03o\%03o' "$b0" "$b1" "$b2" "$b3")
{
  printf 'BAM\001%b' "$len_esc"
  cat "$CASE_WORK/bigbam.hdr"
  printf '\000\000\000\000'
} | gzip -nc > "$bam"
echo index > "$bam.bai"
n=$(calls)
run_expect 2 bigbam-boundary env SAME_PERSON=true "$launch" "$id" male
output_has bigbam-boundary "sample name in the BAM is now 'A2'; it was 'A'"
[ "$(calls)" = "$n" ] || fail "truncated 4 MiB BAM header SM:A2 to A"

# Truncated binary BAM header (declared l_text larger than decompressed bytes) must yield unknown SM (-), not partial SM.
vendor truncbam
seed_sample "$GENOME_DIR" "$id"
rm "$bam" "$bam.bai"
header A vendor > "$cram"
echo index > "$cram.crai"
run_expect 0 truncbam-init env FAKE_ALIGNMENT_ROUTE=cram "$launch" "$id" male
rm "$cram" "$cram.crai"
trunc_hdr=$(printf '@HD\tVN:1.6\n@RG\tID:1\tSM:A')
trunc_decl=$(( ${#trunc_hdr} + 32 ))
tb0=$((trunc_decl & 255))
tb1=$(((trunc_decl >> 8) & 255))
tb2=$(((trunc_decl >> 16) & 255))
tb3=$(((trunc_decl >> 24) & 255))
tlen_esc=$(printf '\%03o\%03o\%03o\%03o' "$tb0" "$tb1" "$tb2" "$tb3")
{
  printf 'BAM\001%b' "$tlen_esc"
  printf '%s' "$trunc_hdr"
} | gzip -nc > "$bam"
echo index > "$bam.bai"
n=$(calls)
run_expect 2 truncbam-reject env SAME_PERSON=true "$launch" "$id" male
output_has truncbam-reject 'known, matching sample name'
[ "$(calls)" = "$n" ] || fail "accepted truncated binary BAM header under SAME_PERSON=true"

# Four-x binary BAM header (BAM\x01xxxx = declared length 2021161080) must also yield unknown SM (-), not SM:A.
n=$(calls)
printf 'BAM\001xxxx@HD\tVN:1.6\n@RG\tID:1\tSM:A\n' | gzip -nc > "$bam"
echo index > "$bam.bai"
run_expect 2 xxxxbam-reject env SAME_PERSON=true "$launch" "$id" male
output_has xxxxbam-reject 'known, matching sample name'
[ "$(calls)" = "$n" ] || fail "accepted four-x declared length binary BAM header under SAME_PERSON=true"

# Middle-only source mutation during a run (preserving size, first/last 1 MiB, and header) must refuse proof issuance.
vendor midmut
# Build a >3 MiB valid binary BAM + incompressible gzip payload so input_stamp
# (first 1 MiB + last 1 MiB + size) is unchanged when byte 1100000 is modified mid-run.
mid_hdr=$(header "$id" vendor)
mid_len=${#mid_hdr}
mb0=$((mid_len & 255)); mb1=$(((mid_len >> 8) & 255))
mb2=$(((mid_len >> 16) & 255)); mb3=$(((mid_len >> 24) & 255))
mlen_esc=$(printf '\%03o\%03o\%03o\%03o' "$mb0" "$mb1" "$mb2" "$mb3")
{
  printf 'BAM\001%b' "$mlen_esc"
  printf '%s' "$mid_hdr"
  printf '\000\000\000\000'
} | gzip -nc > "$bam"
dd if=/dev/urandom bs=1048576 count=3 2>/dev/null | gzip -1 -nc >> "$bam"
echo index > "$bam.bai"
mid_size_before=$(wc -c < "$bam" | tr -d ' ')
mid_head_before=$(head -c 1048576 "$bam" | sha /dev/stdin)
mid_tail_before=$(tail -c 1048576 "$bam" | sha /dev/stdin)
mid_sha_before=$(sha "$bam")
run_expect 1 midmut-run env FAKE_ALIGNMENT_ROUTE=miss FAKE_MUTATE_SOURCE_MIDRUN=1 "$launch" "$id" male
output_has midmut-run 'cannot bind the recovered alignment'
[ ! -e "$proof" ] || fail "issued recovery proof after mid-run middle-byte source mutation"
mid_size_after=$(wc -c < "$bam" | tr -d ' ')
mid_head_after=$(head -c 1048576 "$bam" | sha /dev/stdin)
mid_tail_after=$(tail -c 1048576 "$bam" | sha /dev/stdin)
mid_sha_after=$(sha "$bam")
[ "$mid_size_after" = "$mid_size_before" ] || fail "mid-run mutation changed file size"
[ "$mid_head_after" = "$mid_head_before" ] || fail "mid-run mutation changed first 1 MiB"
[ "$mid_tail_after" = "$mid_tail_before" ] || fail "mid-run mutation changed last 1 MiB"
[ "$mid_sha_after" != "$mid_sha_before" ] || fail "mid-run mutation was a no-op (full SHA-256 unchanged)"

# Replacing all five published call files after the recovery receipt was written must refuse proof issuance.
vendor swapcalls
run_expect 1 swapcalls-run env FAKE_ALIGNMENT_ROUTE=miss FAKE_SWAP_CALLS_AFTER_RECEIPT=1 "$launch" "$id" male
output_has swapcalls-run 'cannot bind the recovered alignment'
[ ! -e "$proof" ] || fail "issued recovery proof over swapped published call files"

# Truncated recovery receipt (line 1 only) must refuse both proof issuance and reuse.
vendor truncrec
run_expect 1 truncrec-issue env FAKE_ALIGNMENT_ROUTE=miss FAKE_TRUNCATE_RECEIPT=1 "$launch" "$id" male
output_has truncrec-issue 'cannot bind the recovered alignment'
[ ! -e "$proof" ] || fail "issued recovery proof from truncated 1-line receipt"
vendor truncreuse
run_expect 0 truncreuse-init env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
[ -f "$proof" ] || fail "missing proof before receipt truncation reuse check"
rec_file=$(find "$sample/aligned/realigned" -name '.calls-*.tsv' | head -n 1)
[ -f "$rec_file" ] || fail "missing recovery receipt file"
head -n 1 "$rec_file" > "$rec_file.trunc" && mv -f "$rec_file.trunc" "$rec_file"
n=$(calls)
run_expect 1 truncreuse-reject env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has truncreuse-reject 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused calls with truncated 1-line recovery receipt"

# Ploidy (sex) and capture BED content changes must invalidate recovered WES calls.
vendor wesbind
kit_bed=$CASE_WORK/kit.bed
printf 'chr1\t100\t200\n' > "$kit_bed"
run_expect 0 wesbind-init env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" female --model_type WES --capture_bed "$kit_bed"
[ -f "$proof" ] || fail "missing WES recovery proof"
run_expect 0 wesbind-same env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" female --model_type WES --capture_bed "$kit_bed"
output_has wesbind-same 'Using verified calls from'
n=$(calls)
run_expect 1 wesbind-sex env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male --model_type WES --capture_bed "$kit_bed"
output_has wesbind-sex 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused female WES recovery calls after changing sex to male"
printf 'chr1\t100\t400\n' > "$kit_bed"
n=$(calls)
run_expect 1 wesbind-nobed-reuse env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" female --model_type WES
output_has wesbind-nobed-reuse 'unverified alignment'
output_has wesbind-nobed-reuse 'pass --capture_bed on the command line'
[ "$(calls)" = "$n" ] || fail "reused WES recovery calls without explicit --capture_bed"
n=$(calls)
run_expect 1 wesbind-bed-edit env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" female --model_type WES --capture_bed "$kit_bed"
output_has wesbind-bed-edit 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused WES recovery calls after editing capture BED contents in place"

# Bare -ansi-log must not swallow a following forwarded option in the proof binding.
vendor ansibind
run_expect 0 ansibind-init env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male -ansi-log --minimap2_index=/data/a.mmi
[ -f "$proof" ] || fail "missing proof for bare -ansi-log run"
n=$(calls)
run_expect 1 ansibind-change env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male -ansi-log --minimap2_index=/data/b.mmi
output_has ansibind-change 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "bare -ansi-log hid --minimap2_index change in recovery proof"

# Capture BED mutated mid-run after DeepVariant wrote the receipt must refuse proof issuance.
vendor bedmid
mid_bed=$CASE_WORK/mid-kit.bed
printf 'chr1\t100\t200\n' > "$mid_bed"
bed_sha_before=$(sha "$mid_bed")
run_expect 1 bedmid-run env FAKE_ALIGNMENT_ROUTE=miss FAKE_MUTATE_CAPTURE_BED_MIDRUN="$mid_bed" "$launch" "$id" female --model_type WES --capture_bed "$mid_bed"
output_has bedmid-run 'cannot bind the recovered alignment'
[ ! -e "$proof" ] || fail "issued recovery proof after mid-run capture BED replacement"
[ "$(sha "$mid_bed")" != "$bed_sha_before" ] || fail "mid-run capture BED fixture did not mutate"

# Damaged recovery receipts (embedded NUL byte or missing final LF) must fail both issuance and reuse.
vendor recnul
run_expect 1 recnul-issue env FAKE_ALIGNMENT_ROUTE=miss FAKE_CORRUPT_RECEIPT_NUL=1 "$launch" "$id" male
output_has recnul-issue 'cannot bind the recovered alignment'
[ ! -e "$proof" ] || fail "issued recovery proof from receipt containing embedded NUL byte"
vendor recnolf
run_expect 1 recnolf-issue env FAKE_ALIGNMENT_ROUTE=miss FAKE_CORRUPT_RECEIPT_NOLF=1 "$launch" "$id" male
output_has recnolf-issue 'cannot bind the recovered alignment'
[ ! -e "$proof" ] || fail "issued recovery proof from receipt missing final LF"
vendor recdam
run_expect 0 recdam-init env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
[ -f "$proof" ] || fail "missing proof before damaged-receipt reuse checks"
rec_dam=$(find "$sample/aligned/realigned" -name '.calls-*.tsv' | head -n 1)
cp "$rec_dam" "$CASE_WORK/recdam.orig"
{ head -n 1 "$CASE_WORK/recdam.orig"; tail -n +2 "$CASE_WORK/recdam.orig" | { IFS= read -r rl; printf '%s\000%s\n' "${rl:0:${#rl}-4}" "${rl:${#rl}-4}"; cat; }; } > "$rec_dam"
n=$(calls)
run_expect 1 recdam-nul-reuse env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has recdam-nul-reuse 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused calls with embedded NUL in recovery receipt"
dam_sz=$(wc -c < "$CASE_WORK/recdam.orig" | tr -d ' ')
head -c $((dam_sz - 1)) "$CASE_WORK/recdam.orig" > "$rec_dam"
n=$(calls)
run_expect 1 recdam-nolf-reuse env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has recdam-nolf-reuse 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "reused calls with missing final LF in recovery receipt"

# Bare -N must not swallow a following option, while -N <addr> and -N=<addr> preserve reuse.
vendor noptbind
run_expect 0 noptbind-init env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male -N --minimap2_index=/data/a.mmi
[ -f "$proof" ] || fail "missing proof for bare -N run"
run_expect 0 noptbind-addr env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male -N user@example.com --minimap2_index=/data/a.mmi
output_has noptbind-addr 'Using verified calls from'
run_expect 0 noptbind-eq env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male -N=user --minimap2_index=/data/a.mmi
output_has noptbind-eq 'Using verified calls from'
n=$(calls)
run_expect 1 noptbind-change env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male -N --minimap2_index=/data/b.mmi
output_has noptbind-change 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "bare -N hid --minimap2_index change in recovery proof"

# WES recovery with explicit --model_type WES and no --capture_bed (and no -params-file) must decline proof cleanly.
vendor wesnobed
run_expect 1 wesnobed-run env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" female --model_type WES
output_has wesnobed-run 'pass --capture_bed on the command line'
[ ! -e "$proof" ] || fail "issued WES recovery proof without explicit --capture_bed"

# External Nextflow config / params-file flags must be refused on automatic alignment recovery launch,
# deferred recovery proof issuance, and recovery proof reuse, while normal non-recovery runs stay unaffected.
pf_both=$CASE_WORK/wes-both-params.yml
printf 'model_type: WES\ncapture_bed: %s\n' "$mid_bed" > "$pf_both"
ext_cfg=$CASE_WORK/ext.config
printf 'params.model_type = "WES"\nparams.capture_bed = "%s"\n' "$mid_bed" > "$ext_cfg"

# Fresh reusable recovery proof (built with the small reference before reseeding the large validation fixture)
# proves valid no-config reuse immediately before and after the 8-flag refusal matrix.
vendor extreuse
run_expect 0 extreuse-init env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
[ -f "$proof" ] || fail "missing proof before external-config reuse matrix"
run_expect 0 extreuse-ok-before env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has extreuse-ok-before 'Using verified calls from'
for spec in \
  "pf-sep:-params-file:$pf_both" \
  "pf-eq:-params-file=$pf_both" \
  "c-sep:-c:$ext_cfg" \
  "c-eq:-c=$ext_cfg" \
  "config-sep:-config:$ext_cfg" \
  "config-eq:-config=$ext_cfg" \
  "C-sep:-C:$ext_cfg" \
  "C-eq:-C=$ext_cfg"; do
  lbl=${spec%%:*}
  rest=${spec#*:}
  if [[ $rest == *:* ]]; then
    flag=${rest%%:*} val=${rest#*:}
    ext_args=("$flag" "$val")
  else
    ext_args=("$rest")
  fi
  n=$(calls)
  run_expect 2 "extreuse-${lbl}" env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male "${ext_args[@]}"
  output_has "extreuse-${lbl}" 'cannot be used with automatic alignment recovery'
  output_has "extreuse-${lbl}" 'explicit CLI flags'
  [ "$(calls)" = "$n" ] || fail "launched recovery reuse with ${ext_args[*]}"
done
run_expect 0 extreuse-ok-after env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
output_has extreuse-ok-after 'Using verified calls from'

# Nextflow would read another reference, whose bytes the proof does not hold.
other_ref=$CASE_WORK/other.fasta
cp "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta" "$other_ref"
for form in "--reference $other_ref" "--reference=$other_ref"; do
  read -ra ref_args <<< "$form"
  n=$(calls)
  run_expect 2 extreuse-ref env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male "${ref_args[@]}"
  output_has extreuse-ref '--reference cannot be used with automatic alignment recovery or recovery proof reuse'
  output_has extreuse-ref 'Set REF_FASTA'
  [ "$(calls)" = "$n" ] || fail "launched recovery reuse with $form"
done

# Known deferred recovery retry (INPUT=bam + SKIP_VALIDATION=true + proven recovery calls) must refuse -c before launch.
vendor extretry
seed_proven_recovery_calls "$sample"
n=$(calls)
run_expect 2 extretry-c env INPUT=bam "$launch" "$id" male -c "$ext_cfg"
output_has extretry-c '-c cannot be used with automatic alignment recovery'
output_has extretry-c 'explicit CLI flags'
[ "$(calls)" = "$n" ] || fail "launched known deferred recovery retry with -c"

# Separate --outdir deferred recovery with -params-file must fail before import_pair and leave no imported BAM/BAI in the primary sample.
vendor extout
run_expect 1 extout-pf env FAKE_ALIGNMENT_ROUTE=hit "$launch" "$id" male --outdir "$CASE_WORK/ext-results" -params-file "$pf_both"
output_has extout-pf '-params-file cannot be used with automatic alignment recovery'
output_has extout-pf 'explicit CLI flags'
! compgen -G "$sample/aligned/realigned/*/*/${id}_sorted.bam*" >/dev/null || fail "imported recovered pair into primary sample under separate --outdir with -params-file"

# Defense in depth: primary-root deferred recovery (SKIP_VALIDATION=true) with -params-file must still refuse proof issuance.
vendor extdef
run_expect 1 extdef-pf-both env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" female -params-file "$pf_both"
output_has extdef-pf-both '-params-file cannot be used with automatic alignment recovery'
output_has extdef-pf-both 'explicit CLI flags'
[ ! -e "$proof" ] || fail "issued deferred recovery proof with -params-file"
# The refusal names the fix. The same command again would be refused again.
vendor extdef-ref
run_expect 1 extdef-ref env FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" female --reference "$other_ref"
output_has extdef-ref '--reference cannot be used with automatic alignment recovery. Set REF_FASTA'
output_lacks extdef-ref 'Run the same command again|a part of step 02'
grep -qx $'step\t02\tnot finished' "$sample/logs/run_status.tsv" || fail "a refused recovery counts as finished"
[ ! -e "$proof" ] || fail "issued deferred recovery proof with --reference"

seed_reference "$GENOME_DIR"
vendor extrec
n=$(calls)
run_expect 2 extrec-pf-both env -u SKIP_VALIDATION FAKE_CLASSIFY=recover "$launch" "$id" female -params-file "$pf_both"
output_has extrec-pf-both '-params-file cannot be used with automatic alignment recovery'
output_has extrec-pf-both 'explicit CLI flags'
[ "$(calls)" = "$n" ] || fail "launched automatic recovery with -params-file"
[ ! -e "$proof" ] || fail "issued proof for refused -params-file recovery"

for spec in \
  "pf-eq:-params-file=$pf_both" \
  "c-sep:-c:$ext_cfg" \
  "c-eq:-c=$ext_cfg" \
  "config-sep:-config:$ext_cfg" \
  "config-eq:-config=$ext_cfg" \
  "C-sep:-C:$ext_cfg" \
  "C-eq:-C=$ext_cfg"; do
  lbl=${spec%%:*}
  rest=${spec#*:}
  if [[ $rest == *:* ]]; then
    flag=${rest%%:*} val=${rest#*:}
    ext_args=("$flag" "$val")
  else
    ext_args=("$rest")
  fi
  n=$(calls)
  run_expect 2 "extrec-${lbl}" env -u SKIP_VALIDATION FAKE_CLASSIFY=recover "$launch" "$id" female "${ext_args[@]}"
  output_has "extrec-${lbl}" 'cannot be used with automatic alignment recovery'
  output_has "extrec-${lbl}" 'explicit CLI flags'
  [ "$(calls)" = "$n" ] || fail "launched automatic recovery with ${ext_args[*]}"
  [ ! -e "$proof" ] || fail "issued proof for refused ${ext_args[*]} recovery"
done

for form in "--reference $other_ref" "--reference=$other_ref"; do
  read -ra ref_args <<< "$form"
  n=$(calls)
  run_expect 2 extrec-ref env -u SKIP_VALIDATION FAKE_CLASSIFY=recover "$launch" "$id" female "${ref_args[@]}"
  output_has extrec-ref '--reference cannot be used with automatic alignment recovery'
  output_has extrec-ref 'Set REF_FASTA'
  [ "$(calls)" = "$n" ] || fail "launched automatic recovery with $form"
  [ ! -e "$proof" ] || fail "issued proof for refused $form recovery"
done

# Normal non-recovery run (matching GRCh38 BAM) with -params-file and -c remains completely unaffected.
vendor extnorm
n=$(calls)
run_expect 0 extnorm-ok env -u SKIP_VALIDATION FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male -params-file "$pf_both" -c "$ext_cfg"
[ "$(calls)" = "$((n + 1))" ] || fail "blocked normal non-recovery run with -params-file and -c"
vendor refnorm
n=$(calls)
run_expect 0 refnorm env -u SKIP_VALIDATION FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male --reference "$other_ref"
[ "$(calls)" = "$((n + 1))" ] || fail "blocked normal non-recovery run with --reference"

echo "Recovered calls: links, optional failures, a restart, aligner binding and a change of format passed"
