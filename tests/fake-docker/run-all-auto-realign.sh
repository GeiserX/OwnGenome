#!/usr/bin/env bash
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
export GENOME_DIR="$CASE_WORK/genome" SKIP_VALIDATION=true
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
use_output_hook
# The recovery receipt hashes this target. No need for a sparse 3 GB fixture.
printf '>chr1\nA\n' > "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
launch=$SCRIPTS/run-all.sh
probes() { grep -c 'input-validation.sh classify ' "$FAKE_DOCKER_LOG" || true; }
calls() { grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG" || true; }
vendor() {
  id=$1
  sample=$GENOME_DIR/$id
  bam=$sample/aligned/${id}_sorted.bam
  cram=${bam%.bam}.cram
  sheet=$sample/nextflow/samplesheet.csv
  mkdir -p "$sample/aligned"
  printf 'vendor\n' > "$bam"
  echo index > "$bam.bai"
}
for skip in true 1; do
  vendor "defer$skip"
  before=$(probes)
  run_expect 0 "$id" env SKIP_VALIDATION="$skip" FAKE_CLASSIFY=corrupt FAKE_ALIGNMENT_ROUTE=miss "$launch" "$id" male
  [ "$(probes)" = "$before" ] || fail "classified with SKIP_VALIDATION=$skip"
  [ "$(cat "$bam")" = vendor ] && [ "$(cat "$bam.bai")" = index ] || fail "modified inputs"
  grep -qx $'step\t02\tok' "$sample/logs/run_status.tsv" || fail "lost deferred step 02"
  [ -s "$sample/nextflow/realigned-calls.tsv" ] || fail "missing call receipt"
done
run_expect 0 reuse env FAKE_ALIGNMENT_ROUTE=bam "$launch" "$id" male
grep -q '/aligned/realigned/' "$sheet" || fail "did not submit the verified BAM"
record=$sample/nextflow/called_from.tsv
cp "$record" "$record.good"
sed '$d' "$record.good" > "$record"
printf 'unchecked\nend\n' >> "$record"
run_expect 1 unchecked env SAME_PERSON=true "$launch" "$id" male
output_has unchecked 'unverified alignment'
mv "$record.good" "$record"
echo changed >> "$sample/vcf/$id.g.vcf.gz.tbi"
n=$(calls)
run_expect 1 changed env SAME_PERSON=true "$launch" "$id" male
output_has changed 'unverified alignment'
[ "$(calls)" = "$n" ] || fail "changed index launched"

vendor private
rm -f "$bam.bai"
run_expect 0 private env INPUT=bam FAKE_ALIGNMENT_ROUTE=private "$launch" "$id" female
grep -qx "$id,,,$bam,,,,female" "$sheet" || fail "unindexed BAM row"
[ ! -e "$bam.bai" ] || fail "indexed vendor BAM"
vendor cram
mv "$bam" "$cram"
rm -f "$bam.bai"
run_expect 0 cram env INPUT=cram FAKE_ALIGNMENT_ROUTE=cram CRAM_REFGET=1 REALIGN_TRIM=true CRAM_REF=/ref/vendor.fa \
  "$launch" "$id" female --cram_refget true --cram_refget --realign_trim
grep -qx "$id,,,,,,,female,$cram," "$sheet" || fail "unindexed CRAM row"
line=$(grep '^nextflow :: ' "$FAKE_DOCKER_LOG" | tail -1)
[[ $line == *'--cram_ref /ref/vendor.fa --cram_refget true --realign_trim true'* && ${line#*--cram_refget} != *--cram_refget* ]] || fail "switch mapping"
n=$(calls)
run_expect 2 conflict env REALIGN_TRIM=true "$launch" "$id" female --realign_trim=false
run_expect 2 alias "$launch" "$id" female --cram-refget true
run_expect 2 trim env REALIGN_TRIM=true SKIP_TRIM=true "$launch" "$id" female
run_expect 1 unindexed "$launch" "$id" female
output_has unindexed 'Missing CRAM index'
[ "$(calls)" = "$n" ] || fail "invalid input launched"

vendor external
run_expect 0 external env FAKE_ALIGNMENT_ROUTE=hit "$launch" "$id" male --outdir "$CASE_WORK/results"
compgen -G "$sample/aligned/realigned/*/*/external_sorted.bam.bai" >/dev/null || fail "external pair was not imported"
# Exercise the other-filesystem path without needing two test disks.
mkdir "$CASE_WORK/device"
cat > "$CASE_WORK/device/ln" <<'SH'
#!/usr/bin/env bash
case "$*" in *'/aligned/realigned/'*) exit 1 ;; esac
exec /bin/ln "$@"
SH
cat > "$CASE_WORK/device/df" <<'SH'
#!/usr/bin/env bash
case "$*" in *'/aligned/realigned/'*) printf 'disk\nfs 1 0 %s\n' "${FREE_KB:-1024}"; exit 0 ;; esac
exec /bin/df "$@"
SH
cat > "$CASE_WORK/copy" <<'SH'
#!/usr/bin/env bash
set -eu
[[ ${2:-} == bash && ${3:-} == -euc && ${5:-} == copy && ${6:-} == /private/*.bam ]] || exec "$CASE_WORK/hook-outputs" "$@"
. "$CASE_WORK/host-path.sh"
mount_is_ro /source/input.bam && mount_is_ro /source/input.bam.bai || exit 2
cp "$(host_path /source/input.bam)" "$(host_path "$6")"
cp "$(host_path /source/input.bam.bai)" "$(host_path "$6.bai")"
SH
chmod +x "$CASE_WORK"/device/* "$CASE_WORK/copy"
cross=(env "PATH=$CASE_WORK/device:$PATH" "FAKE_DOCKER_RUN_HOOK=$CASE_WORK/copy" FAKE_ALIGNMENT_ROUTE=hit)
vendor full
run_expect 1 full "${cross[@]}" FREE_KB=0 "$launch" "$id" male --outdir "$CASE_WORK/results"
output_has full 'private alignment needs'
[ ! -d "$GENOME_DIR/.realign-space.lock" ] || fail "left space locked"
no_partial() {
  ! compgen -G "$sample/aligned/realigned/*/g.*" >/dev/null || fail "$id left a partial pair"
  compgen -G "$CASE_WORK/results/$id/aligned/realigned/*/*/${id}_sorted.bam.bai" >/dev/null || fail "$id removed its source pair"
}
no_partial
# The BAM links and its index does not. Then a copy whose bytes changed.
mkdir "$CASE_WORK/noindex"
cat > "$CASE_WORK/noindex/ln" <<'SH'
#!/usr/bin/env bash
case "$*" in *'/aligned/realigned/'*_sorted.bam.bai) exit 1 ;; esac
exec /bin/ln "$@"
SH
cat > "$CASE_WORK/badcopy" <<'SH'
#!/usr/bin/env bash
set -eu
"$CASE_WORK/copy" "$@"
[[ ${2:-} == bash && ${3:-} == -euc && ${5:-} == copy && ${6:-} == /private/*.bam ]] || exit 0
. "$CASE_WORK/host-path.sh"
echo changed >> "$(host_path "$6")"
SH
chmod +x "$CASE_WORK/noindex/ln" "$CASE_WORK/badcopy"
vendor noindex
run_expect 1 noindex env "PATH=$CASE_WORK/noindex:$PATH" FAKE_ALIGNMENT_ROUTE=hit "$launch" "$id" male --outdir "$CASE_WORK/results"
output_has noindex 'incomplete alignment route'
no_partial
vendor badcopy
run_expect 1 badcopy "${cross[@]}" "FAKE_DOCKER_RUN_HOOK=$CASE_WORK/badcopy" "$launch" "$id" male --outdir "$CASE_WORK/results"
output_has badcopy 'incomplete alignment route'
no_partial
vendor copy
run_expect 0 copy "${cross[@]}" "$launch" "$id" male --outdir "$CASE_WORK/results"
grep -q -- '--network none .*:/source/input.bam:ro' "$FAKE_DOCKER_LOG" || fail "copy used the network"
[ ! -d "$GENOME_DIR/.realign-space.lock" ] || fail "left space locked"
for error in missing stale corrupt escape shard ALIGNMENT_PRECHECK VERIFY_REALIGN PUBLISH_REALIGN; do
  vendor "bad$error"
  run_expect 1 "$id" env FAKE_ALIGNMENT_ROUTE=miss FAKE_ROUTE_ERROR="$error" "$launch" "$id" male
  output_has "$id" 'alignment route|step 02 that did not finish'
  [ ! -e "$sample/nextflow/realigned-calls.tsv" ] || fail "sealed incomplete recovery"
done
vendor aborted
run_expect 3 aborted env FAKE_ALIGNMENT_ROUTE=pending FAKE_NEXTFLOW_RC=3 "$launch" "$id" male
grep -qx $'step\t02\tnot finished' "$sample/logs/run_status.tsv" || fail "pending plan disappeared"
vendor collision
mkdir -p "$sample/vcf"
ln "$bam" "$sample/vcf/$id.vcf.gz"
run_expect 2 collision env INPUT=bam "$launch" "$id" male
output_has collision 'aliases a selected input'
[ "$bam" -ef "$sample/vcf/$id.vcf.gz" ] || fail "moved an alias"
echo "Launcher: deferred classification, receipt integrity, private and external handoff passed"
