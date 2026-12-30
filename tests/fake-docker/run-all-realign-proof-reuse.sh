#!/usr/bin/env bash
# When run-all.sh takes recovered calls again: after an update of the checkout, with another sex, capture BED or option,
# with a damaged receipt, and with settings it cannot see. run-all-realign-proof.sh has the inputs and the calls.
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
  sheet=$sample/nextflow/samplesheet.csv
  proof=$sample/nextflow/realigned-calls.tsv
  mkdir -p "$sample/aligned"
  header "$id" vendor | gzip -nc > "$bam"
  echo index > "$bam.bai"
}
sha() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | awk '{print $1}'
  else shasum -a 256 "$1" | awk '{print $1}'; fi
}
# The receipt hashes the reference, so a small one will do until the checks below need its real size.
printf '>chr1\nA\n' > "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"

# --- an updated checkout -----------------------------------------------------------------
# The images and the code of a new run say nothing of where these calls came from. Copies only, never the real tree.
checkout=$CASE_WORK/checkout
mkdir "$checkout"
for f in "$REPO_ROOT"/*; do
  case "${f##*/}" in
    assets|conf|main.nf|modules|nextflow.config|scripts|versions.env|workflows) cp -R "$f" "$checkout/" ;;
    *) ln -s "$f" "$checkout/" ;;
  esac
done
vendor update
run_expect 0 update-init env FAKE_ALIGNMENT_ROUTE=miss "$checkout/scripts/run-all.sh" "$id" male
[ -s "$proof" ] || fail "missing recovery proof from the copied checkout"
reused() {
  run_expect 0 "$1" env FAKE_ALIGNMENT_ROUTE=bam "$checkout/scripts/run-all.sh" "$id" male
  output_has "$1" 'Using verified calls from'
  awk -F, 'NR == 2 { exit !($4 ~ "/aligned/realigned/" && $6 != "") }' "$sheet" || fail "$1 calls again"
}
change() {
  cp "$checkout/$1" "$CASE_WORK/before"
  sed "$2" "$CASE_WORK/before" > "$checkout/$1"
  ! cmp -s "$CASE_WORK/before" "$checkout/$1" || fail "could not change $1"
}
change versions.env 's/^SLIVAR_IMAGE="[^"]*/&-next/'
reused update-versions
change versions.env 's/^DEEPVARIANT_IMAGE="[^"]*/&-next/'
reused update-caller
for f in modules/local/realign/main.nf modules/local/deepvariant/main.nf scripts/lib/realign.sh scripts/lib/input-validation.sh; do
  change "$f" '2s/$/ /'
done
reused update-code
mv "$checkout" "$checkout-moved"
checkout=$checkout-moved
reused update-folder
# The PAR regions decided how these calls were made.
cp "$checkout/assets/par_grch38.bed" "$CASE_WORK/par.bed"
printf 'chrX\t1\t2\n' >> "$checkout/assets/par_grch38.bed"
n=$(calls)
run_expect 1 update-par env FAKE_ALIGNMENT_ROUTE=bam "$checkout/scripts/run-all.sh" "$id" male
output_has update-par 'Recovery proof is incomplete or stale'
[ "$(calls)" = "$n" ] || fail "reused calls made with other PAR regions"
# Both ways that the message names work.
output_has update-par 'restore the files and options of the run that made them'
output_has update-par 'add INPUT=bam and --outdir with an empty folder\.'
output_lacks update-par 'INPUT=vcf|[Mm]ove |another folder'
cp -R "$sample/vcf" "$CASE_WORK/calls-before"
mkdir "$CASE_WORK/empty"
run_expect 0 update-again env INPUT=bam FAKE_ALIGNMENT_ROUTE=miss "$checkout/scripts/run-all.sh" "$id" male --outdir "$CASE_WORK/empty"
awk -F, -v bam="$bam" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
  NR == 2 { exit !($c["bam"] == bam && c["vcf"] && c["vcf_index"] && $c["vcf"] $c["vcf_index"] == "") }' "$sheet" ||
  fail "a new call does not start from the alignment alone"
[ -s "$CASE_WORK/empty/$id/vcf/$id.vcf.gz" ] || fail "did not call again"
diff -r "$CASE_WORK/calls-before" "$sample/vcf" || fail "a new call changed the earlier calls"
cp "$CASE_WORK/par.bed" "$checkout/assets/par_grch38.bed"
reused update-same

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
output_has wesbind-bed-edit 'To call again, add INPUT=bam .* pass the --capture_bed of the exome kit'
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

echo "Recovered calls: updates, sex, capture BED, options, receipts and outside settings passed"
