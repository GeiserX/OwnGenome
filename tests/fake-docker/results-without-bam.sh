#!/usr/bin/env bash
# People delete the BAM to save disk space. A run on a result folder of 1.0.1
# without its BAM must not fail, and must not touch the results that need it:
# - run-all.sh exits 0 with the optional steps on (03a-03d, 04a, 04b, 29),
#   which stop on a missing BAM, and with the steps the pipeline skips (16b,
#   04). Every result file is the same, byte for byte. Each step is recorded
#   as skipped with its old result kept, and the notes say to put the BAM back
#   before the command they give;
# - the steps that take the reads as an extra (06, 12, 31) run, and one line
#   says that their results hold less;
# - step 16b by hand does the same, and its command measures again once the
#   BAM is back;
# - 08 and 21 by hand keep their types and step 36's tables. With the BAM, a
#   stop further down still removes them, so step 36 never reads old ones;
# - an old result that this release would make in another way says so (03d for
#   a female sample, 03c for an exome);
# - without a finished result run-all.sh skips the step ("no BAM") and exits
#   0; by hand the step stops on the missing BAM, and with no input at all
#   run-all.sh stops. A result without its index or its run's record, or with
#   the mark of a run that was cut short, is not a finished one: the file
#   stays, and no note calls it kept;
# - og run state, which og live shows, names both outcomes, and the report's
#   summary.json lists the steps with a kept result and no other.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../fixtures/results-1.0.1/folder.sh
. "${REPO_ROOT}/tests/fixtures/results-1.0.1/folder.sh"

GONE='^( )*NOTE: kept, inputs unknown: there is no BAM, so step'
OPTIONAL=(EXTRA_CALLERS="gatk,freebayes,strelka2,octopus" TIDDIT=true GRIDSS=true SOMATIC=true)
sums() { (cd "$S1" && find mosdepth manta sv_* somatic vcf vcf_* hla hla_t1k hla_optitype kir_t1k cyrius pgx_consensus -type f -exec sha256sum {} + | LC_ALL=C sort -k 2); }
status() { awk -F'\t' -v s="$1" '$1 == "step" && $2 == s { r = $3 } END { print r }' "${S1}/logs/run_status.tsv"; }
no_reads() { rm -f "$BAM" "${BAM}.bai"; }
# The sample's own VCF stays, so run-all.sh has an input.
cp "${S1}/vcf_gatk/sample1.vcf.gz" "${S1}/vcf/sample1.vcf.gz"
# The names of the other results come from the steps, never typed here:
# path_of STEP TEXT: TEXT with the variables STEP itself sets for its paths.
path_of() {
  (
    set +u
    # shellcheck disable=SC2034  # read by the lines of the step
    SAMPLE=sample1 GENOME_DIR=$G ALIGN_DIR=aligned
    # shellcheck disable=SC2329  # the lines of the step call it
    cache_at() { printf -v "$1" '%s' "$2"; }  # a step with receipts names its files with it
    eval "$(grep -E '^([A-Z_0-9]+=|cache_at [A-Z_0-9]+ )"\$\{(GENOME_DIR|SAMPLE_DIR|OUTPUT_DIR|OUTDIR|QC_DIR|KIR_DIR|S|SAMPLE)\}' "${SCRIPTS}/$1")"
    eval "printf '%s' \"$2\""
  )
}
# contract STEP PROCESS: the first file of that process in the output contract.
contract() {
  awk -F'\t' -v s="$1" -v p="$2" '$1 == "file" && $3 == s && $4 == p && $2 !~ /[*]/ { print $2; exit }' "${REPO_ROOT}/assets/output_contract.tsv" \
    | sed "s#{sample}#sample1#g; s#^#${G}/#"
}
# put FILE: a finished file with that name; a VCF gets its index.
put() {
  [[ "$1" == "${S1}/"?* && "$1" != */ ]] || fail "no such name in the step: '$1'"
  mkdir -p "$(dirname "$1")"
  case "$1" in
    *.vcf.gz) cp "${S1}/vcf/sample1.vcf.gz" "$1"; printf 'TBI\001' > "${1}.tbi" ;;
    *) printf 'of an earlier run\n' > "$1" ;;
  esac
}
# shellcheck disable=SC2016  # the variables are the steps' own
{
  put "$(path_of 04a-tiddit.sh '${OUTPUT_DIR}/${VCF}')"
  put "$(path_of 04b-gridss.sh '$RAW')"
  put "$(path_of 04b-gridss.sh '$HIGH')"
  put "$(path_of 29-mutect2-somatic.sh '$FINAL_OUTPUT')"
  put "$(path_of 29-mutect2-somatic.sh '$RUN_FILE')"
  HLA=$(path_of 08-hla-typing.sh '$GENOTYPE') CYP=$(path_of 21-cyrius.sh '$RESULT_FILE')
  OPTITYPE=$(path_of 08-hla-typing.sh '$OT_RESULT') KIR_TYPES=$(path_of 08-hla-typing.sh '${KIR_DIR}/${SAMPLE}_kir_genotype.tsv')
  CALLS_36=$(path_of 36-pgx-consensus.sh '$CALLS') TABLE_36=$(path_of 36-pgx-consensus.sh '$CONSENSUS')
}
for f in "$HLA" "$CYP" "$OPTITYPE" "$KIR_TYPES" "$CALLS_36" "$TABLE_36"; do put "$f"; done
HLA_NF=$(contract 08 HLA_TYPING)
put "$HLA_NF"
for f in "$(contract 04 MANTA)" "$(contract 06 CLINVAR_CDNA_CHECK)" "$(contract 12 MITO_HAPLOGROUP)" "$(contract 31 COMPHET_PHASE)"; do put "$f"; done
rm -rf "${CASE_WORK}/as-left"
cp -a "$G" "${CASE_WORK}/as-left"

no_reads
sums > "${CASE_WORK}/before"
: > "$FAKE_DOCKER_LOG"
# A file of the second in which a run starts counts as the run's own. The
# sleep on this PATH is a stand-in that waits 0.05 s.
/bin/sleep 1
run_expect 0 run-all env SKIP_VALIDATION=true "${OPTIONAL[@]}" "${SCRIPTS}/run-all.sh" sample1 male
sums > "${CASE_WORK}/after"
cmp "${CASE_WORK}/before" "${CASE_WORK}/after" || fail "run-all.sh changed a result that needs the BAM: $(diff "${CASE_WORK}/before" "${CASE_WORK}/after")"
for s in 03a 03b 03c 03d 04a 04b 29; do
  output_has run-all "${GONE} ${s} did not run\. .* put the BAM and its index back at .*sample1_sorted\.bam, then run "
done
output_has run-all '^NOTE: kept, inputs unknown: this run has no BAM, .*: (.* )?16b( .*)?\. To refresh them, put the BAM and its index back at .*sample1_sorted\.bam, then run: '
output_has run-all '^NOTE: kept, inputs unknown: this run has no BAM, .*: (.* )?04( .*)?\. To refresh them, '
for s in 03a 03b 03c 03d 04 04a 04b 16b 29; do
  [ "$(status "$s")" = 'skipped (no BAM, old result kept)' ] || fail "step ${s} is recorded as '$(status "$s")'"
done
# shown REASON STEP...: og run state gives REASON for each.
shown() {
  local why=$1 s; shift
  "${OG:-${REPO_ROOT}/bin/og}" run state --sample sample1 --sample-dir "$S1" > "${CASE_WORK}/state.out" || fail "og run state failed"
  for s in "$@"; do grep -qE "^${s} .* skipped \(${why}\)$" "${CASE_WORK}/state.out" || fail "og run state does not say '${why}' for step ${s}: $(cat "${CASE_WORK}/state.out")"; done
}
shown 'no BAM, old result kept' 03a 03b 03c 03d 04a 04b 29
# in_report: the steps the report lists as kept without the BAM. Step 24 makes it in a container, so og runs here.
in_report() {
  "${OG:-${REPO_ROOT}/bin/og}" report render --assets "${REPO_ROOT}/assets" --sample sample1 --sample-dir "$S1" \
    --json "${CASE_WORK}/summary.json" -o "${CASE_WORK}/report.html" > "${CASE_WORK}/render.out" 2>&1 || { cat "${CASE_WORK}/render.out"; return 2; }
  tr -d ' \n' < "${CASE_WORK}/summary.json" | grep -o '"kept_without_bam":\[[^]]*\]' || [ $? = 1 ]
}
kept=$(in_report) || fail "og report render failed: ${kept}"
for s in 03a 03b 03c 03d 04a 04b 16b 29; do [[ "$kept" == *"\"${s}"* ]] || fail "the report does not list step ${s} as kept: ${kept}"; done
output_has run-all '^NOTE: run without the reads, so their results hold less than those of a run with the BAM: 12 06\. '
# A step with no result is a plain skip, and no note names it.
[ "$(status 19)" = 'skipped (no BAM)' ] || fail "step 19 has no result, and is recorded as '$(status 19)'"
output_lacks run-all '^NOTE: kept.*stay as they are:.* 19[ .]'

# A result that stays needs no memory for TIDDIT.
FAKE_DOCKER_MEM_BYTES=8589934592 TIDDIT_MEM=16 run_expect 0 tiddit-small "${SCRIPTS}/04a-tiddit.sh" sample1
output_has tiddit-small "${GONE} 04a did not run"

# By hand: 16b, and its command once the BAM is back.
run_expect 0 by-hand "${SCRIPTS}/16b-mosdepth.sh" sample1
output_has by-hand "${GONE} 16b did not run"
sums | cmp - "${CASE_WORK}/before" || fail "16b by hand changed a result"
cmd=$(sed -n 's/^NOTE: kept.*(it takes a few minutes): //p' "${CASE_WORK}/by-hand.out")
[ -n "$cmd" ] || fail "the note of 16b has no command"
cp "${CASE_WORK}/as-left/sample1/aligned/"* "${S1}/aligned/"
: > "$FAKE_DOCKER_LOG"
run_expect 0 bam-is-back env -u GENOME_DIR bash -c "$cmd"
ran ' mosdepth ' || fail "the command of 16b did not measure again"
output_lacks bam-is-back "$GONE"

# 08 and 21 by hand. HLA types of the Nextflow pipeline alone count as well.
# by_hand NAME STEP TEXT: STEP keeps everything and says TEXT.
by_hand() {
  sums > "${CASE_WORK}/before"
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "$1" "${SCRIPTS}/$2" sample1
  ! ran '^run ' || fail "$1: a container ran"
  sums | cmp - "${CASE_WORK}/before" || fail "$1: a result changed: $(sums | diff "${CASE_WORK}/before" -)"
  output_has "$1" "${GONE} ${2%%-*} did not run\\. .*$3.* put the BAM and its index back at .*sample1_sorted\\.bam, then run "
}
restore
no_reads
by_hand types-08 08-hla-typing.sh 'So the HLA types are those of the earlier run\.'
output_has types-08 ' KIR=true HLA_QC=true bash [^ ]*/08-hla-typing\.sh sample1 && .*/36-pgx-consensus\.sh sample1 && .*/07-pharmacogenomics\.sh sample1 && .*/27-cpic-lookup\.sh sample1'
by_hand call-21 21-cyrius.sh 'So the CYP2D6 call is that of the earlier run\.'
rm -f "$HLA"
by_hand types-08-nextflow 08-hla-typing.sh 'So the HLA types are those of the earlier run\.'

# With the BAM, a stop further down removes the old types and step 36's tables.
# gone NAME FILE...: none of them is left.
gone() {
  local n=$1 f
  shift
  for f in "$@"; do [ ! -e "$f" ] || fail "$n: the step stopped and left ${f##*/} of an earlier run"; done
}
restore
rm -f "${BAM}.bai"
run_expect 1 stop-08 "${SCRIPTS}/08-hla-typing.sh" sample1
output_has stop-08 '^ERROR: File not found: .*sample1_sorted\.bam\.bai$'
gone stop-08 "$HLA" "$OPTITYPE" "$KIR_TYPES" "$CALLS_36" "$TABLE_36"
restore
rm -f "${BAM}.bai"
run_expect 1 stop-21 "${SCRIPTS}/21-cyrius.sh" sample1
output_has stop-21 '^ERROR: Required file not found: .*sample1_sorted\.bam\.bai$'
gone stop-21 "$CYP" "$CALLS_36" "$TABLE_36"

# A result of 1.0.1 made in a way this release has replaced.
restore
rm -rf "${S1}/vcf_octopus" "${S1}/vcf_strelka2"
run_expect 0 old-female "${OLD}/scripts/03d-octopus.sh" sample1 female
run_expect 0 old-exome "${OLD}/scripts/03c-strelka2-germline.sh" sample1 female
no_reads
printf 'chr1\t100\t200\n' > "${CASE_WORK}/kit.bed"
REPLACED='a method that this release has replaced'
run_expect 0 female "${SCRIPTS}/03d-octopus.sh" sample1 female
output_has female "${GONE} 03d did not run\\. .*${REPLACED}: chrY was called as well\\..* To refresh it, put the BAM"
run_expect 0 exome env MODEL_TYPE=WES CAPTURE_BED="${CASE_WORK}/kit.bed" "${SCRIPTS}/03c-strelka2-germline.sh" sample1 female
output_has exome "${GONE} 03c did not run\\. .*${REPLACED}: the exome was called like a whole genome\\..* To refresh it, put the BAM"
run_expect 0 genome "${SCRIPTS}/03c-strelka2-germline.sh" sample1 female
output_has genome "${GONE} 03c did not run"
output_lacks genome "$REPLACED"

# No result, or one cut short: the missing BAM stops the step, as before.
restore
no_reads
rm -rf "${S1}/mosdepth" "${S1}/sv_tiddit" "${S1}/sv_gridss" "${S1}/somatic" "${S1}/vcf_gatk" "${S1}/vcf_freebayes" "${S1}/vcf_strelka2" "$HLA" "$HLA_NF" "$CYP"
rm -f "${S1}/vcf_octopus/sample1.vcf.gz.tbi"
for s in 03a-gatk-haplotypecaller 03b-freebayes 03c-strelka2-germline 03d-octopus 04a-tiddit 04b-gridss 08-hla-typing 16b-mosdepth 21-cyrius 29-mutect2-somatic; do
  run_expect 1 "never-${s%%-*}" "${SCRIPTS}/${s}.sh" sample1
  output_has "never-${s%%-*}" '^ERROR: (File|BAM|Required file) not found: .*sample1_sorted\.bam$'
  output_lacks "never-${s%%-*}" '^NOTE: kept'
done
run_expect 0 never-run-all env SKIP_VALIDATION=true "${OPTIONAL[@]}" "${SCRIPTS}/run-all.sh" sample1 male
for s in 03a 03b 03c 03d 04a 04b 16b 29; do
  [ "$(status "$s")" = 'skipped (no BAM)' ] || fail "${s} without a result is recorded as '$(status "$s")'"
done
for s in 03a 03b 03c 04a 04b 29; do output_has never-run-all "^  SKIPPED: there is no BAM, so step ${s} did not run\\.$"; done
output_has never-run-all '^  SKIPPED: there is no BAM, so step 03d did not run\. .*/vcf_octopus/sample1\.vcf\.gz stays as it is, but '
output_lacks never-run-all 'NOTE: kept.* step (03|04|29)|: (.* )?16b( .*)?\. To refresh'
shown 'no BAM' 03a 03b 03c 03d 04a 04b 29
kept=$(in_report) || fail "og report render failed: ${kept}"
[[ ! "$kept" =~ \"(03|04[ab]|16b|29) ]] || fail "the report lists a step without a result as kept: ${kept}"

# A result that is there and is not finished: what each step leaves when it is cut short.
restore
no_reads
for f in "${VCFS[@]:0:3}" sv_tiddit/sample1_sv.vcf.gz; do [ -s "${S1}/${f}.tbi" ] || fail "${f} has no index to take away"; done
# unfinished NAME: no step calls its result kept, every file stays; by hand a step stops on the BAM.
unfinished() {
  local n=$1 s; shift
  sums > "${CASE_WORK}/before"
  run_expect 0 "$n" env SKIP_VALIDATION=true "${OPTIONAL[@]}" "${SCRIPTS}/run-all.sh" sample1 male
  sums | cmp - "${CASE_WORK}/before" || fail "${n}: run-all.sh changed a result"
  for s in "$@"; do
    [ "$(status "${s%%-*}")" = 'skipped (no BAM)' ] || fail "${n}: step ${s%%-*} is recorded as '$(status "${s%%-*}")'"
    output_has "$n" "^  SKIPPED: there is no BAM, so step ${s%%-*} did not run\\. .* stays as it is, but it is not known to be a finished result\\.$"
    output_lacks "$n" "${GONE} ${s%%-*} did not run"
    run_expect 1 "${n}-${s%%-*}" "${SCRIPTS}/${s}.sh" sample1
    output_has "${n}-${s%%-*}" '^ERROR: File not found: .*sample1_sorted\.bam$'
    output_lacks "${n}-${s%%-*}" '^NOTE: kept|^SKIPPED'
  done
}
for f in "${VCFS[@]}" sv_tiddit/sample1_sv.vcf.gz; do rm -f "${S1}/${f}.tbi"; done
printf 'a run\n' > "${S1}/sv_gridss/sample1.run.part"
unfinished no-index "${CALLERS[@]}" 04a-tiddit 04b-gridss
restore
no_reads
for d in "${FOLDERS[@]}"; do rm -f "${S1}/${d}/sample1.run"; done
rm -f "$(path_of 29-mutect2-somatic.sh "\$RUN_FILE")"
unfinished no-record "${CALLERS[@]}" 29-mutect2-somatic
restore
no_reads
rm -rf "${S1}/mosdepth" "${S1}/sv_tiddit" "${S1}/sv_gridss" "${S1}/somatic"
rm -f "${S1}/vcf/"*
run_expect 1 no-input env SKIP_VALIDATION=true "${SCRIPTS}/run-all.sh" sample1 male
output_has no-input '^ERROR: no input for sample1'
output_lacks no-input '^NOTE: kept'

echo "Results that need a deleted BAM stay as they are, with a note; without a result the missing BAM stops the step."
