#!/usr/bin/env bash
# Steps 33 (sample identity and contamination) and 34 (CRAM archive), with a
# hook that plays somalier, VerifyBamID2 and samtools, and runs the verdict
# (og qc sample, through bin/og) for real on the host.
#
# Step 33: a sex somalier infers that differs from the declared one stops the
# step; SEX_CHECK=warn goes on; a sex somalier cannot tell, or reads as X and Y
# disagreeing (-2), is not checked; somalier gets the declared sex as a
# one-line pedigree (--ped), and the pedigree's sex it keeps when chrX cannot
# tell is not checked either;
# FREEMIX above 0.03 warns and exits 0; "Insufficient Available markers"
# reruns VerifyBamID2 with --DisableSanityCheck and records it; any other
# VerifyBamID2 failure, or missing data, stops the step. The markers its
# check kept come from the first run's log: a skipped check, or fewer than
# 5,000 markers, reads uncertain; fewer than 1,000 somalier sites make
# identity uncertain, and one sample alone leaves it not checked. The log
# names a match "Genetic match with" only when identity is checked and the
# pair shares 1,000 sites or more, and every other one "Possible match to",
# as the reports do. The hook names somalier's tables as somalier 0.3.7 does
# (a '.' after -o only when -o has none), so a sample named 'sample2.' must
# get sample2..samples.tsv.
# Step 34: a CRAM whose flagstat differs from the BAM's, or that fails
# quickcheck or its content checksum fails, is removed and the BAM kept; the BAM is
# deleted only after the check passed; --restore refuses to write over a BAM
# and leaves no partial BAM when it fails; a restored BAM answers to the
# checksum of the original BAM, which is never written over, also when the
# CRAM's own checksum is gone; archive and restore both stop while another run
# holds the sample's lock, and the lock goes with its run. The lock of a run
# that was cut off is back after the step, whether it worked or not, so og run
# state goes on to say that the run stopped, and no reader takes that run's files
# as whole while the step works. A folder, or a link to one, that has the name of
# a file the step writes stops it, also one that comes just before the rename: mv
# would put the new file inside, over a file of the user's in there. The BAM goes
# only when the CRAM and its index that were checked are at their own names, by
# their bytes and not by their size, and when the BAM is still the one that was
# read. The CRAM is looked at once more just before that. A checksum tool that
# fails proves nothing, also when it prints the right sum. A restore ends well only
# when the BAM and its index are, and one that fails leaves no BAM at its name.
# An older CRAM is back, with its files, when a new archive fails or is stopped,
# also after the new files got their names. After a kill the next run puts it back.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook   # writes host-path.sh, which the hook below reads
mkdir -p "${GENOME_DIR}/reference/somalier" "${GENOME_DIR}/reference/verifybamid2"
printf 'placeholder\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
for e in UD mu bed; do
  printf 'placeholder\n' > "${GENOME_DIR}/reference/verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat.${e}"
done

cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
image=$1; shift
# reads_whole DIR: 0 when a report step would read sample1's results in DIR, else 1
reads_whole() {
  local rc=0
  # shellcheck disable=SC2016  # the inner bash expands them
  bash -c '. "$1/scripts/lib/common.sh"; require_complete_pipeline_outputs "$2" sample1' _ "$REPO_ROOT" "$1" > /dev/null 2>&1 || rc=1
  echo "$rc"
}
arg() {  # arg FLAG: the value after FLAG in the call
  local prev=""
  for a in "$@"; do [ "$prev" = "$FLAG" ] && { printf '%s' "$a"; return; }; prev=$a; done
}
case "$*" in
  "somalier extract"*)
    FLAG=-d; d=$(arg "$@"); h=$(host_path "$d"); mkdir -p "$h"
    printf 'fake' > "${h}/${FAKE_SM:-sample1}.somalier" ;;
  "somalier relate"*)
    FLAG=-o; o=$(host_path "$(arg "$@")")
    # As somalier 0.3.7 (relate.nim): a '.' goes after -o only when -o does
    # not already end with one.
    case "$o" in *.) ;; *) o="${o}." ;; esac
    # As somalier: the pedigree's sex is original_pedigree_sex, and the sex
    # column starts from it (FAKE_SOMALIER_SEX plays what the reads change it to).
    FLAG=--ped; ped=$(arg "$@"); ped_code=-9; ped_sex=-9
    if [ -n "$ped" ]; then
      ped_code=$(awk -F'\t' '{print $5; exit}' "$(host_path "$ped")")
      case "$ped_code" in 1) ped_sex=male ;; 2) ped_sex=female ;; *) ped_sex=unknown ;; esac
    fi
    printf '#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\toriginal_pedigree_sex\tgt_depth_mean\tn_hom_ref\tn_het\tn_hom_alt\tX_depth_mean\tX_n\tX_hom_ref\tX_het\tX_hom_alt\tY_depth_mean\tY_n\n%s\t%s\t-9\t-9\t%s\t-9\t%s\t30.0\t%s\t%s\t%s\t15.0\t%s\t40\t%s\t260\t%s\t%s\n' \
      "${FAKE_SM:-sample1}" "${FAKE_SM:-sample1}" "${FAKE_SOMALIER_SEX:-$ped_code}" "$ped_sex" \
      "${FAKE_HOM_REF:-5000}" "${FAKE_HET:-6000}" "${FAKE_HOM_ALT:-4000}" \
      "${FAKE_X_N:-300}" "${FAKE_X_HET:-0}" "${FAKE_Y_DEPTH:-14.0}" "${FAKE_Y_N:-17}" > "${o}samples.tsv"
    # FAKE_PAIRS: the pair rows (\t and \n escapes), with n, the sites the
    # pair shares, as og qc sample reads it.
    if [ -n "${FAKE_PAIRS:-}" ]; then
      printf '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n%b' "$FAKE_PAIRS" > "${o}pairs.tsv"
    else
      printf '#sample_a\tsample_b\trelatedness\n' > "${o}pairs.tsv"
    fi ;;
  "verifybamid2 "*)
    FLAG=--Output; o=$(host_path "$(arg "$@")")
    case " $* " in *" --DisableSanityCheck "*) few=false ;; *) few=${FAKE_VB2_FEW:-false} ;; esac
    if [ -n "${FAKE_VB2_FAIL:-}" ]; then echo "Segmentation fault"; exit 139; fi
    # As VerifyBamID2: only a run with its marker check logs the markers kept.
    case " $* " in
      *" --DisableSanityCheck "*) ;;
      *) echo "NOTICE - $($few && echo 320 || echo "${FAKE_VB2_MARKERS:-42000}") SNP markers remained after sanity check." ;;
    esac
    if $few; then echo "WARNING - Insufficient Available markers, check input bam depth"; exit 1; fi
    printf '#SEQ_ID\tRG\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREEMIX\n%s\tNA\tNA\t%s\t1\t30\t%s\n' \
      "${FAKE_SM:-sample1}" "$([ "${FAKE_VB2_FEW:-false}" = true ] && echo 320 || echo 99000)" "${FAKE_FREEMIX:-0.004}" > "${o}.selfSM" ;;
  "/pgp-bin/og qc sample "*)
    # The real verdict, with the container paths mapped to the host.
    args=()
    for a in "$@"; do
      case "$a" in
        /pgp-bin/*) args+=("${REPO_ROOT}/bin/${a#/pgp-bin/}") ;;
        /genome*) args+=("$(host_path "$a")") ;;
        *) args+=("$a") ;;
      esac
    done
    exec "${args[@]}" ;;
  "samtools view -H "*)
    if [ -n "${FAKE_HEADER_FAIL:-}" ]; then echo "samtools view: could not connect" >&2; exit 1; fi
    printf '@HD\tVN:1.6\n@PG\tID:samtools\tPN:samtools\tCL:samtools view -C --output-fmt-option store_md=1 --output-fmt-option store_nm=1\n' ;;
  "samtools view"*" -C "*)
    FLAG=-o; h=$(host_path "$(arg "$@")"); printf 'fake cram' > "$h" ;;
  "samtools view"*" -b "*)
    FLAG=-o; h=$(host_path "$(arg "$@")"); printf 'fake bam' > "$h"
    [ -z "${FAKE_LOOK:-}" ] || reads_whole "$FAKE_LOOK" >> "${CASE_WORK}/looks"
    if [ -n "${FAKE_VIEW_FAIL:-}" ]; then echo "samtools view: disk full" >&2; exit 1; fi ;;
  "samtools index"*)
    for a in "$@"; do last=$a; done
    h=$(host_path "$last"); case "$h" in *.cram) h+=.crai ;; *) h+=.bai ;; esac
    printf 'fake index' > "$h" ;;
  "samtools quickcheck"*)
    for a in "$@"; do last=$a; done
    if [ "${FAKE_QUICKCHECK_FAIL:-}" = "${last##*.}" ]; then echo "${last} had no EOF block" >&2; exit 1; fi ;;
  "samtools checksum"*)
    for a in "$@"; do last=$a; done
    case "${FAKE_CHECKSUM_FAIL:-}:$last" in
      cram:*.cram|bam:*.bam) echo "checksum: decode failed" >&2; exit 1 ;;
    esac
    [ "${FAKE_CHECKSUM_EMPTY:-}" != "${last##*.}" ] || exit 0
    sum=good
    # A BAM written from a changed CRAM holds what the CRAM holds now.
    case "$last" in *.cram) sum=${FAKE_CRAM_CONTENT:-good} ;; *.part.bam) sum=${FAKE_RESTORED_CONTENT:-good} ;; esac
    # Another program writes the BAM, or its index, while the archive is checked.
    case "${FAKE_BAM_CHANGES:-}:$last" in :*) ;; *.part.cram) cp -p "${CASE_WORK:?}/newer" "$FAKE_BAM_CHANGES" ;; esac
    # The folder comes while the step works, after its first look at the names.
    [ -z "${FAKE_LATE_FOLDER:-}" ] || mkdir -p "$FAKE_LATE_FOLDER"
    printf '# Checksum for file: %s\nall all 1000 %s\n' "$last" "$sum" ;;
  "samtools flagstat"*)
    for a in "$@"; do last=$a; done
    n=1000
    case "$last" in *.cram) n=${FAKE_CRAM_READS:-1000} ;; esac
    printf '%s + 0 in total (QC-passed reads + QC-failed reads)\n%s + 0 primary\n' "$n" "$n" ;;
esac
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"
T="${GENOME_DIR}/sample1/qc/sample1_sample_qc.tsv"
tval() { awk -F'\t' -v k="$1" '$1 == k { print $2; exit }' "$T"; }

# --- step 33 -----------------------------------------------------------------------------
FAKE_SOMALIER_SEX=1 run_expect 1 qc-mismatch "${SCRIPTS}/33-sample-qc.sh" sample1 female
output_has qc-mismatch 'SEX CHECK MISMATCH: declared female, somalier infers male'
output_has qc-mismatch 'chrX sites 300: 0 heterozygous, 260 homozygous ALT'
[ "$(tval sex_check)" = mismatch ] || fail "the table does not record the mismatch"

FAKE_SOMALIER_SEX=1 SEX_CHECK=warn run_expect 0 qc-mismatch-warn "${SCRIPTS}/33-sample-qc.sh" sample1 female
output_has qc-mismatch-warn 'SEX_CHECK=warn: continuing'

FAKE_SOMALIER_SEX=1 run_expect 0 qc-match "${SCRIPTS}/33-sample-qc.sh" sample1 male
output_has qc-match 'Sex check: OK'
docker_log_has 'somalier relate --infer --ped /genome/sample1/qc/somalier/sample1\.declared\.ped ' "somalier relate got no pedigree"
[ "$(cat "${GENOME_DIR}/sample1/qc/somalier/sample1.declared.ped")" = "$(printf 'sample1\tsample1\t-9\t-9\t1\t-9')" ] \
  || fail "the pedigree does not hold the declared male: $(cat "${GENOME_DIR}/sample1/qc/somalier/sample1.declared.ped")"
[ "$(tval contamination)" = ok ] || fail "FREEMIX 0.004 was not reported ok"
[ "$(tval verifybamid2_marker_check)" = passed ] || fail "the marker check was not recorded as passed"
[ "$(tval verifybamid2_markers)" = 42000 ] || fail "the markers VerifyBamID2 kept were not read from its log: $(tval verifybamid2_markers)"
[ "$(tval contamination_confidence)" = ok ] || fail "FREEMIX on 42,000 markers was not ok: $(tval contamination_confidence)"
[ "$(tval identity)" = not_checked ] || fail "one sample alone was not left unchecked: $(tval identity)"
output_has qc-match 'Identity: not_checked \(no other sample in the somalier run'

# A passed marker check that kept only 3,000 markers: FREEMIX is uncertain.
FAKE_VB2_MARKERS=3000 run_expect 0 qc-thin-markers "${SCRIPTS}/33-sample-qc.sh" sample1
[ "$(tval contamination_confidence)" = uncertain ] || fail "FREEMIX on 3,000 markers was not uncertain"
output_has qc-thin-markers 'The estimate is uncertain: FREEMIX rests on 3000 markers; a firm estimate needs 5,000'

# An exome (MODEL_TYPE=WES or CAPTURE_BED set) uses VerifyBamID2's exome panel
# when it is installed in reference/verifybamid2/exome/: the genome-wide
# panel's marker check fails on a capture. A whole genome keeps the
# genome-wide panel, and so does an exome without the exome panel.
VB2_DIR="${GENOME_DIR}/reference/verifybamid2"
: > "$FAKE_DOCKER_LOG"
MODEL_TYPE=WES run_expect 0 qc-exome-no-panel "${SCRIPTS}/33-sample-qc.sh" sample1
docker_log_has 'verifybamid2 --SVDPrefix /genome/reference/verifybamid2/1000g\.phase3\.100k\.b38\.vcf\.gz\.dat ' \
  "an exome without the exome panel did not keep the genome-wide panel"
output_has qc-exome-no-panel 'NOTE: an exome with the genome-wide VerifyBamID2 panel'
mkdir -p "${VB2_DIR}/exome"
printf 'placeholder\n' > "${VB2_DIR}/exome/1000g.phase3.10k.b38.exome.vcf.gz.dat.UD"
: > "$FAKE_DOCKER_LOG"
MODEL_TYPE=WES run_expect 0 qc-exome-cut-short "${SCRIPTS}/33-sample-qc.sh" sample1
docker_log_has 'verifybamid2 --SVDPrefix /genome/reference/verifybamid2/1000g\.phase3\.100k\.b38\.vcf\.gz\.dat ' \
  "an exome panel install cut short (.UD alone) replaced the genome-wide panel"
for e in UD mu bed V; do
  printf 'placeholder\n' > "${VB2_DIR}/exome/1000g.phase3.10k.b38.exome.vcf.gz.dat.${e}"
done
for how in MODEL_TYPE=WES CAPTURE_BED=capture.bed; do
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 qc-exome env "$how" "${SCRIPTS}/33-sample-qc.sh" sample1
  docker_log_has 'verifybamid2 --SVDPrefix /genome/reference/verifybamid2/exome/1000g\.phase3\.10k\.b38\.exome\.vcf\.gz\.dat ' \
    "an exome (${how}) did not use VerifyBamID2's exome panel"
done
: > "$FAKE_DOCKER_LOG"
run_expect 0 qc-genome-panel "${SCRIPTS}/33-sample-qc.sh" sample1
docker_log_has 'verifybamid2 --SVDPrefix /genome/reference/verifybamid2/1000g\.phase3\.100k\.b38\.vcf\.gz\.dat ' \
  "a whole genome did not keep the genome-wide panel"
rm -rf "${VB2_DIR}/exome"

# 300 informative somalier sites: identity is uncertain.
FAKE_HOM_REF=100 FAKE_HET=120 FAKE_HOM_ALT=80 run_expect 0 qc-thin-sites "${SCRIPTS}/33-sample-qc.sh" sample1
[ "$(tval identity)" = uncertain ] || fail "identity from 300 sites was not uncertain: $(tval identity)"
output_has qc-thin-sites 'Identity: uncertain \(somalier genotyped 300 sites'

# Same-person matches, worded as the reports word them. T shares 12,000
# sites with sample1, so identity is checked and T is the same person; U
# reaches 0.97 on 300 shared sites only, so U is only a possible match.
FAKE_PAIRS='sample1\tT\t0.99\t0\t300\t12000\nU\tsample1\t0.97\t0\t300\t300\n' \
  run_expect 0 qc-pair-thin "${SCRIPTS}/33-sample-qc.sh" sample1
[ "$(tval possible_same_person_as)" = "U (0.97)" ] || fail "the thin pair is not in possible_same_person_as: $(tval possible_same_person_as)"
output_has qc-pair-thin '^!!! Genetic match with: T \(0\.99\) \(a duplicate, a sample swap or an identical twin\)$'
output_has qc-pair-thin '^Possible match to: U \(0\.97\) \(on fewer than 1,000 shared sites\)$'
output_lacks qc-pair-thin 'Genetic match with: .*U \('
# A firm match alone: no possible one.
FAKE_PAIRS='sample1\tT\t0.99\t0\t300\t12000\n' run_expect 0 qc-pair-firm "${SCRIPTS}/33-sample-qc.sh" sample1
output_has qc-pair-firm '^!!! Genetic match with: T \(0\.99\) \(a duplicate, a sample swap or an identical twin\)$'
output_lacks qc-pair-firm 'Possible match'
# Identity uncertain (300 somalier sites): every match is only possible,
# and the identity line says why.
FAKE_HOM_REF=100 FAKE_HET=120 FAKE_HOM_ALT=80 FAKE_PAIRS='sample1\tT\t0.99\t0\t300\t12000\n' \
  run_expect 0 qc-pair-uncertain "${SCRIPTS}/33-sample-qc.sh" sample1
[ "$(tval identity)" = uncertain ] || fail "identity from 300 sites was not uncertain: $(tval identity)"
output_has qc-pair-uncertain '^Possible match to: T \(0\.99\)$'
output_lacks qc-pair-uncertain 'Genetic match with'

FAKE_SOMALIER_SEX=-9 FAKE_Y_DEPTH=0.3 run_expect 0 qc-unknown "${SCRIPTS}/33-sample-qc.sh" sample1 female
output_has qc-unknown 'Sex check: not done \(somalier could not tell the sex'

# chrX cannot tell, but chrY has a full dosage over 17 sites: a declared
# female is a mismatch from chrY depth alone
FAKE_SOMALIER_SEX=-9 run_expect 1 qc-y-only "${SCRIPTS}/33-sample-qc.sh" sample1 female
output_has qc-y-only "SEX CHECK MISMATCH: declared female, somalier infers male"

# 2 chrX sites and 1 chrY site: somalier keeps the pedigree's male, which is no
# call from the reads
FAKE_X_N=2 FAKE_Y_N=1 run_expect 0 qc-ped-kept "${SCRIPTS}/33-sample-qc.sh" sample1 male
output_has qc-ped-kept 'Sex check: not done \(somalier could not tell the sex from 2 chrX sites'
[ "$(tval inferred_sex)" = unknown ] || fail "the pedigree's sex somalier kept was read as its call: $(tval inferred_sex)"

# No declared sex: the pedigree says -9
run_expect 0 qc-ped-none "${SCRIPTS}/33-sample-qc.sh" sample1
[ "$(awk -F'\t' '{print $5}' "${GENOME_DIR}/sample1/qc/somalier/sample1.declared.ped")" = -9 ] \
  || fail "the pedigree of an undeclared sample is not -9"

# A sample name may end with '.'. somalier adds the '.' before samples.tsv only
# when -o does not end with one, so -o must end with its own '.' for the tables
# to be <sample>.samples.tsv and <sample>.pairs.tsv.
seed_sample "$GENOME_DIR" sample2.
FAKE_SM=sample2. run_expect 0 qc-dot-name "${SCRIPTS}/33-sample-qc.sh" sample2.
for t in samples pairs; do
  [ -s "${GENOME_DIR}/sample2./qc/somalier/sample2..${t}.tsv" ] || fail "a sample named sample2. has no sample2..${t}.tsv"
done

# somalier's -2: chrX heterozygous like a female, yet chrY depth over 0.4 copies
FAKE_SOMALIER_SEX=-2 FAKE_X_HET=150 run_expect 0 qc-x-and-y "${SCRIPTS}/33-sample-qc.sh" sample1 female
output_has qc-x-and-y 'Sex check: not done \(chrX is heterozygous like a female sample and chrY depth is above 0\.4 copies'
FAKE_SOMALIER_SEX=-2 FAKE_X_HET=150 run_expect 0 qc-x-and-y-undeclared "${SCRIPTS}/33-sample-qc.sh" sample1
output_has qc-x-and-y-undeclared 'Sex check: not done \(chrX is heterozygous like a female sample and chrY depth is above 0\.4 copies'

FAKE_SOMALIER_SEX=2 FAKE_X_HET=150 FAKE_Y_DEPTH=0.3 FAKE_FREEMIX=0.12 run_expect 0 qc-contaminated "${SCRIPTS}/33-sample-qc.sh" sample1 female
output_has qc-contaminated 'FREEMIX 0\.1200 is above 0\.03: about 12% of the reads may come'
[ "$(tval contamination)" = warn ] || fail "FREEMIX 0.12 was not reported as a warning"

FAKE_FREEMIX=0.05 FREEMIX_WARN=0.08 run_expect 0 qc-threshold "${SCRIPTS}/33-sample-qc.sh" sample1
[ "$(tval contamination)" = ok ] || fail "FREEMIX_WARN=0.08 did not move the threshold"
FREEMIX_WARN=3 run_expect 1 qc-bad-threshold "${SCRIPTS}/33-sample-qc.sh" sample1
output_has qc-bad-threshold 'FREEMIX_WARN must be a fraction between 0 and 1'

: > "$FAKE_DOCKER_LOG"
FAKE_VB2_FEW=true run_expect 0 qc-few-markers "${SCRIPTS}/33-sample-qc.sh" sample1
output_has qc-few-markers 'Too few panel markers have reads'
[ "$(grep -c ' verifybamid2 --SVDPrefix ' "$FAKE_DOCKER_LOG")" -eq 2 ] || fail "VerifyBamID2 did not run exactly twice"
docker_log_has 'verifybamid2 .*--DisableSanityCheck' "the second VerifyBamID2 call lacks --DisableSanityCheck"
[ "$(tval verifybamid2_marker_check)" = skipped ] || fail "the skipped marker check was not recorded"
[ "$(tval panel_markers)" = 320 ] || fail "the panel size was not recorded"
[ "$(tval verifybamid2_markers)" = 320 ] || fail "the markers of the first run's log were lost by the rerun: $(tval verifybamid2_markers)"
[ "$(tval contamination_confidence)" = uncertain ] || fail "FREEMIX with the marker check skipped was not uncertain"
output_has qc-few-markers 'The estimate is uncertain: VerifyBamID2 skipped its marker check'

FAKE_VB2_FAIL=1 run_expect 1 qc-vb2-crash "${SCRIPTS}/33-sample-qc.sh" sample1
output_has qc-vb2-crash 'ERROR: VerifyBamID2 failed'

FAKE_SM=SM_from_header run_expect 0 qc-sm-name "${SCRIPTS}/33-sample-qc.sh" sample1
output_has qc-sm-name "somalier reads the sample as 'SM_from_header'"

mv "${GENOME_DIR}/reference/verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat.mu" "${CASE_WORK}/mu"
run_expect 1 qc-no-panel "${SCRIPTS}/33-sample-qc.sh" sample1
output_has qc-no-panel 'Install it with: ./scripts/setup.sh --sample-qc-data '
mv "${CASE_WORK}/mu" "${GENOME_DIR}/reference/verifybamid2/1000g.phase3.100k.b38.vcf.gz.dat.mu"

# --- step 34 -----------------------------------------------------------------------------
A="${GENOME_DIR}/sample1/aligned"
FAKE_CRAM_READS=999 run_expect 1 cram-fewer "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
output_has cram-fewer 'The CRAM does not hold the same reads as the BAM'
[ -s "${A}/sample1_sorted.bam" ] || fail "the BAM was deleted although the CRAM held fewer reads"
[ ! -e "${A}/sample1_sorted.cram" ] && [ ! -e "${A}/sample1_sorted.part.cram" ] || fail "a CRAM that failed the check was left"

FAKE_QUICKCHECK_FAIL=cram run_expect 1 cram-truncated "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
output_has cram-truncated 'fails samtools quickcheck'
[ -s "${A}/sample1_sorted.bam" ] || fail "the BAM was deleted although the CRAM failed quickcheck"

FAKE_CRAM_CONTENT=changed run_expect 1 cram-content "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
output_has cram-content 'CRAM content differs from the BAM'
[ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "a content mismatch deleted the BAM or index"
[ ! -e "${A}/sample1_sorted.part.cram" ] && [ ! -e "${A}/sample1_sorted.part.cram.checksum" ] || fail "a content mismatch left partial files"
for format in bam cram; do
  FAKE_CHECKSUM_FAIL=$format run_expect 1 "cram-checksum-fails-$format" "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
  output_has "cram-checksum-fails-$format" 'samtools checksum failed'
  FAKE_CHECKSUM_EMPTY=$format run_expect 1 "cram-checksum-empty-$format" "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
  [ -s "${A}/sample1_sorted.bam" ] || fail "an empty or failed checksum deleted the BAM"
done

# A folder, or a link to one, with the name of a file that the archive writes.
mkdir "${CASE_WORK}/linked"
# in_the_way NAME: what mv put into the folder that has a file's name, and what the archive left under another name
in_the_way() { find "$A" "${CASE_WORK}/linked" -mindepth 1 \( -name '*.part.*' -o -path "${CASE_WORK}/linked/*" -o -path "$1/*" \); }
for file in cram cram.crai cram.checksum cram.flagstat bam.checksum bam.flagstat; do for kind in folder link; do
  f="${A}/sample1_sorted.${file}"
  rm -f "$f"
  if [ "$kind" = folder ]; then mkdir "$f"; else ln -s "${CASE_WORK}/linked" "$f"; fi
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "cram-${kind}-${file}" "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
  output_has "cram-${kind}-${file}" "^ERROR: .*/sample1_sorted[.]${file} is a folder, or a link to one"
  [ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "the BAM was deleted beside a ${kind} named ${file}"
  [ -z "$(in_the_way "$f")" ] || fail "a ${kind} named ${file} took a file of the archive: $(in_the_way "$f")"
  if grep -q samtools "$FAKE_DOCKER_LOG"; then fail "hours of work began although a ${kind} is named ${file}"; fi
  if [ "$kind" = folder ]; then rmdir "$f"; else rm "$f"; fi
done; done
FAKE_LATE_FOLDER="${A}/sample1_sorted.cram" run_expect 1 cram-late-folder "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
output_has cram-late-folder '^ERROR: The CRAM could not get its name\.'
[ -s "${A}/sample1_sorted.bam" ] && [ -z "$(in_the_way "${A}/sample1_sorted.cram")" ] || fail "a folder that came while the archive worked cost the BAM or took the CRAM"
rmdir "${A}/sample1_sorted.cram"
# What another program does just before or just after the rename that gives a file its name LATE. This stands for mv and
# for og, so it does not matter which of the two renames. KIND before: a folder, or a link to one, with a file of the
# user's in it that has the name of the new one, or a plain file of the user's. KIND after: the file is cut short in its
# place, or another one takes its name: one of the same size with only zeros, an empty one, or one of the user's.
mkdir "${CASE_WORK}/latebin"
cat > "${CASE_WORK}/latebin/mv" <<'LATE'
#!/usr/bin/env bash
to=${*: -1} from=${*: -2:1} rc=0
case "${0##*/} $*" in "mv "* | "og setup take-name "*) ;; *) exec "$REAL_OG" "$@" ;; esac
if [ "$to" != "${LATE:?}" ] || [ -e "${CASE_WORK}/came" ]; then KIND=none; else : > "${CASE_WORK}/came"; fi
case "$KIND" in
  folder) mkdir "$to"; echo "the user's" > "${to}/${from##*/}" ;;
  link) echo "the user's" > "${CASE_WORK}/linked/${from##*/}"; ln -s "${CASE_WORK}/linked" "$to" ;;
  file) echo "the user's" > "$to" ;;
esac
if [ "${0##*/}" = og ]; then "$REAL_OG" "$@" || rc=$?; else /bin/mv "$@" || rc=$?; fi
case "$KIND" in
  cut) printf 'cut' > "$to" ;;
  zeros | empty | mine)
    case "$KIND" in zeros) head -c "$(wc -c < "$to")" /dev/zero ;; mine) echo "the user's" ;; esac > "${CASE_WORK}/other"
    /bin/mv -f "${CASE_WORK}/other" "$to" ;;
esac
exit "$rc"
LATE
cp "${CASE_WORK}/latebin/mv" "${CASE_WORK}/latebin/og"
chmod +x "${CASE_WORK}/latebin/mv" "${CASE_WORK}/latebin/og"
export REAL_OG="${OG:-${REPO_ROOT}/bin/og}"
# late NAME FILE KIND OPTION: step 34 fails
late() {
  rm -f "${CASE_WORK}/came"
  LATE="${A}/sample1_sorted.$2" KIND=$3 PATH="${CASE_WORK}/latebin:${PATH}" OG="${CASE_WORK}/latebin/og" run_expect 1 "$1-$3-$2" "${SCRIPTS}/34-cram-archive.sh" sample1 "$4"
  [ -e "${CASE_WORK}/came" ] || fail "$1-$3-$2: $2 never got its name"
}
# late_folder NAME FILE KIND OPTION: the same, and the folder that came is as it was
late_folder() {
  local at="${A}/sample1_sorted.$2" had
  late "$@"
  output_has "$1-$3-$2" "^ERROR: .*/sample1_sorted[.]$2 became a folder, or a link to one: not written"
  had=$(find -H "$at" -mindepth 1)
  [ "$(wc -l <<< "$had")" -eq 1 ] && [ "$(cat "$had")" = "the user's" ] || fail "$1-$3-$2: the ${3} does not hold the user's file alone: ${had} $(cat "$had")"
  rm -r "$had" "$at"
}
# not_there NAME FILE: after a failure no file is at FILE's name, and what the user put there is in previous/
not_there() {
  local at="sample1_sorted.$2"
  [ ! -e "${A}/${at}" ] || fail "$1-$2: a file that nobody checked is at ${at}: $(cksum "${A}/${at}")"
  if [ "$KIND" = mine ]; then grep -qx "the user's" "${A}/previous/"*"/${at}" || fail "$1-$2: the user's file is gone"; fi
  rm -rf "${A}/previous"
}
# A CRAM, or a file of it, that is not the one that was checked by the time the step ends: the BAM stays.
for file in cram cram.crai cram.checksum; do for KIND in cut zeros empty mine; do
  late lost "$file" "$KIND" --delete-bam
  output_has "lost-${KIND}-${file}" '^ERROR: the (CRAM|index|checksum) that was checked is not at .*The BAM is kept'
  [ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "the BAM was deleted although ${file} is not the one that was checked (${KIND})"
  not_there "lost-${KIND}" "$file"
  [ -z "$(find "$A" -name '*.cram' -o -name '*.part.*')" ] || fail "lost-${KIND}-${file}: a CRAM was left: $(ls "$A")"
  rm -f "${A}/sample1_sorted.cram"*
done; done
# The BAM that is there at the end is not the one that the CRAM was made from. The harder case is one that differs only
# in the middle: the size, the time, the first MiB and the last MiB are the same.
mkdir "${CASE_WORK}/old"
cp -p "${A}/sample1_sorted.bam" "${A}/sample1_sorted.bam.bai" "${CASE_WORK}/old/"
bam_with() { head -c 1500000 /dev/zero; printf '%s' "$1"; head -c 1500000 /dev/zero; }
bam_with A > "${A}/sample1_sorted.bam"; touch -t 202601020304 "${A}/sample1_sorted.bam"
cp -p "${A}/sample1_sorted.bam" "${CASE_WORK}/large.bam"
bam_with B > "${CASE_WORK}/middle.bam"; touch -r "${CASE_WORK}/large.bam" "${CASE_WORK}/middle.bam"
stamp_of() { bash -c '. "$0"; input_stamp "$1"' "${SCRIPTS}/lib/common.sh" "$1" | cut -f 2-; }
[ "$(stamp_of "${CASE_WORK}/large.bam")" = "$(stamp_of "${CASE_WORK}/middle.bam")" ] || fail "the two BAMs differ in more than their middle"
echo 'newer bam' > "${CASE_WORK}/newer.bam"
[ "$(stamp_of "${CASE_WORK}/large.bam")" != "$(stamp_of "${CASE_WORK}/newer.bam")" ] || fail "the stamps say nothing"
# bam_kept CASE NAME FILE: the step says so and exits 1, and FILE is still what is at NAME, beside the other of the two
bam_kept() {
  output_has "$1" '^ERROR: .*/sample1_sorted[.]bam or its index changed while the CRAM was made from it.* The BAM is kept[.]'
  cmp "${A}/${2}" "$3" || fail "${1}: the ${2} that came while the step worked was deleted"
  [ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "${1}: the BAM or its index was deleted"
  [ -z "$(find "$A" -name '*.old.*')" ] || fail "${1}: a file was left under another name: $(ls "$A")"
  cp -p "${CASE_WORK}/large.bam" "${A}/sample1_sorted.bam"; cp -p "${CASE_WORK}/old/sample1_sorted.bam.bai" "$A/"
  rm -f "${A}/sample1_sorted.cram"*
}
for case in newer:bam middle:bam newer:bam.bai; do
  name="sample1_sorted.${case#*:}" case="bam-changes-${case/:/-}"
  cp -p "${CASE_WORK}/$(cut -d- -f3 <<< "$case").bam" "${CASE_WORK}/newer"
  FAKE_BAM_CHANGES="${A}/${name}" run_expect 1 "$case" "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
  bam_kept "$case" "$name" "${CASE_WORK}/newer"
done
# It comes later still, when the step does its last checks. This stands for the programs that the step calls then. WHEN:
#   rename  just before AT gives up its name, or a link of that name is deleted
#   read    just after the whole of READ was read for its TIMES-th time: the second time of the BAM and of the CRAM is the last
#   delete  just before the BAM that was set aside, and its index, are deleted
#   stat    just before the sizes and times of the BAM that was set aside are asked for the TIMES-th time: the second is the last
# HOW: a new file or link takes the place of AT, or the new bytes go into the file that is there, or it is cut to nothing, or
# it goes, or a hidden file comes beside it, or the tool that read prints the right sum and fails, or a signal ends the step.
# AT old is the BAM that was set aside, and old.bai its index. WHO is the sample. SIDE names a file that another program puts
# into the folder of the two as soon as it is there.
mkdir "${CASE_WORK}/lastbin"
cat > "${CASE_WORK}/lastbin/og" <<'LAST'
#!/usr/bin/env bash
comes() {
  [ ! -e "${CASE_WORK}/came" ] || return 0
  : > "${CASE_WORK}/came"
  case "$AT" in old | old.bai) AT="$(find "$GENOME_DIR" -path "*.old.*/${WHO}_sorted.bam")${AT#old}" ;; esac
  case "$HOW" in
    replace) cp -p "$NEW" "${CASE_WORK}/other"; /bin/mv -f "${CASE_WORK}/other" "$AT" ;;
    inplace) cp -p "$NEW" "$AT" ;;
    relink) ln -sfn "$NEW" "$AT" ;;
    cut) : > "$AT" ;;
    gone) /bin/rm "$AT" ;;
    beside) : > "${AT%/*}/.beside" ;;
    fails) rc=17 ;;
    *) kill "-$HOW" "$(cat "${GENOME_DIR}/${WHO}/.run-all.lock/pid")" ;;
  esac
}
if [ "${0##*/}" = mktemp ]; then
  made=$(PATH=${PATH#*:} mktemp "$@") || exit
  case "$SIDE:$*" in ?*:*.bam.old.*) : > "${made}/${SIDE}" ;; esac
  echo "$made"; exit
fi
rc=0 last=""
# THEN: once it came, the step is killed when it has deleted that file
if [ -n "${THEN:-}" ] && [ -e "${CASE_WORK}/came" ] && [ "${0##*/}:$*" = "rm:-f $THEN" ]; then
  /bin/rm -f "$THEN"; kill -KILL "$(cat "${GENOME_DIR}/${WHO}/.run-all.lock/pid")"; exit
fi
case "${0##*/}:$WHEN:$*" in
  "og:rename:setup take-name --new ${WAITS:-$AT} "* | "mv:rename:$AT "* | "rm:rename:-f $AT" | "rm:delete:-f "*".bam.old."*) comes ;;
  "stat:stat:-c "*".old."*)
    echo >> "${CASE_WORK}/reads"
    [ "$(wc -l < "${CASE_WORK}/reads")" -ne "$TIMES" ] || comes ;;
  *sum:read:*"/$READ")
    echo >> "${CASE_WORK}/reads"
    if [ "$(wc -l < "${CASE_WORK}/reads")" -eq "$TIMES" ]; then last=${!#}; fi ;;
esac
case "${0##*/}" in og) "$REAL_OG" "$@" || rc=$? ;; *) PATH=${PATH#*:} "${0##*/}" "$@" || rc=$? ;; esac
if [ -n "$last" ]; then AT=${AT:-$last}; comes; fi
exit "$rc"
LAST
for tool in mktemp mv rm stat sha256sum shasum; do cp "${CASE_WORK}/lastbin/og" "${CASE_WORK}/lastbin/${tool}"; done
chmod +x "${CASE_WORK}/lastbin/"*
# last_check CASE EXIT WHEN HOW AT NEW: --delete-bam (or OPTION), and NEW comes to AT, or to the file that is read when AT is empty
last_check() {
  local who=${WHO:-sample1}
  rm -f "${CASE_WORK}/came" "${CASE_WORK}/reads"
  WHEN=$3 HOW=$4 AT=${5-} NEW=${6-} READ=${READ:-sample1_sorted.bam} TIMES=${TIMES:-2} WHO=$who SIDE=${SIDE-} \
    PATH="${CASE_WORK}/lastbin:${PATH}" OG="${CASE_WORK}/lastbin/og" \
    run_expect "$2" "$1" "${SCRIPTS}/34-cram-archive.sh" "$who" "${OPTION:---delete-bam}"
  [ -e "${CASE_WORK}/came" ] || fail "${1}: nothing came"
}
SORTED="${A}/sample1_sorted.bam"
echo 'newer index' > "${CASE_WORK}/newer.bai"
# both_kept CASE: the BAM and its index are at their names, as they were
both_kept() {
  cmp "$SORTED" "${CASE_WORK}/large.bam" || fail "${1}: the BAM is not as it was"
  cmp "${SORTED}.bai" "${CASE_WORK}/old/sample1_sorted.bam.bai" || fail "${1}: the index is not as it was"
  [ -z "$(find "$A" -name '*.old.*')" ] || fail "${1}: a file was left under another name: $(ls "$A")"
}
# cram_lost CASE: the step says that the CRAM is not there, and leaves none. The BAM and its index are as they were.
cram_lost() {
  output_has "$1" '^ERROR: the (CRAM|index|checksum) that was checked is not at .*/sample1_sorted[.]cram.* The BAM is kept[.]'
  both_kept "$1"
  [ -z "$(find "$A" -name '*.cram' -o -name '*.crai' -o -name '*.part.*')" ] || fail "${1}: a CRAM was left: $(ls "$A")"
  rm -f "${A}/sample1_sorted.cram"*
}
for how in replace inplace; do
  last_check "bam-rename-${how}" 1 rename "$how" "$SORTED" "${CASE_WORK}/middle.bam"
  cmp "${SORTED}.bai" "${CASE_WORK}/old/sample1_sorted.bam.bai" || fail "bam-rename-${how}: the index is not as it was"
  bam_kept "bam-rename-${how}" sample1_sorted.bam "${CASE_WORK}/middle.bam"
  last_check "bai-rename-${how}" 1 rename "$how" "${SORTED}.bai" "${CASE_WORK}/newer.bai"
  cmp "$SORTED" "${CASE_WORK}/large.bam" || fail "bai-rename-${how}: the BAM is not as it was"
  bam_kept "bai-rename-${how}" sample1_sorted.bam.bai "${CASE_WORK}/newer.bai"
done
# The index changes when the BAM gives up its name, so before its own turn.
WAITS=$SORTED last_check bai-early 1 rename replace "${SORTED}.bai" "${CASE_WORK}/newer.bai"
cmp "$SORTED" "${CASE_WORK}/large.bam" || fail "bai-early: the BAM is not as it was"
bam_kept bai-early sample1_sorted.bam.bai "${CASE_WORK}/newer.bai"
# A program that had the BAM open writes to a part that was read already, and sets back the time.
last_check bam-read-inplace 1 read inplace "" "${CASE_WORK}/middle.bam"
bam_kept bam-read-inplace sample1_sorted.bam "${CASE_WORK}/middle.bam"
# The same when the CRAM is read, which is after the BAM.
READ=sample1_sorted.cram last_check bam-late-inplace 1 read inplace old "${CASE_WORK}/middle.bam"
bam_kept bam-late-inplace sample1_sorted.bam "${CASE_WORK}/middle.bam"
# The same when the last look of all begins.
last_check bam-last-inplace 1 stat inplace old "${CASE_WORK}/middle.bam"
bam_kept bam-last-inplace sample1_sorted.bam "${CASE_WORK}/middle.bam"
# Another BAM takes the name while the first, or the CRAM, is checked, or when the last look begins: both stay, and a message
# says where the first one is.
for file in bam cram last; do
  what="read"; [ "$file" != last ] || what="stat"
  READ="sample1_sorted.${file}" last_check "bam-replace-${file}" 1 "$what" replace "$SORTED" "${CASE_WORK}/middle.bam"
  output_has "bam-replace-${file}" '^NOTE: what was .*/sample1_sorted[.]bam is now .*[.]old[.].*/sample1_sorted[.]bam[.]$'
  cmp "$(find "$A" -path '*.old.*' -type f)" "${CASE_WORK}/large.bam" || fail "bam-replace-${file}: the first BAM is gone"
  rm -r "${SORTED}.old."*
  bam_kept "bam-replace-${file}" sample1_sorted.bam "${CASE_WORK}/middle.bam"
done
# The CRAM or its index is cut to nothing, or goes, while the BAM is read for the last time, or just after its own last read.
for file in cram cram.crai; do for how in cut gone; do for from in bam "$file"; do
  READ="sample1_sorted.${from}" last_check "${file}-${how}-at-${from}" 1 read "$how" "${A}/sample1_sorted.${file}"
  cram_lost "${file}-${how}-at-${from}"
done; done; done
# The same when the last look of all begins, with the BAM and the CRAM already read: it looks at the CRAM and its index too.
for file in cram cram.crai; do for how in cut gone; do
  last_check "${file}-${how}-at-last" 1 stat "$how" "${A}/sample1_sorted.${file}"
  cram_lost "${file}-${how}-at-last"
done; done
# A hidden file that another program puts beside the BAM then: the step deletes the BAM, leaves that file, and does not fail.
last_check bam-beside 0 stat beside old
output_has bam-beside '^NOTE: .*/sample1_sorted[.]bam[.]old[.].* is not empty, so it stays[.]$'
[ "$(find "$A" -path '*.old.*' -type f)" = "$(echo "${SORTED}.old."*/.beside)" ] || fail "bam-beside: other files stayed: $(find "$A" -path '*.old.*')"
[ ! -e "$SORTED" ] && [ ! -e "${SORTED}.bai" ] && [ -s "${A}/sample1_sorted.cram" ] || fail "bam-beside: $(ls "$A")"
# That file is no BAM, so the next run does not say that a killed one left files to move back.
run_expect 1 after-beside "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
output_has after-beside '^ERROR: File not found: .*/sample1_sorted[.]bam$'
output_lacks after-beside 'killed left files'
rm -r "${SORTED}.old."* "${A}/sample1_sorted.cram"*
cp -p "${CASE_WORK}/large.bam" "$SORTED"; cp -p "${CASE_WORK}/old/sample1_sorted.bam.bai" "$A/"
# The checksum tool prints the right sum and exits 17, at the last read of each file, and when the CRAM got its name.
for file in bam bam.bai cram cram.crai; do
  READ="sample1_sorted.${file}" last_check "sum-fails-${file}" 1 read fails
  case "$file" in
    bam*) both_kept "sum-fails-${file}"; bam_kept "sum-fails-${file}" sample1_sorted.bam "${CASE_WORK}/large.bam" ;;
    *) cram_lost "sum-fails-${file}" ;;
  esac
done
for file in cram cram.crai cram.checksum; do
  READ="sample1_sorted.${file}" TIMES=1 last_check "sum-fails-first-${file}" 1 read fails
  cram_lost "sum-fails-first-${file}"
done
READ=sample1_sorted.part.cram.flagstat TIMES=1 last_check sum-fails-flagstat 1 read fails
output_has sum-fails-flagstat '^ERROR: The flagstat of the CRAM cannot be read[.] .* the BAM is kept[.]$'
both_kept sum-fails-flagstat
# Also where the caller has no pipefail.
sum_of() { bash -c '. "$0"; _digest sha256 "$1"' "${SCRIPTS}/lib/common.sh" "$1"; }
is_same() {
  WHEN=read HOW=fails READ=large.bam TIMES=1 PATH="${CASE_WORK}/lastbin:${PATH}" \
    bash -c '. "$0"; set +o pipefail; same_bytes "$1" "$2"' "${SCRIPTS}/lib/common.sh" "${CASE_WORK}/large.bam" "$SUM_WAS"
}
SUM_WAS=$(sum_of "${CASE_WORK}/large.bam")
rm -f "${CASE_WORK}/came" "${CASE_WORK}/reads"
if AT="" is_same; then fail "same_bytes believed a checksum tool that failed"; fi
AT="" is_same || fail "same_bytes does not know the file again when the tool works"
# Two other places where a checksum says whose a file is. undo_set (keep-user-files.sh) puts the older file back and takes
# the new one away only when that is the one its own run wrote: a checksum that failed does not say so.
undo() {
  rm -rf "${CASE_WORK}/came" "${CASE_WORK}/reads" "${CASE_WORK}/set"; mkdir -p "${CASE_WORK}/set/.new/old"
  echo older > "${CASE_WORK}/set/.new/old/result"; echo new > "${CASE_WORK}/set/result"
  printf '%s  result\n' "$(sum_of "${CASE_WORK}/set/result")" > "${CASE_WORK}/set/.new/set"
  AT="" WHEN=read HOW=fails READ=result TIMES=$1 PATH="${CASE_WORK}/lastbin:${PATH}" OG="$REAL_OG" \
    bash -c '. "$0"; . "${0%/*}/keep-user-files.sh"; undo_set "$1/.new" "$1"' "${SCRIPTS}/lib/common.sh" "${CASE_WORK}/set"
}
for times in 1 2; do
  if undo "$times"; then fail "undo_set believed a checksum tool that failed (${times})"; fi
  [ "$(cat "${CASE_WORK}/set/result" "${CASE_WORK}/set/.new/old/result")" = new$'\n'older ] || fail "undo_set moved a file that it did not know (${times})"
done
undo 3 || fail "undo_set does not put the older file back when the tool works"
grep -qx older "${CASE_WORK}/set/result" || fail "undo_set did not put the older file back"
# made_here (run-all.sh) says that a run may write over a BAM: not when the copy in work/ differs in the middle only, and not
# when a tool fails. keep-user-calls.sh has the whole runs.
mkdir -p "${CASE_WORK}/nosum" "${CASE_WORK}/work/a1"
printf '#!/bin/sh\nexit 1\n' | tee "${CASE_WORK}/nosum/sha256sum" "${CASE_WORK}/nosum/shasum" "${CASE_WORK}/nosum/cut" > "${CASE_WORK}/nosum/cmp"
chmod +x "${CASE_WORK}/nosum/"*
printf '### name: "ALIGN_MINIMAP2 (sample1)"\n' > "${CASE_WORK}/work/a1/.command.run"
touch -t 202601010000 "${CASE_WORK}/work/a1/.command.begin"; touch "${CASE_WORK}/work/a1/.exitcode"
may_write_over() {
  cp -p "$1" "${CASE_WORK}/work/a1/sample1_sorted.bam"
  # shellcheck disable=SC2016  # the inner bash expands them
  SAMPLE=sample1 WD="${CASE_WORK}/work" bash -c '. "$0"; eval "$(sed -n "/^file_bytes() {/p; /^in_pair_record() {\$/,/^}\$/p; /^made_here() {\$/,/^}\$/p" "${0%/lib/*}/run-all.sh")"; made_here "$1"' \
    "${SCRIPTS}/lib/common.sh" "$SORTED"
}
may_write_over "${CASE_WORK}/large.bam" || fail "made_here does not know the BAM of its own run"
for other in newer middle; do
  if may_write_over "${CASE_WORK}/${other}.bam"; then fail "made_here takes another BAM for the one of its run (${other})"; fi
done
for other in newer middle large; do
  if PATH="${CASE_WORK}/nosum:${PATH}" may_write_over "${CASE_WORK}/${other}.bam"; then fail "made_here takes a BAM that it could not read for the one of its run (${other})"; fi
done
# Stopped while it checks: both files have their names again. Killed: they are in the folder, and the next run says so.
for file in bam cram; do
  READ="sample1_sorted.${file}" last_check "bam-stopped-${file}" 143 read TERM
  both_kept "bam-stopped-${file}"
done
last_check bam-read-killed 137 read KILL
run_expect 1 bam-after-kill "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
output_has bam-after-kill '^ERROR: File not found: .*/sample1_sorted[.]bam$'
# Nothing says yet that the CRAM holds what is in the folder, so the message must not tell the user to delete it.
output_has bam-after-kill 'killed left files in .*/sample1_sorted[.]bam[.]old[.].* Keep them: .* Move them back to .*/aligned/, then run this again[.]$'
output_lacks bam-after-kill '(delete|remove) (that|the) folder|(delete|remove) them'
cmp "${SORTED}.old."*/sample1_sorted.bam "${CASE_WORK}/large.bam" || fail "bam-read-killed: the BAM is gone"
mv "${SORTED}.old."*/sample1_sorted.bam* "$A/"
rmdir "${SORTED}.old."*
# The name of a sample can start with a dot, and then a pattern such as "$folder"/* finds none of its files.
D="${GENOME_DIR}/.sample/aligned" DOT="${GENOME_DIR}/.sample/aligned/.sample_sorted.bam"
mkdir -p "$D"
dot_bam() {
  rm -rf "$DOT"* "${D}/.sample_sorted.cram"*
  cp -p "${CASE_WORK}/large.bam" "$DOT"; cp -p "${CASE_WORK}/old/sample1_sorted.bam.bai" "${DOT}.bai"
}
# in_old: the files in the folder of the last check
in_old() { find "$D" -path '*.old.*/*' | sed 's|.*/||' | LC_ALL=C sort | tr '\n' ' '; }
dot_bam
run_expect 0 dot-goes "${SCRIPTS}/34-cram-archive.sh" .sample --delete-bam
[ ! -e "$DOT" ] && [ ! -e "${DOT}.bai" ] && [ -s "${D}/.sample_sorted.cram" ] && [ -z "$(find "$D" -name '*.old.*')" ] || fail "dot-goes: $(ls -A "$D")"
run_expect 0 dot-comes-back "${SCRIPTS}/34-cram-archive.sh" .sample --restore
[ -s "$DOT" ] && [ -e "${DOT}.bai" ] || fail "dot-comes-back: $(ls -A "$D")"
# Another program has put a visible file beside the two. The BAM or its index still changes when the last look begins.
for file in bam bai; do
  dot_bam; at=old new="${CASE_WORK}/middle.bam"; [ "$file" = bam ] || { at=old.bai new="${CASE_WORK}/newer.bai"; }
  WHO=.sample SIDE=note last_check "dot-${file}-last" 1 stat replace "$at" "$new"
  output_has "dot-${file}-last" '^ERROR: .*/[.]sample_sorted[.]bam or its index changed while the CRAM was made from it.* The BAM is kept[.]'
  [ "$file" = bam ] || { cmp "$DOT" "${CASE_WORK}/large.bam" || fail "dot-bai-last: the BAM is not as it was"; }
  cmp "${DOT}${at#old}" "$new" || fail "dot-${file}-last: the file that came was deleted"
  [ -e "${DOT}.bai" ] && [ "$(in_old)" = 'note ' ] || fail "dot-${file}-last: $(ls -A "$D"), beside the note: $(in_old)"
done
# Nothing changes: the two go, and the other file stays.
dot_bam
WHO=.sample SIDE=note last_check dot-beside 0 stat beside old
[ ! -e "$DOT" ] && [ ! -e "${DOT}.bai" ] && [ "$(in_old)" = '.beside note ' ] || fail "dot-beside: $(ls -A "$D"), beside the note: $(in_old)"
# Killed: the next run says where the files are.
dot_bam
WHO=.sample READ=.sample_sorted.bam last_check dot-killed 137 read KILL
[ "$(in_old)" = '.sample_sorted.bam .sample_sorted.bam.bai ' ] || fail "dot-killed: $(in_old)"
# What is left in the folder decides whether it says so: the BAM or its index, or a link of that name, and nothing else.
rm -rf "$DOT"*
for left in .sample_sorted.bam .sample_sorted.bam.bai link both hidden note none; do
  mkdir "${DOT}.old.abc123"
  case "$left" in
    .sample*) : > "${DOT}.old.abc123/${left}" ;;
    link) ln -s "${CASE_WORK}/not-there" "${DOT}.old.abc123/.sample_sorted.bam" ;;
    both) : > "${DOT}.old.abc123/.sample_sorted.bam"; : > "${DOT}.old.abc123/.sample_sorted.bam.bai" ;;
    hidden) : > "${DOT}.old.abc123/.beside" ;;
    note) : > "${DOT}.old.abc123/note" ;;
  esac
  run_expect 1 "dot-left-${left}" "${SCRIPTS}/34-cram-archive.sh" .sample --delete-bam
  output_has "dot-left-${left}" '^ERROR: File not found: .*/[.]sample_sorted[.]bam$'
  case "$left" in
    hidden | note | none) output_lacks "dot-left-${left}" 'killed left files' ;;
    *) output_has "dot-left-${left}" 'killed left files in .*/[.]sample_sorted[.]bam[.]old[.]abc123/[.] Keep them: ' ;;
  esac
  rm -r "${DOT}.old.abc123"
done
rm -r "${GENOME_DIR}/.sample"
# The BAM and its index are links to files elsewhere: only the links go, whether they name a path from / or from here.
mkdir "${A}/elsewhere"
# linked FOLDER: the BAM and its index are links to files in it
linked() {
  rm -f "$SORTED" "${SORTED}.bai"
  cp -p "${CASE_WORK}/large.bam" "${A}/elsewhere/a.bam"
  cp -p "${CASE_WORK}/old/sample1_sorted.bam.bai" "${A}/elsewhere/a.bai"
  ln -s "$1/a.bam" "$SORTED"
  ln -s "$1/a.bai" "${SORTED}.bai"
}
# still_linked CASE: the files that the links name are as they were
still_linked() {
  cmp "${A}/elsewhere/a.bam" "${CASE_WORK}/large.bam" || fail "${1}: the BAM that a link names is gone or changed"
  cmp "${A}/elsewhere/a.bai" "${CASE_WORK}/old/sample1_sorted.bam.bai" || fail "${1}: the index that a link names is gone or changed"
}
for to in "${A}/elsewhere" elsewhere; do
  linked "$to"
  run_expect 0 bam-link "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
  [ -z "$(find "$A" -name 'sample1_sorted.bam' -o -name '*.bam.bai' -o -name '*.old.*')" ] || fail "bam-link: a link stayed: $(ls "$A")"
  still_linked bam-link
  # A file takes the place of one link just before that link goes: the file and the other link stay.
  linked "$to"
  last_check bam-link-file 1 rename replace "$SORTED" "${CASE_WORK}/middle.bam"
  [ ! -L "$SORTED" ] && [ "$(readlink "${SORTED}.bai")" = "${to}/a.bai" ] || fail "bam-link-file: the index is not the link that it was"
  still_linked bam-link-file
  cmp "$SORTED" "${CASE_WORK}/middle.bam" || fail "bam-link-file: the file that came was deleted"
  linked "$to"
  last_check bai-link-file 1 rename replace "${SORTED}.bai" "${CASE_WORK}/newer.bai"
  [ "$(readlink "$SORTED")" = "${to}/a.bam" ] || fail "bai-link-file: the BAM is not the link that it was"
  still_linked bai-link-file
  cmp "${SORTED}.bai" "${CASE_WORK}/newer.bai" || fail "bai-link-file: the file that came was deleted"
  linked "$to"
  READ=a.bam TIMES=1 last_check bam-link-fails 1 read fails
  [ "$(readlink "$SORTED")" = "${to}/a.bam" ] && [ "$(readlink "${SORTED}.bai")" = "${to}/a.bai" ] || fail "bam-link-fails: a link was deleted"
  still_linked bam-link-fails
  # A link to another file is not the link that was read.
  linked "$to"
  cp -p "${CASE_WORK}/large.bam" "${A}/elsewhere/b.bam"
  last_check bam-link-other 1 rename relink "$SORTED" "${to}/b.bam"
  [ "$(readlink "$SORTED")" = "${to}/b.bam" ] && [ -L "${SORTED}.bai" ] || fail "bam-link-other: the new link was deleted"
done
rm -r "${A}/elsewhere"
rm -f "$SORTED" "${SORTED}.bai"
cp -p "${CASE_WORK}/old/"* "$A/"
# With nothing in the way both go, and no folder stays.
run_expect 0 bam-goes "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
[ -z "$(find "$A" -name 'sample1_sorted.bam' -o -name '*.bam.bai' -o -name '*.old.*')" ] || fail "bam-goes: a file stayed: $(ls "$A")"
cp -p "${CASE_WORK}/old/"* "$A/"
rm -f "${A}/sample1_sorted.cram"*
for file in cram cram.crai cram.checksum cram.flagstat; do for kind in folder link; do
  late_folder late-archive "$file" "$kind" --delete-bam
  output_has "late-archive-${kind}-${file}" '^ERROR: the (CRAM|index|checksum|flagstat) that was checked is not at .*The BAM is kept'
  [ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "the BAM was deleted beside a ${kind} that took the name of ${file}"
  rm -f "${A}/sample1_sorted.cram"*
done; done

# An older CRAM is there, and the new attempt fails when files of the new one have their names already: the older one is back
# with its files, byte for byte, and nothing of the attempt stays.
older_there() {
  local f
  rm -rf "${A}/sample1_sorted.cram"*
  for f in cram cram.crai cram.checksum cram.flagstat bam.checksum; do echo "older ${f}" > "${A}/sample1_sorted.${f}"; done
}
older_kept() {   # with the checksum of the BAM that the older CRAM was made from, or a restore of that CRAM stops
  local f
  for f in cram cram.crai cram.checksum cram.flagstat bam.checksum; do
    [ "$(cat "${A}/sample1_sorted.${f}" 2>&1)" = "older ${f}" ] || fail "${1}: the older ${f} is not back: $(ls "$A")"
  done
  [ -z "$(find "$A" -name '*.part.*' -o -name '*.older.*')" ] || fail "${1}: a file of the attempt was left: $(ls "$A")"
  [ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "${1}: the BAM is gone"
  rm -rf "${A}/previous"
}
for file in cram cram.crai cram.checksum; do for case in cut:archive mine:--delete-bam; do
  KIND=${case%%:*} mode=${case#*:}
  older_there
  late "older${mode}" "$file" "$KIND" "$mode"
  older_kept "older${mode}-${KIND}-${file}"
done; done
# The same when the CRAM is cut short at the last look of all.
older_there
last_check older-last 1 stat cut "${A}/sample1_sorted.cram"
older_kept older-last
# A kill at that look: nothing says yet that the new CRAM is the one that was checked, so the older one is back.
again() { FAKE_QUICKCHECK_FAIL=cram run_expect 1 "$1" "${SCRIPTS}/34-cram-archive.sh" sample1; }
older_there
last_check older-look 137 stat KILL
flock "${A}/sample1_sorted.lock" true
mv "${SORTED}.old."*/* "$A/"; rmdir "${SORTED}.old."*
again older-after-look
older_kept older-look
# The CRAM is cut short at that look, and a kill comes when the step has taken it away, before the older one is back.
older_there
THEN="${A}/sample1_sorted.cram" last_check older-late 137 stat cut "${A}/sample1_sorted.cram"
flock "${A}/sample1_sorted.lock" true
rm -f "${A}/"*.part.*
again older-after-late
older_kept older-late
# A kill when the BAM is about to be deleted comes after the last look, and the BAM can be gone: the new CRAM stays, and
# the older one goes.
older_there
last_check older-counts 137 delete KILL
flock "${A}/sample1_sorted.lock" true
rm -rf "${SORTED}.old."*; cp -p "${CASE_WORK}/old/"* "$A/"
again older-after-counts
if [ ! -s "${A}/sample1_sorted.cram" ] || grep -q older "${A}/sample1_sorted.cram"*; then fail "older-counts: the checked CRAM is gone: $(ls "$A")"; fi
[ -z "$(find "$A" -name '*.older.*')" ] || fail "older-counts: the older files were left: $(ls "$A")"
# The step is stopped while it deletes the BAM: the new CRAM is all that is left of its reads, so it stays. The next run, here
# the restore, deletes the older one.
older_there
last_check older-deleted 143 delete TERM
flock "${A}/sample1_sorted.lock" true
[ ! -e "$SORTED" ] || fail "older-deleted: the BAM was not deleted"
if [ ! -s "${A}/sample1_sorted.cram" ] || grep -q older "${A}/sample1_sorted.cram"{,.crai,.checksum}; then fail "older-deleted: the BAM is gone, and so is the CRAM made from it: $(ls "$A")"; fi
run_expect 0 older-after-deleted "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
[ -z "$(find "$A" -name '*.older.*')" ] || fail "older-deleted: the older files were left: $(ls "$A")"
rm -f "$SORTED"*; cp -p "${CASE_WORK}/old/"* "$A/"
# The step is stopped, or killed, when a new file has just got its name. After a kill the next run puts the older ones
# back before it does anything else, here a run that fails before it writes a CRAM of its own.
mkdir "${CASE_WORK}/stopbin"
cat > "${CASE_WORK}/stopbin/og" <<'STOP'
#!/usr/bin/env bash
rc=0
"$REAL_OG" "$@" || rc=$?
if [[ "$*" == "setup take-name "*".${FROM:-part}."*" $LATE" ]]; then
  : > "${CASE_WORK}/came"; kill "-$KIND" "$(cat "${GENOME_DIR}/sample1/.run-all.lock/pid")"
fi
exit "$rc"
STOP
chmod +x "${CASE_WORK}/stopbin/og"
# stopped CASE FILE SIGNAL: --delete-bam ends by SIGNAL when the new FILE has its name, or with FROM=older the older one
stopped() {
  local rc=137
  [ "$3" = KILL ] || rc=143
  rm -f "${CASE_WORK}/came"
  LATE="${A}/sample1_sorted.$2" KIND=$3 OG="${CASE_WORK}/stopbin/og" run_expect "$rc" "$1" "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
  [ -e "${CASE_WORK}/came" ] || fail "$1: $2 never got its name"
  flock "${A}/sample1_sorted.lock" true   # what the step had started has ended
}
for file in bam.checksum cram.checksum cram.crai cram cram.flagstat; do
  older_there
  stopped "older-term-${file}" "$file" TERM
  rm -f "${A}/"*.part.*   # the next run deletes these
  older_kept "older-term-${file}"
  older_there
  stopped "older-kill-${file}" "$file" KILL
  FAKE_QUICKCHECK_FAIL=cram run_expect 1 "older-after-kill-${file}" "${SCRIPTS}/34-cram-archive.sh" sample1
  older_kept "older-after-kill-${file}"
done
# A restore after a kill takes no CRAM away and reads none that had no last check. It says where the older one is and what to
# do, and that works without the BAM.
mkdir "${CASE_WORK}/bam"
all_of() { (cd "$A" && find . -type f ! -name '*.lock' -exec cksum {} + | sort -k 3); }
restore_stops() {
  local before
  before=$(all_of)
  run_expect 1 "$1" "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
  output_has "$1" "$2"
  [ "$(all_of)" = "$before" ] || fail "$1: the restore changed a file: $(ls "$A")"
}
restored() {
  run_expect 0 "$1" "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
  [ -s "$SORTED" ] || fail "$1: no BAM"
  rm -f "$SORTED"*; mv "${CASE_WORK}/bam/"* "$A/"
}
killed_at() { older_there; stopped "$1" "$2" KILL; rm -f "${A}/"*.part.*; mv "$SORTED" "${SORTED}.bai" "${CASE_WORK}/bam/"; }
KILLED='^ERROR: an archive of sample1 was killed before its last check had ended[.] The older CRAM is in .*/sample1_sorted[.]cram[.]older[.].*Nothing was changed'
HINT='An archive that was killed left the older CRAM in .*/sample1_sorted[.]cram[.]older[.].*/[.]'
killed_at older-hint cram.checksum
restore_stops older-hint-restore "${HINT} First move sample1_sorted[.]cram and its .* keep them[.] Move the sample1_sorted[.][*] files of that folder"
mkdir "${CASE_WORK}/new"; mv "${A}/sample1_sorted.cram.checksum" "${CASE_WORK}/new/"
mv "${A}/sample1_sorted.cram.older."*/sample1_sorted.* "$A/"; rm -r "${A}/sample1_sorted.cram.older."* "${CASE_WORK}/new"
rm "${A}/sample1_sorted."{cram,bam}.checksum   # these lines are no checksum of a CRAM or a BAM
restored older-hint-done
# Killed when only the CRAM was in the folder: the index at its name is the older one too, so nothing is to be moved away.
older_there
rm "${A}/sample1_sorted."{cram,bam}.checksum
mkdir "${A}/sample1_sorted.cram.older.aaaaaa"; mv "${A}/sample1_sorted.cram" "${A}/sample1_sorted.cram.older.aaaaaa/"
mv "$SORTED" "${SORTED}.bai" "${CASE_WORK}/bam/"
restore_stops older-first-restore "${HINT} Move the sample1_sorted[.][*] files of that folder"
mv "${A}/sample1_sorted.cram.older.aaaaaa/"* "$A/"; rmdir "${A}/sample1_sorted.cram.older.aaaaaa"
restored older-first-done
# Killed when the BAM was gone: the new CRAM is all that is left of its reads. Without its index the restore stops, and
# nothing tells the user to put the older one in its place.
older_there
last_check older-only 137 delete KILL
flock "${A}/sample1_sorted.lock" true
rm -rf "${SORTED}.old."* "${A}/sample1_sorted.cram.crai"
restore_stops older-only-restore '^ERROR: File not found: .*/sample1_sorted[.]cram[.]crai'
output_lacks older-only-restore 'older CRAM|older[.]'
cp -p "${CASE_WORK}/old/"* "$A/"
# The older CRAM is a link.
older_there
mv "${A}/sample1_sorted.cram" "${CASE_WORK}/away.cram"; ln -s "${CASE_WORK}/away.cram" "${A}/sample1_sorted.cram"
stopped older-link cram.checksum KILL
rm "${CASE_WORK}/away.cram" "${A}/"*.part.*; mv "$SORTED" "${SORTED}.bai" "${CASE_WORK}/bam/"
rm -f "${A}/sample1_sorted.cram.older."*/{put,*.checksum,*.crai,*.flagstat}
restore_stops older-link-restore "${HINT} Move the"
mv "${CASE_WORK}/bam/"* "$A/"
for file in cram cram.flagstat; do
  killed_at "older-new-${file}" "$file"
  restore_stops "older-new-${file}-restore" "$KILLED"
  mv "${A}/sample1_sorted.cram.older."* "${CASE_WORK}/set-away"
  restored "older-new-${file}-done"
  rm -r "${CASE_WORK}/set-away"
done
# Another program's file keeps the folder there. It holds no CRAM any more, so it stops nothing.
older_there
run_expect 0 older-side-first "${SCRIPTS}/34-cram-archive.sh" sample1
mkdir "${A}/sample1_sorted.cram.older.aaaaaa"; : > "${A}/sample1_sorted.cram.older.aaaaaa/.DS_Store"
run_expect 0 older-side "${SCRIPTS}/34-cram-archive.sh" sample1
[ -e "${A}/sample1_sorted.cram.older.aaaaaa/.DS_Store" ] || fail "older-side: the file of another program is gone"
rm -r "${A}/sample1_sorted.cram.older.aaaaaa"
# The CRAM and its index are flushed to the disk before the BAM gives up its name. One that cannot be flushed keeps the BAM.
mkdir "${CASE_WORK}/flushbin"
cat > "${CASE_WORK}/flushbin/og" <<'FLUSH'
#!/usr/bin/env bash
if [ "$1 $2" = "setup flush" ]; then
  if [ -e "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam" ]; then echo "${*:3}" >> "${CASE_WORK}/flushed"; fi
  exit 1
fi
exec "$REAL_OG" "$@"
FLUSH
chmod +x "${CASE_WORK}/flushbin/og"
older_there
OG="${CASE_WORK}/flushbin/og" run_expect 1 older-flush "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
grep -qxF "${A}/sample1_sorted.cram ${A}/sample1_sorted.cram.crai ${A}" "${CASE_WORK}/flushed" || fail "older-flush: the CRAM, its index and their folder were not flushed"
older_kept older-flush
# The new files hold the same bytes as the older ones: a run that was killed takes none of them for its own.
run_expect 0 older-same-first "${SCRIPTS}/34-cram-archive.sh" sample1
for f in cram cram.crai cram.checksum cram.flagstat; do cp "${A}/sample1_sorted.${f}" "${CASE_WORK}/same.${f}"; done
for file in cram.checksum cram again; do
  if [ "$file" != again ]; then stopped "older-same-${file}" "$file" KILL
  else   # the run that puts the older files back is killed too
    stopped older-same-once cram KILL
    FROM=older stopped older-same-twice cram.crai KILL
  fi
  FAKE_QUICKCHECK_FAIL=cram run_expect 1 "older-same-after-${file}" "${SCRIPTS}/34-cram-archive.sh" sample1
  for f in cram cram.crai cram.checksum cram.flagstat; do
    cmp "${A}/sample1_sorted.${f}" "${CASE_WORK}/same.${f}" || fail "older-same-${file}: the older ${f} is gone"
  done
done
# When the attempt ends well, only the new files are there.
older_there
run_expect 0 older-replaced "${SCRIPTS}/34-cram-archive.sh" sample1
for f in cram cram.crai cram.checksum cram.flagstat; do
  cmp "${A}/sample1_sorted.${f}" "${CASE_WORK}/same.${f}" || fail "older-replaced: ${f} is not the new one"
done
[ -z "$(find "$A" -name '*.older.*')" ] || fail "older-replaced: the older files were left: $(ls "$A")"
rm -f "${A}/sample1_sorted.cram"*

run_expect 0 cram-keep "${SCRIPTS}/34-cram-archive.sh" sample1
[ -s "${A}/sample1_sorted.cram" ] && [ -e "${A}/sample1_sorted.cram.crai" ] || fail "no checked CRAM"
[ -s "${A}/sample1_sorted.bam" ] || fail "the BAM was deleted without --delete-bam"

# A second archive or restore while another run holds the sample's lock
# (aligned/sample1_sorted.lock) stops before it touches a file: no samtools
# call, the BAM and the CRAM as they were. This shell holds the lock on fd 8.
LOCK="${A}/sample1_sorted.lock"
command -v flock >/dev/null || fail "flock is not on PATH; the lock cases need it"
: >> "$LOCK"
exec 8<"$LOCK"
flock -n 8 || fail "the test could not take ${LOCK}"
CRAM_SUM=$(cksum < "${A}/sample1_sorted.cram")
: > "$FAKE_DOCKER_LOG"
run_expect 1 cram-locked "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
output_has cram-locked 'another archive or restore of sample1 is running'
# --restore checks the lock before it looks at the BAM, so a held lock is
# what it reports here, not the BAM that exists.
run_expect 1 cram-restore-locked "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-locked 'another archive or restore of sample1 is running'
output_lacks cram-restore-locked 'exists already'
if grep -q 'samtools' "$FAKE_DOCKER_LOG"; then fail "a run that found the lock held called samtools"; fi
[ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "a run that found the lock held deleted the BAM"
[ "$(cksum < "${A}/sample1_sorted.cram")" = "$CRAM_SUM" ] || fail "a run that found the lock held changed the CRAM"
exec 8<&-
# A run of the sample that goes on holds .run-all.lock, and its steps read the
# BAM: no archive, delete or restore under it. This shell plays that run. A
# lock whose run is gone does not stop the step.
RUN_LOCK="${GENOME_DIR}/sample1/.run-all.lock"
[ ! -e "$RUN_LOCK" ] || fail "a step that ended left ${RUN_LOCK}"
mkdir "$RUN_LOCK"; echo $$ > "${RUN_LOCK}/pid"
: > "$FAKE_DOCKER_LOG"
for mode in archive --delete-bam --restore; do
  run_expect 1 "cram-run-lock${mode}" timeout 60 "${SCRIPTS}/34-cram-archive.sh" sample1 "$mode"
  output_has "cram-run-lock${mode}" 'a run-all.sh run or another archive or restore of sample1 is running'
done
if grep -q 'samtools' "$FAKE_DOCKER_LOG"; then fail "step 34 called samtools while a run held the sample"; fi
[ "$(cat "${RUN_LOCK}/pid")" = $$ ] || fail "step 34 took the lock of a run that goes on"
[ -s "${A}/sample1_sorted.bam" ] && [ "$(cksum < "${A}/sample1_sorted.cram")" = "$CRAM_SUM" ] || fail "step 34 changed the files of a run that goes on"
# The lock goes with the run that holds it: once this shell lets go, the
# step runs. (The failed runs above, cram-fewer and cram-truncated, let go
# too: cram-keep after them took the lock.) The lock that is there then is of a
# run that was cut off, and it is what says so.
echo 99999999 > "${RUN_LOCK}/pid"
mkdir -p "${GENOME_DIR}/sample1/logs"
printf 'meta\tstarted_utc\t2026-01-03 01:00:00 UTC\nstep\t03\tplanned\n' > "${GENOME_DIR}/sample1/logs/run_status.tsv"
# still_stopped WHEN: the lock is the cut-off run's, alone, and og run state reads it
still_stopped() {
  local said
  [ "$(cat "${RUN_LOCK}/pid" 2>/dev/null)" = 99999999 ] || fail "$1: the lock of the run that was cut off is gone"
  [ "$(find "${GENOME_DIR}/sample1" -maxdepth 1 -name '.run-all.lock*' | wc -l | tr -d ' ')" = 1 ] || fail "$1: step 34 left more than that lock: $(ls -A "${GENOME_DIR}/sample1")"
  said=$("${OG:-${REPO_ROOT}/bin/og}" run state --sample sample1 --sample-dir "${GENOME_DIR}/sample1" | head -n 1)
  [ "$said" = 'Run: stopped' ] || fail "$1: og run state says '${said}', not 'Run: stopped'"
}
still_stopped 'before step 34'
mv "${A}/sample1_sorted.cram" "${A}/away.cram"
run_expect 1 cram-restore-missing "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-missing 'File not found: .*sample1_sorted.cram'
still_stopped 'a restore without a CRAM'
mv "${A}/away.cram" "${A}/sample1_sorted.cram"
mv "${A}/sample1_sorted.bam.bai" "${A}/away.bai"
run_expect 1 cram-archive-missing "${SCRIPTS}/34-cram-archive.sh" sample1
still_stopped 'an archive without a BAM index'
mv "${A}/away.bai" "${A}/sample1_sorted.bam.bai"
FAKE_QUICKCHECK_FAIL=cram run_expect 1 cram-stale-fails "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
still_stopped 'an archive that failed'

run_expect 0 cram-delete "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
[ ! -e "${A}/sample1_sorted.bam" ] && [ ! -e "${A}/sample1_sorted.bam.bai" ] || fail "--delete-bam left the BAM"

for kind in folder link; do
  if [ "$kind" = folder ]; then mkdir "${A}/sample1_sorted.bam.bai"; else ln -s "${CASE_WORK}/linked" "${A}/sample1_sorted.bam.bai"; fi
  run_expect 1 "cram-restore-${kind}" "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
  output_has "cram-restore-${kind}" '^ERROR: .*/sample1_sorted\.bam\.bai is a folder, or a link to one'
  [ ! -e "${A}/sample1_sorted.bam" ] && [ -z "$(in_the_way "${A}/sample1_sorted.bam.bai")" ] || fail "a restore beside a ${kind} named as the index wrote a file"
  if [ "$kind" = folder ]; then rmdir "${A}/sample1_sorted.bam.bai"; else rm "${A}/sample1_sorted.bam.bai"; fi
done

# One that comes just before a rename of the restore: it fails, and leaves what was there and nothing else.
cp -p "${A}/sample1_sorted.bam.checksum" "${A}/sample1_sorted.cram.checksum" "${CASE_WORK}/"
for file in bam bam.bai bam.checksum cram.checksum; do for kind in folder link; do
  case "$file" in *.checksum) rm "${A}/sample1_sorted.bam.checksum" "${A}/sample1_sorted.cram.checksum" ;; esac
  before=$(cd "$A" && find . -type f ! -name '*.flagstat' -exec cksum {} + | sort)
  late_folder late-restore "$file" "$kind" --restore
  output_has "late-restore-${kind}-${file}" '^ERROR: The restored BAM could not be put in place .* Nothing was kept\.$'
  [ "$(cd "$A" && find . -type f ! -name '*.flagstat' -exec cksum {} + | sort)" = "$before" ] || fail "a restore that found a ${kind} named ${file} left other files than before: $(ls "$A")"
  cp -p "${CASE_WORK}/sample1_sorted.bam.checksum" "${CASE_WORK}/sample1_sorted.cram.checksum" "${A}/"
done; done
# A BAM of the user's that comes just before the rename is not written over.
late late-restore bam file --restore
output_has late-restore-file-bam '^ERROR: .*/sample1_sorted[.]bam is there already: not written'
[ "$(cat "${A}/sample1_sorted.bam")" = "the user's" ] && [ ! -e "${A}/sample1_sorted.bam.bai" ] || fail "a restore wrote over a BAM that came while it worked, or left its index beside it"
rm "${A}/sample1_sorted.bam"
# A BAM, or an index, that is not the one that was checked by the time the restore ends: no BAM is at its name.
for file in bam bam.bai; do for KIND in cut zeros empty mine; do
  before=$(cd "$A" && find . -type f ! -name '*.flagstat' -exec cksum {} + | sort)
  late lost-restore "$file" "$KIND" --restore
  output_has "lost-restore-${KIND}-${file}" '^ERROR: .* Nothing was kept[.]$'
  not_there "lost-restore-${KIND}" "$file"
  [ "$(cd "$A" && find . -type f ! -name '*.flagstat' -exec cksum {} + | sort)" = "$before" ] || fail "a restore whose ${file} was replaced (${KIND}) left other files than before: $(ls "$A")"
done; done
still_stopped 'a restore that failed at a rename'

# The run that was cut off published into an --outdir of its own. Its results
# stay unreadable before the restore, while it works and after it, there and in
# the sample's folder: the lock of this step is not that run's.
OUT_DIR="${CASE_WORK}/results"
mkdir -p "${OUT_DIR}/sample1" "${GENOME_DIR}/sample1/nextflow"
printf 'run\tr1\noutdir\t%s\nend\n' "$OUT_DIR" > "${GENOME_DIR}/sample1/nextflow/open-run"
printf 'run\tr1\noutdir\t%s\nsample\t%s\nend\n' "$OUT_DIR" "${GENOME_DIR}/sample1" > "${OUT_DIR}/sample1/.owngenome-open-run"
eval "$(sed -n '/^reads_whole() {$/,/^}$/p' "${CASE_WORK}/hook")"
for dir in "$OUT_DIR" "$GENOME_DIR"; do
  [ "$(reads_whole "$dir")" = 1 ] || fail "the results of a run that was cut off can be read in ${dir} before the restore"
  rm -f "${A}/sample1_sorted.bam" "${A}/sample1_sorted.bam.bai" "${CASE_WORK}/looks"
  touch -t 202001010000 "${A}/sample1_sorted.cram"
  touch -t 202501010000 "${CASE_WORK}/a-later-result"
  FAKE_LOOK=$dir run_expect 0 cram-restore "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
  [ -s "${A}/sample1_sorted.bam" ] && [ -e "${A}/sample1_sorted.bam.bai" ] || fail "--restore wrote no BAM"
  [ "$(cat "${CASE_WORK}/looks")" = 1 ] || fail "while the restore worked, the results of the run that was cut off could be read in ${dir}"
  [ "$(reads_whole "$dir")" = 1 ] || fail "the results of a run that was cut off can be read in ${dir} after the restore"
  # A result made from an older BAM must not look newer than this one.
  [ "${A}/sample1_sorted.bam" -nt "${CASE_WORK}/a-later-result" ] || fail "the restored BAM has the time of its CRAM"
  still_stopped 'an archive and a restore that worked'
done
rm -r "$RUN_LOCK" "$OUT_DIR"
rm "${GENOME_DIR}/sample1/nextflow/open-run"
run_expect 1 cram-restore-again "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-again 'exists already; there is nothing to restore'

rm -f "${A}/sample1_sorted.bam" "${A}/sample1_sorted.bam.bai"
FAKE_CRAM_READS=999 run_expect 1 cram-restore-differs "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
[ ! -e "${A}/sample1_sorted.bam" ] && [ ! -e "${A}/sample1_sorted.part.bam" ] || fail "--restore kept a BAM that does not match the CRAM"

# A header that cannot be read does not mean "no stored MD/NM": the step stops
# before it writes a BAM decoded in another way.
FAKE_HEADER_FAIL=1 run_expect 1 cram-restore-header "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-header 'could not read the header of the CRAM'
output_lacks cram-restore-header 'regenerated from the reference'
[ ! -e "${A}/sample1_sorted.bam" ] && [ ! -e "${A}/sample1_sorted.part.bam" ] || fail "--restore wrote a BAM without the CRAM's header"

# The checksum written with the CRAM is the one a restore answers to: a CRAM
# that reads differently now is refused, and that checksum stays as it was.
SUM="${A}/sample1_sorted.cram.checksum"
grep -q good "$SUM" || fail "the archive left no checksum beside the CRAM"
FAKE_CRAM_CONTENT=changed run_expect 1 cram-restore-made "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-made 'The CRAM does not hold what .*sample1_sorted.cram.checksum recorded'
grep -q good "$SUM" || fail "a restore wrote over the checksum made with the CRAM"
[ ! -e "${A}/sample1_sorted.bam" ] && [ ! -e "${A}/sample1_sorted.part.cram.checksum" ] || fail "a refused restore left a BAM or its own checksum"
rm -f "$SUM"

# With that checksum gone the original BAM's still stands: a changed CRAM and
# the BAM made from it agree with each other, and with nothing older.
ORIGINAL="${A}/sample1_sorted.bam.checksum"
grep -q good "$ORIGINAL" || fail "the archive left no checksum of the BAM it read"
before=$(cksum < "$ORIGINAL")
FAKE_CRAM_CONTENT=changed FAKE_RESTORED_CONTENT=changed run_expect 1 cram-restore-original "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-original 'The restored BAM does not hold what .*sample1_sorted.bam.checksum recorded of the original BAM'
[ "$(cksum < "$ORIGINAL")" = "$before" ] || fail "a restore wrote over the checksum of the original BAM"
[ ! -e "${A}/sample1_sorted.bam" ] && [ ! -e "$SUM" ] || fail "a restore kept a BAM or a checksum of a CRAM that changed"
[ -z "$(find "$A" -name '*.part.*')" ] || fail "a refused restore left partial files: $(ls "$A")"
run_expect 0 cram-restore-matches "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
[ "$(cksum < "$ORIGINAL")" = "$before" ] || fail "a good restore wrote over the checksum of the original BAM"
rm -f "${A}/sample1_sorted.bam" "${A}/sample1_sorted.bam.bai" "$SUM" "$ORIGINAL"
# A CRAM from elsewhere has neither: the BAM is checked against the CRAM alone, and the step says so.
run_expect 0 cram-restore-elsewhere "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-elsewhere '^NOTE: no checksum of the original BAM or of this CRAM'
[ -s "$ORIGINAL" ] && [ -s "$SUM" ] || fail "a restore of a CRAM from elsewhere recorded no checksum"
rm -f "${A}/sample1_sorted.bam" "${A}/sample1_sorted.bam.bai" "$SUM" "$ORIGINAL"
# A checksum tool that prints the right sum and fails: no restore ends well, and none leaves a BAM or a checksum.
for file in part.bam.checksum part.cram.checksum bam bam.bai; do
  OPTION=--restore READ="sample1_sorted.${file}" TIMES=1 last_check "restore-sum-fails-${file}" 1 read fails
  output_has "restore-sum-fails-${file}" '^ERROR: .* Nothing was kept[.]$'
  [ -z "$(find "$A" -name '*.bam' -o -name '*.bai' -o -name '*.part.*' -o -name '*.checksum')" ] || fail "restore-sum-fails-${file}: a file was left: $(ls "$A")"
done

FAKE_CRAM_CONTENT=changed run_expect 1 cram-restore-content "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-content 'restored BAM content differs from the CRAM'
[ ! -e "${A}/sample1_sorted.bam" ] && [ ! -e "${A}/sample1_sorted.part.bam" ] && [ ! -e "${A}/sample1_sorted.part.bam.checksum" ] || fail "a restore content mismatch left a BAM or partial checksum"
for format in bam cram; do
  FAKE_CHECKSUM_FAIL=$format run_expect 1 "restore-checksum-fails-$format" "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
  FAKE_CHECKSUM_EMPTY=$format run_expect 1 "restore-checksum-empty-$format" "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
  [ ! -e "${A}/sample1_sorted.bam" ] && [ ! -e "${A}/sample1_sorted.part.bam" ] || fail "a restore with no checksum left a BAM"
done

FAKE_VIEW_FAIL=1 run_expect 1 cram-restore-write-fails "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
output_has cram-restore-write-fails 'samtools could not write the BAM from the CRAM'
[ ! -e "${A}/sample1_sorted.part.bam" ] || fail "a failed --restore left its partial BAM"

run_expect 2 cram-bad-option "${SCRIPTS}/34-cram-archive.sh" sample1 --delete
echo "PASS: steps 33 and 34"
