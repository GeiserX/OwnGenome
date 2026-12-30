#!/usr/bin/env bash
# A rerun that is refused or fails leaves no result of the earlier run for a
# later step or a report (withdraw_results in scripts/lib/common.sh):
#   - step 06 refuses a VCF of two samples: its earlier hits, their tables and
#     the PASS copy are gone, and steps 27 and 39 do not read them;
#   - step 07 stops on a preprocessed VCF cut short: its earlier report is gone
#     and step 27 says so, without its own earlier drug table;
#   - steps 06, 07, 11, 17, 23 and 27 leave nothing of the earlier run when an
#     input is missing;
#   - a result that cannot go stops the step.
# And a hits file of other calls than those in the folder now is left out by
# steps 23, 27, 31 and 39, whatever the file times say (hits_of_other_calls);
# the same calls, a copy with a new time and hits the record does not hold are read.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
S="${G}/sample1"
seed_reference "$G"
# Step 06 reads the whole reference for its key; 3 GB each time would take minutes.
truncate -s 4096 "$G/reference/GRCh38_no_alt_analysis_set.fasta"
seed_clinvar "$G"
seed_sample "$G" sample1
use_output_hook

cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
S="${CASE_WORK}/genome/sample1"
case "${*:2}" in
  *"/pgp-bin/og pgx origin "*) echo same; exit 0 ;;
  *pharmcat_vcf_preprocessor*)
    out=$(host_path /data/sample1.preprocessed.vcf.bgz)
    { printf '##fileformat=VCFv4.2\n'; seq 1 20000; } | gzip -c > "$out"
    if [ -e "${CASE_WORK}/cut" ]; then head -c 2000 "$out" > "${out}.cut"; mv "${out}.cut" "$out"; fi
    exit 0 ;;
  *"gzip -dc"*)
    shift
    cmd=()
    for a in "$@"; do case "$a" in /data/*) cmd+=("$(host_path "$a")") ;; *) cmd+=("$a") ;; esac; done
    exec "${cmd[@]}" ;;
  *pharmcat.jar*) printf '{"genes":{}}\n' > "$(host_path /data/sample1.report.json)"; exit 0 ;;
  *"+split-vep -l "*) printf '0\tIMPACT\n1\tSYMBOL\n2\tConsequence\n3\tCLIN_SIG\n'; exit 0 ;;
esac
"${CASE_WORK}/hook-outputs" "$@"
case "${*:2}" in
  *"query -f '%CHROM"*) echo chr1 ;;
  *"index -s "*) printf 'chr1\t248956422\t3\n' ;;
  *"index -n "*) echo 3 ;;
  *"view -H -f PASS "*) echo 1 ;;
  *"view --no-version -h "*)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$(cat "${CASE_WORK}/samples")" ;;
  *"cdna check "*) : > "${S}/clinvar/sample1_clinvar_cdna_check.tsv.part" ;;
  *"cdna scan "*) : > "${S}/clinvar/sample1_clinvar_cdna_scan.tsv.part" ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

# plant FILE...: a result of an earlier run.
plant() { local f; for f in "$@"; do mkdir -p "${f%/*}"; echo 'the earlier run' > "$f"; done; }
gone() { local n=$1 f; shift; for f in "$@"; do [ ! -e "$f" ] || fail "${n} left the earlier run's ${f#"$S"/}"; done; }
no_hits_read() { if grep -qE -- '--clinvar(-hits)? |sample1_clinvar_hits' "$FAKE_DOCKER_LOG"; then fail "$1 read the ClinVar hits"; fi; }
C="${S}/clinvar/sample1"
R06=("${C}_clinvar_hits.vcf" "${C}_clinvar_hits.tsv" "${C}_clinvar_conflicting.tsv" "${C}_clinvar_cdna_check.tsv"
  "${C}_clinvar_cdna_scan.tsv" "${C}_clinvar_deep_intronic.tsv" "${C}_pass.vcf.gz" "${C}_pass.vcf.gz.tbi" "${C}_clinvar_run.tsv")
R07=("${S}/vcf/sample1.report.json" "${S}/vcf/sample1.report.html" "${S}/vcf/sample1.report.pair.tsv" "${S}/vcf/sample1.pharmcat_run.tsv")
# shellcheck disable=SC2034 # R06 to R27 are read by name (${!n}) below
{
R11=("${S}/vcf/sample1_roh.txt" "${S}/vcf/sample1_roh_summary.txt")
R17=("${S}/cpsr/sample1.cpsr.grch38.html" "${S}/cpsr/sample1.cpsr.grch38.classification.tsv.gz" "${S}/cpsr/sample1_cpsr_cdna_check.tsv")
R23=("${S}/clinical/sample1_clinical.vcf.gz" "${S}/clinical/sample1_clinical.vcf.gz.tbi" "${S}/clinical/sample1_clinical_summary.tsv"
  "${S}/clinical/sample1_clinvar_pathogenic.vcf.gz" "${S}/clinical/sample1_cadd_high.vcf.gz")
R27=("${S}/cpic/sample1_cpic_recommendations.txt" "${S}/cpic/sample1_phenotypes.tsv" "${S}/cpic/sample1_cpic.proof"
  "${S}/cpic/sample1_cpic.run" "${S}/pypgx/sample1_pharmcat_comparison.tsv")
}
printf 'sample\tfather\tmother\tsex\tphenotype\tpartner\nsample1\t0\t0\tmale\t1\tsample2\nsample2\t0\t0\tfemale\t1\tsample1\n' > "${G}/pedigree.tsv"

# --- a first good run of steps 06 and 07, read by step 27 ---------------------------------
printf 'sample1' > "${CASE_WORK}/samples"
run_expect 0 screen "${SCRIPTS}/06-clinvar-screen.sh" sample1
[ "$(cut -f1,2 "${C}_clinvar_run.tsv" | tr '\t\n' ' ;')" = "vcf vcf/sample1.vcf.gz;hits sample1_clinvar_hits.vcf;hits sample1_clinvar_hits.tsv;" ] \
  || fail "step 06 did not write down its calls: $(cat "${C}_clinvar_run.tsv")"
run_expect 0 pharmcat "${SCRIPTS}/07-pharmacogenomics.sh" sample1
: > "$FAKE_DOCKER_LOG"
run_expect 0 drugs "${SCRIPTS}/27-cpic-lookup.sh" sample1
grep -q -- '--clinvar-hits' "$FAKE_DOCKER_LOG" || fail "step 27 did not read the hits of these calls"
: > "$FAKE_DOCKER_LOG"
run_expect 0 couple "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
grep -q 'sample1_clinvar_hits' "$FAKE_DOCKER_LOG" || fail "step 39 did not read the hits of these calls"

# --- the VCF is replaced and no step ran since: its old hits are left out -----------------
# The new VCF keeps an old time, so only its content shows the change.
V="${S}/vcf/sample1.vcf.gz"
cp "$V" "${CASE_WORK}/A"
swap() { cp "$1" "${V}.new"; touch -t 202001010000 "${V}.new"; mv -f "${V}.new" "$V"; }
echo 'other calls' > "${CASE_WORK}/B"
swap "${CASE_WORK}/B"
VEP="${S}/vep/sample1_vep.vcf.gz"
mkdir -p "${VEP%/*}"; printf '##fileformat=VCFv4.2\n#CHROM\n' | gzip -c > "$VEP"; : > "${VEP}.tbi"
for step in 23-clinical-filter 31-slivar 27-cpic-lookup 39-couple; do
  : > "$FAKE_DOCKER_LOG"
  args=(sample1); [ "$step" != 39-couple ] || args=(fam "${G}/pedigree.tsv")
  run_rc "other-${step}" "${SCRIPTS}/${step}.sh" "${args[@]}"
  output_has "other-${step}" 'WARNING: .*made from other calls than those in .*[Rr]un step 06'
  no_hits_read "step ${step}"
done
# The same calls again, and a copy with a new time: read.
swap "${CASE_WORK}/A"
touch "$V" "${R06[@]}" "${C}_clinvar_run.tsv" "${R07[@]}"
run_expect 0 same-calls "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_lacks same-calls 'WARNING: ClinVar hits'
# Other calls, and the same hits with a time after the record's (a copied folder, a
# touch): left out all the same.
swap "${CASE_WORK}/B"
touch -t 203001010000 "${C}_clinvar_hits.vcf"
: > "$FAKE_DOCKER_LOG"
run_expect 0 later-hits "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has later-hits 'WARNING: .*made from other calls than those in .*[Rr]un step 06'
no_hits_read "step 27 with the same hits and a newer time"
# Hits of other bytes than the record's are not that run's (run-all.sh writes them
# without a record), so it says nothing of them.
echo '##from=another run' >> "${C}_clinvar_hits.vcf"
: > "$FAKE_DOCKER_LOG"
run_expect 0 other-hits "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_lacks other-hits 'WARNING: ClinVar hits'
grep -q -- '--clinvar-hits' "$FAKE_DOCKER_LOG" || fail "step 27 did not read hits the record does not hold"

# --- step 06 refuses a VCF of two samples -------------------------------------------------
plant "${R06[@]}"
printf 'sample1\tsample2' > "${CASE_WORK}/samples"
run_expect 1 refused "${SCRIPTS}/06-clinvar-screen.sh" sample1
output_has refused 'holds 2 samples'
gone "the refused step 06" "${R06[@]}"
: > "$FAKE_DOCKER_LOG"
run_expect 0 drugs-after-refusal "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has drugs-after-refusal 'disease-gene contraindications are not checked'
no_hits_read "step 27 after the refusal"
: > "$FAKE_DOCKER_LOG"
run_expect 0 couple-after-refusal "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
no_hits_read "step 39 after the refusal"

# --- two people who left the pedigree -----------------------------------------------------
# Their report in the family's folder goes, and so do their copies of it. A table of other content stays.
plant "${G}/fam/couple_old1_old2.tsv" "${G}/old1/couple/old1_couple_carrier.tsv" "${G}/old2/couple/old2_couple_carrier.tsv" "${G}/old3/couple/old3_couple_carrier.tsv"
# couple_of [A B]: a couple's table, with a row for A and B.
couple_of() { printf 'gene\tpartner_a\tpartner_b\n'; [ "$#" -eq 0 ] || printf 'GENE1\t%s\t%s\n' "$1" "$2"; }
couple_of new4 old2 > "${G}/old2/couple/old2_couple_carrier.tsv"
run_expect 0 couple-of-others "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 without them in the pedigree" "${G}/fam/couple_old1_old2.tsv" "${G}/old1/couple/old1_couple_carrier.tsv"
is_table() { [ "$(cat "${G}/$1/couple/$1_couple_carrier.tsv" 2>/dev/null)" = "$(shift; couple_of "$@")" ]; }
is_table old2 new4 old2 || fail "step 39 moved a table that is not a copy of this family's"
[ -e "${G}/old3/couple/old3_couple_carrier.tsv" ] || fail "step 39 moved the table of a person whom the report does not name"
# Only the report itself is left, after a move that was cut short: it names the couple too.
left() { printf '# Couple carrier screen: %s and %s\n' "$1" "$2" > "${G}/fam/couple_$1_$2.md"; }
copy() { local s=$1; shift; mkdir -p "${G}/${s}/couple"; couple_of "$@" > "${G}/${s}/couple/${s}_couple_carrier.tsv"; }
left old1 old2; copy old1 old1 old2; copy old2 new4 old2
run_expect 0 couple-report-alone "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 after a report without its table" "${G}/fam/couple_old1_old2.md" "${G}/old1/couple/old1_couple_carrier.tsv"
is_table old2 new4 old2 || fail "step 39 moved a newer table of another couple"
left old1 old2; copy old1; copy old2
run_expect 0 couple-without-a-finding "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 after a report without a finding" "${G}/old1/couple/old1_couple_carrier.tsv" "${G}/old2/couple/old2_couple_carrier.tsv"
# A name that reads in two ways: the heading says whose it is.
left old1_x y; copy old1_x old1_x y; copy y y old1_x; copy old1; copy x_y old1 x_y
run_expect 0 couple-of-two-readings "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 after a name that reads in two ways" "${G}/old1_x/couple/old1_x_couple_carrier.tsv" "${G}/y/couple/y_couple_carrier.tsv"
if ! is_table old1 || ! is_table x_y old1 x_y; then fail "step 39 moved the tables of another couple with the same report name"; fi
# The table and the report of one name are of two couples, or the table's rows are:
# everything stays, because that name holds back the copies of both.
left old1_x y; mv "${G}/fam/couple_old1_x_y.md" "${CASE_WORK}/two.md"
for case in two-files two-rows half-row cut-heading no-columns; do
  copy old1_x old1_x y; copy y y old1_x
  case $case in
    two-files) cp "${CASE_WORK}/two.md" "${G}/fam/couple_old1_x_y.md"; couple_of old1 x_y ;;
    two-rows) couple_of old1_x y; couple_of old1 x_y | tail -n 1 ;;
    half-row) couple_of old1_x '' ;;
    # One file is of another couple, and the one that is of these two is damaged.
    cut-heading) echo '# Couple carrier' > "${G}/fam/couple_old1_x_y.md"; couple_of old1 x_y ;;
    no-columns) left old1 x_y; couple_of old1_x y | cut -f 1 ;;
  esac > "${G}/fam/couple_old1_x_y.tsv"
  cp "${G}/fam/couple_old1_x_y.tsv" "${CASE_WORK}/before.tsv"
  cp "${G}/fam/couple_old1_x_y.md" "${CASE_WORK}/before.md" 2>/dev/null || : > "${CASE_WORK}/before.md"
  run_expect 1 "couple-of-${case}" "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
  output_has "couple-of-${case}" 'cannot tell whose couple screen couple_old1_x_y is, so it moved nothing'
  cmp -s "${G}/fam/couple_old1_x_y.tsv" "${CASE_WORK}/before.tsv" || fail "${case}: step 39 moved the table of the family's folder"
  [ ! -s "${CASE_WORK}/before.md" ] || cmp -s "${G}/fam/couple_old1_x_y.md" "${CASE_WORK}/before.md" || fail "${case}: step 39 moved the report"
  if ! is_table old1_x old1_x y || ! is_table y y old1_x; then fail "${case}: step 39 moved a copy"; fi
  rm -f "${G}"/fam/couple_old1_x_y.*
done
# Every entry that step 39 would move counts, a link that leads nowhere too, and so
# does a table without a row when no report says whose it is. The check of this family
# has passed for two others, so og holds back the couple that has left it, and it does
# so after the refusal too.
F="${G}/fam"; B="${F}/couple_old1_x_y"
printf 'sample\tsex\tfather\tmother\tpartner\tsequenced\trun\nold1\tunknown\t\t\tx_y\tyes\tr\nx_y\tunknown\t\t\told1\tyes\tr\n' > "${F}/members.tsv"
mark=$(sha256sum "${F}/members.tsv" | cut -d ' ' -f 1)
printf 'sample_a\tsample_b\tverdict\trun\nold1\tx_y\tok\t%s\n' "$mark" > "${F}/relationships.tsv"
printf 'sample\tverdict\trun\nold1\tok\t%s\nx_y\tok\t%s\n' "$mark" "$mark" > "${F}/sex_check.tsv"
printf '{"sample": "old1_x", "generated_utc": "2026-01-01 00:00 UTC", "run": {"started_utc": ""}, "not_assessed": [], "manifest": [], "sections": {"couple": {"title": "Couple", "step": "39", "state": "ok", "source": "s", "data": {"partner": "y"}}}}\n' > "${CASE_WORK}/saved.json"
has_left() { # the couple of old1_x and y is held back because it left the family
  "${REPO_ROOT}/bin/og" report render --summary "${CASE_WORK}/saved.json" --sample-dir "${G}/old1_x" --json "${CASE_WORK}/asked.json" -o "${CASE_WORK}/asked.txt" > /dev/null || fail "og cannot read the saved summary"
  grep -q 'does not include both people of this couple' "${CASE_WORK}/asked.json"
}
if has_left; then fail "the couple is held back without a file of theirs"; fi
entries() { (cd "$F" && for f in couple_*; do if [ -L "$f" ]; then echo "$f -> $(readlink "$f")"; else sha256sum "$f"; fi; done); }
for case in broken-heading broken-table lone-heading lone-table rowless-alone; do
  copy old1_x old1_x y; copy y y old1_x
  case $case in
    broken-heading) couple_of old1 x_y > "${B}.tsv"; ln -s ../work/none.md "${B}.md" ;;
    broken-table) left old1 x_y; ln -s ../work/none.tsv "${B}.tsv" ;;
    lone-heading) ln -s ../work/none.md "${B}.md" ;;
    lone-table) ln -s "${CASE_WORK}/none.tsv" "${B}.tsv" ;;
    # old1 has a table without a row too, of a couple in another family: the same bytes.
    rowless-alone) copy old1; couple_of > "${B}.tsv" ;;
  esac
  entries > "${CASE_WORK}/entries"
  has_left || fail "${case}: og does not hold back the couple that has left"
  run_expect 1 "couple-of-${case}" "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
  output_has "couple-of-${case}" 'cannot tell whose couple screen couple_old1_x_y is, so it moved nothing'
  [ "$(entries)" = "$(cat "${CASE_WORK}/entries")" ] || fail "${case}: step 39 moved an entry of the family's folder"
  if ! is_table old1_x old1_x y || ! is_table y y old1_x; then fail "${case}: step 39 moved a copy"; fi
  [ "$case" != rowless-alone ] || is_table old1 || fail "${case}: step 39 moved the table of a couple in another family"
  has_left || fail "${case}: the couple that has left is open after the refusal"
  rm -f "${B}".*
done
rm -f "${F}/members.tsv" "${F}/relationships.tsv" "${F}/sex_check.tsv" "${G}/old1/couple/old1_couple_carrier.tsv"
# Links that lead to a file are read as that file.
mkdir -p "${CASE_WORK}/published"; cp "${CASE_WORK}/two.md" "${CASE_WORK}/published/r.md"; couple_of old1_x y > "${CASE_WORK}/published/t.tsv"
ln -s "${CASE_WORK}/published/r.md" "${B}.md"; ln -s "${CASE_WORK}/published/t.tsv" "${B}.tsv"
run_expect 0 couple-of-links "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 with links to both files" "${B}.tsv" "${B}.md" "${G}/old1_x/couple/old1_x_couple_carrier.tsv" "${G}/y/couple/y_couple_carrier.tsv"
# A name that reads in one way says whose it is, also when the link leads nowhere.
ln -s ../work/none.md "${F}/couple_old1_old2.md"; copy old1 old1 old2; copy old2 old2 old1
run_expect 0 couple-of-one-broken-link "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
[ ! -L "${F}/couple_old1_old2.md" ] || fail "step 39 left the link that leads nowhere"
gone "step 39 with a link that leads nowhere" "${G}/old1/couple/old1_couple_carrier.tsv" "${G}/old2/couple/old2_couple_carrier.tsv"
# A copy that leads nowhere can be anyone's: nothing goes.
left old1 old2; ln -s ../../work/none.tsv "${G}/old1/couple/old1_couple_carrier.tsv"
run_expect 1 couple-of-a-broken-copy "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
output_has couple-of-a-broken-copy 'cannot tell whose couple screen .*old1_couple_carrier.tsv is, so it moved nothing'
if [ ! -L "${G}/old1/couple/old1_couple_carrier.tsv" ] || [ ! -f "${F}/couple_old1_old2.md" ]; then fail "step 39 moved a file beside a copy that leads nowhere"; fi
rm "${G}/old1/couple/old1_couple_carrier.tsv" "${F}/couple_old1_old2.md"
# Both files of one couple.
cp "${CASE_WORK}/two.md" "${G}/fam/couple_old1_x_y.md"; couple_of old1_x y > "${G}/fam/couple_old1_x_y.tsv"
run_expect 0 couple-of-one-pair "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 with both files of one couple" "${G}/fam/couple_old1_x_y.tsv" "${G}/old1_x/couple/old1_x_couple_carrier.tsv" "${G}/y/couple/y_couple_carrier.tsv"
# A table without a row is no damage: the heading says whose both files are.
cp "${CASE_WORK}/two.md" "${G}/fam/couple_old1_x_y.md"; couple_of > "${G}/fam/couple_old1_x_y.tsv"
copy old1_x old1_x y; copy y
run_expect 0 couple-of-no-row "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 with a table without a row" "${G}/fam/couple_old1_x_y.tsv" "${G}/old1_x/couple/old1_x_couple_carrier.tsv" "${G}/y/couple/y_couple_carrier.tsv"
# The same couple in another family's folder, with a newer table.
left old1 old2; copy old1 old1 old2; mkdir -p "${G}/fam2"; couple_of old1 old2 > "${G}/fam2/couple_old1_old2.tsv"
run_expect 0 couple-of-two-families "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
is_table old1 old1 old2 || fail "step 39 moved the table that another family's folder holds"
rm -r "${G}/fam2"
# Nobody knows whose this file is: everything stays, and so does the report that holds it back.
left old1 old2; echo 'of someone' > "${G}/old2/couple/old2_couple_carrier.tsv"
run_expect 1 couple-of-nobody "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
output_has couple-of-nobody 'cannot tell whose couple screen .*old2_couple_carrier.tsv is, so it moved nothing'
if [ ! -e "${G}/fam/couple_old1_old2.md" ] || ! is_table old1 old1 old2 || [ "$(cat "${G}/old2/couple/old2_couple_carrier.tsv")" != 'of someone' ]; then
  fail "step 39 moved a file although it could not tell whose a copy is"
fi
rm "${G}/old2/couple/old2_couple_carrier.tsv"
run_expect 0 couple-without-that-file "${SCRIPTS}/39-couple.sh" fam "${G}/pedigree.tsv"
gone "step 39 without the unknown file" "${G}/fam/couple_old1_old2.md" "${G}/old1/couple/old1_couple_carrier.tsv"

# --- step 07 stops before PharmCAT --------------------------------------------------------
[ -e "${R07[0]}" ] || fail "no earlier report to test with"
touch "${CASE_WORK}/cut"
run_expect 1 cut "${SCRIPTS}/07-pharmacogenomics.sh" sample1
gone "the failed step 07" "${R07[@]}"
plant "${R27[@]}"
run_expect 1 drugs-after-cut "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has drugs-after-cut 'PharmCAT output not found'
gone "step 27 without a report" "${R27[@]}"

# --- an input is missing ------------------------------------------------------------------
rm -f "$V" "$VEP"
for step in 06-clinvar-screen 07-pharmacogenomics 11-roh-analysis 17-cpsr 23-clinical-filter; do
  n="R${step%%-*}[@]"
  plant "${!n}"
  run_expect 1 "missing-${step}" "${SCRIPTS}/${step}.sh" sample1
  gone "step ${step} without its input" "${!n}"
done

# --- a result that cannot go stops the step -----------------------------------------------
mkdir -p "${C}_clinvar_hits.vcf/kept"
: > "$FAKE_DOCKER_LOG"
run_expect 1 stuck "${SCRIPTS}/06-clinvar-screen.sh" sample1
output_has stuck 'ERROR: cannot remove the earlier run.s .*sample1_clinvar_hits\.vcf'
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then fail "step 06 went on with an earlier result in place"; fi
echo "PASS: a refused or failed rerun leaves no earlier result behind"
