#!/usr/bin/env bash
# The Nextflow pipeline given a families file (--pedigree with a leading
# family column, tests/fixtures/families/stub_families.tsv), in stub runs of
# the stub samplesheet (no containers):
#   - two families without --family_name stop the run before any task and
#     name both families;
#   - --family_name family_b runs family_b and publishes it under
#     <outdir>/family_b/: members.tsv, the family's own pedigree.tsv,
#     family_plan.tsv and the couple tables, and nothing under <outdir>/family/;
#   - red control: the same run on a copy whose modules publish to the
#     literal family/ folder leaves no family_plan.tsv under family_b/;
#   - the stub pedigree without the column still publishes under
#     <outdir>/family/ (couple-carrier-1.sh checks that on real tools);
#   - a name that no new family can have (it starts with a dot), given with
#     --family_name, without --pedigree too, or anywhere in the file, and a column that is there twice
#     stop the run before any task, and nothing in the folder moves;
#   - a family folder that holds the results of another family, or of this one
#     with a person exchanged, stops the run, at launch or when that family
#     wrote it during the setup or while the samples were called. A family
#     that only lost people, or only gained some, runs into its folder again.
#     A folder whose members.tsv has a column twice, or no 'sample' column, stops the run too;
#   - red controls: without the check the exchange runs, and a check that stops
#     for every missing person stops the smaller family too.
# It also checks the joint-calling presets for WGS, exome, and supplied gVCFs.
. "$(dirname "$0")/lib.sh"

FAMS="${REPO}/tests/fixtures/families/stub_families.tsv"
# The profile turns KIR typing on, which needs hla_typing: a params file turns it off.
echo '{"kir": false}' > "${CASE_TMP}/no-kir.json"
stub() {  # stub TREE NAME [nextflow options]: a stub run of TREE's main.nf, output in CASE_TMP/NAME
  local tree=$1 name=$2; shift 2
  rm -rf "${CASE_TMP:?}/${name}"
  ( cd "$tree" && nextflow run main.nf -profile test_all -stub -ansi-log false --outdir "${CASE_TMP}/${name}/out" \
      -work-dir "${CASE_TMP}/${name}/work" --tools "${STUB_TOOLS:-clinvar,html_report}" \
      -params-file "${CASE_TMP}/no-kir.json" "$@" ) \
    > "${CASE_TMP}/${name}.log" 2>&1
}
tasks() { find "$1" -name .command.run -exec sed -n "s/^### name: [\"']\(.*\)[\"']\$/\1/p" {} + | grep -c "$2" || true; }

glnexus_options() {
  find "${CASE_TMP}/$1/work" -name .command.sh -exec grep -hF 'glnexus_cli --config ' {} + 2>/dev/null
}

# --- 1. two families, no --family_name: the run stops and lists them --------------------
stub "$REPO" both --pedigree "$FAMS"
RC=$?
tail -n 5 "${CASE_TMP}/both.log"
check "two families without --family_name: the run fails (exit ${RC})" test "$RC" -ne 0
check "and names both families" grep -q 'holds 2 families (family_a, family_b): name the one to run with --family_name' "${CASE_TMP}/both.log"
check_eq "before any family task" "$(tasks "${CASE_TMP}/both/work" FAMILY_PREPARE)" 0

# --- 2. --family_name family_b: published under family_b/ -----------------------------------
stub "$REPO" famb --pedigree "$FAMS" --family_name family_b
RC=$?
tail -n 5 "${CASE_TMP}/famb.log"
O="${CASE_TMP}/famb/out"
check_eq "--family_name family_b: exit" "$RC" 0
check_eq "one FAMILY_PREPARE task" "$(tasks "${CASE_TMP}/famb/work" FAMILY_PREPARE)" 1
for f in family_plan.tsv members.tsv pedigree.tsv family.vcf.gz relationships.tsv; do
  check "family_b/${f} is published" test -e "${O}/family_b/${f}"
done
check "the couple table of the two partners is under family_b/" sh -c "ls '${O}/family_b/' | grep -q '^couple_stub_bam_stub_fastq\.tsv$'"
check "each partner's copy stays in its own folder" test -e "${O}/stub_bam/couple/stub_bam_couple_carrier.tsv"
check "nothing is published under family/" test ! -e "${O}/family"
check "WGS family called in this run uses DeepVariantWGS" \
  has 'glnexus_cli --config DeepVariantWGS' "$(glnexus_options famb)"

# --- 3. red control: modules that publish to the literal family/ ----------------------------
RED="${CASE_TMP}/red-tree"
rm -rf "$RED"; mkdir -p "$RED"
git -C "$REPO" ls-files -z | (cd "$REPO" && tar --null -T - -cf -) | tar -xf - -C "$RED"
# shellcheck disable=SC2016  # the Groovy expression, literally
sed -i 's/\${params.family_name ?: '"'"'family'"'"'}/family/g' "$RED"/modules/local/*/main.nf
check "red control: no publishDir of the copy's modules names --family_name" sh -c "! grep -q 'params.family_name ?:' '${RED}'/modules/local/*/main.nf"
stub "$RED" red --pedigree "$FAMS" --family_name family_b
check "red: without the change family_plan.tsv is not under family_b/" test ! -e "${CASE_TMP}/red/out/family_b/family_plan.tsv"
check "red: it went to family/ instead" test -e "${CASE_TMP}/red/out/family/family_plan.tsv"
rm -rf "$RED" "${CASE_TMP}/red"

# --- 4. a pedigree without the column: family/ as before ------------------------------------
stub "$REPO" plain --pedigree "${REPO}/assets/stub/pedigree.tsv"
RC=$?
check_eq "the stub pedigree without the family column: exit" "$RC" 0
check "it publishes under family/" test -e "${CASE_TMP}/plain/out/family/family_plan.tsv" -a -e "${CASE_TMP}/plain/out/family/members.tsv"
check "and has no family_b/ folder" test ! -e "${CASE_TMP}/plain/out/family_b"

# --- 4a. names that no new family can have --------------------------------------------------
NAMES="${CASE_TMP}/names-out"
rm -rf "${NAMES:?}"
# refused NAME TEXT PEDIGREE [nextflow options]: the run stops with TEXT, and earlier results stay. '' is no
# --pedigree at all.
refused() {
  local name=$1 text=$2 ped=$3 d; shift 3
  for d in family .fa family_b; do
    mkdir -p "${NAMES}/${d}"
    printf 'sample\tsex\nstub_bam\tmale\nstub_fastq\tmale\n' > "${NAMES}/${d}/members.tsv"
    echo earlier > "${NAMES}/${d}/de_novo.tsv"
  done
  stub "$REPO" "$name" ${ped:+--pedigree "$ped"} --outdir "$NAMES" "$@"
  RC=$?
  check "${name}: the run stops (exit ${RC})" test "$RC" -ne 0
  check "${name}: it says why" grep -qF -- "$text" "${CASE_TMP}/${name}.log"
  check_eq "${name}: before any task" "$(tasks "${CASE_TMP}/${name}/work" .)" 0
  for d in family .fa family_b; do
    check_eq "${name}: ${d}/ is as it was" "$(cat "${NAMES}/${d}/de_novo.tsv")$(find "${NAMES}/${d}" -name previous)" earlier
  done
}
NBSP=$'\302\240'
DOT="names the family's folder, and a name that starts with '.' hides it: remove the dot, for example 'fa'."
ONE="${CASE_TMP}/one-family.tsv" OTHER="${CASE_TMP}/other-family.tsv" TWICE="${CASE_TMP}/twice.tsv"
sed -n -e 's/^family_b/.fa/p' -e '/^family\t/p' "$FAMS" > "$ONE"
sed 's/^family_a/.fa/' "$FAMS" > "$OTHER"
printf '##sample\tsex\tSample\nstub_bam\tmale\tstub_bam\nstub_fastq\tmale\tstub_fastq\n' > "$TWICE"
refused dot-only "the family name '.fa' ${DOT}" "$ONE"
refused dot-other "the family name '.fa' ${DOT}" "$OTHER" --family_name family_b
refused dot-given "--family_name '.fa' ${DOT}" "${REPO}/assets/stub/pedigree.tsv" --family_name .fa
refused no-pedigree-dot "--family_name '.fa' ${DOT}" '' --family_name .fa
refused no-pedigree-up "--family_name '..' ${DOT%"'fa'."}'family'." '' --family_name ..
refused column-twice "the column 'sample' is in the header twice: keep one." "$TWICE"
# og takes a no-break space off a name too
printf 'sample\tsex\t%sSample\nstub_bam\tmale\tstub_bam\nstub_fastq\tmale\tstub_fastq\n' "$NBSP" > "$TWICE"
refused column-space "the column 'sample' is in the header twice: keep one." "$TWICE"
sed 's/^family_a/f a/' "$FAMS" > "$OTHER"
refused space-other "the family name 'f a' names the family's folder: use only a-z" "$OTHER" --family_name family_b
# Every '#' before the header goes, and a no-break space beside a name, as in og family prepare.
{ printf '##'; sed "s/^sample/${NBSP}Sample${NBSP}/; s/^stub_bam/${NBSP}stub_bam/" "${REPO}/assets/stub/pedigree.tsv"; } > "$ONE"
check_eq "hashes: two no-break spaces in the header, one before a sample" "$(grep -o "$NBSP" "$ONE" | grep -c .)" 3
stub "$REPO" hashes --pedigree "$ONE"
check_eq "a header with two '#' and no-break spaces: exit" "$?" 0
rm -rf "${NAMES:?}" "${CASE_TMP:?}"/{dot-only,dot-other,dot-given,no-pedigree-dot,no-pedigree-up,column-twice,column-space,space-other,hashes}

# --- 4b. a second family never goes into the folder of another one --------------------------
# The stubs write no people, so the members.tsv of the earlier run is written here.
members() {  # members FILE NAME...: the members.tsv of a family of these people
  local f=$1 s; shift
  mkdir -p "${f%/*}"
  { printf 'sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\trun\n'; for s; do printf '%s\t\t\t\t\tyes\tyes\tab-1\n' "$s"; done; } > "$f"
}
stub_in() {  # stub_in TREE NAME PEDIGREE OUTDIR [nextflow options]: a stub run into a folder that is there already
  local tree=$1 name=$2 ped=$3 out=$4; shift 4
  stub "$tree" "$name" --pedigree "$ped" --outdir "$out" "$@"
}
COUPLE="${REPO}/assets/stub/pedigree.tsv"   # stub_bam and stub_fastq, partners
# The two and a child of theirs, not sequenced. The file holds each value that
# names nobody: '.', '0', '-9' and an empty cell.
CHILD2="${CASE_TMP}/child2.tsv"
printf 'sample\tsex\tfather\tmother\tpartner\nstub_bam\tmale\t.\t0\tstub_fastq\nstub_fastq\tmale\t-9\t\tstub_bam\nchild_2\tfemale\tstub_bam\tstub_fastq\t.\n' > "$CHILD2"
stops() {  # stops NAME OUT PEOPLE: the run NAME stopped and named PEOPLE, and OUT/family has the members of before.tsv
  check "${1}: the run stops (exit ${RC})" test "$RC" -ne 0
  check "${1}: the error names the people and the way out" \
    grep -qF "holds the results of a family with ${3} instead. Give this family a folder of its own with --family_name" "${CASE_TMP}/${1}.log"
  check "${1}: the earlier members.tsv is as it was" cmp "${CASE_TMP}/before.tsv" "${2}/family/members.tsv"
}
TAKEN="${CASE_TMP}/taken-out"; SWAP="${CASE_TMP}/swap-out"; LESS="${CASE_TMP}/less-out"
MORE="${CASE_TMP}/more-out"; LATE="${CASE_TMP}/late-out"; SETUP="${CASE_TMP}/setup-out"
DOUBLE="${CASE_TMP}/double-out"
rm -rf "${DOUBLE:?}" "${TAKEN:?}" "${SWAP:?}" "${LESS:?}" "${MORE:?}" "${LATE:?}" "${SETUP:?}"
# Another family that shares one person
members "${TAKEN}/family/members.tsv" child_a stub_bam
cp "${TAKEN}/family/members.tsv" "${CASE_TMP}/before.tsv"
echo child_a > "${TAKEN}/family/de_novo.tsv"
stub_in "$REPO" taken "$COUPLE" "$TAKEN"; RC=$?
stops taken "$TAKEN" 'child_a, not in --pedigree, which names stub_fastq'
check_eq "taken: it stops before any task" "$(tasks "${CASE_TMP}/taken/work" .)" 0
check_eq "taken: the other family's de_novo.tsv is as it was" "$(cat "${TAKEN}/family/de_novo.tsv")" child_a
stub_in "$REPO" taken-named "$COUPLE" "$TAKEN" --family_name second
check_eq "the same run with --family_name: exit" "$?" 0
check "it publishes under its own folder" test -e "${TAKEN}/second/members.tsv" -a -e "${TAKEN}/second/de_novo.tsv"
check "beside the other family's, unchanged" cmp "${CASE_TMP}/before.tsv" "${TAKEN}/family/members.tsv"
# The same parents with one child, then with another one
members "${SWAP}/family/members.tsv" child_1 stub_bam stub_fastq
cp "${SWAP}/family/members.tsv" "${CASE_TMP}/before.tsv"
stub_in "$REPO" exchanged "$CHILD2" "$SWAP"; RC=$?
stops exchanged "$SWAP" 'child_1, not in --pedigree, which names child_2'
# A members.tsv with a column twice, or without a 'sample' column, does not say who is in it.
# unclear NAME FIRST SECOND TEXT: the first two columns are called FIRST and SECOND, and the run stops with TEXT
unclear() {
  local name=$1 first=$2 second=$3 text=$4
  rm -rf "${DOUBLE:?}"
  members "${DOUBLE}/family/members.tsv" stub_bam stub_fastq
  awk -F'\t' -v OFS='\t' -v a="$first" -v b="$second" '{ $1 = (NR == 1 ? a : $1) OFS (NR == 1 ? b : NR == 2 ? "child_1" : $1) } 1' \
    "${DOUBLE}/family/members.tsv" > "${CASE_TMP}/before.tsv"
  check_eq "${name}: the earlier members.tsv has two lists" "$(cut -f1,2 "${CASE_TMP}/before.tsv" | tr '\t\n' ', ')" \
    "${first},${second} stub_bam,child_1 stub_fastq,stub_fastq "
  cp "${CASE_TMP}/before.tsv" "${DOUBLE}/family/members.tsv"
  echo child_1 > "${DOUBLE}/family/de_novo.tsv"
  stub_in "$REPO" "$name" "$COUPLE" "$DOUBLE"; RC=$?
  check "${name}: the run stops (exit ${RC})" test "$RC" -ne 0
  check "${name}: it says why" grep -qF "${DOUBLE}/family/members.tsv: ${text}" "${CASE_TMP}/${name}.log"
  check_eq "${name}: before any task" "$(tasks "${CASE_TMP}/${name}/work" .)" 0
  check "${name}: the earlier members.tsv is as it was" cmp "${CASE_TMP}/before.tsv" "${DOUBLE}/family/members.tsv"
  check_eq "${name}: the earlier de_novo.tsv too, with no previous/" \
    "$(cat "${DOUBLE}/family/de_novo.tsv")$(find "${DOUBLE}/family" -name previous)" child_1
}
unclear column-double sample Sample "the column 'sample' is in the header twice: keep one."
unclear column-double-space sample "${NBSP}Sample" "the column 'sample' is in the header twice: keep one."
unclear column-none name note "the first line must be a header with a 'sample' column."
# The people are in the column named sample, wherever it stands
awk -F'\t' -v OFS='\t' '{ print $2, $1 }' "${CASE_TMP}/before.tsv" | sed '1s/.*/note\tSample/' > "${DOUBLE}/family/members.tsv"
stub_in "$REPO" column-moved "$COUPLE" "$DOUBLE"
check_eq "a sample column that is not the first: exit" "$?" 0
# The same family with two people fewer, then with one more
members "${LESS}/family/members.tsv" child_2 grandma old_partner stub_bam stub_fastq
echo grandma > "${LESS}/family/de_novo.tsv"
stub_in "$REPO" removed "$CHILD2" "$LESS"
check_eq "the same family with two people fewer: exit" "$?" 0
check "it writes its folder again" sh -c "test -e '${LESS}/family/de_novo.tsv' && ! grep -q grandma '${LESS}/family/de_novo.tsv' '${LESS}/family/members.tsv'"
check_eq "and keeps the earlier result in previous/" "$(cat "${LESS}"/family/previous/*/de_novo.tsv)" grandma
members "${MORE}/family/members.tsv" stub_bam stub_fastq
stub_in "$REPO" added "$CHILD2" "$MORE"
check_eq "the same family with one person more: exit" "$?" 0
check "it writes its folder again too" test -e "${MORE}/family/de_novo.tsv"
# Two runs at the same time: the other family's files arrive while this run calls its samples
members "${CASE_TMP}/before.tsv" child_a stub_bam
printf "process { withName: 'DEEPVARIANT' { beforeScript = \"mkdir -p '%s/family' && cp '%s/before.tsv' '%s/family/members.tsv'\" } }\n" \
  "$LATE" "$CASE_TMP" "$LATE" > "${CASE_TMP}/late.config"
stub_in "$REPO" late "$COUPLE" "$LATE" -c "${CASE_TMP}/late.config"; RC=$?
stops late "$LATE" 'child_a, not in --pedigree, which names stub_fastq'
check_ge "late: it stops after the calls" "$(tasks "${CASE_TMP}/late/work" DEEPVARIANT)" 1
check_eq "late: and before any family task" "$(tasks "${CASE_TMP}/late/work" FAMILY_PREPARE)" 0

red_tree() {  # a fresh copy of the tree in RED
  rm -rf "${RED:?}"; mkdir -p "$RED"
  git -C "$REPO" ls-files -z | (cd "$REPO" && tar --null -T - -cf -) | tar -xf - -C "$RED"
}
# The same between the check at launch and the family workflow: a copy of the
# tree writes the other family's files there. They stay where they are.
red_tree
mkdir -p "${SETUP}/family"
echo child_a > "${CASE_TMP}/before-de_novo.tsv"
sed -i "/^    ch_family_versions = Channel.empty()\$/a\\    file('${CASE_TMP}/before.tsv').copyTo('${SETUP}/family/members.tsv')\\n    file('${CASE_TMP}/before-de_novo.tsv').copyTo('${SETUP}/family/de_novo.tsv')" "${RED}/main.nf"
check_eq "setup: the copy writes the two files" "$(grep -c "copyTo('${SETUP}/family/" "${RED}/main.nf")" 2
stub_in "$RED" setup "$COUPLE" "$SETUP"; RC=$?
stops setup "$SETUP" 'child_a, not in --pedigree, which names stub_fastq'
check_eq "setup: it stops before any task" "$(tasks "${CASE_TMP}/setup/work" .)" 0
check "setup: the other family's de_novo.tsv is still in its place" cmp "${CASE_TMP}/before-de_novo.tsv" "${SETUP}/family/de_novo.tsv"

# Red controls: two of these runs on copies of the tree with another rule
red_rule() {  # red_rule RULE: a copy of the tree whose check stops the run for RULE
  red_tree
  sed -i "s/^    gone && added ? /    ${1} ? /" "${RED}/main.nf"
  check "red control: the copy's check stops the run for '${1}'" grep -q "^    ${1} ? " "${RED}/main.nf"
}
red_rule false
stub_in "$RED" red "$CHILD2" "$SWAP"
check_eq "red: without the check the run with the exchanged child goes on: exit" "$?" 0
check "red: and replaces the first child's members.tsv" sh -c "! grep -q child_1 '${SWAP}/family/members.tsv'"
red_rule gone
members "${LESS}/family/members.tsv" child_2 grandma old_partner stub_bam stub_fastq
stub_in "$RED" red "$CHILD2" "$LESS"; RC=$?
check "red: a check for missing people alone stops the smaller family (exit ${RC})" test "$RC" -ne 0
check "red: with this check's message" grep -q 'holds the results of a family with grandma, old_partner, not in --pedigree' "${CASE_TMP}/red.log"
rm -rf "${CASE_TMP:?}"/{both,famb,plain,taken,taken-named,exchanged,column-double,column-double-space,column-none,column-moved,removed,added,late,setup,red}
rm -rf "${RED:?}" "${DOUBLE:?}" "${TAKEN:?}" "${SWAP:?}" "${LESS:?}" "${MORE:?}" "${LATE:?}" "${SETUP:?}"

# --- 5. family preset follows the assay when every member is called here -------------------
BED="${CASE_TMP}/family-capture.bed"
printf 'chr1\t0\t5\n' > "$BED"
STUB_TOOLS=sample_qc stub "$REPO" exome --pedigree assets/stub/pedigree.tsv --model_type WES --capture_bed "$BED"
check_eq "WES family: exit" "$?" 0
check "WES family called in this run uses DeepVariantWES" \
  has 'glnexus_cli --config DeepVariantWES' "$(glnexus_options exome)"

# One family member supplies a gVCF, and the other is called from a BAM.
# The run's model alone cannot select the preset for this mixed input.
MIXED_PED="${CASE_TMP}/mixed-pedigree.tsv"
MIXED_SHEET="${CASE_TMP}/mixed-samplesheet.csv"
printf 'sample\tsex\nstub_bam\tmale\nstub_sample\tfemale\n' > "$MIXED_PED"
GVCF="${CASE_TMP}/stub_sample.g.vcf.gz"
{
  printf '##fileformat=VCFv4.2\n##source=DeepVariant\n##contig=<ID=chr1,length=10>\n'
  printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tstub_sample\n'
  printf 'chr1\t1\t.\tN\t<*>\t.\tPASS\tEND=4\tGT\t0/0\n'
  printf 'chr1\t5\t.\tN\tA\t50\tPASS\t.\tGT\t0/1\n'
} | gzip -c > "$GVCF"
# The stub precheck does not open the contents or index. Record the
# deliberately small pair so the launcher's provenance check can run.
touch "${GVCF}.tbi"
if bash "${REPO}/scripts/lib/input-validation.sh" record-pair DeepVariant \
    "families-file-1/stub_sample" "Stub reference block and the same alternate as the stub variant file" \
    "${REPO}/assets/stub/sample.vcf.gz" "${REPO}/assets/stub/sample.vcf.gz.tbi" "$GVCF" "${GVCF}.tbi" \
    > "${GVCF}.pair.tsv"; then
  pass "the mixed stub inputs have call-pair provenance"
else
  fail "could not record the mixed stub pair"
fi
{
  printf 'sample,bam,bam_index,vcf,vcf_index,gvcf,gvcf_index,sex\n'
  printf 'stub_bam,assets/stub/sample.bam,assets/stub/sample.bam.bai,,,,,male\n'
  printf 'stub_sample,,,assets/stub/sample.vcf.gz,assets/stub/sample.vcf.gz.tbi,%s,%s,female\n' "$GVCF" "${GVCF}.tbi"
} > "$MIXED_SHEET"
STUB_TOOLS=mosdepth stub "$REPO" mixed --input "$MIXED_SHEET" --pedigree "$MIXED_PED"
RC=$?
check "mixed input without --glnexus_preset stops (exit ${RC})" test "$RC" -ne 0
check "mixed input error names the required flag" grep -q 'requires --glnexus_preset' "${CASE_TMP}/mixed.log"
check "mixed input stops before any joint call" test -z "$(glnexus_options mixed)"

STUB_TOOLS=mosdepth stub "$REPO" restricted --pedigree assets/stub/pedigree.tsv --intervals chr1:1-5
RC=$?
check "restricted calls without --glnexus_preset stop (exit ${RC})" test "$RC" -ne 0
check "restricted call error names the required flag" grep -q 'requires --glnexus_preset' "${CASE_TMP}/restricted.log"

STUB_TOOLS=mosdepth stub "$REPO" targeted --input "$MIXED_SHEET" --pedigree "$MIXED_PED" \
  --intervals chr1:1-5 --glnexus_preset DeepVariantWES
check_eq "explicit targeted preset: exit" "$?" 0
check "explicit targeted preset reaches GLnexus" has 'glnexus_cli --config DeepVariantWES' "$(glnexus_options targeted)"

# --- 6. a supplied family gVCF from another caller stops before the joint call -------------
# The same pair recorded as HaplotypeCaller's: GLnexus's DeepVariant preset
# would read its fields on DeepVariant's scale.
HC_DIR="${CASE_TMP}/hc-input"
mkdir -p "$HC_DIR"
cp "$GVCF" "${GVCF}.tbi" "$HC_DIR/"
HC_GVCF="${HC_DIR}/stub_sample.g.vcf.gz"
bash "${REPO}/scripts/lib/input-validation.sh" record-pair HaplotypeCaller \
  "families-file-1/stub_sample-hc" "Stub reference block and the same alternate as the stub variant file" \
  "${REPO}/assets/stub/sample.vcf.gz" "${REPO}/assets/stub/sample.vcf.gz.tbi" "$HC_GVCF" "${HC_GVCF}.tbi" \
  > "${HC_GVCF}.pair.tsv"
sed "s#${GVCF}#${HC_GVCF}#g" "$MIXED_SHEET" > "${CASE_TMP}/hc-samplesheet.csv"
STUB_TOOLS=mosdepth stub "$REPO" hc --input "${CASE_TMP}/hc-samplesheet.csv" --pedigree "$MIXED_PED" \
  --intervals chr1:1-5 --glnexus_preset DeepVariantWES
RC=$?
check "a HaplotypeCaller family gVCF stops the run (exit ${RC})" test "$RC" -ne 0
check "the error names the member and the caller" \
  grep -q "Sample 'stub_sample' is in --pedigree, and its gVCF's call-pair record .* names the caller 'HaplotypeCaller'" "${CASE_TMP}/hc.log"
check "it stops before any joint call" test -z "$(glnexus_options hc)"
finish
