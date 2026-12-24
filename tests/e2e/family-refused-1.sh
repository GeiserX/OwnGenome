#!/usr/bin/env bash
# A family run into a results folder that already holds the family's earlier
# run: the relationship verdict there is always this run's, never the earlier
# one's. A synthetic trio on 300 kb of chr21, FATHER, MOTHER (partners) and
# CHILD, and a second CHILD file with the genotypes of an unrelated person,
# through the whole family workflow (joint call, shared segments and the
# couple screen included) and through step 38.
#   - the trio passes; then the same family with the wrong CHILD, into the same
#     folder, is refused: the run fails and names the pairs, relationships.tsv
#     and the live page's family.json say mismatch, and no phasing, report,
#     shared segments or couple screen ran (the trace);
#   - every run after the first is a -resume, so a table can come from the
#     cache: the refused run again refuses again, and the right CHILD puts the
#     "ok" table and the members table back;
#   - in an empty folder the other way round: the refused run leaves its
#     table, the trio passes, and the refused run refuses again;
#   - a pedigree that names only the couple still gets its couple screen;
#   - no refused or stopped run leaves a result of an earlier run in the
#     family folder: the joint call, the phased call, the tables, maps, shared
#     segments and reports go to previous/. This holds when the check is refused
#     before this run's own joint call is written, as with real genomes, where
#     the joint call takes longer. After a refusal every file in the folder is
#     compared with a list, so an output nobody listed fails;
#   - step 38 does the same on a pass, a refusal and a stop in GLnexus.
# Cost: about 4 minutes.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

F="${E2E_WORK}/genome-refused"
REF=reference/GRCh38_no_alt_analysis_set.fasta
docker run --rm -v "${E2E_WORK}:/w" "$BCFTOOLS_IMAGE" rm -rf /w/genome-refused
rm -rf "${CASE_TMP:?}"/*
mkdir -p "${F}/reference" "${F}/swapped/reference" "${F}/panel/panel" "${F}/panel/maps" "${F}/panel/model"
export GENOME_DIR="$F"

# --- 1. The reference, the sites and the four people -------------------------------------
# rnd: a fixed sequence, the same with every awk
# shellcheck disable=SC2016  # awk program
RND='function rnd(n) { seed = (seed * 16807) % 2147483647; return int(seed / 2147483647 * n) }'
awk "$RND"' BEGIN { seed = 102; print ">chr21"
  for (i = 0; i < 5000; i++) { l = ""; for (j = 0; j < 60; j++) l = l substr("ACGT", rnd(4) + 1, 1); print l }
  l = sprintf("%60s", ""); gsub(/ /, "N", l); for (i = 5000; i < 778499; i++) print l; print substr(l, 1, 43) }' > "${F}/${REF}"
sam faidx "$REF"
cp "${F}/${REF}.fai" "${F}/swapped/reference/"
# genotypes.tsv: POS REF ALT, then FATHER, MOTHER, CHILD, OTHER and two panel
# people as a|b. CHILD has the first copy of each parent.
awk "$RND"' BEGIN { seed = 2021 } NR > 1 && NR <= 5001 { s = s $0 }
  END { for (p = 1001; p < 299000; p += 100) {
    r = substr(s, p, 1); a = r == "A" ? "C" : "A"
    for (i = 0; i < 10; i++) h[i] = rnd(2)
    printf "%d\t%s\t%s\t%d|%d\t%d|%d\t%d|%d\t%d|%d\t%d|%d\t%d|%d\n", p, r, a, h[0], h[1], h[2], h[3], h[0], h[2], h[4], h[5], h[6], h[7], h[8], h[9] } }' \
  "${F}/${REF}" > "${F}/genotypes.tsv"
check_ge "synthetic sites" "$(wc -l < "${F}/genotypes.tsv" | tr -d ' ')" 2000

HEAD='##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description="All filters passed">\n##contig=<ID=chr21,length=46709983>\n'
# gvcf DIR SAMPLE COLUMN: a DeepVariant-style gVCF of the genotypes in COLUMN, and its VCF
# (recorded as DeepVariant's: the family joint call takes no other caller's gVCFs)
gvcf() {
  mkdir -p "${1}/${2}/vcf"
  {
    # shellcheck disable=SC2059  # the header holds the escapes
    printf "$HEAD"'##source=DeepVariant\n##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
    printf '##FORMAT=<ID=%s,Number=%s,Type=%s,Description="%s">\n' GT 1 String Genotype GQ 1 Integer Quality DP 1 Integer Depth \
      MIN_DP 1 Integer "Minimum depth" AD R Integer "Allele depths" VAF A Float "Allele fractions" PL G Integer Likelihoods
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$2"
    awk -F'\t' -v c="$3" '{ n = substr($c, 1, 1) + substr($c, 3, 1) }
      n == 0 { printf "chr21\t%s\t.\t%s\t<*>\t0\t.\tEND=%s\tGT:GQ:MIN_DP:PL\t0/0:50:30:0,90,990\n", $1, $2, $1 }
      n == 1 { printf "chr21\t%s\t.\t%s\t%s,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t0/1:40:30:15,15,0:0.5,0:40,0,40,990,990,990\n", $1, $2, $3 }
      n == 2 { printf "chr21\t%s\t.\t%s\t%s,<*>\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:40:30:0,30,0:1,0:60,40,0,990,990,990\n", $1, $2, $3 }' "${F}/genotypes.tsv"
  } > "${1}/${2}/vcf/${2}.g.vcf"
  GENOME_DIR=$1 bcf view -Oz -o "${2}/vcf/${2}.g.vcf.gz" --write-index=tbi "${2}/vcf/${2}.g.vcf" &&
    GENOME_DIR=$1 PAIR_CALLER=DeepVariant fixture_variant_mate "$2" "This case generates the synthetic gVCF and derives its VCF."
}
gvcf "$F" FATHER 4 && gvcf "$F" MOTHER 5 && gvcf "$F" CHILD 6 && gvcf "${F}/swapped" CHILD 7
check_eq "the four call pairs are written" "$?" 0
{
  # shellcheck disable=SC2059
  printf "$HEAD"'##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  awk -F'\t' '{ printf "chr21\t%s\t.\t%s\t%s\t.\tPASS\tAF=0.5\n", $1, $2, $3 }' "${F}/genotypes.tsv"
} > "${F}/sites.vcf"
# One pathogenic record at a site where FATHER is heterozygous, for the couple screen
{
  # shellcheck disable=SC2059
  printf "$HEAD"'##fileDate=2026-12-01\n'
  printf '##INFO=<ID=%s,Number=.,Type=String,Description="ClinVar">\n' ALLELEID CLNDN CLNREVSTAT CLNSIG CLNVC GENEINFO
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  awk -F'\t' '$4 == "0|1" { printf "chr21\t%s\t900000201\t%s\t%s\t.\t.\tALLELEID=1;CLNDN=Synthetic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;CLNSIG=Pathogenic;CLNVC=single_nucleotide_variant;GENEINFO=SNAP25:6616\n", $1, $2, $3; exit }' "${F}/genotypes.tsv"
} > "${F}/clinvar.vcf"
bcf view -Oz -o clinvar.vcf.gz --write-index=tbi clinvar.vcf
# A panel of the two other people, for the shared segments
{
  # shellcheck disable=SC2059
  printf "$HEAD"'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\n'
  awk -F'\t' '{ printf "chr21\t%s\t.\t%s\t%s\t.\tPASS\t.\tGT\t%s\t%s\n", $1, $2, $3, $8, $9 }' "${F}/genotypes.tsv"
} > "${F}/panel.vcf"
bcf view -Oz -o panel/panel/chr21.vcf.gz --write-index=tbi panel.vcf
printf 'chr21 . 0 1\nchr21 . 30 300000\n' > "${F}/panel/maps/chr21.map"
touch "${F}/panel/panel/DONE" "${F}/panel/model/DONE"
printf 'sample\tsex\tfather\tmother\tpartner\nCHILD\tmale\tFATHER\tMOTHER\t.\nFATHER\tmale\t.\t.\tMOTHER\nMOTHER\tfemale\t.\t.\tFATHER\n' > "${F}/pedigree.tsv"
# The refused runs also name a grandmother nobody sequenced, so their members.tsv differs
{ sed 's/^MOTHER\tfemale\t\.\t\./MOTHER\tfemale\t.\tGRANDMA/' "${F}/pedigree.tsv"; printf 'GRANDMA\tfemale\t.\t.\t.\n'; } > "${F}/pedigree_refused.tsv"
# The couple alone, with no child
grep -v '^CHILD' "${F}/pedigree.tsv" > "${F}/pedigree_couple.tsv"
# FATHER as his own father: og family prepare stops on it, before the check
sed 's/^FATHER\tmale\t\./FATHER\tmale\tFATHER/' "${F}/pedigree.tsv" > "${F}/pedigree_broken.tsv"

# --- 2. The pipeline ------------------------------------------------------------------------
row() { printf '%s,%s.vcf.gz,%s.vcf.gz.tbi,%s.g.vcf.gz,%s.g.vcf.gz.tbi,%s\n' "$2" "$1/$2/vcf/$2" "$1/$2/vcf/$2" "$1/$2/vcf/$2" "$1/$2/vcf/$2" "$3"; }
for d in "$F" "${F}/swapped"; do
  { echo 'sample,vcf,vcf_index,gvcf,gvcf_index,sex'; row "$d" CHILD male; row "$F" FATHER male; row "$F" MOTHER female; } > "${d}/samplesheet.csv"
done
# nf NAME CHILD_FROM OUT PEDIGREE [options]: one run; its log is NAME.log, its trace NAME.trace
nf() {
  local name=$1 from=$2 out=$3 ped=$4; shift 4
  echo "+ nextflow run main.nf (${name}) $*"
  ( cd "$CASE_TMP" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -work-dir "${F}/nfwork" "$@" \
      --input "${from}/samplesheet.csv" --reference "${F}/${REF}" --tools clinvar \
      --clinvar "${F}/clinvar.vcf.gz" --clinvar_index "${F}/clinvar.vcf.gz.tbi" --ancestry_fine_panel "${F}/panel" \
      --pedigree "$ped" --family_name fam --somalier_sites "${F}/sites.vcf" --glnexus_preset DeepVariantWGS \
      --outdir "$out" --max_cpus 4 --max_memory 8.GB -with-trace "${CASE_TMP}/${name}.trace" ) > "${CASE_TMP}/${name}.log" 2>&1
  RC=$?
  grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists' "${CASE_TMP}/${name}.log" | tail -n 30
}
# verdicts FILE: the verdict of each pair, in the table's order (CHILD-FATHER, CHILD-MOTHER, FATHER-MOTHER)
verdicts() { awk -F'\t' 'NR > 1 { printf "%s%s", s, $10; s = " " }' "$1" 2>/dev/null; }
# page DIR: how often each verdict stands in the live page's family.json, which holds each pair twice.
# The fixture has no chrX sites, so the page also lists the sex of the three members as not_checked
page() {
  "${REPO}/bin/og" live family page "$1" --name fam 2>/dev/null | grep -oE '"verdict": ?"[^"]*"' \
    | sed -E 's/^"verdict": ?"(.*)"$/\1/' | sort | uniq -c | awk '{ $1 = $1; printf "%s%s", s, $0; s = ", " }'
}
# ran NAME PROCESSES: how many tasks of the processes the run's trace holds
ran() { awk -F'\t' -v p="^([A-Z_]+:)*($2)( |\$)" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["name"] ~ p && $c["status"] ~ (s ? s : ".") { n++ } END { print n + 0 }' s="${3:-}" "${CASE_TMP}/${1}.trace"; }
RESULTS='WHATSHAP_PED|FAMILY_REPORT|FAMILY_IBD_SITES|FAMILY_IBD_PHASE|FAMILY_IBD_SEGMENTS|FAMILY_IBD_REPORT|COUPLE_CARRIER'
PAIR='CHILD and FATHER: declared parent-child \(first degree\), but somalier measures unrelated'
OUT="${CASE_TMP}/out"
R="${OUT}/fam/relationships.tsv"
# The results a run sets aside. left DIR: which of them are there; differ DIR: which are not the first run's
EARLIER=(relationships.tsv sex_check.tsv family.vcf.gz family.vcf.gz.tbi family.phased.vcf.gz family.phased.vcf.gz.tbi
  de_novo.tsv compound_het.tsv trio_sites.tsv family_report.md CHILD_inheritance.tsv.gz CHILD_segments.tsv CHILD_segments.svg
  CHILD_dnapainter.csv ibd_pairs.tsv ibd_segments.tsv ibd_report.md)
left() { local f; for f in "${EARLIER[@]}"; do [ ! -e "${1}/${f}" ] || printf '%s ' "$f"; done; }
differ() { local f; for f in "${EARLIER[@]}"; do cmp -s "${CASE_TMP}/first/${f}" "${1}/${f}" || printf '%s ' "$f"; done; }
# newest DIR: the folder that the last run made in DIR/previous/
newest() { find "${1}/previous" -mindepth 1 -maxdepth 1 -type d | sort | tail -n 1; }
# stay NAME DIR LEFT WRITTEN: every file a refused run leaves in the family folder,
# apart from previous/. LEFT: from the earlier run, on purpose. WRITTEN: by this
# run (newer than the marker). A new output nobody listed here fails: set it aside
# in workflows/family.nf and in step 38, or add it with its reason.
MARK="${CASE_TMP}/marker"
# shellcheck disable=SC2086  # $3 and $4 are lists of names
stay() {
  check_eq "${1}: the files in the family folder are the listed ones" \
    "$(cd "$2" && find . -name previous -prune -o ! -type d ! -name .og-written.sha256 -print | sed 's|^\./||' | sort | tr '\n' ' ')" \
    "$(printf '%s\n' $3 $4 | sort | tr '\n' ' ')"
  check_eq "${1}: this run wrote all but the couple screen" \
    "$(cd "$2" && find . -name previous -prune -o ! -type d ! -newer "$MARK" -print | sed 's|^\./||' | sort | tr '\n' ' ')" \
    "$(printf '%s\n' $3 | sort | tr '\n' ' ')"
}
# The couple screen reads each partner's own calls, not the joint call (docs/39-couple.md)
COUPLE='couple_FATHER_MOTHER.md couple_FATHER_MOTHER.tsv'
INPUTS='family.ped family_plan.tsv members.tsv pedigree.tsv trios.ped'
CHECKED='relationships.tsv sex_check.tsv family_report.md somalier/family.html somalier/family.pairs.tsv somalier/family.samples.tsv'
refused() {  # refused NAME TABLE: the checks of every refused run
  check "${1}: the run fails (exit ${RC})" test "$RC" -ne 0
  check "${1}: the terminal names the pair" has "$PAIR" "$(cat "${CASE_TMP}/${1}.log")"
  check_eq "${1}: relationships.tsv" "$(verdicts "$2")" "mismatch mismatch ok"
  check_eq "${1}: the live page" "$(page "${2%/*}")" "2 matches the declared relation, 4 mismatch, 3 not_checked"
  check_eq "${1}: no phasing, report, shared segments or couple screen ran" "$(ran "$1" "$RESULTS")" 0
}

nf passes "$F" "$OUT" "${F}/pedigree.tsv"
check_eq "the trio: exit" "$RC" 0
check_eq "the trio: relationships.tsv" "$(verdicts "$R")" "ok ok ok"
check_eq "the trio: the live page" "$(page "${OUT}/fam")" "6 matches the declared relation, 3 not_checked"
check_eq "the trio: all seven later processes ran" "$(ran passes "$RESULTS" COMPLETED)" 7
cp "$R" "${CASE_TMP}/ok.tsv"
cp -RL "${OUT}/fam" "${CASE_TMP}/first"
check_eq "the trio: every result a run sets aside is written" "$(differ "${OUT}/fam")" ""
cp "${OUT}/fam/members.tsv" "${CASE_TMP}/members.tsv"
cp "${OUT}/fam/couple_FATHER_MOTHER.tsv" "${CASE_TMP}/couple.tsv"

# The joint call of real genomes ends long after the relationship check. Here it
# waits until the run's log says that the check stopped the run, so this run
# writes no family.vcf.gz. GLNEXUS asks for 4 CPUs, all that a CI runner has: the
# executor counts 8, or the check would wait for the task that waits for it.
WAIT=600
cat > "${CASE_TMP}/wait.sh" <<SH
for ((i = 0; i < ${WAIT}; i++)); do
  if grep -qF 'Execution cancelled' '${CASE_TMP}/refused.log'; then sleep 2; exit 0; fi
  sleep 1
done
touch '${CASE_TMP}/gave-up'
exit 1
SH
printf "executor.cpus = 8\nprocess { withName: '.*:GLNEXUS' { beforeScript = 'bash %s/wait.sh' } }\n" "$CASE_TMP" > "${CASE_TMP}/slow.config"
touch "$MARK"; sleep 1
nf refused "${F}/swapped" "$OUT" "${F}/pedigree_refused.tsv" -resume -c "${CASE_TMP}/slow.config"
check "refused: the check stopped the run within ${WAIT} s of the joint call's start" test ! -e "${CASE_TMP}/gave-up"
refused refused "$R"
check_eq "refused: the check stopped the run before GLNEXUS_VCF" "$(ran refused GLNEXUS_VCF)" 0
stay refused "${OUT}/fam" "$COUPLE" "${INPUTS} ${CHECKED} versions.yml somalier/versions.yml"
check_eq "refused: the earlier results are in previous/, all as they were" "$(differ "$(newest "${OUT}/fam")")" ""
check "the family report says that the check refused the family" grep -qF '**Refused.**' "${OUT}/fam/family_report.md"
check "the earlier couple table is still there" cmp -s "${CASE_TMP}/couple.tsv" "${OUT}/fam/couple_FATHER_MOTHER.tsv"
check "the report has no section of the earlier run" sh -c '! grep -q "^## CHILD" "$1"' _ "${OUT}/fam/family_report.md"

nf refused-again "${F}/swapped" "$OUT" "${F}/pedigree_refused.tsv" -resume
refused refused-again "$R"
check_eq "refused-again: FAMILY_CHECK came from the cache" "$(ran refused-again FAMILY_CHECK CACHED)" 1
check "refused-again: members.tsv is the refused run's" grep -q GRANDMA "${OUT}/fam/members.tsv"

nf passes-again "$F" "$OUT" "${F}/pedigree.tsv" -resume
check_eq "the trio with -resume: exit" "$RC" 0
check_eq "its FAMILY_CHECK came from the cache" "$(ran passes-again FAMILY_CHECK CACHED)" 1
check "and its table replaced the refusal" cmp -s "${CASE_TMP}/ok.tsv" "$R"
check_eq "and every result of the first run is back" "$(differ "${OUT}/fam")" ""
check "and its members.tsv the refused run's" cmp -s "${CASE_TMP}/members.tsv" "${OUT}/fam/members.tsv"

nf ends-early "$F" "$OUT" "${F}/pedigree_broken.tsv" -resume
check "a run that ends before the check fails (exit ${RC})" test "$RC" -ne 0
check_eq "and has no FAMILY_CHECK task" "$(ran ends-early FAMILY_CHECK)" 0
check_eq "and leaves no verdict and no other earlier result" "$(left "${OUT}/fam")" ""
check_eq "and keeps them in previous/" "$(differ "$(newest "${OUT}/fam")")" ""
check_eq "and the four runs that moved results made a folder each" "$(find "${OUT}/fam/previous" -mindepth 1 -maxdepth 1 -type d | wc -l | tr -d ' ')" 4

OUT="${CASE_TMP}/out-empty"
R="${OUT}/fam/relationships.tsv"
nf empty-folder "${F}/swapped" "$OUT" "${F}/pedigree_refused.tsv" -resume
refused empty-folder "$R"
nf then-passes "$F" "$OUT" "${F}/pedigree.tsv" -resume
check_eq "then the trio: exit" "$RC" 0
check "and its table replaced the refusal" cmp -s "${CASE_TMP}/ok.tsv" "$R"
nf then-refused "${F}/swapped" "$OUT" "${F}/pedigree_refused.tsv" -resume
refused then-refused "$R"
check_eq "then-refused: FAMILY_CHECK came from the cache" "$(ran then-refused FAMILY_CHECK CACHED)" 1

OUT="${CASE_TMP}/out-couple"
nf couple-only "$F" "$OUT" "${F}/pedigree_couple.tsv" -resume
check_eq "a couple with no child: exit" "$RC" 0
check_eq "the couple: relationships.tsv" "$(verdicts "${OUT}/fam/relationships.tsv")" "ok"
check_eq "the couple: the couple screen ran" "$(ran couple-only COUPLE_CARRIER COMPLETED)" 1
check "the couple: its table is there" test -s "${OUT}/fam/couple_FATHER_MOTHER.tsv"

# --- 3. Step 38 -----------------------------------------------------------------------------
export SOMALIER_SITES="${F}/sites.vcf" THREADS=4 GLNEXUS_MEM=4 GLNEXUS_PRESET=DeepVariantWGS
R="${F}/fam/relationships.tsv"
run_step 38-family.sh fam "${F}/pedigree.tsv"
check_step_exit 38-family.sh
check_eq "step 38: relationships.tsv" "$(verdicts "$R")" "ok ok ok"
cp "$R" "${CASE_TMP}/ok38.tsv"  # its last column names the run, so it is not the pipeline's table
THREADS=none run_step 38-family.sh fam "${F}/pedigree.tsv"
# shellcheck disable=SC2016  # the inner sh expands them
check "step 38 stopped at GLnexus (exit ${STEP_RC})" \
  sh -c '[ "$1" -ne 0 ] && grep -q "joint call (GLnexus" "$2" && ! grep -q "relationships (somalier)" "$2"' _ "$STEP_RC" "$STEP_LOG"
check_eq "it leaves no verdict and no other earlier result" "$(left "${F}/fam")" ""
check "and keeps the earlier table in previous/" cmp -s "${CASE_TMP}/ok38.tsv" "${F}"/fam/previous/*/relationships.tsv
check "and the earlier joint call" test -s "${F}"/fam/previous/*/family.vcf.gz
run_step 38-family.sh fam "${F}/pedigree.tsv"
mv "${F}/CHILD" "${F}/CHILD.right"
cp -R "${F}/swapped/CHILD" "${F}/CHILD"
# Step 38 has no panel here; an earlier run with one left its phased calls
mkdir -p "${F}/fam/ibd"; echo earlier > "${F}/fam/ibd/chr21.vcf.gz"
for f in $COUPLE; do echo earlier > "${F}/fam/${f}"; done
touch "$MARK"; sleep 1
run_step 38-family.sh fam "${F}/pedigree.tsv"
check_eq "step 38 with the wrong CHILD: exit" "$STEP_RC" 1
check "it names the pair" has "$PAIR" "$(cat "$STEP_LOG")"
check_eq "its relationships.tsv" "$(verdicts "$R")" "mismatch mismatch ok"
# Step 38 leaves a pedigree.tsv that already says the same as it is
stay "step 38 with the wrong CHILD" "${F}/fam" "${COUPLE} pedigree.tsv" "${INPUTS/pedigree.tsv /} ${CHECKED} family.vcf.gz family.vcf.gz.tbi"
docker run --rm -v "${E2E_WORK}:/w" "$BCFTOOLS_IMAGE" rm -rf /w/genome-refused
finish
