#!/usr/bin/env bash
# The disease-gene contraindications of step 27 and CPIC_LOOKUP
# (assets/pgx_contraindications.tsv), in the Python image. Everything is
# synthetic (no one's variant or medications):
#   - step 27 on a synthetic PharmCAT report and a synthetic step 06 hits
#     VCF with a pathogenic POLG hit: the report gives the valproic acid
#     WARNING, marked when valproate is on MEDICATIONS; fluconazole on the list
#     gives CYP2C9 a note in the fifth column; one heterozygous ASS1 hit (a
#     recessive urea-cycle gene) gives a carrier NOTE and no WARNING, and an
#     SCN1A hit gives no drug line;
#   - a VCF newer than the hits table: step 27 does not use the table, says
#     to run step 06 again and lists the genes as not checked;
#   - the same sample without the hits table lists the genes as not checked
#     and gives no valproic acid line (the bash control);
#   - Nextflow with --tools pharmcat,clinvar,cpic on the HG002 VCF and a
#     ClinVar file of one record, the fixture's planted SNV (HG002 is
#     homozygous for it) labelled POLG: CPIC_LOOKUP joins CLINVAR_SCREEN's
#     hits and gives the valproic acid WARNING;
#   - control: a copy of the pipeline whose main.nf passes [] for the
#     contraindication table gives no such line, so the check above depends
#     on main.nf's ch_contraindications line;
#   - The standalone parser reads PharmCAT's input VCF (--vcf): a chip-to-vcf.sh
#     header in vcf/<sample>.vcf.gz marks every call as a genotyping array
#     call in the report and table, a corrupt one marks them as of
#     unknown source, and CPIC_LOOKUP gets the sample's VCF from the PGx
#     workflow, whose sequencing header gives neither mark.
. "$(dirname "$0")/lib.sh"

G="$GENOME_DIR"
S2="${SAMPLE}contra"
rm -rf "${G:?}/${S2}"
mkdir -p "${G}/${S2}/pharmcat" "${G}/${S2}/clinvar"
cat > "${G}/${S2}/pharmcat/${S2}.report.json" <<'JSON'
{"pharmcatVersion": "3.4.0",
 "genes": {
  "CYP2C9": {"geneSymbol": "CYP2C9", "callSource": "MATCHER",
             "sourceDiplotypes": [{"label": "*1/*1", "allele1": {"name": "*1"}, "allele2": {"name": "*1"},
                                   "phenotypes": ["Normal Metabolizer"]}]}},
 "drugs": {}}
JSON
pair_unmarked_pharmcat "${G}/${S2}/pharmcat/${S2}.report.json"
HITS="${G}/${S2}/clinvar/${S2}_clinvar_hits.vcf"
{
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
  printf 'chr15\t89300000\t9900001\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:35\n'
  printf 'chr9\t130500000\t9900002\tG\tA\t.\tPASS\tGENEINFO=ASS1:445;CLNSIG=Likely_pathogenic\tGT:GQ:DP\t0/1:60:35\n'
  printf 'chr2\t166000000\t9900003\tC\tT\t.\tPASS\tGENEINFO=SCN1A:6323;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:35\n'
} > "$HITS"
MED="${CASE_TMP}/medications.txt"
printf 'valproate 500 mg\nfluconazole\n' > "$MED"
REC="${G}/${S2}/cpic/${S2}_cpic_recommendations.txt"
PHENO="${G}/${S2}/cpic/${S2}_phenotypes.tsv"

# --- bash step 27 --------------------------------------------------------------
MEDICATIONS="$MED" run_step 27-cpic-lookup.sh "$S2"
check_step_exit 27-cpic-lookup.sh
OUT=$(cat "$REC" 2>/dev/null)
check "step 27: a pathogenic POLG hit gives the valproic acid WARNING, marked as on the list" \
  has 'WARNING: valproic acid -- POLG chr15:89300000 C>T, genotype 0/1, ClinVar Pathogenic; ON THE MEDICATION LIST\.' "$OUT"
check "step 27: the line carries the label's note and its provisional CPIC level" \
  has 'mitochondrial disorders caused by POLG mutations.*\(provisional CPIC level A/B: no CPIC guideline covers this pair\)' "$OUT"
check "step 27: one heterozygous ASS1 hit gives the carrier NOTE" \
  has 'NOTE: valproic acid -- ASS1 chr9:130500000 G>A, genotype 0/1, ClinVar Likely_pathogenic; ON THE MEDICATION LIST\.' "$OUT"
check "step 27: one heterozygous ASS1 hit gives no WARNING" lacks 'WARNING: valproic acid -- ASS1' "$OUT"
check "step 27: an SCN1A hit gives no drug line" lacks 'SCN1A' "$OUT"
check "step 27: the step's log names the hits VCF" grep -q 'ClinVar hits (step 06): .*_clinvar_hits\.vcf' "$STEP_LOG"
check "step 27: fluconazole gives CYP2C9 a note in the fifth column" \
  grep -q $'^CYP2C9\t\\*1/\\*1\tNormal Metabolizer\tnormal\tnot computed: fluconazole inhibits CYP2C9' "$PHENO"

check "step 27 verifies the pipeline pair and keeps five columns" \
  grep -q $'^Gene\tDiplotype\tPhenotype\tStatus\tPhenoconverted_phenotype$' "$PHENO"

# A VCF newer than the hits table (re-called after step 06): the table is
# not used, the log says to run step 06 again, and the genes read as not
# checked. The PharmCAT report stays newer than the VCF, as step 07 leaves it.
mkdir -p "${G}/${S2}/vcf"
: > "${G}/${S2}/vcf/${S2}.vcf.gz"
touch -t 202601010000 "$HITS"
touch -t 202601020000 "${G}/${S2}/vcf/${S2}.vcf.gz"
touch -t 202601030000 "${G}/${S2}/pharmcat/${S2}.report.json"
MEDICATIONS="$MED" run_step 27-cpic-lookup.sh "$S2"
check_step_exit 27-cpic-lookup.sh
OUT=$(cat "$REC" 2>/dev/null)
check "step 27, hits older than the VCF: the log says to run step 06 again" \
  grep -q 'ClinVar hits (step 06) .* are older than .*: run step 06 again' "$STEP_LOG"
check "step 27, hits older than the VCF: the genes are listed as not checked" \
  has 'Not checked: no current ClinVar hits table' "$OUT"
check "step 27, hits older than the VCF: no valproic acid line from the old hits" \
  lacks 'valproic acid --' "$OUT"
rm -rf "${G:?}/${S2}/vcf"

rm -f "$HITS"
run_step 27-cpic-lookup.sh "$S2"
check_step_exit 27-cpic-lookup.sh
OUT=$(cat "$REC" 2>/dev/null)
check "control, step 27 without the hits table: the genes are listed as not checked" \
  has 'Not checked: no current ClinVar hits table' "$OUT"
check "control, step 27 without the hits table: no valproic acid line" lacks 'WARNING: valproic acid' "$OUT"

# A pipeline page without its pair cannot establish provenance.
rm -f "${G}/${S2}/pharmcat/${S2}.report.pair.tsv"
run_step 27-cpic-lookup.sh "$S2"
check_step_exit 27-cpic-lookup.sh
check "step 27 without a pair warns about missing provenance" \
  grep -q '^WARNING: Nothing records whether' "$REC"
check "step 27 without a pair records an unknown source" \
  grep -q $'^CYP2C9\t.*\tunknown$' "$PHENO"

# Exercise --vcf directly on a standalone report. Step 27 uses the recorded
# source in both layouts, even when a different header is available now.
S2_VCF="${G}/${S2}/vcf/${S2}.vcf.gz"
mkdir -p "${S2_VCF%/*}"
LOCAL_JSON="${G}/${S2}/vcf/${S2}.report.json"
cp "${G}/${S2}/pharmcat/${S2}.report.json" "$LOCAL_JSON"
# shellcheck disable=SC2329  # passed to check
read_header() {
  rm -f "$PHENO" "$REC"
  "${OG:-${REPO}/bin/og}" pgx cpic-report --sample "$S2" --report "$LOCAL_JSON" \
    --outdir "${G}/${S2}/cpic" --vcf "$S2_VCF"
}
printf '##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$S2" > "$S2_VCF"
check "standalone cpic-report reads the report" read_header
OUT=$(cat "$REC" 2>/dev/null)
check "standalone, chip VCF: the report opens with the array WARNING" \
  has '^WARNING: The input VCF holds genotyping array \(chip\) calls\.' "$OUT"
check "standalone, chip VCF: the CYP2C9 result is labelled an array call" \
  has '^CYP2C9 .*\[Genotyping array call\. Confirm with clinical testing\]$' "$OUT"
check "standalone, chip VCF: the phenotypes table records the source" \
  grep -q $'^CYP2C9\t\\*1/\\*1\tNormal Metabolizer\tnormal\tgenotyping array$' "$PHENO"
printf '\037\213\010\000not a gzip stream\n' > "$S2_VCF"
check "standalone cpic-report reads the report" read_header
OUT=$(cat "$REC" 2>/dev/null)
check "unreadable control, standalone: the report says the call source is not known" \
  has '^WARNING: The header of the input VCF could not be read' "$OUT"
check "unreadable control, standalone: the phenotypes table records an unknown source" \
  grep -q $'^CYP2C9\t\\*1/\\*1\tNormal Metabolizer\tnormal\tunknown$' "$PHENO"
check "unreadable control, standalone: no array WARNING" lacks 'genotyping array \(chip\) calls\.' "$OUT"
rm -f "$S2_VCF"

# --- Nextflow: CLINVAR_SCREEN's hits reach CPIC_LOOKUP -----------------------------
if ! command -v nextflow >/dev/null; then
  fail "nextflow is not on PATH"
  finish
fi
CV="${G}/pgx-contra-clinvar"
rm -rf "${CV:?}"
mkdir -p "$CV"
read -r PC PP PR PA < <(awk -F'\t' 'NR == 2 {print $1, $2, $3, $4}' "${FIXTURE_DIR}/planted.tsv")
check "the fixture's planted record is readable (${PC:-?}:${PP:-?})" test -n "${PA:-}"
{
  printf '##fileformat=VCFv4.2\n'
  awk '{printf "##contig=<ID=%s,length=%s>\n", $1, $2}' "${G}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
  printf '##INFO=<ID=ALLELEID,Number=1,Type=Integer,Description="synthetic">\n'
  printf '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="synthetic">\n'
  printf '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="synthetic">\n'
  printf '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="synthetic">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  printf '%s\t%s\t9900001\t%s\t%s\t.\t.\tALLELEID=9900001;CLNREVSTAT=criteria_provided,_single_submitter;CLNSIG=Pathogenic;GENEINFO=POLG:5428\n' \
    "$PC" "$PP" "$PR" "$PA"
} > "${CV}/clinvar_polg.vcf"
in_genome "$BCFTOOLS_IMAGE" sh -c "set -e
  bcftools view -Oz -o pgx-contra-clinvar/clinvar_polg.vcf.gz pgx-contra-clinvar/clinvar_polg.vcf
  bcftools index -f -t pgx-contra-clinvar/clinvar_polg.vcf.gz"

SHEET="${CASE_TMP}/samplesheet.csv"
printf 'sample,sex,vcf,vcf_index\n%s,male,%s,%s\n' "$SAMPLE" \
  "${G}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" "${G}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz.tbi" > "$SHEET"
# nf_run <pipeline dir> <outdir> <log> [-resume]
nf_run() {
  ( cd "$CASE_TMP" && nextflow run "$1/main.nf" -profile docker -ansi-log false \
      -work-dir "${E2E_WORK}/nf-work-contra" --input "$SHEET" \
      --reference "${G}/reference/GRCh38_no_alt_analysis_set.fasta" --tools pharmcat,clinvar,cpic \
      --clinvar "${CV}/clinvar_polg.vcf.gz" --clinvar_index "${CV}/clinvar_polg.vcf.gz.tbi" \
      --outdir "$2" --max_cpus 4 --max_memory 14.GB "${@:4}" ) > "$3" 2>&1
  local rc=$?
  sed 's/^/    | /' "$3" | grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists'
  return "$rc"
}
NF_OUT="${G}/nf-contra"
rm -rf "${NF_OUT:?}"
echo "+ nextflow run main.nf --tools pharmcat,clinvar,cpic (ClinVar: the planted record as POLG)"
nf_run "$REPO" "$NF_OUT" "${CASE_TMP}/nf.log"
check_eq "nextflow run exits 0" "$?" 0
cp "${CASE_TMP}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.nextflow.log" 2>/dev/null
check_ge "CLINVAR_SCREEN: the POLG record is a hit" \
  "$(grep -c 'POLG:5428' "${NF_OUT}/${SAMPLE}/clinvar/${SAMPLE}_clinvar_hits.tsv" 2>/dev/null || true)" 1
NF_REC=$(cat "${NF_OUT}/${SAMPLE}/cpic/${SAMPLE}_cpic_recommendations.txt" 2>/dev/null)
check "CPIC_LOOKUP: the POLG hit gives the valproic acid WARNING" \
  has "WARNING: valproic acid -- POLG ${PC}:${PP} ${PR}>${PA}, genotype [^,]+, ClinVar Pathogenic\." "$NF_REC"
# The PGx workflow hands CPIC_LOOKUP the sample's VCF; its sequencing header
# is read to #CHROM, so the report has neither the array nor the unknown mark.
CPIC_CMD=$(grep -l 'og pgx cpic-report' "${E2E_WORK}"/nf-work-contra/*/*/.command.sh 2>/dev/null | head -1)
check "CPIC_LOOKUP: the task gets PharmCAT's input VCF (--vcf)" \
  grep -Eq -- '--vcf [^ ]+\.vcf(\.gz)?' "${CPIC_CMD:-/dev/null}"
check "CPIC_LOOKUP: a sequencing VCF gives no array WARNING" lacks 'genotyping array' "$NF_REC"
check "CPIC_LOOKUP: the VCF's header was read (no unknown-source WARNING)" \
  lacks 'header of the input VCF could not be read' "$NF_REC"

# Control: the same run from a copy of the pipeline whose main.nf passes []
# for the contraindication table.
CTRL="${CASE_TMP}/pipeline-control"
rm -rf "${CTRL:?}"
mkdir -p "$CTRL"
for f in main.nf nextflow.config nextflow_schema.json versions.env assets bin conf modules workflows scripts; do
  cp -R "${REPO}/${f}" "${CTRL}/"
done
# shellcheck disable=SC2016  # ${projectDir} is Nextflow's, matched as written
LINE='Channel.value(file("${projectDir}/assets/pgx_contraindications.tsv", checkIfExists: true))'
check_eq "control: main.nf has the ch_contraindications line once" "$(grep -cF "$LINE" "${CTRL}/main.nf")" 1
# The line swapped as written (no pattern), the file's last newline kept.
MAIN=$(cat "${CTRL}/main.nf"; printf x)
MAIN=${MAIN%x}
printf '%s' "${MAIN//"$LINE"/Channel.value([])}" > "${CTRL}/main.nf"
check_eq "control: the copy's main.nf no longer reads the table" "$(grep -cF "$LINE" "${CTRL}/main.nf")" 0
CTRL_OUT="${G}/nf-contra-control"
rm -rf "${CTRL_OUT:?}"
echo "+ nextflow run <copy>/main.nf with ch_contraindications = [] (control)"
nf_run "$CTRL" "$CTRL_OUT" "${CASE_TMP}/nf-control.log" -resume
check_eq "control: nextflow run exits 0" "$?" 0
CTRL_REC=$(cat "${CTRL_OUT}/${SAMPLE}/cpic/${SAMPLE}_cpic_recommendations.txt" 2>/dev/null)
check "control: CPIC_LOOKUP wrote its report" test -n "$CTRL_REC"
check "control: without the table there is no valproic acid line" lacks 'WARNING: valproic acid' "$CTRL_REC"

rm -rf "${CTRL:?}" "${CTRL_OUT:?}"
finish
