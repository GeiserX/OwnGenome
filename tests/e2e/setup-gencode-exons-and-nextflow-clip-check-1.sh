#!/usr/bin/env bash
# The Nextflow side of step 06's cDNA read check: CLINVAR_CDNA_CHECK runs
# og cdna check on CLINVAR_SCREEN's hits with the sample's BAM and
# --gencode_exons, as scripts/06 does. Case clinvar-clip-check-1 ran first and
# left the copy <sample>cdna, whose reads at the planted hit are spliced alt
# reads, and step 06's table for it. Its planted BAM holds one region only, so
# here it is merged with the real BAM's other reads: the BAM's sex check
# (INDEXCOV) then sees a whole sample. The exon file is built as that case
# builds it. One run, two rows:
#   1. <sample>cdnanf: the VCF with the merged BAM. The planted hit gets the
#      verdict and the read counts step 06 gave it (flagged, 12 of 12 alt
#      reads, 0 of 10 ref reads clipped), and no other hit is flagged. The
#      run log carries the check's counts with no sample id and no variant.
#   2. <sample>nobam: the VCF alone. The module still writes the table, every
#      hit not checked with the reason "no BAM", instead of passing silently.
# Then a control: the same run with -resume and no --gencode_exons. The planted
# hit is then not checked, so the "flagged" check above can go red.
# Last, the run-log lines both workflows print (cdna_run_log of the module)
# for og's summaries of a flagged and a clear known construct site: the
# caveat for both, the hold for the flagged one, and no variant.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

C="${SAMPLE}cdna"
BASH_T="${GENOME_DIR}/${C}/clinvar/${C}_clinvar_cdna_check.tsv"
PLANTED_BAM="${GENOME_DIR}/${C}/aligned/${C}_sorted.bam"
HITS_TSV="${GENOME_DIR}/${SAMPLE}/clinvar/${SAMPLE}_clinvar_hits.tsv"
check "case clinvar-clip-check-1 left its planted BAM" test -s "$PLANTED_BAM"
check "case clinvar-clip-check-1 left step 06's table for it" test -s "$BASH_T"
check "case 30 left a hits table" test -s "$HITS_TSV"
CHR=$(planted chrom)
POS=$(planted pos)
P0=$((POS - 1))
FROM=$((P0 - 2000))
TO=$((P0 + 5000))

# The exon file of case clinvar-clip-check-1.
EXONS="${CASE_TMP}/exons.bed"
{
  awk -F'\t' -v OFS='\t' 'NR > 1 {print $1, $2 - 31, $2 + 29}' "$HITS_TSV"
  printf '%s\t%s\t%s\n' "$CHR" "$((P0 + 3000))" "$((P0 + 3150))"
} | sort -k1,1 -k2,2n > "$EXONS"

# The planted region plus the real BAM's reads outside it.
N="${SAMPLE}cdnanf"
D="${GENOME_DIR}/${N}/aligned"
rm -rf "${GENOME_DIR:?}/${N}"
mkdir -p "$D"
printf '%s\t%s\t%s\n' "$CHR" "$FROM" "$TO" > "${GENOME_DIR}/${N}/region.bed"
in_user() { docker run --rm -u "$(id -u):$(id -g)" -v "${GENOME_DIR}:/genome" -w /genome "$SAMTOOLS_IMAGE" samtools "$@"; }
in_user view -b -L "${N}/region.bed" -o /dev/null -U "${N}/aligned/outside.bam" "${SAMPLE}/aligned/${SAMPLE}_sorted.bam"
in_user merge -f -c -p -o "${N}/aligned/${N}_sorted.bam" "${N}/aligned/outside.bam" "${C}/aligned/${C}_sorted.bam"
in_user index "${N}/aligned/${N}_sorted.bam"
rm -f "${D}/outside.bam"
check_ge "the merged BAM has reads" "$(in_user view -c "${N}/aligned/${N}_sorted.bam" 2>/dev/null || echo 0)" 1000

VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
SHEET="${CASE_TMP}/sheet.csv"
{
  printf 'sample,vcf,vcf_index,bam,bam_index\n'
  printf '%s,%s,%s,%s,%s\n' "$N" "$VCF" "${VCF}.tbi" "${D}/${N}_sorted.bam" "${D}/${N}_sorted.bam.bai"
  printf '%s,%s,%s,,\n' "${SAMPLE}nobam" "$VCF" "${VCF}.tbi"
} > "$SHEET"
NF_OUT="${CASE_TMP}/nf"
echo "+ nextflow run main.nf --tools clinvar --gencode_exons"
(
  cd "$CASE_TMP" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false \
    -work-dir "${E2E_WORK}/nf-work-cdna" --input "$SHEET" \
    --reference "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta" --tools clinvar \
    --clinvar "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz" \
    --clinvar_index "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz.tbi" \
    --gencode_exons "$EXONS" \
    --outdir "$NF_OUT" --max_cpus 4 --max_memory 14.GB
) > "$STEP_LOG" 2>&1
NF_RC=$?
sed 's/^/    | /' "$STEP_LOG" | grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists'
check_eq "nextflow run exits 0" "$NF_RC" 0

# --- 1. the merged BAM: the verdict step 06 gave -------------------------------------
T1="${NF_OUT}/${N}/clinvar/${N}_clinvar_cdna_check.tsv"
row() { awk -F'\t' -v c="$CHR" -v p="$POS" '$1 == c && $2 == p' "$1" 2>/dev/null; }
NF_ROW=$(row "$T1")
BASH_ROW=$(row "$BASH_T")
echo "Nextflow planted row: ${NF_ROW}"
echo "step 06 planted row:  ${BASH_ROW}"
check_eq "CLINVAR_CDNA_CHECK writes the cdna_check column" \
  "$(head -n 1 "$T1" 2>/dev/null | tr '\t' '\n' | grep -cx cdna_check)" 1
check_eq "one row per hit" "$(awk 'NR > 1' "$T1" 2>/dev/null | wc -l | tr -d ' ')" \
  "$(awk 'NR > 1' "$HITS_TSV" | wc -l | tr -d ' ')"
check_eq "the planted hit is flagged" "$(cut -f9 <<< "$NF_ROW")" flagged
check_eq "the planted hit's counts and verdict match step 06's" "$(cut -f5-10 <<< "$NF_ROW")" "$(cut -f5-10 <<< "$BASH_ROW")"
check_eq "12 of 12 alt reads and 0 of 10 ref reads clipped at the exon edge" "$(cut -f5-8 <<< "$NF_ROW" | tr '\t' ' ')" "12 12 10 0"
# shellcheck disable=SC2016  # awk program
check_eq "no other hit is flagged" \
  "$(awk_count "$T1" -F'\t' -v c="$CHR" -v p="$POS" 'NR > 1 && $9 == "flagged" && !($1 == c && $2 == p)')" 0
check "the task log names the flagged hit" grep -rqs "FLAGGED ${CHR}:${POS} " "${E2E_WORK}/nf-work-cdna" --include=.command.out
# The run log carries the check's counts, as og printed them in the task's
# output, with no sample id and no variant: the flagged hit stays in the
# table and the task output (section 4 covers the construct caveat and hold).
OUT=$(grep -rls --include=.command.out "FLAGGED ${CHR}:${POS} " "${E2E_WORK}/nf-work-cdna" | head -n 1)
check "the check's task output was found" test -n "$OUT"
COUNTS=$(grep -m 1 '^cDNA read check: ' "${OUT:-/dev/null}")
check "the run log carries the check's counts" grep -qF "cDNA read check of the ClinVar hits: ${COUNTS#cDNA read check: }" "$STEP_LOG"
check_eq "no run-log line of the check names the sample" "$(grep -F 'cDNA read check' "$STEP_LOG" | grep -cF "$N" || true)" 0
check_eq "the run log does not name the flagged hit" "$(grep -cF "${CHR}:${POS} " "$STEP_LOG" || true)" 0

# --- 2. no BAM: every hit not checked, with the reason ---------------------------------
T2="${NF_OUT}/${SAMPLE}nobam/clinvar/${SAMPLE}nobam_clinvar_cdna_check.tsv"
check "CLINVAR_CDNA_CHECK writes a table for the sample without a BAM" test -s "$T2"
# shellcheck disable=SC2016  # awk program
check_eq "every hit of the sample without a BAM is not checked" \
  "$(awk_count "$T2" -F'\t' 'NR > 1 && $9 != "not_checked"')" 0
check_eq "rows that give no BAM as the reason" \
  "$(awk -F'\t' 'NR > 1 && $10 == "no BAM for this sample in the samplesheet"' "$T2" 2>/dev/null | wc -l | tr -d ' ')" \
  "$(awk 'NR > 1' "$HITS_TSV" | wc -l | tr -d ' ')"

# --- 3. control: the same run without --gencode_exons -------------------------------
# Proves the checks of section 1 can go red: with no exon file the planted hit is
# not checked, so "the planted hit is flagged" would fail. -resume reuses every
# task but CLINVAR_CDNA_CHECK.
NF_OFF="${CASE_TMP}/nf-no-exons"
echo "+ nextflow run main.nf --tools clinvar -resume (no --gencode_exons)"
(
  cd "$CASE_TMP" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -resume \
    -work-dir "${E2E_WORK}/nf-work-cdna" --input "$SHEET" \
    --reference "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta" --tools clinvar \
    --clinvar "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz" \
    --clinvar_index "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz.tbi" \
    --outdir "$NF_OFF" --max_cpus 4 --max_memory 14.GB
) > "${CASE_TMP}/no-exons.log" 2>&1
check_eq "control: nextflow run without --gencode_exons exits 0" "$?" 0
OFF_ROW=$(row "${NF_OFF}/${N}/clinvar/${N}_clinvar_cdna_check.tsv")
echo "control planted row:  ${OFF_ROW}"
check_eq "control: without --gencode_exons the planted hit is not checked, so the flagged check can fail" \
  "$(cut -f9 <<< "$OFF_ROW")" not_checked
check_eq "control: the reason names the missing exon file" "$(cut -f10 <<< "$OFF_ROW")" "no GENCODE exons (--gencode_exons)"
check "control: the run log counts no flagged hit, so the counts check above can fail" \
  grep -qF "cDNA read check of the ClinVar hits: 0 flagged" "${CASE_TMP}/no-exons.log"

# --- 4. the run-log lines of a known construct site, flagged and clear -------------------
# og's own summaries (og-bam's stdout fixtures, which og cdna check prints for
# a catalogue match) through the function pgx.nf and clinical.nf call.
FX="${REPO}/rust/crates/og-bam/tests/data/reads/og"
cp "${REPO}/modules/local/clinvar_screen/main.nf" "${CASE_TMP}/clinvar_screen.nf"
cat > "${CASE_TMP}/run_log.nf" <<'NF'
include { cdna_run_log } from './clinvar_screen'

workflow {
    cdna_run_log(file(params.flagged).readLines(), 'ClinVar hits').each { l -> log.info "flagged| ${l}" }
    cdna_run_log(file(params.clear).readLines(), 'CPSR P/LP rows').each { l -> log.info "clear| ${l}" }
}
NF
( cd "$CASE_TMP" && nextflow run run_log.nf -ansi-log false -work-dir "${CASE_TMP}/run-log-work" \
    --flagged "${FX}/check-spliced-construct/stdout" --clear "${FX}/check-both-construct/stdout" ) > "${CASE_TMP}/run-log.log" 2>&1
check_eq "construct run-log lines: the script runs" "$?" 0
RL=$(cat "${CASE_TMP}/run-log.log")
echo "$RL"
CAVEAT="Lab constructs carry these alleles, and so do real carriers, so a call at such a site can be real."
HOLD="is held: it can be real or come from construct DNA, so confirm it with a clinical test on a new sample before acting on it."
check "flagged construct site: the counts and the sites" has "flagged\\| cDNA read check of the ClinVar hits: 2 flagged, 0 clear, 3 not checked; 3 at a known lab-construct site" "$RL"
check "flagged construct site: the caveat" has "flagged\\| ${CAVEAT}" "$RL"
check "flagged construct site: the hold" has "flagged\\| A hit here that the cDNA read check flagged.*${HOLD}" "$RL"
check "clear construct site: the counts and the sites" has "clear\\| cDNA read check of the CPSR P/LP rows: 0 flagged, 2 clear, 3 not checked; 3 at a known lab-construct site" "$RL"
check "clear construct site: the caveat" has "clear\\| ${CAVEAT}" "$RL"
check "clear construct site: no hold" lacks "clear\\| A hit here that the cDNA read check flagged" "$RL"
check "neither names a variant or a construct" lacks "chrT:1151|T:1151|GENET|X1Y|FLAGGED |KNOWN CONSTRUCT SITE" "$RL"

rm -rf "${GENOME_DIR:?}/${N}"
finish
