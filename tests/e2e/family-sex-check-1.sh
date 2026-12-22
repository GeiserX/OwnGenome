#!/usr/bin/env bash
# The family sex check of step 38 and of the Nextflow family workflow on real
# containers, with chrX and chrY sites. Case family-joint-1 has no such site,
# so there every member is not_checked.
#
# Four made-up, unrelated people (no reads and no real person's genotypes):
# XY1 and XY2 have male genotypes, XX1 and XX2 female ones. The sex check needs
# more than 10 chrX sites with reads, and for a male also reads on chrY. Each
# gVCF has 1024 autosomal, 12 chrX and 4 chrY sites:
#   - XY: chrX homozygous at half the autosomal depth, chrY at that depth too;
#   - XX: chrX half heterozygous at full depth, no chrY record;
#   - the autosomal genotypes are all 256 combinations of 0/0, 0/1, 0/1 and
#     1/1 over the four, four times, so each pair measures a relatedness of 0
#     (the relationship check needs 1000 sites).
# Checked in the family's sex_check.tsv:
#   - pedigree A declares XY1 male and XX1 female (right), XY2 female and XX2
#     male (wrong): two ok and two mismatch, and the step stops;
#   - red control, pedigree B: the declared sexes of XY1 and XY2, and of XX1
#     and XX2, are swapped. All four verdicts must change;
#   - pedigree C declares all four right: four ok, and the step goes on;
#   - the pipeline publishes the same sex_check.tsv for C, and for A it stops
#     in FAMILY_CHECK_VERDICT, whose error names the two people that differ.
#     FAMILY_CHECK runs the same command before it and passes.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }
G0="$GENOME_DIR"
F="${E2E_WORK}/genome-family-sex"
REF_NAME=GRCh38_no_alt_analysis_set
docker run --rm -v "${E2E_WORK}:/w" "$BCFTOOLS_IMAGE" rm -rf /w/genome-family-sex
mkdir -p "${F}/reference/somalier"
for f in "${G0}/reference/${REF_NAME}".{fasta,fasta.fai,dict}; do ln -f "$f" "${F}/reference/" 2>/dev/null || cp -f "$f" "${F}/reference/"; done
export GENOME_DIR="$F"
FAI="${F}/reference/${REF_NAME}.fasta.fai"
PEOPLE=(XY1 XY2 XX1 XX2)

# --- 1. The sites and the four callsets ---------------------------------------------------
# Every 100th base of three slices with a known reference base.
sam faidx "reference/${REF_NAME}.fasta" chr20:10000001-10110000 chrX:73700001-73703000 chrY:2800001-2802000 2>/dev/null \
  | awk -v OFS='\t' '
      /^>/ { split(substr($0, 2), r, /[:-]/); c = r[1]; at = r[2]; n = 0; max = c == "chr20" ? 1024 : c == "chrX" ? 12 : 4; next }
      { for (i = 1; i <= length($0); i++) { b = toupper(substr($0, i, 1)); p = at + i - 1
          if (p % 100 == 0 && n < max && b ~ /[ACGT]/) { n++; print c, p, b, b == "A" ? "G" : b == "G" ? "A" : b == "C" ? "T" : "C" } }
        at += length($0) }' > "${CASE_TMP}/sites.tsv"
check_eq "sites: 1024 autosomal, 12 on chrX, 4 on chrY" "$(cut -f1 "${CASE_TMP}/sites.tsv" | sort | uniq -c | awk '{print $2 "=" $1}' | paste -sd' ' -)" "chr20=1024 chrX=12 chrY=4"
SITES="${F}/reference/somalier/sites.vcf"
"${REPO}/bin/og" dev fixture sites-vcf "$FAI" "${CASE_TMP}/sites.tsv" "$SITES"

# callset K SAMPLE KIND: a DeepVariant-like gVCF and its VCF. K is the person's
# place (0 to 3) in the autosomal combinations.
# shellcheck disable=SC2329  # check runs it
callset() {
  local k=$1 s=$2 d="${F}/$2/vcf"
  mkdir -p "$d"
  {
    printf '##fileformat=VCFv4.2\n##source=DeepVariant\n##FILTER=<ID=PASS,Description="All filters passed">\n##FILTER=<ID=RefCall,Description="Reference call">\n'
    printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
    printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Lowest depth of the block">\n'
    printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads per allele">\n##FORMAT=<ID=VAF,Number=A,Type=Float,Description="Allele fractions">\n'
    printf '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Genotype likelihoods">\n'
    awk -F'\t' '{print "##contig=<ID=" $1 ",length=" $2 ">"}' "$FAI"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$s"
    awk -F'\t' -v OFS='\t' -v k="$k" -v male="$([[ $s == XY* ]] && echo 1 || echo 0)" '
      function block(dp) { print $1, $2, ".", $3, "<*>", 0, ".", "END=" $2, "GT:GQ:MIN_DP:PL", "0/0:50:" dp ":0,90,900" }
      function call(gt, r, a) { print $1, $2, ".", $3, $4 ",<*>", 50, "PASS", ".", "GT:GQ:DP:AD:VAF:PL",
        gt ":50:" (r + a) ":" r "," a ",0:" (r ? "0.5" : "1") ",0:" (gt == "0/1" ? "50,0,60,990,990,990" : "60,50,0,990,990,990") }
      $1 == "chr20" { g = int((NR - 1) / 4 ^ k) % 4; if (g == 0) block(30); else if (g == 3) call("1/1", 0, 30); else call("0/1", 15, 15); next }
      $1 == "chrX" && male { if (x++ % 2) block(15); else call("1/1", 0, 15); next }
      $1 == "chrX" { g = x++ % 4; if (g == 0) block(30); else if (g == 1) call("1/1", 0, 30); else call("0/1", 15, 15); next }
      $1 == "chrY" && male { block(15) }' "${CASE_TMP}/sites.tsv"
  } > "${d}/${s}.g.vcf"
  awk -F'\t' -v OFS='\t' '/^#/ {print; next} $5 != "<*>" {
    sub(/,<\*>$/, "", $5); n = split($10, v, ":"); sub(/,0$/, "", v[4]); sub(/,0$/, "", v[5]); split(v[6], p, ","); v[6] = p[1] "," p[2] "," p[3]
    $10 = v[1]; for (i = 2; i <= n; i++) $10 = $10 ":" v[i]; print }' "${d}/${s}.g.vcf" > "${d}/${s}.vcf"
  bcf view -Oz -o "${s}/vcf/${s}.g.vcf.gz" "${s}/vcf/${s}.g.vcf" && bcf index -t "${s}/vcf/${s}.g.vcf.gz" \
    && bcf view -Oz -o "${s}/vcf/${s}.vcf.gz" "${s}/vcf/${s}.vcf" && bcf index -t "${s}/vcf/${s}.vcf.gz" \
    && PAIR_CALLER=DeepVariant bind_fixture_pair "$s" "Both files written by this case from one list of genotypes"
}
for k in 0 1 2 3; do
  s=${PEOPLE[k]}
  check "${s}: a gVCF and its VCF" callset "$k" "$s"
done
for s in XY1 XX1; do
  echo "${s} chrX genotypes: $(bcf query -r chrX -f '[%GT]\n' "${s}/vcf/${s}.g.vcf.gz" | sort | uniq -c | awk '{print $2 " x" $1}' | paste -sd' ' -)"
done

# --- 2. Three pedigrees ----------------------------------------------------------------------
# pedigree FILE SEX_XY1 SEX_XY2 SEX_XX1 SEX_XX2
pedigree() {
  printf 'sample\tsex\tfather\tmother\tpartner\nXY1\t%s\t.\t.\t.\nXY2\t%s\t.\t.\t.\nXX1\t%s\t.\t.\t.\nXX2\t%s\t.\t.\t.\n' "${@:2}" > "${F}/$1.tsv"
}
pedigree a male female female male
pedigree b female male male female
pedigree c male male female female
# verdicts FILE: "XY1=... XY2=... XX1=... XX2=..."; reason FILE SAMPLE: that person's reason
verdicts() { local s o=''; for s in "${PEOPLE[@]}"; do o+=" ${s}=$(awk -F'\t' -v s="$s" '$1 == s {print $2}' "$1" 2>/dev/null)"; done; echo "${o# }"; }
reason() { awk -F'\t' -v s="$2" '$1 == s {print $3}' "$1" 2>/dev/null; }
# shellcheck disable=SC2329  # check runs it
names_both() { grep -q 'XY2: declared female, but the reads look male' "$1" && grep -q 'XX2: declared male, but the reads look female' "$1"; }
A_WANT="XY1=ok XY2=mismatch XX1=ok XX2=mismatch"

# --- 3. Step 38 ------------------------------------------------------------------------------
export SOMALIER_SITES="$SITES" ANCESTRY_FINE_DIR=none THREADS=2 GLNEXUS_MEM=4 GLNEXUS_PRESET=DeepVariantWGS
run_step 38-family.sh fam_a "${F}/a.tsv"
A="${F}/fam_a/sex_check.tsv"
cat "$A" "${F}/fam_a/relationships.tsv" 2>/dev/null
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} {print $c["sample_id"] ": X_n " $c["X_n"] ", X_het " $c["X_het"] ", X_hom_alt " $c["X_hom_alt"] ", Y_n " $c["Y_n"] ", Y_depth_mean " $c["Y_depth_mean"]}' "${F}/fam_a/somalier/family.samples.tsv" 2>/dev/null
check "A, two people declared wrong: the step stops (exit ${STEP_RC})" test "$STEP_RC" -eq 1
check_eq "A: the verdicts in sex_check.tsv" "$(verdicts "$A")" "$A_WANT"
check_eq "A: XY2's reason" "$(reason "$A" XY2)" "declared female, but the reads look male"
check_eq "A: XX2's reason" "$(reason "$A" XX2)" "declared male, but the reads look female"
check_eq "A: XY1's reason" "$(reason "$A" XY1)" "male, as declared"
check_eq "A: XX1's reason" "$(reason "$A" XX1)" "female, as declared"
check_eq "A: all six pairs agree with the pedigree, so the sex alone stopped it" "$(grep -c $'\tok\t' "${F}/fam_a/relationships.tsv" 2>/dev/null)" 6
check "A: the message names both people" names_both "$STEP_LOG"
check "A: no report after the stop" test ! -e "${F}/fam_a/family_report.md"

run_step 38-family.sh fam_b "${F}/b.tsv"
check "B, the declared sexes swapped: the step stops (exit ${STEP_RC})" test "$STEP_RC" -eq 1
check_eq "B: all four verdicts change" "$(verdicts "${F}/fam_b/sex_check.tsv")" "XY1=mismatch XY2=ok XX1=mismatch XX2=ok"

run_step 38-family.sh fam_c "${F}/c.tsv"
check_step_exit 38-family.sh
check_eq "C, all declared right: four ok" "$(verdicts "${F}/fam_c/sex_check.tsv")" "XY1=ok XY2=ok XX1=ok XX2=ok"
check "C: the family report is written" test -s "${F}/fam_c/family_report.md"

# --- 4. The pipeline ----------------------------------------------------------------------------
nf_family() {  # nf_family NAME SEX_XY1 SEX_XY2 SEX_XX1 SEX_XX2: a run with pedigree NAME
  local name=$1 dir="${CASE_TMP}/nf-$1" k s
  mkdir -p "$dir"
  {
    echo 'sample,vcf,vcf_index,gvcf,gvcf_index'
    for s in "${PEOPLE[@]}"; do k="${F}/${s}/vcf/${s}"; echo "${s},${k}.vcf.gz,${k}.vcf.gz.tbi,${k}.g.vcf.gz,${k}.g.vcf.gz.tbi"; done
  } > "${dir}/samplesheet.csv"
  ( cd "$dir" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -work-dir "${dir}/work" \
      --input samplesheet.csv --reference "${F}/reference/${REF_NAME}.fasta" --tools roh \
      --pedigree "${F}/${name}.tsv" --somalier_sites "$SITES" --glnexus_preset DeepVariantWGS \
      --outdir "${dir}/out" --max_cpus 2 --max_memory 8.GB ) > "${dir}/run.log" 2>&1
  RC=$?
  grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists' "${dir}/run.log" | tail -n 40
}
nf_family c
check_eq "pipeline, C: exit" "$RC" 0
check "pipeline, C: sex_check.tsv is the same as step 38's" cmp "${F}/fam_c/sex_check.tsv" "${CASE_TMP}/nf-c/out/family/sex_check.tsv"
nf_family a
check "pipeline, A: the run stops (exit ${RC})" test "$RC" -ne 0
# verdict_task WORK: the folder of FAMILY_CHECK_VERDICT's task, by the name in its .command.run
verdict_task() { grep -lE "^### name: .*FAMILY_CHECK_VERDICT\b" "$1"/*/*/.command.run 2>/dev/null | sed 's/\.command\.run$//' | tail -n 1; }
FC=$(verdict_task "${CASE_TMP}/nf-a/work")
check "pipeline, A: FAMILY_CHECK_VERDICT ran and failed" test "$(cat "${FC}.exitcode" 2>/dev/null)" = 1
check_eq "pipeline, A: its verdicts" "$(verdicts "${FC}sex_check.tsv")" "$A_WANT"
check "pipeline, A: its error names both people" names_both "${FC}.command.err"
echo "pipeline, A: published in the family folder:"
find "${CASE_TMP}/nf-a/out/family" -maxdepth 1 2>/dev/null | sort
check "pipeline, A: no family report" test ! -e "${CASE_TMP}/nf-a/out/family/family_report.md"

docker run --rm -v "${E2E_WORK}:/w" "$BCFTOOLS_IMAGE" rm -rf /w/genome-family-sex
finish
