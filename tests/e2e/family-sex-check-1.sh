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
#   - the pipeline publishes the same verdicts for C. Then A runs into C's
#     results: it stops, its error names the two people that differ, and the
#     folder shows A's refusal in both tables and in the report, nothing of C;
#   - A again with -resume is refused again, and C again with -resume shows
#     C's verdicts and report again, its joint call taken from the cache;
#   - pedigree D, C without XX2, and C with its work folder deleted are each
#     another run: a new mark, never the verdict of the run before.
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
grep -v '^XX2' "${F}/c.tsv" > "${F}/d.tsv"
# verdicts FILE: "XY1=... XY2=... XX1=... XX2=..."; reason FILE SAMPLE: that person's reason
verdicts() { local s o=''; for s in "${PEOPLE[@]}"; do o+=" ${s}=$(awk -F'\t' -v s="$s" '$1 == s {print $2}' "$1" 2>/dev/null)"; done; echo "${o# }"; }
reason() { awk -F'\t' -v s="$2" '$1 == s {print $3}' "$1" 2>/dev/null; }
# shellcheck disable=SC2329  # check runs it
names_both() { grep -q 'XY2: declared female, but the reads look male' "$1" && grep -q 'XX2: declared male, but the reads look female' "$1"; }
# shellcheck disable=SC2329  # check runs it
refusal() { grep -q '[*][*]Refused[.][*][*]' "$1" && names_both "$1" && ! grep -q '^## Compound heterozygotes' "$1"; }
# one_run FOLDER: both tables and the report carry the mark of the members.tsv beside them
# shellcheck disable=SC2329  # check runs it
one_run() {
  local m t
  m=$(sha256sum "$1/members.tsv" | cut -d' ' -f1)
  for t in relationships sex_check; do
    [ "$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "run") c = i; next} {print c ? $c : "none"}' "$1/${t}.tsv" 2>/dev/null | sort -u)" = "$m" ] || return 1
  done
  [ "$(tail -n 1 "$1/family_report.md")" = "<!-- family run: ${m} -->" ]
}
# page FOLDER: what the live site says of the check
page() { "${REPO}/bin/og" live family page "$1" --name fam 2>/dev/null | grep -o '"state": "[a-z_]*"' | head -n 1 | cut -d'"' -f4; }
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
check "A: the report is the refusal, and names both people" refusal "${F}/fam_a/family_report.md"

run_step 38-family.sh fam_b "${F}/b.tsv"
check "B, the declared sexes swapped: the step stops (exit ${STEP_RC})" test "$STEP_RC" -eq 1
check_eq "B: all four verdicts change" "$(verdicts "${F}/fam_b/sex_check.tsv")" "XY1=mismatch XY2=ok XX1=mismatch XX2=ok"

run_step 38-family.sh fam_c "${F}/c.tsv"
check_step_exit 38-family.sh
check_eq "C, all declared right: four ok" "$(verdicts "${F}/fam_c/sex_check.tsv")" "XY1=ok XY2=ok XX1=ok XX2=ok"
check "C: the family report is written" test -s "${F}/fam_c/family_report.md"

# --- 4. The pipeline ----------------------------------------------------------------------------
OUT="${CASE_TMP}/nf/out/family"
nf_family() {  # nf_family NAME [ARG...]: a run with pedigree NAME, every run into the same results folder
  local name=$1 dir="${CASE_TMP}/nf" k s
  shift
  mkdir -p "$dir"
  {
    echo 'sample,vcf,vcf_index,gvcf,gvcf_index'
    for s in "${PEOPLE[@]}"; do k="${F}/${s}/vcf/${s}"; echo "${s},${k}.vcf.gz,${k}.vcf.gz.tbi,${k}.g.vcf.gz,${k}.g.vcf.gz.tbi"; done
  } > "${dir}/samplesheet.csv"
  ( cd "$dir" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -work-dir "${dir}/work" \
      --input samplesheet.csv --reference "${F}/reference/${REF_NAME}.fasta" --tools roh \
      --pedigree "${F}/${name}.tsv" --somalier_sites "$SITES" --glnexus_preset DeepVariantWGS \
      --outdir "${dir}/out" --max_cpus 2 --max_memory 8.GB "$@" ) > "${dir}/run.log" 2>&1
  RC=$?
  grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists' "${dir}/run.log" | tail -n 40
}
C_WANT="XY1=ok XY2=ok XX1=ok XX2=ok"
# cached PROCESS: whether the last run took the process from the cache. PROCESS is the whole name: GLNEXUS is not GLNEXUS_VCF
# shellcheck disable=SC2329  # check runs it
cached() { awk -F'\t' -v p="$1" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $c["name"] ~ ("(^|:)" p "( |$)") {n++; if ($c["status"] != "CACHED") bad = 1} END {exit !(n && !bad)}' "${CASE_TMP}/nf/trace.tsv"; }
trace=(-with-trace "${CASE_TMP}/nf/trace.tsv")
rows() { cut -f1-3 "$1" 2>/dev/null; }   # the table without its run
nf_family c "${trace[@]}"
check_eq "pipeline, C: exit" "$RC" 0
check_eq "pipeline, C: sex_check.tsv has step 38's verdicts" "$(rows "${OUT}/sex_check.tsv")" "$(rows "${F}/fam_c/sex_check.tsv")"
check "pipeline, C: the tables and the report belong to this run" one_run "$OUT"
check_eq "pipeline, C: the page" "$(page "$OUT")" passed

rm -f "${CASE_TMP}/nf/trace.tsv"; nf_family c -resume "${trace[@]}"
check_eq "pipeline, C again with -resume: exit" "$RC" 0
for p in GLNEXUS GLNEXUS_VCF FAMILY_CHECK FAMILY_CHECK_VERDICT FAMILY_PREPARE; do check "pipeline, C again: ${p} comes from the cache" cached "$p"; done
check "pipeline, C again: the verdict still belongs to the run" one_run "$OUT"
check_eq "pipeline, C again: the page" "$(page "$OUT")" passed

for again in "" -resume; do
  w="A into C's results${again:+, again with ${again}}"
  nf_family a ${again:+"$again"}
  check "pipeline, ${w}: the run stops (exit ${RC})" test "$RC" -ne 0
  check "pipeline, ${w}: the relationship check is the task that failed" \
    grep -qE "Error executing process > '([A-Za-z_]+:)*FAMILY:FAMILY_CHECK_VERDICT" "${CASE_TMP}/nf/.nextflow.log"
  check "pipeline, ${w}: its message names both people" names_both "${CASE_TMP}/nf/run.log"
  check_eq "pipeline, ${w}: the published sex_check.tsv" "$(verdicts "${OUT}/sex_check.tsv")" "$A_WANT"
  check_eq "pipeline, ${w}: the published relationships.tsv, six pairs ok" "$(grep -c $'\tok\t' "${OUT}/relationships.tsv" 2>/dev/null)" 6
  check "pipeline, ${w}: the published report is the refusal" refusal "${OUT}/family_report.md"
  check "pipeline, ${w}: all of it belongs to this run" one_run "$OUT"
  check_eq "pipeline, ${w}: the page" "$(page "$OUT")" refused
done

rm -f "${CASE_TMP}/nf/trace.tsv"; nf_family c -resume "${trace[@]}"
check_eq "pipeline, C after A with -resume: exit" "$RC" 0
check "pipeline, C after A: the joint call comes from the cache" cached GLNEXUS
check_eq "pipeline, C after A: the published verdicts" "$(verdicts "${OUT}/sex_check.tsv")" "$C_WANT"
check "pipeline, C after A: all of it belongs to one run" one_run "$OUT"
check_eq "pipeline, C after A: the page" "$(page "$OUT")" passed

mark() { tail -n 1 "${OUT}/family_report.md"; }
before=$(mark)
nf_family d -resume
check_eq "pipeline, D, one member fewer: exit" "$RC" 0
check_eq "pipeline, D: three people in the published verdicts" "$(verdicts "${OUT}/sex_check.tsv")" "XY1=ok XY2=ok XX1=ok XX2="
check "pipeline, D: all of it belongs to one run" one_run "$OUT"
check "pipeline, D: another mark than C's" test "$(mark)" != "$before"
nf_family c -resume
check_eq "pipeline, C after D, a member added: exit" "$RC" 0
check_eq "pipeline, C after D: the published verdicts" "$(verdicts "${OUT}/sex_check.tsv")" "$C_WANT"
check "pipeline, C after D: all of it belongs to one run" one_run "$OUT"
before=$(mark)
docker run --rm -v "${CASE_TMP}/nf:/w" "$BCFTOOLS_IMAGE" rm -rf /w/work
nf_family c -resume
check_eq "pipeline, C with its work folder deleted: exit" "$RC" 0
check "pipeline, C with its work folder deleted: all of it belongs to one run" one_run "$OUT"
check "pipeline, C with its work folder deleted: another mark" test "$(mark)" != "$before"
check_eq "pipeline, C with its work folder deleted: the page" "$(page "$OUT")" passed

docker run --rm -v "${E2E_WORK}:/w" "$BCFTOOLS_IMAGE" rm -rf /w/genome-family-sex
finish
