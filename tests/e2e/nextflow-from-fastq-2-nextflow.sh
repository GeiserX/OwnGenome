#!/usr/bin/env bash
# The Nextflow pipeline from the fixture's FASTQ pair, real containers: FASTP,
# MINIMAP2_INDEX (the reference is given from a folder without the .sr.mmi
# case 20 built, so the run builds its own), ALIGN_MINIMAP2 (minimap2 piped
# into samtools fixmate, sort and markdup in one task, no SAM on disk),
# INDEXCOV, DEEPVARIANT (male: haploid chrX/chrY outside the PARs), then the
# default tools plus clinvar and hla_typing. Not cyrius: it normalises depth
# over bins on every autosome and stops on the first contig the BAM lacks,
# and a BAM aligned from the fixture reads has only the fixture's slices
# (case 37 gives step 21 a separate BAM for that reason). Sample HG002P, the name case
# nextflow-from-fastq-1-bash ran the bash steps under; the E2E workflow
# compares the two with scripts/ci/parity-diff.sh.
#
# The fixture's slices are not a whole genome, so indexcov infers no sex (case
# 34) and the run warns that the declared one is not checked. Case
# nextflow-from-fastq-3-sexcheck checks the stop on copy numbers that disagree.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

P=HG002P
G="$GENOME_DIR"
NF_OUT="${G}/nf-fastq"
WORK="${E2E_WORK}/nf-work-fastq"
SHEET="${CASE_TMP}/samplesheet.csv"
printf 'sample,fastq_1,fastq_2,sex\n%s,%s,%s,male\n' "$P" \
  "${G}/${SAMPLE}/fastq/${SAMPLE}_R1.fastq.gz" "${G}/${SAMPLE}/fastq/${SAMPLE}_R2.fastq.gz" > "$SHEET"

# The reference without its minimap2 index beside it (hard links: a symlink
# could point outside the folders Nextflow mounts into the containers).
REFDIR="${E2E_WORK}/nf-fastq-ref"
rm -rf "$REFDIR"
mkdir -p "$REFDIR"
for e in fasta fasta.fai dict; do
  ln -f "${G}/reference/GRCh38_no_alt_analysis_set.${e}" "${REFDIR}/GRCh38_no_alt_analysis_set.${e}"
done

# The HLA data case bash-step-08 installed (installed here when it did not)
HLA=$(bash -c '. "$1/scripts/lib/common.sh" && install_data_file hla_dat >/dev/null && data_file hla_dat' _ "$REPO")
GENES=$(bash -c '. "$1/scripts/lib/common.sh" && install_data_file gencode_genes >/dev/null && data_file gencode_genes' _ "$REPO")
check "hla.dat is installed" test -s "$HLA"
check "the GENCODE gene lines are installed" test -s "$GENES"
PGS="${E2E_WORK}/parity-pgs"
check "case nextflow-from-fastq-1-bash wrote the score files" test -s "${PGS}/PGS000018.txt.gz"
INTERVALS=$(awk '{printf "%s%s:%d-%d", (NR > 1 ? " " : ""), $1, $2 + 1, $3}' "${FIXTURE_DIR}/regions.bed")

# Keep going after a failed task, so one run shows every broken module.
cat > "${CASE_TMP}/e2e.config" <<'NFCONF'
process.errorStrategy = 'ignore'
NFCONF

TOOLS=pharmcat,cpic,vcfanno,roh,prs,mito_haplogroup,telomere_hunter,mosdepth,mito_variants,html_report,multiqc,clinvar,hla_typing
echo "+ nextflow run main.nf -profile docker (from FASTQ)"
(
  cd "$CASE_TMP" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false \
    -c "${CASE_TMP}/e2e.config" \
    -work-dir "$WORK" \
    --input "$SHEET" \
    --reference "${REFDIR}/GRCh38_no_alt_analysis_set.fasta" \
    --intervals "$INTERVALS" \
    --sex_check warn \
    --tools "$TOOLS" \
    --clinvar "${G}/clinvar/clinvar_pathogenic_chr.vcf.gz" \
    --clinvar_index "${G}/clinvar/clinvar_pathogenic_chr.vcf.gz.tbi" \
    --revel "${G}/annotations/revel_grch38.tsv.gz" \
    --revel_index "${G}/annotations/revel_grch38.tsv.gz.tbi" \
    --pgs_scoring "$PGS" \
    --hla_dat "$HLA" \
    --hla_genes "$GENES" \
    --outdir "$NF_OUT" \
    --max_cpus 4 --max_memory 14.GB
) 2>&1 | tee "$STEP_LOG"
NF_RC=${PIPESTATUS[0]}
check_eq "nextflow run exits 0" "$NF_RC" 0
cp "${CASE_TMP}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.nextflow.log" 2>/dev/null
TRACE=$(find "${NF_OUT}/pipeline_info" -name 'trace_*.txt' 2>/dev/null | LC_ALL=C sort | awk 'END {print}')
FAILED=$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
                      $c["status"] != "COMPLETED" && $c["status"] != "CACHED" {print $c["name"] " (" $c["status"] ", exit " $c["exit"] ")"}' \
  "${TRACE:-/dev/null}" 2>/dev/null)
echo "tasks that did not complete: ${FAILED:-none}"
check "the trace lists the tasks" test -s "${TRACE:-/dev/null}"
check_eq "tasks that did not complete" "$(grep -c . <<< "$FAILED" || true)" 0
if [ -n "$FAILED" ]; then
  grep -E 'Error executing process|Command exit status|Command error' -A 6 "${CASE_TMP}/.nextflow.log" \
    | grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists' | head -80
fi
# tasks NAME: how many tasks of process NAME completed
tasks() {
  awk -F'\t' -v p="$1" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    $c["status"] == "COMPLETED" { n = $c["name"]; sub(/ \(.*/, "", n); sub(/.*:/, "", n); if (n == p) k++ }
    END {print k + 0}' "${TRACE:-/dev/null}" 2>/dev/null
}
for p in FASTP MINIMAP2_INDEX ALIGN_MINIMAP2 INDEXCOV DEEPVARIANT T1K_BUILD HLA_TYPING; do
  check_eq "${p} tasks completed" "$(tasks "$p")" 1
done
# The alignment is one pipe: no task writes the SAM to disk (it was a
# <sample>.sam.gz in the work directory, 119 GB in one observed 30x run).
check_eq "SAM files in the work directory (.sam, .sam.gz)" \
  "$(find "$WORK" -type f \( -name '*.sam' -o -name '*.sam.gz' \) 2>/dev/null | wc -l | tr -d ' ')" 0
check_eq "process ALIGN_MARKDUP tasks (merged into ALIGN_MINIMAP2)" "$(tasks ALIGN_MARKDUP)" 0
# The alignment task runs in MINIMAP2_SAMTOOLS_IMAGE and states the minimap2
# and samtools it ran, which must be the releases of MINIMAP2_IMAGE and
# SAMTOOLS_IMAGE, the images of step 02.
VERS="${NF_OUT}/pipeline_info/software_versions.yml"
align_version() {
  awk -v k="$1" '/^"/ {inblock = ($0 ~ /[":]ALIGN_MINIMAP2":$/); next}
    inblock && $1 == k ":" {print $2; exit}' "$VERS" 2>/dev/null
}
MM_WANT=${MINIMAP2_IMAGE%@*}; MM_WANT=${MM_WANT##*:}; MM_WANT=${MM_WANT%%--*}
ST_WANT=${SAMTOOLS_IMAGE%@*}; ST_WANT=${ST_WANT##*:}; ST_WANT=${ST_WANT%%--*}
MM_GOT=$(align_version minimap2)
check "ALIGN_MINIMAP2 ran minimap2 ${MM_WANT} (got '${MM_GOT}')" has "^${MM_WANT//./\\.}(-r[0-9]+)?\$" "$MM_GOT"
check_eq "ALIGN_MINIMAP2 ran samtools" "$(align_version samtools)" "$ST_WANT"

R="nf-fastq/${P}"
# --- alignment ---------------------------------------------------------------------
BAM="${R}/aligned/${P}_sorted.bam"
check "BAM passes samtools quickcheck" sam quickcheck -v "$BAM"
check "BAM index exists" nonempty "${BAM}.bai"
HDR=$(sam view -H "$BAM" 2>/dev/null)
TAB=$'\t'
check "@RG SM equals the sample name (${P})" has "^@RG.*${TAB}SM:${P}(${TAB}|\$)" "$HDR"
check "the BAM header records samtools markdup" has '^@PG.*ID:samtools.*markdup' "$HDR"
check_eq "supplementary records with a hard clip (H) in the CIGAR (minimap2 -Y)" \
  "$(sam view -f 0x800 "$BAM" 2>/dev/null | awk '$6 ~ /H/' | wc -l | tr -d ' ')" 0
check "markdup flagged the supplementary records of duplicates (-S)" has '^@PG.*ID:samtools.*CL:samtools markdup .* -S ' "$HDR"
check_ge "reads flagged as duplicates" "$(sam flagstat "$BAM" 2>/dev/null | awk '/ duplicates$/ {print $1; exit}')" 1
check "fastp's report is published" nonempty "${R}/fastq_trimmed/${P}_fastp.json"
check_eq "trimmed reads published (they stay in the work directory)" \
  "$(find "${G}/${R}" -name '*.fastq.gz' 2>/dev/null | wc -l | tr -d ' ')" 0

# --- sex check ---------------------------------------------------------------------------
check "INDEXCOV wrote the sex check" nonempty "${R}/${P}_sex_check.tsv"
check "the run warns that the declared sex is not checked, with the copy numbers" \
  has "the declared sex male is not checked: indexcov infers unknown \\(CNchrX=" "$(cat "$STEP_LOG")"

# --- calling -------------------------------------------------------------------------------
VCF="${R}/vcf/${P}.vcf.gz"
GVCF="${R}/vcf/${P}.g.vcf.gz"
check "VCF is readable" vcf_ok "$VCF"
check "VCF index exists" nonempty "${VCF}.tbi"
check "gVCF is readable" vcf_ok "$GVCF"
check_ge "gVCF reference blocks (records with END)" "$(vcf_count -i 'INFO/END>0' "$GVCF")" 10
check_eq "VCF sample column" "$(bcf query -l "$VCF" 2>/dev/null)" "$P"
check_ge "PASS records on the chr20 slice" "$(vcf_count -f PASS -r chr20:10000000-10500000 "$VCF")" 200
GT=$(bcf query -r "$(planted chrom):$(planted pos)" -f '[%GT]\n' "$VCF" 2>/dev/null | awk 'NR == 1')
check "planted SNV is called non-reference (GT ${GT:-none})" has '1' "${GT:-}"
NONPAR="chrX:73700001-74000000,chrY:2700001-3000000"
check_ge "calls with an ALT allele on the non-PAR slices" "$(vcf_count -i 'GT="alt"' -r "$NONPAR" "$VCF")" 5
check_eq "heterozygous calls on non-PAR chrX and chrY (male: haploid)" "$(vcf_count -g het -r "$NONPAR" "$VCF")" 0
check_ge "heterozygous calls on the PAR1 slice (diploid there)" "$(vcf_count -g het -r chrX:1000001-1200000 "$VCF")" 1

# --- the tools on the called VCF and the aligned BAM ------------------------------
GENE=$(planted gene)
check_ge "CLINVAR_SCREEN names the planted hit's gene (${GENE})" "$(sample_side_hits "${G}/${R}/clinvar" "$GENE")" 1
JSON="${G}/${R}/pharmcat/${P}.report.json"
check_pharmcat_called "PHARMCAT genes called" "$JSON"
check_eq "PRS scores in the summary (one per author-terms score)" "$(awk 'NR > 1' "${G}/${R}/prs/${P}_prs_summary.tsv" 2>/dev/null | wc -l | tr -d ' ')" \
  "$(awk -F'\t' '$1 == "pgs_id" { for (i=1; i<=NF; i++) col[$i]=i; next }
    $1 ~ /^PGS[0-9]+$/ && $col["licence"] == "author" { n++ } END { print n+0 }' "${REPO}/assets/pgs_scores.tsv")"
check_eq "PRS input (hom-ref sites from the gVCF)" "$(awk -F'\t' 'NR == 2 {print $NF}' "${G}/${R}/prs/${P}_prs_summary.tsv" 2>/dev/null)" gvcf
check "MOSDEPTH summary has a chr20 row" grep -q '^chr20' "${G}/${R}/coverage/${P}.mosdepth.summary.txt"
check_ge "ROH output lines" "$(cat "${G}/${R}"/roh/*_roh.txt 2>/dev/null | grep -vc '^#' || true)" 1
GT_HLA="${G}/${R}/hla/${P}_hla_genotype.tsv"
head -n 6 "$GT_HLA" 2>/dev/null
for g in HLA-A HLA-B HLA-C; do
  check_ge "${g} rows with a called allele" "$(awk -F'\t' -v g="$g" '$1 == g && $3 ~ /^HLA-/' "$GT_HLA" 2>/dev/null | wc -l | tr -d ' ')" 1
done
check "the HTML report is written" nonempty "${R}/${P}_report.html"
check_eq "the report summary names the academic-only scores left out" \
  "$(jq -r '.sections.prs.data.skipped[].pgs_id' "${G}/${R}/summary.json" | LC_ALL=C sort | paste -sd, -)" \
  "PGS000014,PGS000016,PGS000017,PGS000027"
check "MultiQC report is written in the sample's folder" nonempty "${R}/multiqc/multiqc_report.html"
check "a run of one sample writes no shared multiqc/" test ! -e "${NF_OUT}/multiqc"

# --- the report receives every output the bash report reads -------------------
# This run had telomere_hunter, mito_variants and hla_typing, so its report
# fills the Telomere content (relative), Mitochondrial Analysis and HLA Typing
# cards instead of saying "Not run" (the CPSR card, never run in CI, is the
# control that the check can see "Not run").
# section JSON KEY: the state of a section of a summary.json (ok, stale, missing, ...)
section() { jq -r --arg k "$2" '.sections[$k].state // empty' "$1" 2>/dev/null; }
# card HTML TITLE: "Not run" when the card titled TITLE says so, "filled" when it
# is there and does not, "absent" when the report has no such card
card() {
  awk -v t="<h2>$2</h2>" '{s = s $0 "\n"}
    END {
      i = index(s, t)
      if (!i) {print "absent"; exit}
      r = substr(s, i); j = index(r, "<div class=\"card")
      if (j) r = substr(r, 1, j - 1)
      print index(r, ">Not run<") ? "Not run" : "filled"
    }' 2>/dev/null < "$1" || echo absent
}
FQ="${G}/${R}"
for c in "Telomere content (relative):telomere" "Mitochondrial Analysis:mito" "HLA Typing:hla"; do
  check_eq "the report's ${c%%:*} card is filled" "$(card "${FQ}/${P}_report.html" "${c%%:*}")" filled
  check_eq "and its summary.json section ${c##*:} is ok" "$(section "${FQ}/summary.json" "${c##*:}")" ok
done
check_eq "control: the check sees the CPSR card, which never runs here, as Not run" \
  "$(card "${FQ}/${P}_report.html" "Cancer Predisposition")" "Not run"

# Two copies of the same reads. One has an unused ALT contig. Its vendor
# index stays untouched and its sibling CRAM must survive the archive task.
REAL="nf-realign"
mkdir -p "$G/$REAL" "$CASE_TMP/recovery"
cp "$G/$BAM" "$G/$REAL/match.bam"
cp "$G/$BAM.bai" "$G/$REAL/match.bam.bai"
sam view -H --no-PG "$BAM" | awk '!added && !/^@HD|^@SQ/ {print "@SQ\tSN:unused_alt\tLN:200"; added=1} {print}' > "$G/$REAL/header"
sam reheader -P "$REAL/header" "$BAM" > "$G/$REAL/vendor.bam"
sam index "$REAL/vendor.bam"
vendor_identity() {
  sha256sum "$G/$REAL/vendor.bam"{,.bai}
  stat -c '%i %s %y' "$G/$REAL/vendor.bam"{,.bai}
}
before=$(vendor_identity)
cat > "$CASE_TMP/recovery/input.csv" << EOF
sample,sex,bam,bam_index
match,male,$G/$REAL/match.bam,$G/$REAL/match.bam.bai
recover,male,$G/$REAL/vendor.bam,$G/$REAL/vendor.bam.bai
EOF
dest="$G/$REAL/results"
mkdir -p "$dest/recover/aligned"
echo preserved > "$dest/recover/aligned/recover_sorted.cram"
# shellcheck disable=SC2329  # check invokes this function with its arguments
recover_run() {
  (cd "$CASE_TMP/recovery" && nextflow run "$REPO/main.nf" -profile docker -ansi-log false \
     -work-dir "$1" --input input.csv --outdir "$dest" --tools cram_archive \
     --reference "$REFDIR/GRCh38_no_alt_analysis_set.fasta" --intervals "$INTERVALS" \
     --sex_check warn --max_cpus 4 --max_memory 14.GB "${@:2}")
}
check "the two alignments pass the workflow" recover_run "$CASE_TMP/recovery/work"
route_file="$CASE_TMP/recovery/alignment-route.tsv"
check "the matching BAM bypassed recovery" grep -q $'\tmatch\tbam\t' "$route_file"
check "only the mismatch needed extraction" grep -q $'\trecover\tmiss\t' "$route_file"
rel=$(awk -F'\t' '$2=="recover" {print $6}' "$route_file")
if [[ $rel =~ ^aligned/realigned/[a-f0-9]{64}/g\.[a-zA-Z0-9]{8}/recover_sorted\.bam$ ]]; then
  result="$REAL/results/recover/$rel"
  dir="${result%/*}"
  check "manifest binds the BAM" test "$(jq -r .bam "$G/$dir/manifest.json")" = "$(sha256sum "$G/$result" | cut -d' ' -f1)"
  check "private CRAM" nonempty "$dir/archive/recover_sorted.cram"
  check "private CRAI" nonempty "$dir/archive/recover_sorted.cram.crai"
  check "archive receipt covers the BAM and four archive files" awk 'length != 64 || /[^0-9a-f]/ {bad=1} END {exit (bad || NR!=5)}' "$G/$dir/archive/archive.sha256"
  check "the committed generation has no pending marker" test ! -e "$G/${dir%/*}/.pending-${dir##*/}"
  check "completion record" nonempty "${dir%/*}/complete"
  check "full BAM passes quickcheck" sam quickcheck "$result"
  check_ge "indexed chr20 query" "$(sam view -c "$result" chr20)" 1
  check_eq "all retained primaries have the library tag" "$(sam view -c -F 0x900 -d ZL:0 "$result")" "$(sam view -c -F 0xB00 "$BAM")"
  check_eq "exact target dictionary" "$(sam view -H "$result" | awk -F'\t' '$1=="@SQ" {print substr($2,4),substr($3,4)}')" \
    "$(awk '{print $1,$2}' "$REFDIR/GRCh38_no_alt_analysis_set.fasta.fai")"
  sam view -H "$result" > "$CASE_TMP/recovery/header"
  check "normalized RG" grep -q $'^@RG\tID:g00\tSM:recover' "$CASE_TMP/recovery/header"
  check "one report count" grep -q $'^read_count_check\tok' "$G/$dir/recover_read_count.tsv"
  check "sibling CRAM preserved" grep -qx preserved "$dest/recover/aligned/recover_sorted.cram"
  check "vendor bytes, inode and modification time unchanged" test "$before" = "$(vendor_identity)"
  # Leave the generation in place, with fresh call destinations.
  mv "$dest/recover/vcf" "$CASE_TMP/recovery/initial-vcf"
  check "resume uses the first work directory" recover_run "$CASE_TMP/recovery/work" -resume
  # shellcheck disable=SC2016  # awk field references
  check "resume prechecks both sources and reuses verification" awk -F'\t' '
    $1 ~ /ALIGNMENT_PRECHECK$/ {pre=$3}
    $1 ~ /VERIFY_REALIGN$/ {verified=$3}
    $1 ~ /RECOVER_READS$/ {again=$2+$3}
    END {exit !(pre==2 && verified==1 && !again)}' "$CASE_TMP/recovery/process_status.tsv"
  mv "$dest/recover/vcf" "$CASE_TMP/recovery/resumed-vcf"
  check "empty work uses the committed bundle" recover_run "$CASE_TMP/recovery/empty"
  check "reopened as a verified hit" grep -q $'\trecover\thit\t' "$route_file"
  # shellcheck disable=SC2016  # awk field references
  check "no recovery producer ran on a hit" awk -F'\t' '
    $1 ~ /VERIFY_REALIGN$/ && $2+$3==1 {seen=1}
    $1 ~ /(RECOVER_READS|REALIGN_RG|PUBLISH_REALIGN)$/ && $2+$3 {bad=1}
    END {exit (!seen || bad)}' "$CASE_TMP/recovery/process_status.tsv"
  # Replace only the published copy. Keep size and mtime unchanged so a
  # metadata-only check would let this bad archive through.
  cram="$G/$dir/archive/recover_sorted.cram"
  mv "$dest/recover/vcf" "$CASE_TMP/recovery/empty-work-vcf"
  if cp "$cram" "$cram.changed" && printf X | dd of="$cram.changed" bs=1 count=1 conv=notrunc status=none &&
     touch -r "$cram" "$cram.changed" && ln "$cram" "$cram.original" && mv "$cram.changed" "$cram"; then
    if recover_run "$CASE_TMP/recovery/empty" -resume > "$CASE_TMP/recovery/tampered.log" 2>&1; then
      fail "accepted a corrupted recovery archive"
    else
      check "a changed archive fails its digest check" grep -qE '^[[:space:]]*Archive digest mismatch for recover' "$CASE_TMP/recovery/tampered.log"
    fi
    mv "$cram.original" "$cram" || fail "could not restore the test archive"
  else
    fail "could not prepare the archive tamper control"
  fi
else
  fail "missing or unsafe generation path"
fi
finish
