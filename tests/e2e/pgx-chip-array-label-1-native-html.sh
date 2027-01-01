#!/usr/bin/env bash
# PharmCAT's own HTML report says when its calls come from a genotyping array.
#
# The report shows the same diplotypes and drug recommendations as step 27,
# so step 07 and the PHARMCAT module run og pgx html-warning after PharmCAT:
# a VCF whose header is chip-to-vcf.sh's (##source=OwnGenome-chip-to-vcf)
# gets step 27's array warning at the top of the page. Two samples, each
# HG002's VCF (case 21) with an invented heterozygous DPYD c.1905+1G>A
# (rs3918290, *2A) added, in a GENOME_DIR of their own (the fixture
# reference hard-linked into it), so no later case sees them:
#   CHIPDPYD  under chip-to-vcf.sh's ##source line: the published HTML of
#             step 07 and of Nextflow (--tools pharmcat) opens with the
#             warning, and still shows DPYD;
#   SEQDPYD   the control, the same records under the sequencing header:
#             both HTML reports show DPYD and no warning.
. "$(dirname "$0")/lib.sh"

G="${E2E_WORK}/genome-chip-html"
REF="reference/GRCh38_no_alt_analysis_set.fasta"
SRC="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
check "case 21 wrote HG002's VCF" test -s "$SRC"
rm -rf "$G"
mkdir -p "${G}/reference"
for f in "$REF" "${REF}.fai"; do
  ln -f "${GENOME_DIR}/${f}" "${G}/${f}" 2>/dev/null || cp "${GENOME_DIR}/${f}" "${G}/${f}"
done
cp "$SRC" "${G}/src.vcf.gz"
BASE=$(GENOME_DIR="$G" in_genome "$SAMTOOLS_IMAGE" samtools faidx "$REF" chr1:97450058-97450058 | sed -n 2p | tr 'acgt' 'ACGT')
check_eq "the fixture reference has C at DPYD c.1905+1 (chr1:97450058, rs3918290)" "$BASE" C

# sample P TAG: P's VCF, HG002's records and the DPYD *2A call, with the
# ##source line TAG (the sequencing one stays when TAG is empty).
sample() {
  mkdir -p "${G}/$1/vcf"
  # shellcheck disable=SC2016 # inner sh -c expands its own $1/$2
  GENOME_DIR="$G" in_genome "$BCFTOOLS_IMAGE" sh -c '
    set -e
    {
      if [ -n "$2" ]; then bcftools view -h src.vcf.gz | grep "^##" | grep -v "^##source="; echo "$2"
      else bcftools view -h src.vcf.gz | grep "^##"; fi
      bcftools view -h src.vcf.gz | grep "^#CHROM"
      bcftools view -H src.vcf.gz
      printf "chr1\t97450058\trs3918290\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n"
    } > "$1/vcf/in.vcf"
    bcftools sort -Oz -o "$1/vcf/$1.vcf.gz" "$1/vcf/in.vcf"
    bcftools index -f -t "$1/vcf/$1.vcf.gz"
    rm -f "$1/vcf/in.vcf"' _ "$1" "$2"
  check_eq "$1: the VCF holds the DPYD call" \
    "$(GENOME_DIR="$G" bcf view -H -r chr1:97450058 "$1/vcf/$1.vcf.gz" 2>/dev/null | wc -l | tr -d ' ')" 1
}
sample CHIPDPYD '##source=OwnGenome-chip-to-vcf'
sample SEQDPYD ''
check_eq "CHIPDPYD: the header is chip-to-vcf.sh's" \
  "$(GENOME_DIR="$G" bcf view -h CHIPDPYD/vcf/CHIPDPYD.vcf.gz | grep -c '^##source=OwnGenome-chip-to-vcf$' || true)" 1
check_eq "SEQDPYD: the header has no array mark" \
  "$(GENOME_DIR="$G" bcf view -h SEQDPYD/vcf/SEQDPYD.vcf.gz | grep -c 'OwnGenome-chip-to-vcf' || true)" 0

BANNER='<body[^>]*><div id="og-call-source-warning" role="alert"[^>]*>WARNING: The input VCF holds genotyping array \(chip\) calls\.'
# html_checks RUNNER P HTML ROOT: the warning on CHIPDPYD's page only, DPYD on both.
html_checks() {
  local page source=unmarked table="$4/$2/cpic/${2}_phenotypes.tsv"
  page=$(cat "$3" 2>/dev/null)
  check "$1 $2: PharmCAT wrote the HTML report" test -s "$3"
  check "$1 $2: the HTML report shows DPYD" has 'DPYD' "$page"
  if [ "$2" = CHIPDPYD ]; then
    source=array
    check "$1 $2: the HTML report opens with the array warning" has "$BANNER" "$page"
    check_eq "$1 $2: the warning is there once" "$(grep -o 'og-call-source-warning' <<< "$page" | wc -l | tr -d ' ')" 1
  else
    check "$1 $2 (control): the HTML report has no array warning" lacks 'og-call-source-warning' "$page"
  fi
  check "$1 $2: the HTML records the input source" has "<!-- og-call-source: $source -->" "$page"
  check "$1 $2: no literal outside-call marker" lacks '\[outside call\]' "$page"
  check "$1 $2: the report pair was published" test -s "${3%.html}.pair.tsv"

  GENOME_DIR="$4" run_step 27-cpic-lookup.sh "$2"
  check_step_exit "27-cpic-lookup.sh ($1 $2)"
  if [ "$source" = array ]; then
    check "$1 $2: step 27 labels DPYD as an array call" grep -q $'^DPYD\t.*\tgenotyping array$' "$table"
  else
    check "$1 $2: step 27 keeps the sequencing table unmarked" \
      grep -q $'^Gene\tDiplotype\tPhenotype\tStatus$' "$table"
    check "$1 $2: the sequencing table includes DPYD" grep -q $'^DPYD\t' "$table"
  fi
}

# --- bash step 07 ----------------------------------------------------------------
for p in CHIPDPYD SEQDPYD; do
  GENOME_DIR="$G" run_step 07-pharmacogenomics.sh "$p"
  check_step_exit "07-pharmacogenomics.sh (${p})"
  html_checks "step 07" "$p" "${G}/${p}/vcf/${p}.report.html" "$G"
done

# --- Nextflow PHARMCAT --------------------------------------------------------------
command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }
for p in CHIPDPYD SEQDPYD; do
  mkdir -p "${CASE_TMP}/nf-${p}"
  printf 'sample,vcf,vcf_index\n%s,%s,%s\n' "$p" "${G}/${p}/vcf/${p}.vcf.gz" "${G}/${p}/vcf/${p}.vcf.gz.tbi" \
    > "${CASE_TMP}/nf-${p}/sheet.csv"
  echo "+ nextflow run main.nf (${p}): --tools pharmcat"
  (
    cd "${CASE_TMP}/nf-${p}" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false \
      -work-dir "${E2E_WORK}/nf-work-chip-html" \
      --input sheet.csv --reference "${G}/${REF}" --tools pharmcat --allow_unfiltered \
      --outdir "${G}/nf-${p}" --max_cpus 4 --max_memory 14.GB
  ) > "${CASE_TMP}/nf-${p}.log" 2>&1
  NF_RC=$?
  cp "${CASE_TMP}/nf-${p}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.${p}.nextflow.log" 2>/dev/null
  sed 's/^/    | /' "${CASE_TMP}/nf-${p}.log" | grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists'
  check_eq "nextflow run (${p}) exits 0" "$NF_RC" 0
  html_checks Nextflow "$p" "${G}/nf-${p}/${p}/pharmcat/${p}.report.html" "${G}/nf-${p}"
done

finish
