#!/usr/bin/env bash
# Steps 03a (GATK HaplotypeCaller) and 03b (FreeBayes) on chr20 and chr22 of
# the fixture, scattered (one container per chromosome, two at a time) and in
# one process (SCATTER=false): both runs must give the same records. A copy of
# the sample (the BAM hard-linked) keeps case 22's vcf_gatk/ as it is.
# All four alternative callers then check male ploidy on chrX and chrY.
# A filtered Octopus call also exercises the hap.py PASS summary.
. "$(dirname "$0")/lib.sh"

T="${SAMPLE}sc"
mkdir -p "${GENOME_DIR}/${T}/aligned"
ln -f "${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam" "${GENOME_DIR}/${T}/aligned/${T}_sorted.bam"
ln -f "${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam.bai" "${GENOME_DIR}/${T}/aligned/${T}_sorted.bam.bai"
records() { bcf query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT]\n' "$1" 2>/dev/null; }

for step in 03a-gatk-haplotypecaller.sh:vcf_gatk 03b-freebayes.sh:vcf_freebayes; do
  s=${step%%:*} dir=${step#*:}
  VCF="${T}/${dir}/${T}.vcf.gz"
  INTERVALS="chr20 chr22" SCATTER_JOBS=2 run_step "$s" "$T"
  check_step_exit "$s (scattered)"
  check "${s}: two units, two at a time" has '2 unit\(s\), 2 at a time' "$(cat "$STEP_LOG")"
  records "$VCF" > "${CASE_TMP}/${dir}-scattered.tsv"
  INTERVALS="chr20 chr22" SCATTER=false run_step "$s" "$T"
  check_step_exit "$s (one process)"
  check "${s}: one unit" has '1 unit\(s\), 1 at a time' "$(cat "$STEP_LOG")"
  records "$VCF" > "${CASE_TMP}/${dir}-single.tsv"
  N=$(grep -c . "${CASE_TMP}/${dir}-single.tsv" || true)
  check_ge "${s}: records on chr20 and chr22" "$N" 200
  check_ge "${s}: of them on chr22" "$(grep -c '^chr22' "${CASE_TMP}/${dir}-single.tsv" || true)" 50
  check "${s}: the scattered run has the same records" cmp -s "${CASE_TMP}/${dir}-scattered.tsv" "${CASE_TMP}/${dir}-single.tsv"
  diff "${CASE_TMP}/${dir}-scattered.tsv" "${CASE_TMP}/${dir}-single.tsv" | head -n 10
done

# A male run must emit at least one called genotype of the expected ploidy
# in each window, without mixing ploidies. PAR1 provides the diploid control.
X=chrX:73700000-74000000
Y=chrY:2800000-3000000
PAR=chrX:1000000-1200000
AUTO=chr20:10000000-10500000
# shellcheck disable=SC2329  # called by check
called_ploidy() {
  bcf query -r "$2" -f '[%GT\n]' "$1" | awk -v ploidy="$3" '
    /^[.\/|]+$/ { next }
    {
      n = split($0, allele, /[\/|]/)
      if (n != ploidy) {
        print "Expected ploidy " ploidy ", got " n > "/dev/stderr"
        exit 1
      }
      called++
    }
    END { if (!called) exit 1 }'
}

# Strelka2 learns its error model across the reference. Use the complete
# sex chromosomes and their reads so autosomal work adds no time here.
strelka_input() {
  local input="${T}/aligned/${T}_sorted.bam"
  mkdir -p "${GENOME_DIR}/${T}/aligned_sex"
  sam faidx reference/GRCh38_no_alt_analysis_set.fasta chrX chrY > "${GENOME_DIR}/$SEX_REF" \
    && sam faidx "$SEX_REF" \
    && sam view -h "$input" chrX chrY \
      | awk -F'\t' '/^@SQ/ && $2 !~ /^SN:chr[XY]$/ { next }
                    /^@/ || $7 ~ /^(=|\*|chr[XY])$/ { print }' \
      | sam view -b -o "$SEX_BAM" - || return 1
  sam index "$SEX_BAM"
}
SEX_REF="${T}/strelka-sex.fa"
SEX_BAM="${T}/aligned_sex/${T}_sorted.bam"

for step in 03a-gatk-haplotypecaller.sh:vcf_gatk 03b-freebayes.sh:vcf_freebayes \
            03c-strelka2-germline.sh:vcf_strelka2 03d-octopus.sh:vcf_octopus; do
  s=${step%%:*} dir=${step#*:}
  if [ "$dir" = vcf_strelka2 ]; then
    if ! strelka_input; then
      fail "could not prepare the Strelka2 sex-chromosome BAM and reference"
      continue
    fi
    REF_FASTA="${GENOME_DIR}/$SEX_REF" ALIGN_DIR=aligned_sex run_step "$s" "$T" male
  else
    INTERVALS="$X $Y $PAR $AUTO" run_step "$s" "$T" male
  fi
  check_step_exit "$s (male)"
  VCF="${T}/${dir}/${T}.vcf.gz"
  if [ "$dir" = vcf_strelka2 ]; then VCF="${T}/${dir}/results/variants/variants.vcf.gz"; fi
  check "${s}: haploid GTs in non-PAR chrX" called_ploidy "$VCF" "$X" 1
  check "${s}: haploid GTs in non-PAR chrY" called_ploidy "$VCF" "$Y" 1
  check "${s}: diploid GTs in chrX PAR1" called_ploidy "$VCF" "$PAR" 2
done

# Benchmark one called Octopus SNP against itself. Its deliberately filtered
# query copy must still be counted as a true positive in hap.py's PASS row.
B="${T}bench"
mkdir -p "${GENOME_DIR}/${B}/vcf_octopus"
TRUTH="${B}/truth.vcf.gz"
QUERY="${B}/vcf_octopus/${B}.vcf.gz"
REGIONS="${GENOME_DIR}/${B}/regions.bed"
POS=$(bcf view -r "$AUTO" -v snps -m2 -M2 -i 'GT="alt"' -H "$VCF" \
  | awk 'NR == 1 { print $2 }') || { fail "could not read the Octopus calls"; finish; }
[ -n "$POS" ] || { fail "Octopus emitted no autosomal SNP for the benchmark"; finish; }
if ! bcf view -r "chr20:${POS}-${POS}" -v snps -m2 -M2 -i 'GT="alt"' -Ou "$VCF" \
  | bcf annotate -x FILTER -Oz -o "$TRUTH" --write-index=tbi \
  || ! bcf filter -s E2EFiltered -e 'POS>0' -Oz -o "$QUERY" --write-index=tbi "$TRUTH"; then
  fail "could not prepare the filtered Octopus query and matching truth"
  finish
fi
printf 'chr20\t%d\t%d\n' "$((POS - 1))" "$POS" > "$REGIONS"
# The BED is on chr20, so hap.py only needs that contig in its RTG template.
BENCH_REF="$B/chr20.fa"
if ! sam faidx reference/GRCh38_no_alt_analysis_set.fasta chr20 > "${GENOME_DIR}/$BENCH_REF" \
  || ! sam faidx "$BENCH_REF"; then
  fail "could not prepare chr20 for the Octopus benchmark"
  finish
fi
REF_FASTA="${GENOME_DIR}/$BENCH_REF" run_step benchmark-variants.sh "$B" --truth "${GENOME_DIR}/${TRUTH}" --regions "$REGIONS"
check_step_exit "benchmark-variants.sh (Octopus)"
check_ge "the filtered Octopus SNP counts as a PASS truth match" \
  "$(awk -F'\t' '$1 == "Octopus" { print $2 }' "${GENOME_DIR}/${B}/benchmark/comparison.tsv")" 1

finish
