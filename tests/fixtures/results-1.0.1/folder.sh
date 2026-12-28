# shellcheck shell=bash
# shellcheck disable=SC2034,SC2154  # the cases read these variables; lib.sh sets the others
# A result folder as the release 1.0.1 leaves it, sourced by the fake-docker
# cases that start from one (results-of-1.0.1.sh, results-without-bam.sh)
# after lib.sh. The scripts of the tag (scripts.tar.gz) make it with the fake
# docker, for a male sample1: steps 03a to 03d and 16b. The headers are those
# the pinned images write. A copy stays in ${CASE_WORK}/as-left.

OLD="${CASE_WORK}/release-1.0.1"
mkdir -p "$OLD"
tar -xzf "${REPO_ROOT}/tests/fixtures/results-1.0.1/scripts.tar.gz" -C "$OLD"
cp "${REPO_ROOT}"/assets/callability_*.tsv "${OLD}/assets/"
export GENOME_DIR="${CASE_WORK}/genome" THREADS=4
G=$GENOME_DIR
S1="${G}/sample1"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
REF="${G}/reference/GRCh38_no_alt_analysis_set"
truncate -s 1000 "${REF}.fasta"
printf 'chr1\t248956422\t6\t60\t61\nchrX\t156040895\t253105752\t60\t61\nchrY\t57227415\t411747563\t60\t61\nchrM\t16569\t469928629\t60\t61\n' > "${REF}.fasta.fai"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${REF}.dict"
BAM="${S1}/aligned/sample1_sorted.bam"
printf 'BAM\001\100\000\000\000@HD\tVN:1.6\n@RG\tID:lane1\tSM:sample1\tPL:ILLUMINA\n' | gzip -nc > "$BAM"

use_output_hook
cat > "${CASE_WORK}/caller-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" ${*:2} "
opt() { sed -n "s/.* $1 \\([^ ]*\\) .*/\\1/p" <<<"$args"; }
# header LINE: the VCF header of a caller, with its own LINE about the reference.
header() {
  printf '##fileformat=VCFv4.2\n%s\n' "$1"
  awk -F'\t' '{ printf "##contig=<ID=%s,length=%s>\n", $1, $2 }' "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
}
bgzf() {
  mkdir -p "$(dirname "$1")"
  { gzip -nc
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
}
R=/genome/reference/GRCh38_no_alt_analysis_set.fasta
case "$args" in
  *" HaplotypeCaller "*)
    o=$(host_path "$(opt -O)")
    header "##GATKCommandLine=<ID=HaplotypeCaller,CommandLine=\"HaplotypeCaller --output x.vcf.gz --reference ${R} --verbosity INFO\",Version=\"4\">" | bgzf "$o"
    printf 'TBI\001' > "${o}.tbi"; exit 0 ;;
  *" freebayes "*) header "##reference=${R}"; exit 0 ;;
  *" octopus "*)
    o=$(host_path "$(opt -o)"); header "##reference=GRCh38_no_alt_analysis_set" | bgzf "$o"
    printf 'TBI\001' > "${o}.tbi"; exit 0 ;;
  *" samtools view -H "*) printf '@HD\tVN:1.6\n@RG\tID:lane1\tSM:sample1\n'; exit 0 ;;
  *" configureStrelkaGermlineWorkflow.py "*)
    d=$(host_path "$(opt --runDir)"); mkdir -p "$d"; printf 'configured\n' > "${d}/runWorkflow.py"; exit 0 ;;
  *"/runWorkflow.py "*)
    d=$(host_path /genome/sample1/vcf_strelka2/results/variants)
    header "##reference=file://${R}" | bgzf "${d}/variants.vcf.gz"; printf 'TBI\001' > "${d}/variants.vcf.gz.tbi"; exit 0 ;;
  *" bcftools concat "* | *" bcftools sort "*)
    # The first input's header, as bcftools does.
    read -r -a a <<< "$args"
    case "$args" in *" sort "*) in="${a[${#a[@]}-1]}" ;; *) for in in "${a[@]}"; do case "$in" in "$(opt -o)") ;; *.vcf.gz) break ;; esac; done ;; esac
    gzip -cdf "$(host_path "$in")" | bgzf "$(host_path "$(opt -o)")"; exit 0 ;;
  *" bcftools index "*) printf 'TBI\001' > "$(host_path "${*: -1}").tbi"; exit 0 ;;
  *" bcftools stats "*) printf 'SN\t0\tnumber of records:\t1\n'; exit 0 ;;
  *" mosdepth "*)
    read -r -a a <<< "$args"; p=$(host_path "${a[${#a[@]}-2]}"); mkdir -p "$(dirname "$p")"
    printf 'chrom\tlength\tbases\tmean\tmin\tmax\ntotal\t1\t30\t30\t0\t60\n' > "${p}.mosdepth.summary.txt"
    printf 'chr1\t0\t500\t.\t500\n' | gzip -nc > "${p}.thresholds.bed.gz"; exit 0 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/caller-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/caller-hook"

CALLERS=(03a-gatk-haplotypecaller 03b-freebayes 03c-strelka2-germline 03d-octopus)
FOLDERS=(vcf_gatk vcf_freebayes vcf_strelka2 vcf_octopus)
VCFS=(vcf_gatk/sample1.vcf.gz vcf_freebayes/sample1.vcf.gz vcf_strelka2/results/variants/variants.vcf.gz vcf_octopus/sample1.vcf.gz)
CALLS=(' HaplotypeCaller ' ' freebayes ' '/runWorkflow.py ' ' octopus -R ')
ran() { grep -qE -- "$1" "$FAKE_DOCKER_LOG"; }
restore() { rm -rf "$G"; cp -a "${CASE_WORK}/as-left" "$G"; }

SEX=male
for s in "${CALLERS[@]}" 16b-mosdepth; do
  if [ "$s" = 16b-mosdepth ]; then run_expect 0 "old-${s}" "${OLD}/scripts/${s}.sh" sample1
  else run_expect 0 "old-${s}" "${OLD}/scripts/${s}.sh" sample1 male; fi
done
for d in "${FOLDERS[@]}"; do
  [ "$(wc -l < "${S1}/${d}/sample1.run" | tr -d ' ')" = 2 ] || fail "${d}: this is not the record 1.0.1 leaves"
done
cp -a "$G" "${CASE_WORK}/as-left"
