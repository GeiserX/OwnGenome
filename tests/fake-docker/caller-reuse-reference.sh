#!/usr/bin/env bash
# The alternative callers (03a GATK, 03b FreeBayes, 03c Strelka2, 03d Octopus)
# keep a finished result when it was called the same way. Their run record
# holds the BAM's input_stamp and the input_stamp of the
# reference FASTA and its .fai too, so a reference replaced at the same path
# (same name, same size, same modification time, other bytes) is called again
# instead of answered with the calls made against the old sequence.
# For each caller: a first run calls; the same run again keeps the result;
# the FASTA's first bytes changed in place (size and time kept) call again;
# the same then again keeps the new result; a .fai changed in place calls
# again too.

# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" THREADS=4
G=$GENOME_DIR
seed_reference "$G"
# No step here checks the size, and each new content is read whole.
truncate -s 1000 "${G}/reference/GRCh38_no_alt_analysis_set.fasta"
REF="${G}/reference/GRCh38_no_alt_analysis_set"
printf 'chr1\t248956422\t6\t60\t61\nchrX\t156040895\t253105752\t60\t61\nchrY\t57227415\t411747563\t60\t61\nchrM\t16569\t469928629\t60\t61\n' > "${REF}.fasta.fai"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${REF}.dict"
seed_clinvar "$G"
seed_sample "$G" sample1
use_output_hook
cat > "${CASE_WORK}/ploidy-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" ${*:2} "
# bgzf HOST_PATH: a finished bgzipped VCF (ends with the BGZF end-of-file block)
bgzf() {
  mkdir -p "$(dirname "$1")"
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
}
opt() { sed -n "s/.* $1 \\([^ ]*\\) .*/\\1/p" <<<"$args"; }
# unit TOOL FLAG FILE: one line per call in calls.log: the tool, hap when the
# call carries FLAG (its haploid switch) or dip, and the regions of FILE.
unit() {
  local p=dip
  case "$args" in *" $2 "*) p=hap ;; esac
  printf '%s\t%s\t%s\n' "$1" "$p" "$(tr '\t\n' ':,' < "$(host_path "$3")")" >> "${CASE_WORK}/calls.log"
}
case "$args" in
  *" HaplotypeCaller "*)
    unit gatk "--sample-ploidy 1" "$(opt -L)"
    o=$(host_path "$(opt -O)"); bgzf "$o"; printf 'TBI\001' > "${o}.tbi"
    exit 0 ;;
  *" freebayes "*)
    unit freebayes "--ploidy 1" "$(opt --targets)"
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
    exit 0 ;;
  *" octopus "*)
    if [[ "$args" == *" --regions-file "* ]]; then unit octopus "--contig-ploidies chrX=1 chrY=1" "$(opt --regions-file)"; fi
    o=$(host_path "$(opt -o)"); bgzf "$o"; printf 'TBI\001' > "${o}.tbi"
    exit 0 ;;
  *" samtools view -H "*)
    printf '@HD\tVN:1.6\tSO:coordinate\n@RG\tID:lane1\tSM:NA24385\tPL:ILLUMINA\n'
    [ -z "${FAKE_TWO_SAMPLES:-}" ] || printf '@RG\tID:lane2\tSM:other\tPL:ILLUMINA\n'
    exit 0 ;;
  *" configureStrelkaGermlineWorkflow.py "*)
    d=$(host_path "$(opt --runDir)")
    mkdir -p "$d" && printf '# stub runWorkflow\n' > "${d}/runWorkflow.py"
    exit 0 ;;
  *"/runWorkflow.py "*)
    d=$(host_path /genome/sample1/vcf_strelka2/results/variants)
    mkdir -p "$d" && bgzf "${d}/variants.vcf.gz" && printf 'TBI\001' > "${d}/variants.vcf.gz.tbi"
    exit 0 ;;
  *" bcftools concat "*|*" bcftools sort "*)
    bgzf "$(host_path "$(opt -o)")"
    exit 0 ;;
  *" bcftools index "*)
    printf 'TBI\001' > "$(host_path "${*: -1}").tbi"
    exit 0 ;;
  *" bcftools stats "*)
    printf 'SN\t0\tnumber of records:\t42\n'
    exit 0 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/ploidy-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/ploidy-hook"
fresh() { : > "$FAKE_DOCKER_LOG"; : > "${CASE_WORK}/calls.log"; }
# calls TOOL: TOOL's calls of this run, `hap|dip<TAB>regions`, sorted.
calls() { awk -F'\t' -v t="$1" '$1 == t { print $2 "\t" $3 }' "${CASE_WORK}/calls.log" | LC_ALL=C sort; }
count() { grep -cE -- "$1" "$FAKE_DOCKER_LOG" || true; }
same() { [ "$2" = "$3" ] || fail "$1:
  got:
$2
  want:
$3"; }

FASTA="${REF}.fasta"
# poke FILE: change FILE's first bytes in place, keeping its size and time.
poke() {
  touch -r "$1" "${CASE_WORK}/stamp"
  printf '%s' "$2" | dd of="$1" bs=1 seek=0 conv=notrunc 2> /dev/null
  touch -r "${CASE_WORK}/stamp" "$1"
}

# check_caller NAME SCRIPT SKIP_PATTERN: the five runs above for one caller.
check_caller() {
  local name=$1 script=$2 skip=$3 n=$((++POKES))
  fresh
  run_expect 0 "${name}-first" "${SCRIPTS}/${script}" sample1 female
  output_lacks "${name}-first" "$skip"
  fresh
  run_expect 0 "${name}-again" "${SCRIPTS}/${script}" sample1 female
  output_has "${name}-again" "$skip"
  poke "$FASTA" ">${n}A"
  fresh
  run_expect 0 "${name}-new-fasta" "${SCRIPTS}/${script}" sample1 female
  output_lacks "${name}-new-fasta" "$skip"
  fresh
  run_expect 0 "${name}-new-fasta-again" "${SCRIPTS}/${script}" sample1 female
  output_has "${name}-new-fasta-again" "$skip"
  awk -v n="$((n + 6))" 'BEGIN {FS = OFS = "\t"} NR == 1 {$3 = n} 1' "${FASTA}.fai" > "${CASE_WORK}/fai"
  cat "${CASE_WORK}/fai" > "${FASTA}.fai"
  fresh
  run_expect 0 "${name}-new-fai" "${SCRIPTS}/${script}" sample1 female
  output_lacks "${name}-new-fai" "$skip"
}
: > "${CASE_WORK}/stamp"
POKES=0
check_caller gatk 03a-gatk-haplotypecaller.sh 'Output already exists'
check_caller freebayes 03b-freebayes.sh 'Output already exists'
check_caller strelka2 03c-strelka2-germline.sh 'Strelka2 already done'
check_caller octopus 03d-octopus.sh 'Octopus output already exists'

echo "Each alternative caller calls again when the reference FASTA or its .fai changes in place."
