# shellcheck shell=bash
# For the cases about another input file beside the calls (tests/fake-docker/run-all-other-*.sh). Sourced after lib.sh.
: "${CASE_WORK:?}" "${FAKE_DOCKER_LOG:?}" "${SCRIPTS:?}"   # from lib.sh
export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
seed_reference "$G"
seed_clinvar "$G"
use_output_hook   # the reports at the end read the files their containers write
# shellcheck disable=SC2034  # V is for the cases
S="${G}/s1" B="${G}/s1/aligned/s1_sorted.bam" V="${G}/s1/vcf/s1.vcf.gz" R="${G}/s1/nextflow/called_from.tsv"
calls() { grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG" || true; }
# bam NAME READS: a made-up BAM header with this sample name, and an old file time
bam() {
  local hdr len b0 b1 b2 b3 esc
  hdr=$(printf '@HD\tVN:1.6\n@RG\tID:1\tSM:%s\tPL:ILLUMINA\n%s\n' "$1" "$2")
  len=${#hdr}
  b0=$((len & 255)) b1=$(((len >> 8) & 255)) b2=$(((len >> 16) & 255)) b3=$(((len >> 24) & 255))
  esc=$(printf '\%03o\%03o\%03o\%03o' "$b0" "$b1" "$b2" "$b3")
  { printf 'BAM\001%b' "$esc"; printf '%s' "$hdr"; printf '\000\000\000\000'; } | gzip -nc > "${B}.new"
  touch -t 202001010000 "${B}.new"
  mv -f "${B}.new" "$B"
}
goes() { # goes NAME [VAR=VALUE...]: the run starts Nextflow
  local n; n=$(calls)
  run_expect 0 "$1" env "${@:2}" "${SCRIPTS}/run-all.sh" s1 male
  [ "$(calls)" -eq $((n + 1)) ] || fail "$1: Nextflow was not started"
  # The table of a run that called the variants and nothing else
  printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nDEEPVARIANT\t1\t0\t0\t0\t0\n' > "${S}/nextflow/process_status.tsv"
}
stops() { # stops NAME [VAR=VALUE...]: exit 2 before Nextflow, with the way on
  local n before; n=$(calls) before=$(cat "$R" 2>/dev/null || true)
  run_expect 2 "$1" env "${@:2}" "${SCRIPTS}/run-all.sh" s1 male </dev/null
  [ "$(calls)" -eq "$n" ] || fail "$1: Nextflow was started"
  [ "$(cat "$R" 2>/dev/null || true)" = "$before" ] || fail "$1: the record was changed"
  output_has "$1" 'Start again in a new, empty results folder'
}
seed_sample "$G" s1
bam s1 'reads of input A'
cp -p "$B" "${CASE_WORK}/A.bam"
mkdir -p "${S}/fastq"
for r in R1 R2; do printf 'reads A %s\n' "$r" > "${S}/fastq/s1_${r}.fastq.gz"; done
# ended: the last run ended now
ended() {
  mkdir -p "${S}/logs"; /bin/sleep 1.1
  printf 'meta\tfinished_utc\t%s\n' "$(date -u '+%Y-%m-%d %H:%M:%S UTC')" > "${S}/logs/run_status.tsv"; /bin/sleep 1.1
}
