#!/usr/bin/env bash
# The sample identity check (docs/design/sample-identity.md) in the Nextflow
# pipeline, on real genotypes and real somalier: a BAM+VCF row of HG002, his
# BAM the fixture's, with the sites case family-joint-1 left in
# identity-trio/ (GIAB HG001's SNVs in ten of the fixture's slices, where
# GIAB's benchmark calls give HG002 834 and HG003 850 heterozygous genotypes,
# over the 500 the check needs on each side):
#   - with HG003's VCF (his father, called by case family-joint-1): the run
#     stops before any analysis, naming the samplesheet row, the vcf column
#     and a relatedness below 0.9 (a first-degree relative is another
#     person), and writes no ROH file. The refusal names no genotype and no
#     sketch, and the whole run log never names the sample;
#   - with HG002's own VCF: the run goes on; the status file says verified,
#     in its words, and the record sits in a folder only the owner can read;
#   - the same row without --somalier_sites: nothing is compared, the row is
#     accepted as not checked, and the run log says so and how to turn the
#     check on.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

H="${E2E_WORK}/identity-trio"
SITES="${H}/sites_hg001.vcf"
check "case family-joint-1 left HG003's VCF and the sites" test -s "${H}/HG003.vcf.gz" -a -s "$SITES"
G="$GENOME_DIR"
BAM="${G}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"

# nf_id NAME VCF [ARGS...]: a run of HG002's BAM with VCF, --tools roh. Sets
# RC, LOG, OUT and TRACE.
nf_id() {
  local name=$1 vcf=$2 dir="${CASE_TMP}/$1"
  shift 2
  rm -rf "$dir"
  mkdir -p "$dir"
  printf 'sample,vcf,vcf_index,bam,bam_index,sex\n%s,%s,%s,%s,%s,male\n' "$SAMPLE" "$vcf" "${vcf}.tbi" "$BAM" "${BAM}.bai" \
    > "${dir}/samplesheet.csv"
  OUT="${dir}/out"
  echo "+ nextflow run main.nf (${name}) $*"
  # The fixture BAM is a slice, so indexcov's sex call is noise.
  ( cd "$dir" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false -work-dir "${dir}/work" \
      --input "${dir}/samplesheet.csv" --reference "${G}/reference/GRCh38_no_alt_analysis_set.fasta" \
      --tools roh --sex_check warn --outdir "$OUT" --max_cpus 4 --max_memory 14.GB "$@" ) > "${dir}/run.log" 2>&1
  RC=$?
  LOG="${dir}/run.log"
  grep -vE 'Pulling|Waiting|Verifying|Download complete|Pull complete|Already exists' "$LOG" | tail -n 40
  cp "${dir}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.${name}.nextflow.log" 2>/dev/null
  TRACE=$(find "${OUT}/pipeline_info" -name 'trace_*.txt' 2>/dev/null | LC_ALL=C sort | awk 'END {print}')
}
# ran NAME: tasks of process NAME in the trace, in any state
ran() {
  awk -F'\t' -v p="$1" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    { n = $c["name"]; sub(/ \(.*/, "", n); sub(/.*:/, "", n); if (n == p) k++ }
    END {print k + 0}' "${TRACE:-/dev/null}" 2>/dev/null
}
tv() { awk -F'\t' -v k="$2" '$1 == k {print $2}' "$1" 2>/dev/null; }
# bind_err NAME: the stderr of the run's IDENTITY_BIND task
bind_err() {
  grep -l 'identity_row' "${CASE_TMP}/$1"/work/*/*/.command.sh 2>/dev/null \
    | sed 's/\.command\.sh$/.command.err/' | xargs cat 2>/dev/null
}

# --- HG003's VCF under HG002's BAM ------------------------------------------------------
nf_id father "${H}/HG003.vcf.gz" --somalier_sites "$SITES"
check "HG003's VCF with HG002's BAM: the run stops (exit ${RC})" test "$RC" -ne 0
REL=$(grep -oE "is not the same person as the row's first input \(relatedness [0-9.-]+" "$LOG" | head -n 1 | awk '{print $NF}')
echo "relatedness of HG002's BAM and HG003's VCF: ${REL:-none}"
check "the message names the row, the column and the relatedness" \
  has "samplesheet row 1, column vcf: the file is not the same person as the row's first input \\(relatedness" "$(cat "$LOG")"
check "a parent is another person: relatedness ${REL:-none} is below 0.9" \
  awk -v r="${REL:-1}" 'BEGIN { exit !(r < 0.9) }'
check "the message says what to do" has "Give the row's own file" "$(cat "$LOG")"
check "no longer in the old words that named the sample" \
  lacks "sample '${SAMPLE}':|Give ${SAMPLE}'s own file|the sample's first input" "$(cat "$LOG")"
# The run log in full: the tags (IDENTITY_BIND (row 1)), the refusal, and
# the command Nextflow prints for the failed task (OG_SAMPLE, never the name).
check "the whole run log never names the sample" lacks "${SAMPLE}" "$(cat "$LOG")"
# shellcheck disable=SC2016  # the command text Nextflow prints, matched literally
check "the failed task's command reads the sample from OG_SAMPLE" has 'identity_row "\$OG_SAMPLE"' "$(cat "$LOG")"
check_eq "no analysis task ran: ROH" "$(ran ROH)" 0
check "no ROH file was written" test ! -e "${OUT}/${SAMPLE}/roh"
check "the refusal names no sketch, no record folder and no genotype" \
  lacks '\.somalier|\.owngenome-identity|0/1|1/1' "$(bind_err father)"

# --- HG002's own VCF -----------------------------------------------------------------------
nf_id own "${G}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" --somalier_sites "$SITES"
check_eq "HG002's own VCF: the run exits 0" "$RC" 0
ST="${OUT}/${SAMPLE}/qc/${SAMPLE}.identity.tsv"
check_eq "the status file says verified" "$(tv "$ST" identity)" verified
check_eq "and names both inputs" "$(tv "$ST" inputs)" 2
check "its note says so in words" has "^verified: somalier's genotypes show the sample's inputs are one person$" "$(tv "$ST" note)"
check "the status file names no label" lacks 'HG002' "$(grep -v '^sample' "$ST" 2>/dev/null)"
check "the record is written" test -s "${OUT}/.owngenome-identity/${SAMPLE}/binding.json"
check "in a folder only the owner can read" test "$(stat -c %a "${OUT}/.owngenome-identity" 2>/dev/null)" = 700
check "no sketch in the sample's folder" test -z "$(find "${OUT}/${SAMPLE}" -name '*.somalier' 2>/dev/null)"
check_eq "ROH ran" "$(ran ROH)" 1

# --- no sites file -------------------------------------------------------------------------
nf_id nosites "${G}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
check_eq "without --somalier_sites: the run exits 0" "$RC" 0
check_eq "the status file says not_checked" "$(tv "${OUT}/${SAMPLE}/qc/${SAMPLE}.identity.tsv" identity)" not_checked
check "the run log says the inputs were not checked" \
  has "Samplesheet row 1: input identity NOT CHECKED: the genotypes were not compared" "$(cat "$LOG")"
check "and never names the sample" lacks "'${SAMPLE}': input identity" "$(cat "$LOG")"
check "and how to turn the check on" has 'setup.sh --sample-qc-data\) and pass --somalier_sites' "$(cat "$LOG")"
check "IDENTITY_BIND's WARNING names the row and column" \
  has "WARNING: samplesheet row 1, column vcf: the file was not checked against the row's first input: the run has no somalier sites file" "$(bind_err nosites)"
check "and never names the sample" lacks "WARNING: sample '${SAMPLE}'|${SAMPLE}" "$(bind_err nosites)"

rm -rf "$H"
finish
