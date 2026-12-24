#!/usr/bin/env bash
# INDEXCOV stops the run, before any BAM step, when the chrX and chrY copy
# numbers do not fit the samplesheet's sex, and names both. The fixture's
# slices are not a whole genome, so their copy numbers are not read (case 34):
# a fake goleft in the task's container writes the .ped of a whole genome with
# the copy numbers a run asks for, and the real og reads it. Declared male:
#   - a woman's copy numbers stop the run;
#   - 47,XXY's stop it as unknown (goleft's own sex column, chrX rounded,
#     would say female);
#   - goleft itself on the slices: the run goes on and warns that the declared
#     sex is not checked.
# All use case 21's VCF and case 20's BAM through the VCF+BAM entry with
# mosdepth, a BAM step that must wait for the check.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

G="$GENOME_DIR"

# nf_run NAME SEX [CN_X CN_Y]: run the pipeline on a one-row samplesheet
# declaring SEX, with goleft's copy numbers planted when given. Sets RC, LOG
# (its output) and TRACE (its trace file).
nf_run() {
  local sex=$2 dir="${CASE_TMP}/${1}" conf=()
  rm -rf "$dir"
  mkdir -p "$dir"
  if [ $# -gt 2 ]; then
    # Called as goleft indexcov --directory DIR BAM. goleft's own sex column is int(0.5 + CNchrX).
    # shellcheck disable=SC2016  # $3 belongs to the fake goleft
    {
      printf '#!/bin/sh\nmkdir -p "$3"\n'
      printf "printf '%%s\\n' '%s' '%s' > \"\$3/\$3-indexcov.ped\"\n" \
        $'#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.hi\tbins.in' \
        "$(printf 'unknown\t%s\t-9\t-9\t%d\t-9\t%s\t%s\t18602\t9291\t3053\t156808' "$SAMPLE" "${3%%.*}" "$3" "$4")"
    } > "${dir}/goleft"
    chmod 755 "${dir}/goleft"
    printf "process { withName: 'INDEXCOV' { containerOptions = '--network none -v %s:/usr/local/bin/goleft:ro' } }\n" \
      "${dir}/goleft" > "${dir}/goleft.config"
    conf=(-c "${dir}/goleft.config")
  fi
  printf 'sample,vcf,vcf_index,bam,bam_index,sex\n%s,%s,%s,%s,%s,%s\n' "$SAMPLE" \
    "${G}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" "${G}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz.tbi" \
    "${G}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam" "${G}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam.bai" \
    "$sex" > "${dir}/samplesheet.csv"
  echo "+ nextflow run main.nf -profile docker (${1}: declared ${sex})"
  ( cd "$dir" && nextflow run "${REPO}/main.nf" -profile docker -ansi-log false ${conf[@]+"${conf[@]}"} \
      -work-dir "${dir}/work" \
      --input "${dir}/samplesheet.csv" \
      --reference "${G}/reference/GRCh38_no_alt_analysis_set.fasta" \
      --tools mosdepth \
      --outdir "${dir}/out" \
      --max_cpus 4 --max_memory 14.GB ) > "${dir}/run.log" 2>&1
  RC=$?
  LOG="${dir}/run.log"
  cat "$LOG"
  TRACE=$(find "${dir}/out/pipeline_info" -name 'trace_*.txt' 2>/dev/null | LC_ALL=C sort | awk 'END {print}')
}
# ran NAME: how many tasks of process NAME the trace lists, in any state
ran() {
  awk -F'\t' -v p="$1" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    { n = $c["name"]; sub(/ \(.*/, "", n); sub(/.*:/, "", n); if (n == p) k++ }
    END {print k + 0}' "${TRACE:-/dev/null}" 2>/dev/null
}

nf_run woman male 2.00 0.00
check "a woman's copy numbers, declared male: the run stops (exit ${RC})" test "$RC" -ne 0
check "the message names the sample, the declared and the inferred sex" \
  has "Sample '${SAMPLE}': the samplesheet says sex male, but indexcov infers female from the BAM index \\(CNchrX=2.00, CNchrY=0.00\\)" "$(cat "$LOG")"
check "the message says how to go on" has 'rerun with --sex_check warn' "$(cat "$LOG")"
check_eq "it stops after one INDEXCOV task" "$(ran INDEXCOV)" 1
check_eq "MOSDEPTH tasks (none may start before the check)" "$(ran MOSDEPTH)" 0

nf_run xxy male 2.00 1.00
check "47,XXY, declared male: the run stops (exit ${RC})" test "$RC" -ne 0
check "it reads as unknown, not as the other sex" \
  has "but indexcov infers unknown from the BAM index \\(CNchrX=2.00, CNchrY=1.00\\): .*47,XXY" "$(cat "$LOG")"
check_eq "47,XXY: MOSDEPTH tasks" "$(ran MOSDEPTH)" 0

nf_run slices male
check_eq "the slices, declared male: the run exits 0" "$RC" 0
check "the log says the declared sex is not checked, and why" \
  has "Sample '${SAMPLE}': the declared sex male is not checked: indexcov infers unknown \\(CNchrX=.*not a whole genome" "$(cat "$LOG")"
check_eq "the slices: MOSDEPTH tasks" "$(ran MOSDEPTH)" 1

finish
