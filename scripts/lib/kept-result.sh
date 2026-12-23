# shellcheck shell=bash
# shellcheck disable=SC2154  # the step that sources this sets its paths
# kept-result.sh: the finished results a step keeps although nobody can check
# what they were made from. Sourced after common.sh by the steps that do it.
# - keep_without_bam: the BAM is gone, which people delete to save disk space
#   (03a-03d, 04a, 04b, 08, 16b, 21, 29).
# - keep_old_result: a finished VCF of an alternative caller (03a-03d) that
#   OwnGenome 1.0 made.
# - set_aside_step: run-all.sh moves the fuller files of the steps that take the
#   reads as an extra before a run without the BAM writes poorer ones.
#
# The run record of 1.0 (<sample>.run) names the settings, the BAM and the
# image, and holds the BAM's input_stamp. It holds nothing about the content of
# the reference, so it never equals the record of this release. Calling again
# takes hours, so such a result is kept when nothing that can be seen speaks
# against it, and it is marked: its record becomes this run's record plus
# KEPT_MARK. So a change made from now on is seen, and every run says that the
# inputs are unknown until the step is made again.
#
# What a caller's own VCF header shows (checked with the pinned images):
#   GATK HaplotypeCaller  every contig of the reference with its length, the
#                         sample, and the reference's file name in its command
#                         line (it writes no ##reference line)
#   FreeBayes, Strelka2   ##reference with the file name, every contig with
#                         its length, the sample
#   Octopus               ##reference with the file name without its extension,
#                         the contigs it was asked to call (all of them
#                         without INTERVALS), the sample
# No header shows the bases of the reference: another sequence under the same
# name with the same contigs and lengths is not seen. The note says so.

KEPT_MARK="inputs unknown: made by OwnGenome 1.0, which did not record the content of the reference"
# The sha256 of assets/par_grch38.bed in 1.0.0 and 1.0.1. A male sample's
# chrX and chrY were cut at it, and the record of 1.0 does not name it.
KEPT_PAR_SHA256=598f63936eb3836cc9e32fa7dd6150b2b02b3bf94fc29f6beedadc19c8343f12

# _kept_mtime FILE: its modification time in seconds.
_kept_mtime() { stat -L -c '%Y' "$1" 2>/dev/null || stat -L -f '%m' "$1"; }

# _kept_header VCF BAM CONTIGS: nothing when what VCF's header shows fits
# REF_FASTA and BAM, else one line that says what does not. CONTIGS is all when
# the caller writes every contig of the reference, called when it writes only
# those it called.
_kept_header() {
  local header samples
  header=$({ gzip -cd "$1" 2>/dev/null || true; } | awk '/^##(reference|contig|GATKCommandLine)=/ || /^#CHROM/ { print } /^#CHROM/ { exit }') || true
  # The SM names of the BAM's read groups. Its header is the first part of the
  # decompressed file; the bytes around the text are dropped.
  samples=$({ gzip -cd "$2" 2>/dev/null || true; } | { head -c 8388608 || true; } | LC_ALL=C tr -cd '\11\12\40-\176' \
    | awk -F'\t' '/^@RG\t/ { for (i = 2; i <= NF; i++) if ($i ~ /^SM:/) print substr($i, 4) }') || true
  { printf '%s\n' "$samples"; echo "=header="; printf '%s\n' "$header"; } \
    | awk -F'\t' -v ref="${REF_FASTA##*/}" -v every="$3" '
      function stem(s) { sub(/^.*\//, "", s); return s }
      function noext(s) { s = stem(s); sub(/\.[^.]*$/, "", s); return s }
      function wrong(s) { if (!said) print s; said = 1 }
      FNR == NR { len[$1] = $2; next }
      $0 == "=header=" { inheader = 1; next }
      !inheader { if ($0 != "") { sm[$0] = 1; nsm++ }; next }
      /^##reference=/ {
        r = substr($0, 13)
        if (r ~ /\// ? stem(r) != ref : r != noext(ref) && r != ref) wrong("its header names another reference file")
      }
      /^##GATKCommandLine=/ && match($0, /--reference [^ ]+/) {
        if (stem(substr($0, RSTART + 12, RLENGTH - 12)) != ref) wrong("its header names another reference file")
      }
      /^##contig=/ {
        id = $0; sub(/^##contig=<(.*,)?ID=/, "", id); sub(/[,>].*$/, "", id)
        n = $0; if (!sub(/^.*[<,]length=/, "", n)) next
        sub(/[^0-9].*$/, "", n); seen[id] = 1; contigs++
        if (!(id in len)) wrong("its header has the contig " id ", which the reference in use does not have")
        else if (len[id] != n) wrong("its header has " id " with " n " bases, the reference in use has " len[id])
      }
      /^#CHROM/ {
        chrom = 1
        if (NF != 10) wrong("it does not hold one sample")
        else if (nsm && !($10 in sm)) wrong("it holds another sample than the BAM")
      }
      END {
        if (!chrom) wrong("its header cannot be read")
        if (every == "all" && contigs) for (id in len) if (!(id in seen)) { wrong("the reference in use has the contig " id ", which its header does not have"); break }
      }' "${REF_FASTA}.fai" -
}

# _kept_pairwise: true when benchmark/ holds a comparison of the callers with
# each other. One against a truth set names files only its user knows.
_kept_pairwise() { [[ "$(head -n 1 "${GENOME_DIR}/${SAMPLE}/benchmark/comparison.tsv" 2>/dev/null)" == CallerA* ]]; }

# _kept_remake FILE STEP SEX: the command that makes this step and what reads
# its result again, and nothing else. Removing FILE, the step's record or its
# result, is what makes it run; it is empty for a step that always runs. Under run-all.sh it is that run's own command: the pipeline
# resumes from its cache, the other callers keep their results, and the
# comparison of the callers and the reports are written again.
_kept_remake() {
  local dir="${GENOME_DIR}/${SAMPLE}" here v set="" s compare=false after=()
  here="${PGP_ROOT}/scripts"
  for v in GENOME_DIR REF_FASTA ALIGN_DIR INTERVALS SCATTER THREADS MODEL_TYPE CAPTURE_BED; do
    [ -z "${!v:-}" ] || set+="${v}=$(printf '%q' "${!v}") "
  done
  [ -z "$1" ] || printf 'rm -f %q && ' "$1"
  # Only the comparison of the callers reads a caller's result.
  case "$2" in 03[a-d]-*) ! _kept_pairwise || compare=true ;; esac
  # Steps 36, 07 and 27 read the types of 08 and 21. Step 08 removes the
  # result of a switch that is off, so what is there is switched on.
  case "$2" in
    08-* | 21-*) [ ! -f "${dir}/pgx_consensus/${SAMPLE}_pgx_consensus.tsv" ] || after+=(36-pgx-consensus.sh 07-pharmacogenomics.sh 27-cpic-lookup.sh) ;;
  esac
  if [[ "$2" == 08-* ]]; then
    [ ! -s "${dir}/kir_t1k/${SAMPLE}_kir_genotype.tsv" ] && [ ! -s "${dir}/kir/${SAMPLE}_kir_genotype.tsv" ] || set+="KIR=true "
    [ ! -s "${dir}/hla_optitype/${SAMPLE}_optitype_result.tsv" ] || set+="HLA_QC=true "
  fi
  if [ -n "${OG_RUN_COMMAND:-}" ]; then
    # SCATTER is not one of the switches run-all.sh records.
    if [ -n "${SCATTER:-}" ]; then printf '(export SCATTER=%q; %s)' "$SCATTER" "$OG_RUN_COMMAND"
    else printf '(%s)' "$OG_RUN_COMMAND"; fi
    ! $compare || [[ "${BENCHMARK:-}" =~ ^(true|1)$ ]] \
      || printf ' && %sbash %q %q' "$set" "${here}/benchmark-variants.sh" "$SAMPLE"
    return 0
  fi
  printf '%sbash %q %q%s' "$set" "${here}/$2" "$SAMPLE" "${3:+ $3}"
  ! $compare || printf ' && %sbash %q %q' "$set" "${here}/benchmark-variants.sh" "$SAMPLE"
  [ ! -f "${dir}/${SAMPLE}_report.html" ] || after+=(24-html-report.sh generate-report.sh ownhealth-facts.sh)
  for s in ${after[@]+"${after[@]}"}; do printf ' && %sbash %q %q' "$set" "${here}/${s}" "$SAMPLE"; done
}

# keep_without_bam STEP SEX FILE RESULT...: true when there is no BAM and every
# RESULT is a finished file of an earlier run. The step then stops there and
# touches nothing; it prints the note. FILE as in _kept_remake. False with a
# BAM, and without a finished result: the step then stops on the missing BAM
# as it always did. KEPT_TIME says how long the step takes, KEPT_WHY what is
# wrong with a result that this release would not make like that any more.
keep_without_bam() {
  local step=$1 sex=$2 file=$3
  shift 3
  [ ! -e "$BAM" ] && have_output "$@" || return 1
  echo "NOTE: kept, inputs unknown: there is no BAM, so step ${step%%-*} did not run. $1 is from an earlier run and stays as it is.${KEPT_WHY:+ ${KEPT_WHY}} To refresh it, put the BAM and its index back at ${BAM}, then run (${KEPT_TIME:-it can take hours}): $(_kept_remake "$file" "$step" "$sex")"
}

# keep_old_result STEP VCF RUN_FILE RUN_KEY SEX all|called: true when VCF, a
# finished result with its index, is one 1.0 made and is kept. It then marks
# the record and prints the note. False when the step has to run: a line says
# what does not fit, when the record is one of 1.0. RUN_KEY is this run's
# record: the settings, the BAM's stamp, the stamps of the reference and its
# .fai.
keep_old_result() {
  local step=$1 vcf=$2 run=$3 key=$4 sex=$5 contigs=$6 rec why="" truth="" old now ref_time
  [ -f "$run" ] || return 1
  rec=$(cat "$run")
  if [ "$rec" != "${key}"$'\n'"${KEPT_MARK}" ]; then
    # 1.0: the settings and the BAM's stamp, nothing else.
    [ "$(printf '%s\n' "$rec" | wc -l | tr -d ' ')" = 2 ] || return 1
    if [ "${rec%%$'\n'*}" != "${key%%$'\n'*}" ]; then
      echo "Not kept: ${vcf} is from OwnGenome 1.0, and this run calls with other settings (sex, intervals, image or a path)."
      return 1
    fi
    # The BAM by its name, size and checksums. A folder that was copied or
    # restored can have new times, which prove nothing.
    old=${rec#*$'\n'}
    now=$(printf '%s\n' "$key" | sed -n 2p)
    if [ "$(printf '%s\n' "$old" | cut -f 1,2,4,5)" != "$(printf '%s\n' "$now" | cut -f 1,2,4,5)" ]; then
      echo "Not kept: ${vcf} is from OwnGenome 1.0, and the BAM is not the one it was called from."
      return 1
    fi
    # The BAM still has its recorded time, so the times of this folder count.
    if [ "$(printf '%s\n' "$old" | cut -f 3)" = "$(printf '%s\n' "$now" | cut -f 3)" ]; then
      ref_time=$(printf '%s\n' "$key" | sed -n 3p | cut -f 3)
      [ "$ref_time" -le "$(_kept_mtime "$vcf")" ] || why="the reference is newer than it"
    fi
  fi
  [ -n "$why" ] || why=$(_kept_header "$vcf" "$BAM" "$contigs") || return 1
  if [ -z "$why" ] && [ "$sex" = male ] && [ "$(_digest sha256 "$PAR_BED")" != "$KEPT_PAR_SHA256" ]; then
    why="the pseudoautosomal regions (${PAR_BED#"${PGP_ROOT}"/}) are not those of 1.0"
  fi
  if [ -n "$why" ]; then
    echo "Not kept: ${vcf} is from OwnGenome 1.0, and ${why}."
    return 1
  fi
  printf '%s\n%s\n' "$key" "$KEPT_MARK" > "${run}.tmp" && mv -f "${run}.tmp" "$run" || return 1
  if [ -f "${GENOME_DIR}/${SAMPLE}/benchmark/comparison.tsv" ] && ! _kept_pairwise; then
    truth=" Run your comparison with the truth set again after that."
  fi
  echo "NOTE: kept, inputs unknown: step ${step%%-*} did not run. ${vcf} is from OwnGenome 1.0, which did not record the content of the reference it was called on. The BAM, the reference's name and contigs and the sample fit this run; whether the sequence was the same cannot be seen. To make this step and what reads it again (it can take hours): $(_kept_remake "$run" "$step" "$sex")${truth}"
}

# The steps that start from the VCF and take the reads as an extra, with the
# processes of assets/output_contract.tsv whose files hold less without them.
# Step 42 is not one here: without a BAM run-all.sh gives it no gVCF, so it is
# skipped and its result stays.
KEPT_READS="06:CLINVAR_CDNA_CHECK 12:MITO_EXTRACT_CHRM,MITO_HAPLOGROUP,HAPLOCHECK 17:CLINVAR_CDNA_CHECK 31:COMPHET_PHASE 41:BLOODTYPE,BLOODTYPE_DEPTH"

# takes_reads STEP: true for one of these steps.
takes_reads() { [[ " ${KEPT_READS}" == *" $1:"* ]]; }

# _kept_files STEP [DIR]: the finished files of these processes in the sample's
# folder, one per line; with DIR, those in that folder beside them.
_kept_files() {
  local p=" ${KEPT_READS} " f
  p=${p#* "$1":}
  awk -F'\t' -v s="$1" -v procs=",${p%% *}," -v id="$SAMPLE" '
    $1 == "file" && $3 == s && index(procs, "," $4 ",") && index($2, "{sample}/") == 1 && $2 !~ /[*]/ {
      f = substr($2, 10); gsub(/[{]sample[}]/, id, f); print f }' "${PGP_ROOT}/assets/output_contract.tsv" \
    | while IFS= read -r f; do
        f="${GENOME_DIR}/${SAMPLE}/${f%/*}/${2:+$2/}${f##*/}"
        [ ! -s "$f" ] || printf '%s\n' "$f"
      done
}

# made_with_reads STEP RECORD: yes, no or unknown for the files that are there
# now. The files say it first: a table that was not checked for want of the BAM
# says so, and some files or rows exist only with the reads. Else RECORD, the
# last run's run_status.tsv, says it when that run did this step.
made_with_reads() {
  local step=$1 files=() f
  while IFS= read -r f; do files+=("$f"); done < <(_kept_files "$step")
  [ ${#files[@]} -gt 0 ] || { echo unknown; return 0; }
  if grep -aqE 'no BAM|_reference_filled' "${files[@]}"; then echo no; return 0; fi
  for f in "${files[@]}"; do
    case "$f" in
      */*_haplocheck.txt | */*_bloodtype_depth.tsv) echo yes; return 0 ;;
      */*_cdna_check.tsv) ! awk -F'\t' 'NR > 1 && $9 != "" && $9 != "not_checked" { f = 1 } END { exit !f }' "$f" || { echo yes; return 0; } ;;
      */*_compound_het_pairs.tsv) ! awk -F'\t' 'NR > 1 && $11 ~ /^[0-9]/ { f = 1 } END { exit !f }' "$f" || { echo yes; return 0; } ;;
    esac
  done
  printf '%s\n' "$2" | awk -F'\t' -v s="$step" '
    $1 == "step" { r[$2] = $3; if ($3 ~ /^skipped \(no BAM/) none = 1 }
    END { print (r[s] != "ok" ? "unknown" : none ? "no" : r["16"] == "ok" || r["16b"] == "ok" ? "yes" : "unknown") }'
}

# set_aside_step STEP RECORD: move the files of STEP into previous/ beside them,
# when they were made with the reads. When nobody can tell, only while
# previous/ has none of them, so a run without the BAM never replaces the
# fuller files there with poorer ones; ASIDE_UNSURE then names the step, and
# the run says so. True when it moved them. A symbolic link becomes a copy,
# because its target can go with Nextflow's work folder; a hard link holds the
# content itself.
set_aside_step() {
  local f files=() old=() dir
  while IFS= read -r f; do files+=("$f"); done < <(_kept_files "$1")
  while IFS= read -r f; do old+=("$f"); done < <(_kept_files "$1" previous)
  [ ${#files[@]} -gt 0 ] || return 1
  case "$(made_with_reads "$1" "$2")" in
    yes) ;;
    unknown)
      [ ${#old[@]} -eq 0 ] || return 1
      ASIDE_UNSURE+=" $1"
      ;;
    *) return 1 ;;
  esac
  dir="${files[0]%/*}/previous"
  mkdir -p "$dir" || return 1
  [ ${#old[@]} -eq 0 ] || rm -f "${old[@]}"
  for f in "${files[@]}"; do
    if [ -L "$f" ]; then cp -pL "$f" "${dir}/" && rm -f "$f"; else mv -f "$f" "${dir}/"; fi || return 1
  done
}

# put_back STEP: after a run in which STEP wrote nothing, its files come back
# from previous/. True when they did.
put_back() {
  local f back=1
  [ -z "$(_kept_files "$1")" ] || return 1
  while IFS= read -r f; do mv -f "$f" "${f%/previous/*}/" && back=0; done < <(_kept_files "$1" previous)
  return "$back"
}

# previous_of_step STEP: the folder with the files of an earlier run.
previous_of_step() {
  local f
  f=$(_kept_files "$1" previous | sed -n 1p)
  [ -z "$f" ] || printf '%s/\n' "${f%/*}"
}
