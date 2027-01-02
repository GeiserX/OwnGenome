#!/usr/bin/env bash
# run-all.sh: the whole pipeline for one sample: validate-setup.sh, then main.nf with -resume (a rerun redoes only what changed).
# Usage: GENOME_DIR=/data ./scripts/run-all.sh <sample> <male|female> [nextflow options]
#   Options after the sex go to `nextflow run` as given (--sex_check warn), except -bg, -ansi-log (always false: one line
#   per task), and -w or -work-dir, which become one absolute -w: the work directory validate-setup.sh checks (below).
#   --max_cpus (THREADS) and --max_memory
#   cap each task (default: the host's); they do not limit how much runs at once: Nextflow fills the machine's CPUs and RAM.
#   When the container engine has less (Docker Desktop and colima run the containers in a VM), the defaults are the
#   engine's, and <sample>/nextflow/executor.config makes Nextflow fill only that.
#   A full run on 8 CPUs can take more than a day: start it inside tmux or screen, or with nohup. A closed terminal stops
#   it, as Ctrl-C does, and the next run of the sample starts from the beginning.
# Needs Docker, bash 4.4+, Java 17+ and Nextflow (NEXTFLOW_VERSION in versions.env). Results: GENOME_DIR/<sample>/.
# With INPUT=auto, prefer an indexed BAM, indexed CRAM, two gzipped FASTQs, a validated unindexed
#   alignment, then an indexed VCF. An unfinished run can keep its original inputs for -resume.
#   Use INPUT=bam or INPUT=cram for aligned/<sample>_sorted.bam[.bai] or aligned/<sample>_sorted.cram[.crai].
#   A matching BAM without an index gets a private index. Matching CRAMs decode in work.
#   A mismatch needs complete paired short reads and an empty results folder. Choose INPUT=vcf for calls alone.
#   CRAM_REF=/path/source.fa (--cram_ref) needs its .fai. CRAM_REFGET=true (--cram_refget) allows
#   reference downloads by digest. REALIGN_TRIM=true (--realign_trim) trims recovered pairs. Both default off.
#   ORA files (fastq/*.ora, from Illumina's DRAGEN ORA compression) are not read here: decompress each one first
#   with scripts/01-ora-to-fastq.sh <sample> <ora_reference_dir> <ora_file>, which writes the gzipped FASTQs
#   (docs/01-ora-to-fastq.md: name or join them as <sample>_R1/_R2.fastq.gz).
# The stall watchdog names unfinished tasks after --max_time plus OWNGENOME_STALL_GRACE_SECONDS (default 3600).
# It stops exact task containers when possible. If the driver is interrupted, the sample must run fresh before reports.
# Switches: INPUT=auto (default), fastq (align and call), bam or cram (call variants), or vcf (use the indexed
#   VCF alone). With auto, only an alignment+VCF row takes the indexed gVCF beside the VCF. With fastq, bam or cram, DeepVariant
#   writes a VCF and a gVCF. With vcf, the samplesheet gives PharmCAT and PRS the variant sites from the VCF.
#   A file the run would write over and OwnGenome is not known to have made stops an auto run; with INPUT set, it is
#   moved to previous/ beside it.
#   SAME_PERSON=true: with auto, go on when the BAM or the reads changed since the calls were made, because they are the
#   same person's (without it the run stops; a BAM with another sample name in its header always stops it);
#   SKIP_VALIDATION=true; THREADS=N (--max_cpus); SKIP_TRIM=true (--skip_trim);
#   INTERVALS="chr20 chr22" (--intervals); ALIGN_DIR=dir (the BAM from <sample>/dir/); TOOLS=a,b
#   (only these --tools names; parascopy, paraphase, y_haplogroup, y_str, consumer_export, bloodtype, ancient, lpa, vntyper, viral, chip, mei, mocha and locityper run only when named; paraphase needs the BAM
#   to be PacBio HiFi, PL:PACBIO, or its step fails and the rest goes on; cyrius runs when setup.sh --cyrius installed it, whose
#   licence is non-commercial: TOOLS without cyrius leaves it out); KIR=true (KIR genes with HLA);
#   HLA_QC=true (OptiType beside T1K: HLA-A and HLA-B reach PharmCAT only when both agree);
#   DV_GPU=1 (--deepvariant_gpu true: DeepVariant's GPU image, call_variants on an NVIDIA GPU; needs Docker with the NVIDIA
#   Container Toolkit, checked before Nextflow starts, and sets CUDA_VISIBLE_DEVICES to the GPUs found when it is unset);
#   PRS_ACADEMIC=true (--pgs_academic true: step 25 also scores the four PGS Catalog scores free for academic research
#   use only, after setup.sh --prs-academic; without it summary.json lists them as skipped);
#   CPSR_SECONDARY_FINDINGS=false hides secondary findings and keeps primary cancer findings;
#   HPO=HP:0001250,HP:0001263 (the symptoms as HPO ids: step 48 ranks the variants that could explain them with Exomiser,
#   after setup.sh --exomiser-data);
#   EVERYTHING=true (every optional step of assets/everything.tsv: every --tools name, KIR, HLA_QC, PRS_ACADEMIC, GRIDSS,
#   TIDDIT, IMPUTATION, SOMATIC, BENCHMARK and every EXTRA_CALLERS; TOOLS or a switch set to another value stops it with exit 2.
#   A step that would be skipped because its data is not installed, or because ANCESTRY_PANEL, ANCESTRY_FINE_DIR or
#   ARCHAIC_DIR is none, stops it with exit 2 before Nextflow, naming the setup command; a skip that comes from the
#   input stays a skip: no BAM, no gVCF, a female sample for the Y steps, a BAM that is not PacBio HiFi for Paraphase);
#   REF_FASTA, EH_CATALOG (a file, or bundled), MANTA_CALL_REGIONS, PARASCOPY_POPULATION, PARAPHASE_REGIONS, ANCESTRY_PANEL (--ancestry_ref; none: raw
#   scores), ANCESTRY_FINE_DIR (--ancestry_fine_panel, step 26b,
#   always 100 bootstrap replicates; none: skip), ARCHAIC_DIR and ARCHAIC_POP (--archaic_data and --archaic_pop,
#   step 43; ARCHAIC_DIR=none: skip), PGSC_CALC_DIR (--pgsc_calc), LOCITYPER_DATA (--locityper_data, step 53's
#   database) and LOCITYPER_BG_REGION (--locityper_bg_region) as for the single steps; the panels, the databases and
#   pgsc_calc are passed when installed. When step 25 runs, a PGSC_CALC_DIR without main.nf, or without its Nextflow
#   plugin when that cannot be installed, stops the run with exit 2.
# Run as scripts after the pipeline: TIDDIT=true (04a), GRIDSS=true (04b), IMPUTATION=true (14),
#   SOMATIC=true (29), EXTRA_CALLERS=gatk,freebayes,strelka2,octopus (03a-03d), BENCHMARK=true (needs
#   EXTRA_CALLERS or a second caller VCF); then the HTML report (24) and the text report, also after a failed pipeline.
# --model_type WES --capture_bed <bed> (an exome, docs/wes-guide.md) goes to main.nf like any option. The steps an exome
#   leaves out, the --tools names of exome_skipped_tools() in workflows/exome.nf and indexcov (step 16), are not passed
#   and are recorded as 'skipped (not run: exome)'; so is the SV merge (22) when CNVpytor was one of its two callers.
# FAMILIES=families.tsv (who is related to whom, assets/families.example.tsv): when the sample is in a family, the sex
#   must agree with the file (exit 2 before the pipeline). After the pipeline, before the reports, og family
#   plan writes GENOME_DIR/<family>/family_plan.tsv from what the members have, and step 38 (38-family.sh) and step 39
#   (39-couple.sh) run when it says so, or are recorded as skipped with the reason (waiting: a member has no gVCF, or for step 39 no ClinVar hits, yet).
#   The other members are never run here: run run-all.sh for each, and the last one runs the family steps.
#   Set GLNEXUS_PRESET for step 38 to DeepVariantWES for verified exome or targeted capture gVCFs, or
#   DeepVariantWGS for verified WGS gVCFs. The model of this sample cannot tell what the other members used.
#   A step without its data or BAM is skipped. A report-only tool whose task fails is skipped, and its step is marked
#   failed (logs/run_status.tsv). Results are copied from work/. Only the aligned BAM and CRAM are published by hard link,
#   when work/ and aligned/ share a filesystem, you passed no -w, -c, -params-file, --publish_dir_mode or --publish_bam_mode, and the
#   tasks' files are yours. Unless you are root or Linux's fs.protected_hardlinks is 0, a small container checks that
#   before the run. Else they are copied too.
# logs/run_status.tsv keeps this command with its switches: bin/og recheck --rerun replays it when a newer
#   ClinVar or catalog changes a result (docs/recheck.md).
set -euo pipefail
case "${1:-}" in -h|--help) sed -n '2,/^set -euo/p' "$0" | sed -e '$d' -e 's/^# \{0,1\}//'; exit 0 ;; esac
SAMPLE=${1:-} SEX=${2:-}
[ -n "$SAMPLE" ] && [[ "$SEX" =~ ^(male|female)$ ]] || { { echo "Usage: $0 <sample> <male|female> [nextflow options]"
  [ -z "$SEX" ] || echo "ERROR: sex must be 'male' or 'female', got '${SEX}'."; } >&2; exit 2; }
((BASH_VERSINFO[0] * 100 + BASH_VERSINFO[1] >= 404)) || { echo "ERROR: run-all.sh needs bash 4.4 or later (this is ${BASH_VERSION}); on macOS: brew install bash" >&2; exit 2; }
shift 2; SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd) USER_THREADS=${THREADS:-}
STALL_GRACE_SECONDS=${OWNGENOME_STALL_GRACE_SECONDS:-3600}
[[ "$STALL_GRACE_SECONDS" =~ ^[1-9][0-9]{0,8}$ ]] || { echo "ERROR: OWNGENOME_STALL_GRACE_SECONDS must be a positive integer of at most nine digits." >&2; exit 2; }
# The live site's ingest port (og live serve, docs/live-site.md), checked before anything is recorded. It speaks plain
# HTTP and takes /ingest/<run> with its token (STATE_DIR/ingest-token) as the HTTP Basic password: https or another path
# would lose every post. A URL that holds the token (http://host:port/<token>) is split here: the token goes to
# OWNGENOME_LIVE_TOKEN, and OWNGENOME_LIVE_URL keeps http://host:port, the only form the recorded command, the output,
# live.config and every curl argument hold. The value is never printed: it may hold the token.
# The host and token patterns sit in variables, so the download URL check (og dev links) does not read
# the pattern as a URL to fetch.
LIVE_HOST='[A-Za-z0-9.:_-]+' LIVE_TOKEN_RE='[A-Za-z0-9_-]{43}'
if [ -n "${OWNGENOME_LIVE_URL:-}" ]; then
  [[ "$OWNGENOME_LIVE_URL" =~ ^(http://${LIVE_HOST})(/(${LIVE_TOKEN_RE}))?/?$ ]] \
    || { echo "ERROR: OWNGENOME_LIVE_URL must be a plain http://host:port URL, or http://host:port/<token> (the value is not printed: it may hold the token)" >&2; exit 2; }
  OWNGENOME_LIVE_URL=${BASH_REMATCH[1]}
  [ -z "${BASH_REMATCH[3]}" ] || export OWNGENOME_LIVE_TOKEN=${BASH_REMATCH[3]}
fi
[ -z "${OWNGENOME_LIVE_TOKEN:-}" ] || [[ "$OWNGENOME_LIVE_TOKEN" =~ ^${LIVE_TOKEN_RE}$ ]] \
  || { echo "ERROR: OWNGENOME_LIVE_TOKEN is not an ingest token (43 letters, digits, '-' or '_'; the value is not printed)" >&2; exit 2; }
# This command as given, for bin/og recheck --rerun (logs/run_status.tsv, 'meta command'): the switches
# below that are set, then the arguments, each shell-quoted, run from this directory so relative paths still hold.
# SAME_PERSON is left out on purpose: it is an answer about the files of one run.
# 'meta switches' names them all, so a replay drops one set now that the run did not have. The replay reads this
# shape back word by word and starts run-all.sh with those arguments, never through a shell; it refuses any other.
SWITCHES=(GENOME_DIR INPUT SKIP_VALIDATION THREADS SKIP_TRIM INTERVALS ALIGN_DIR CRAM_REF CRAM_REFGET REALIGN_TRIM REALIGN_ALIGNER TOOLS KIR HLA_QC DV_GPU PRS_ACADEMIC HPO CPSR_SECONDARY_FINDINGS REF_FASTA EH_CATALOG
  MANTA_CALL_REGIONS PARASCOPY_POPULATION PARAPHASE_REGIONS ANCESTRY_PANEL ANCESTRY_FINE_DIR ARCHAIC_DIR ARCHAIC_POP
  PGSC_CALC_DIR ANCIENT_PANEL_DIR VIRAL_REF MEGANE_KMERS MOCHA_DATA GRIDSS TIDDIT IMPUTATION SOMATIC EXTRA_CALLERS BENCHMARK
  FAMILIES OWNGENOME_LIVE_URL OWNGENOME_LIVE_STATE_DIR LOCITYPER_DATA LOCITYPER_BG_REGION EVERYTHING NXF_VER NXF_WORK NXF_HOME NXF_OFFLINE OWNGENOME_STALL_GRACE_SECONDS)
RERUN_CMD="cd $(printf '%q' "$PWD") && "; for v in "${SWITCHES[@]}"; do [ -z "${!v+x}" ] || RERUN_CMD+="${v}=$(printf '%q' "${!v}") "; done
RERUN_CMD+=$(printf '%q ' "${SCRIPT_DIR}/run-all.sh" "$SAMPLE" "$SEX" "$@"); RERUN_CMD=${RERUN_CMD% }
# With -bg nextflow returns at once, and the steps would be recorded and the reports written before the run ends.
for a in "$@"; do [ "$a" != -bg ] || { echo "ERROR: run-all.sh does not take -bg: it waits for the pipeline to record each step and write the reports. Run it inside tmux or screen, or with nohup." >&2; exit 2; }; done
export GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# Without a token, the one of the site's state folder (OWNGENOME_LIVE_STATE_DIR, else GENOME_DIR/.owngenome-live), when
# this account can read it. It is read here, before the first post, and never written anywhere: a replay (og recheck
# --rerun) reads it again, or takes OWNGENOME_LIVE_TOKEN from its environment.
if [ -n "${OWNGENOME_LIVE_URL:-}" ] && [ -z "${OWNGENOME_LIVE_TOKEN:-}" ]; then
  TF="${OWNGENOME_LIVE_STATE_DIR:-${GENOME_DIR}/.owngenome-live}/ingest-token" TOK=""
  if [ -r "$TF" ]; then IFS= read -r TOK < "$TF" || true; fi
  if [[ "$TOK" =~ ^[A-Za-z0-9_-]{43}$ ]]; then
    export OWNGENOME_LIVE_TOKEN=$TOK
  else
    echo "WARNING: no ingest token for the live site: ${TF} cannot be read, so og live serve refuses every post; set OWNGENOME_LIVE_URL=${OWNGENOME_LIVE_URL}/<token>, or OWNGENOME_LIVE_STATE_DIR to the site's state folder" >&2
  fi
  unset TF TOK
fi
# shellcheck source=lib/common.sh
. "${SCRIPT_DIR}/lib/common.sh"
# The samplesheet is comma-separated, and each of its readers splits a row at the commas.
case "$GENOME_DIR" in *[,\"$'\n\r']*)
  printf 'ERROR: GENOME_DIR has a comma, a double quote or a line break in its path: %q\n  The samplesheet cannot hold such a path. Rename the folder, or use another one.\n' "$GENOME_DIR" >&2; exit 2 ;; esac
# shellcheck source=lib/secondary-findings.sh
. "${SCRIPT_DIR}/lib/secondary-findings.sh"
# shellcheck source=lib/kept-result.sh
. "${SCRIPT_DIR}/lib/kept-result.sh"
# shellcheck source=scripts/lib/nextflow-watchdog.sh
. "${SCRIPT_DIR}/lib/nextflow-watchdog.sh"
validate_sample "$SAMPLE"
# Normalize environment and command-line values once. Keep the original argv
# above for recheck, including relative paths and identical duplicates.
declare -A alignment_options=()
alignment_option() {
  local name=$1 value=$2
  case "$name:$value" in
    cram_ref:|*:--*) echo "ERROR: --$name needs a value." >&2; exit 2 ;;
    cram_ref:*) ;;
    *:true|*:1) value=true ;;
    *:false|*:0) value=false ;;
    *) echo "ERROR: --$name must be true or false." >&2; exit 2 ;;
  esac
  if [[ -n ${alignment_options[$name]+x} && ${alignment_options[$name]} != "$value" ]]; then
    echo "ERROR: conflicting values for --$name." >&2; exit 2
  fi
  alignment_options[$name]=$value
}
for v in CRAM_REF CRAM_REFGET REALIGN_TRIM; do
  [ -z "${!v:-}" ] || alignment_option "${v,,}" "${!v}"
done
rest_options=()
while (( $# )); do
  case "$1" in
    --cram_ref) alignment_option cram_ref "${2-}"; shift ;;
    --cram_refget|--realign_trim)
      # Like Nextflow, a bare boolean switch means true.
      if [[ $# == 1 || $2 == -* ]]; then alignment_option "${1#--}" true
      else alignment_option "${1#--}" "$2"; shift; fi ;;
    --cram_ref=*|--cram_refget=*|--realign_trim=*)
      name=${1%%=*}; alignment_option "${name#--}" "${1#*=}" ;;
    --cram-ref*|--realign-trim*) echo "ERROR: use --cram_ref, --cram_refget or --realign_trim." >&2; exit 2 ;;
    *) rest_options+=("$1") ;;
  esac
  shift
done
set -- "${rest_options[@]}"
if [[ ${alignment_options[realign_trim]:-false} == true && ${SKIP_TRIM:-} =~ ^(true|1)$ ]]; then
  echo 'ERROR: REALIGN_TRIM conflicts with SKIP_TRIM.' >&2; exit 2
fi
effective_aligner=${REALIGN_ALIGNER:-minimap2}
case "$effective_aligner" in
  minimap2|bwamem2) ;;
  *) echo 'ERROR: REALIGN_ALIGNER must be minimap2 or bwamem2.' >&2; exit 2 ;;
esac
# An exome (--model_type WES, as main.nf reads it): EXOME_TOOLS are the --tools names workflows/exome.nf leaves out,
# read from its exome_skipped_tools(), the one list both paths use.
# RUN_CAPTURE: the last --capture_bed, for the alternative callers (03a-03d) run after the pipeline.
RUN_MODEL=WGS RUN_CAPTURE=""
expect_model=false expect_capture=false
for a in "$@"; do
  if $expect_model; then
    RUN_MODEL=$a
    expect_model=false
    continue
  fi
  if $expect_capture; then
    RUN_CAPTURE=$a
    expect_capture=false
    continue
  fi
  case "$a" in
    --model_type) expect_model=true ;;
    --model_type=*) RUN_MODEL=${a#*=} ;;
    --capture_bed) expect_capture=true ;;
    --capture_bed=*) RUN_CAPTURE=${a#*=} ;;
  esac
done
if $expect_model || [[ "$RUN_MODEL" != WGS && "$RUN_MODEL" != WES ]]; then
  echo "ERROR: --model_type must be WGS or WES." >&2
  exit 2
fi
EXOME="" EXOME_TOOLS=""
if [ "$RUN_MODEL" = WES ]; then
  EXOME=1
  EXOME_TOOLS=$(sed -n '/^def exome_skipped_tools()/,/^}/p' "${PGP_ROOT}/workflows/exome.nf" | { grep -o "'[a-z0-9_]*'" || true; } | tr -d "'" | tr '\n' ' ')
  [ -n "$EXOME_TOOLS" ] || { echo "ERROR: --model_type WES: no step list in exome_skipped_tools() of ${PGP_ROOT}/workflows/exome.nf" >&2; exit 2; }
fi
# EVERYTHING=true: every tool row of assets/everything.tsv goes into TOOLS (html_report aside: this script writes
# the report itself, step 24) and every switch row is set to its value. EVHOW keeps each row's install command.
EV="" EVMISS=(); declare -A EVHOW=()
if [[ "${EVERYTHING:-}" =~ ^(true|1)$ ]]; then
  EV=1 EVT="" EVF="${PGP_ROOT}/assets/everything.tsv"
  [ -s "$EVF" ] || { echo "ERROR: EVERYTHING=true reads ${EVF}, which is missing" >&2; exit 2; }
  [ -z "${TOOLS:-}" ] || { echo "ERROR: EVERYTHING=true names every step itself: unset TOOLS (TOOLS=${TOOLS})" >&2; exit 2; }
  while IFS=$'\t' read -r kind name value _; do
    case "$kind" in
      tool) [ "$name" = html_report ] || EVT+="${EVT:+,}${name}"; EVHOW[$name]=$value ;;
      input) EVHOW[$name]=$value ;;
      switch) if [ -n "${!name:-}" ] && [ "${!name}" != "$value" ] && ! { [ "$value" = true ] && [ "${!name}" = 1 ]; }; then
          echo "ERROR: EVERYTHING=true sets ${name}=${value}: unset ${name} (it is ${!name})" >&2; exit 2; fi
        printf -v "$name" '%s' "$value" ;;
    esac
  done < <(grep -v '^#' "$EVF" | tail -n +2)
  TOOLS=$EVT
  echo "[Everything] EVERYTHING=true: every optional step (${EVF}); one that lacks its data stops the run before Nextflow"
fi
G=$GENOME_DIR S="${GENOME_DIR}/${SAMPLE}" LOG_DIR="${GENOME_DIR}/${SAMPLE}/logs" T=${TOOLS:-} C=${EXTRA_CALLERS:-}
# The last --outdir is what Nextflow uses. Relative paths start in its launch directory.
NF_OUTDIR="$G" previous=""
for option in "$@"; do
  if [ "$previous" = --outdir ]; then
    NF_OUTDIR=$option
    previous=""
  else
    case "$option" in --outdir=*) NF_OUTDIR=${option#*=} ;; esac
    previous=$option
  fi
done
case "$NF_OUTDIR" in /*) ;; *) NF_OUTDIR="$S/nextflow/$NF_OUTDIR" ;; esac
KEPT_ROOT=${NF_OUTDIR%/}  # lib/kept-result.sh: the files this run would write over are there
SF_EXPLICIT=${CPSR_SECONDARY_FINDINGS:-}
invalid_secondary_findings() {
  echo "ERROR: CPSR_SECONDARY_FINDINGS must be true or false, got '$1'" >&2
  exit 2
}
expect_sf=false
for a in "$@"; do
  if $expect_sf; then
    SF_EXPLICIT=$a
    expect_sf=false
  else
    case "$a" in
      --cpsr_secondary_findings) expect_sf=true; continue ;;
      --cpsr_secondary_findings=*) SF_EXPLICIT=${a#*=} ;;
      *) continue ;;
    esac
  fi
  [[ "$SF_EXPLICIT" =~ ^(true|false)$ ]] || invalid_secondary_findings "$SF_EXPLICIT"
done
! $expect_sf || invalid_secondary_findings ""
# A second launch for this sample shares its launch directory and preference,
# even with another --outdir. Wait before reading or changing that state.
mkdir -p "$S"
[ -w "$S" ] || { echo "ERROR: Cannot write to sample directory $S" >&2; exit 1; }
RUN_LOCK="$S/.run-all.lock"
# A replay can still be refused below. The lock of a run that was cut off then goes back: it says that the run stopped.
LOCK_KEEP=${OWNGENOME_RERUN_OF:+true} lock_acquire "$RUN_LOCK"
# run_nextflow records the process group of Nextflow here, so a later run sees one that outlived this script.
# shellcheck disable=SC2034  # read by run_nextflow (lib/nextflow-watchdog.sh)
NEXTFLOW_GROUP_FILE="$RUN_LOCK/nextflow"
# The names are this script's own: the handler below also sees the locals of the function that was running.
RUN_ALL_PID=$BASHPID RUN_ALL_STATUS_DIR="" CHECK_DIR="" RUN_ALL_STARTED=false CUSTOM_PUBLICATION="" RUN_ALL_CLAIM=""
# remove_status_dir: delete the status folder mktemp made in this run's logs folder, and no other path.
# shellcheck disable=SC2329  # called by the EXIT handler
remove_status_dir() {
  if [ "${RUN_ALL_STATUS_DIR%/*}" = "$LOG_DIR" ] && [ ! -L "$RUN_ALL_STATUS_DIR" ] &&
    [[ "${RUN_ALL_STATUS_DIR##*/}" =~ ^\.run-status\.[[:alnum:]]{8}$ ]]; then
    rm -rf -- "$RUN_ALL_STATUS_DIR" || true
  else
    echo "WARNING: not deleting '${RUN_ALL_STATUS_DIR}': it is not this run's status folder in ${LOG_DIR}" >&2
  fi
}
# As run-all.sh ends, however it ends: a step still 'planned' did not finish, and the time is recorded
# (og run state reads both). A planned row gives way to the step's result, so each step keeps one row.
# The function is the EXIT handler. Bash 5.1 and 5.2 can also run it in a child that gets a signal right after the
# fork (run_nextflow's watchdog), so only the shell that took the lock acts: the run is still going on.
# shellcheck disable=SC2329
finish_status() {
  local rc=$? finished
  [ "$BASHPID" = "$RUN_ALL_PID" ] || return 0
  if [ -n "$CHECK_DIR" ]; then rm -f "$CHECK_DIR/alignment"; rmdir "$CHECK_DIR" || true; fi
  # Nextflow did not start, so the folder in another --outdir is not this run's any more.
  if [ -n "$RUN_ALL_CLAIM" ] && [ "$(open_run_field "$RUN_ALL_CLAIM" run)" = "$OWNGENOME_RUN_ID" ]; then rm -f "$RUN_ALL_CLAIM" || true; fi
  if [ "$RUN_ALL_STARTED" != true ]; then
    [ -z "$RUN_ALL_STATUS_DIR" ] || remove_status_dir
    lock_hand_back "$RUN_LOCK"
    return
  fi
  live_post "$SAMPLE" "{\"event\":\"pgp_run_finished\",\"exit\":${rc},\"utcTime\":\"$(date -u +%Y-%m-%dT%H:%M:%SZ)\",\"runId\":\"$OWNGENOME_RUN_ID\"}"
  awk -F'\t' -v OFS='\t' 'NR == FNR { if ($1 == "step" && $3 != "planned") ended[$2] = 1; next }
    $1 == "step" && $3 == "planned" { if ($2 in ended) next; $3 = "not finished" } { print }' "$STATUS" "$STATUS" \
    > "${STATUS}.tmp" && mv "${STATUS}.tmp" "$STATUS" || true
  finished=$(date -u '+%Y-%m-%d %H:%M:%S UTC')
  printf 'meta\tfinished_utc\t%s\n' "$finished" >> "$STATUS" && publish_progress || true
  if [ -n "$CUSTOM_PUBLICATION" ]; then
    bash "$SCRIPT_DIR/publish-run.sh" finish "$CUSTOM_PUBLICATION" "$OWNGENOME_RUN_ID" "$finished" --snapshot-only || true
  fi
  remove_status_dir
  lock_release "$RUN_LOCK"
}
trap finish_status EXIT
# og recheck --rerun names the run it replays. Another run can have started while this one waited for the lock: its
# command is the last one now, and this one is older.
if [ -n "${OWNGENOME_RERUN_OF:-}" ] &&
  [ "$(awk -F'\t' '$1 == "meta" && $2 == "started_epoch" { print $3; exit }' "$LOG_DIR/run_status.tsv" 2>/dev/null)" != "$OWNGENOME_RERUN_OF" ]; then
  echo "ERROR: Another run of $SAMPLE started after --rerun had read the last one, so its older command was not run. Check again: og recheck --sample $SAMPLE" >&2
  exit 1
fi
RERUN_OF=${OWNGENOME_RERUN_OF:-}
unset OWNGENOME_RERUN_OF
if [ -n "$RERUN_OF" ]; then rm -f "$RUN_LOCK/step"; lock_clear "$RUN_LOCK.before" || true; LOCK_KEPT=""; fi   # a run, not a step
# This run holds the lock, so an open-run record is of a run that is gone. What that run could not do itself is done
# now: its outputs are marked incomplete. Nextflow's cache in this launch directory is not used either, whatever
# --outdir this run has. A record in the --outdir alone is of a run that another sample folder started, of one of this
# folder that was cut off before its Nextflow, or this folder's own record was removed.
resume=(-resume) fresh=""
recovery=""
for record in "$S/nextflow/open-run" "$NF_OUTDIR/$SAMPLE/.owngenome-open-run"; do
  [ -e "$record" ] || continue
  cut_off=$(open_run_field "$record" outdir) run_id=$(open_run_field "$record" run) launched=$(open_run_sample "$record")
  if [ ! "$launched" -ef "$S" ] && run_going_on "$launched"; then
    open_run_busy "$launched" "$NF_OUTDIR/$SAMPLE"
    exit 1
  fi
  if open_run_cut_off "$record"; then
    if ! mark_incomplete_pipeline_outputs "${cut_off:-$NF_OUTDIR}" "$SAMPLE" "${run_id:-unknown}"; then
      echo "ERROR: The last run of $SAMPLE was cut off while its pipeline wrote to ${cut_off:-$NF_OUTDIR}/$SAMPLE, and that folder cannot be marked. Make it writable, or remove $record if you deleted those results. Then run the same command." >&2
      exit 1
    fi
    resume=() fresh=true
    echo "The last run of $SAMPLE was cut off while its pipeline wrote results (run ${run_id:-unknown})."
  fi
  # The mark says it now. With the mark in another --outdir, the record in this launch directory stays until this run's
  # own replaces it: this run may stop before that.
  if [ "$record" != "$S/nextflow/open-run" ]; then open_run_forget "$record" "$run_id" || exit 1
  elif [ -z "$fresh" ] || [ "${cut_off:-$NF_OUTDIR}" -ef "$NF_OUTDIR" ]; then open_run_end "$S"
  else open_run_end_there "$S"; fi
done
if [ "$NF_OUTDIR" != "$G" ]; then require_complete_pipeline_outputs "$G" "$SAMPLE" || exit 1; fi
sentinel="$NF_OUTDIR/$SAMPLE/.owngenome-incomplete"
if [[ -e "$sentinel" || -L "$sentinel" ]]; then
  if [[ ! -f "$sentinel" || -L "$sentinel" ]]; then
    require_complete_pipeline_outputs "$NF_OUTDIR" "$SAMPLE"
    exit 1
  fi
  recovery=$(cat "$sentinel") || exit 1
  [ -n "$recovery" ] || { require_complete_pipeline_outputs "$NF_OUTDIR" "$SAMPLE"; exit 1; }
  resume=() fresh=true
fi
# The mark can be in another --outdir than this run's.
if [ -n "$fresh" ]; then
  for option in "$@"; do
    case "$option" in -resume|-resume=*)
      ! require_complete_pipeline_outputs "$NF_OUTDIR" "$SAMPLE" || echo "ERROR: The last run of $SAMPLE was cut off, so this one starts from the beginning. Run the same command without -resume." >&2
      exit 2 ;;
    esac
  done
fi
[ -z "$fresh" ] || echo "Restarting $SAMPLE without -resume because the previous run left incomplete outputs."
B="${S}/${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam" V="${S}/vcf/${SAMPLE}.vcf.gz" F="${S}/fastq/${SAMPLE}_R"
# og (bin/.og) built from another rust/ than this checkout's stops the run, SKIP_VALIDATION or not (rust/og.sh); before the input is chosen and the family plan, which runs og.
[ ! -f "${PGP_ROOT}/rust/og.sh" ] || OG_MSG=$(bash "${PGP_ROOT}/rust/og.sh" check 2>&1) || { echo "$OG_MSG" >&2; exit 2; }
input_mode=${INPUT:-auto}
RUN_INPUT=""  # vcf or reads once the samplesheet row is known: run_manifest.tsv's run input row
SHEET="${S}/nextflow/samplesheet.csv"
# Only a successful recovery can issue this receipt.
CALL_PROOF=$S/nextflow/realigned-calls.tsv
CRAM=${B%.bam}.cram
BI=$B.bai CRAI=$CRAM.crai VI=$V.tbi
row="" input_files=() original_gvcf="" original_gvcf_index="" fc="" fci=""
on() { [[ "${!1:-}" =~ ^(true|1)$ ]]; }
probe=false
if ! on SKIP_VALIDATION && [ -r "$REF_FASTA.fai" ] && [ -s "$REF_FASTA.fai" ]; then probe=true; fi
case "${ALIGN_DIR:-aligned}" in /*|..|../*|*/../*|*/..|*[,\"$'\t\n\r']*) echo 'ERROR: invalid ALIGN_DIR.' >&2; exit 2 ;; esac
for idx in "$BI" "$CRAI"; do
  data=${idx%.*}
  if [[ $input_mode == auto || $input_mode == "${data##*.}" ]] && [[ ! -f $data && ( -e $idx || -L $idx ) ]]; then
    echo "ERROR: index without alignment: $idx" >&2; exit 2
  fi
done
[ -f "$BI" ] || BI=""
[ -f "$CRAI" ] || CRAI=""
# Read by name. Earlier sheets ended at sex, and some have gVCF columns but no CRAM.
saved_row() {
  awk -F, -v id="$SAMPLE" '
    NR==1 {for(i=1;i<=NF;i++) col[$i]=i; next}
    function value(k) {return k in col ? $(col[k]) : ""}
    NR==2 && value("sample")==id {
      print value("fastq_1") "," value("fastq_2") "," value("bam") "," value("bam_index") "," value("vcf") "," value("vcf_index") "," value("cram") "," value("crai") "," value("gvcf") "," value("gvcf_index")
    }' "$SHEET"
}
case "$input_mode" in
  auto)
    first="" first_cram="" first_crai="" companion="," ended=""
    pipeline_finished_without_failures "${S}/nextflow" && ended=1
    if [ -f "$V" ] && [ -f "$VI" ]; then companion="$V,$VI"; fi
    if [ -n "$BI" ]; then first=",,$B,$BI,$companion"
    elif [ -n "$CRAI" ]; then first=",,,,$companion" first_cram=$CRAM first_crai=$CRAI
    elif [ -f "${F}1.fastq.gz" ] && [ -f "${F}2.fastq.gz" ]; then first="${F}1.fastq.gz,${F}2.fastq.gz,,,,"
    elif [ -f "$B" ] || [ -f "$CRAM" ]; then
      if "$probe"; then
        if [ -f "$B" ]; then first=",,$B,,$companion"; else first=",,,,$companion" first_cram=$CRAM; fi
      elif [ "$companion" != , ]; then
        echo "ERROR: choose INPUT=vcf, INPUT=bam or INPUT=cram for an unindexed alignment beside calls." >&2; exit 1
      fi
    elif [ "$companion" != , ]; then first=",,,,$companion"; fi
    if [ -f "$SHEET" ] && { [ -n "$recovery" ] || [ -z "$ended" ] || [ -z "$first" ]; }; then
      IFS=, read -r fastq1 fastq2 bam bam_index vcf vcf_index fc fci original_gvcf original_gvcf_index <<< "$(saved_row)"
      # Verified reuse writes the recovered BAM into the sheet. Go back to the original alignment: call_binding below
      # checks it, the recovered pair and the calls against the proof, and names the recovered BAM again.
      IFS=, read -r _ _ first_bam first_index _ <<< "$first"
      if [[ -n $first_bam$first_cram && $bam == "$S/aligned/realigned/"* && -f $CALL_PROOF && ! -L $CALL_PROOF ]] &&
         IFS=$'\t' read -r saved_key saved_gen saved_binding < "$CALL_PROOF" &&
         [[ $bam == "$S/aligned/realigned/$saved_key/$saved_gen/${SAMPLE}_sorted.bam" && $bam_index == "$bam.bai" &&
            $vcf == "$V" && $vcf_index == "$VI" ]]; then
        bam=$first_bam bam_index=$first_index fc=$first_cram fci=$first_crai
      fi
      row="$fastq1,$fastq2,$bam,$bam_index,$vcf,$vcf_index"
      for f in "$fastq1" "$fastq2" "$bam" "$bam_index" "$vcf" "$vcf_index" "$fc" "$fci" "$original_gvcf" "$original_gvcf_index"; do
        if [ -n "$f" ] && [ ! -f "$f" ]; then
          [ -z "$recovery" ] || { echo "ERROR: Original input is missing: $f. Restore it before rerunning." >&2; exit 2; }
          row=""
        fi
      done
      if [[ -z $fastq1$bam$fc$vcf || -n $fastq1 && -z $fastq2 || -z $fastq1 && -n $fastq2 ]]; then row=""; fi
      if [[ -n $bam && ( $bam != "$B" || $bam_index != "$BI" ) || -n $fc && ( $fc != "$CRAM" || $fci != "$CRAI" ) ||
            -n $vcf && ( $vcf != "$V" || $vcf_index != "$VI" ) || -n $fc && -n $bam ||
            -n $fastq1 && -n $bam$fc$vcf || -z $fc && -n $fci || -z $bam && -n $bam_index ||
            -z $vcf && -n $vcf_index ]]; then row=""; fi
      if [[ -z $original_gvcf && -n $original_gvcf_index || -n $original_gvcf && -z $original_gvcf_index ]]; then
        [ -z "$recovery" ] || { echo "ERROR: The original samplesheet $SHEET has an incomplete gVCF pair." >&2; exit 2; }
        row=""
      fi
      # A newly discovered companion must go through the same precheck.
      if [[ -z $recovery && -n $bam$fc && -z $vcf && $companion != , ]]; then row=""; fi
      if ! "$probe" && [[ -n $bam$fc && -z $bam_index$fci && -z $recovery ]]; then row=""; fi
    fi
    if [ -z "$row" ]; then
      [ -z "$recovery" ] || { echo "ERROR: No original inputs for $SAMPLE in $SHEET. Restore the inputs before choosing INPUT." >&2; exit 2; }
      row=$first fc=$first_cram fci=$first_crai
    fi
    if [ -z "$recovery" ]; then original_gvcf="" original_gvcf_index=""; fi
    ;;
  fastq) input_files=("${F}1.fastq.gz" "${F}2.fastq.gz"); row="${F}1.fastq.gz,${F}2.fastq.gz,,,," ;;
  bam) input_files=("$B"); row=",,$B,$BI,," ;;
  cram) input_files=("$CRAM"); row=",,,,," fc=$CRAM fci=$CRAI ;;
  vcf) input_files=("$V" "$VI"); row=",,,,$V,$VI" ;;
  *) echo "ERROR: INPUT must be auto, fastq, bam, cram or vcf, got '${input_mode}'." >&2; exit 2 ;;
esac
for f in "${input_files[@]}"; do
  [ -f "$f" ] || { echo "ERROR: INPUT=${input_mode} requires ${f}." >&2; exit 2; }
done
if [ "$input_mode" = auto ]; then
  if [ -z "$row" ]; then
    {
      echo "ERROR: no input for ${SAMPLE}. Supply one complete pair:"
      echo "  FASTQ reads: ${F}1.fastq.gz and ${F}2.fastq.gz"
      echo "  BAM and index: ${B} and ${B}.bai"
      echo "  CRAM and index: $CRAM and $CRAM.crai"
      if [ -f "$CRAM" ]; then echo "  Missing CRAM index: $CRAM.crai"; fi
      echo "  VCF and index: ${V} and ${V}.tbi"
      if [ -f "$B" ]; then echo "  Missing BAM index: ${B}.bai"; fi
      if [ -f "$V" ]; then echo "  Missing VCF index: ${V}.tbi"; fi
      if [ -f "${F}1.fastq.gz" ]; then echo "  Missing FASTQ mate: ${F}2.fastq.gz"; fi
      if [ -f "${F}2.fastq.gz" ]; then echo "  Missing FASTQ mate: ${F}1.fastq.gz"; fi
    } >&2
    exit 1
  fi
fi
IFS=, read -r f1 f2 fb fbi fv fvi <<< "$row"
alignment=$fb$fc
kind=BAM
[ -z "$fc" ] || kind=CRAM
# The regions DeepVariant is limited to: the last --intervals, as for Nextflow, else INTERVALS. genome and chip are
# words of step 29 alone (SOMATIC=true). Checked here, so that a wrong one does not replace the last run's status.
REGIONS=${INTERVALS:-} previous="" ONLY_29=""   # ONLY_29: INTERVALS is step 29's, so no other step gets it
case "$REGIONS" in genome|chip) REGIONS="" ONLY_29=true ;; esac
# So is a BED under /genome: step 29 gives it to Mutect2, and DeepVariant calls the whole genome.
if on SOMATIC && [[ "$REGIONS" =~ ^/genome/[^[:space:]]+\.[Bb][Ee][Dd](\.[Gg][Zz])?$ ]]; then
  [ -f "$G/${REGIONS#/genome/}" ] || { echo "ERROR: INTERVALS=${REGIONS} is the BED for step 29, and there is no $G/${REGIONS#/genome/}." >&2; exit 2; }
  REGIONS="" ONLY_29=true
fi
for option in "$@"; do
  if [ "$previous" = --intervals ]; then REGIONS=$option; fi
  case "$option" in --intervals=*) REGIONS=${option#*=} ;; esac
  previous=$option
done
REGIONS=$(region_list "$REGIONS") || exit 2
# A DV_GPU that is neither on nor off would leave DeepVariant on the CPU without a word.
case "${DV_GPU:-}" in ''|0|false|1|true) ;; *) echo "ERROR: DV_GPU must be 1 or true (or unset), got '${DV_GPU}'." >&2; exit 2 ;; esac
SF_DIR="$NF_OUTDIR/$SAMPLE"
SF_PRIMARY_REV="" SF_OUTDIR_REV=""
if [ "$SF_EXPLICIT" = true ]; then
  SF_PRIMARY_REV=$(secondary_findings_revision "$S")
  SF_OUTDIR_REV=$(secondary_findings_revision "$SF_DIR")
fi
SF=$(secondary_findings_setting "$S" "$SF_EXPLICIT")
# Nextflow reads the output folder; reports and live publication read the
# primary sample folder. An inherited opt-out wins if those choices differ.
if [ -z "$SF_EXPLICIT" ] && [ "$SF" = true ] && [ ! "$SF_DIR" -ef "$S" ]; then
  SF=$(secondary_findings_setting "$SF_DIR" "")
fi
[[ "$SF" =~ ^(true|false)$ ]] || invalid_secondary_findings "$SF"
if [ "$SF" = false ]; then
  # Withdraw consent before startup checks, even if the launch cannot run.
  save_secondary_findings_setting "$S" false "$SF_EXPLICIT"
  if [ ! "$SF_DIR" -ef "$S" ]; then
    mkdir -p "$SF_DIR"
    save_secondary_findings_setting "$SF_DIR" false "$SF_EXPLICIT"
  fi
fi
# The ClinVar files are shared by every sample of GENOME_DIR. The run holds the ClinVar refresh lock shared
# on fd 7 until it ends.
clinvar_read_lock "$G"
require_clinvar_ready "$G" || exit 1
java_major=$(java -version 2>&1 | awk -F'"' '/version "/ {split($2, v, "."); print (v[1] == 1 ? v[2] : v[1]); exit}') || true
if ! command -v nextflow >/dev/null 2>&1 || [[ ! "${java_major:-}" =~ ^[0-9]+$ ]] || [ "$java_major" -lt 17 ]; then
  printf '%s\n' "ERROR: run-all.sh starts the Nextflow pipeline and needs Java 17 or later (found: ${java_major:-none}) and Nextflow ($(command -v nextflow || echo 'not on PATH'))." \
    "  Install the release CRAI validates:  curl -s https://get.nextflow.io | NXF_VER=${NEXTFLOW_VERSION} bash && sudo mv nextflow /usr/local/bin/" \
    "  Or run the steps one by one: ./scripts/<step>.sh ${SAMPLE} (docs/getting-started.md)." >&2; exit 2; fi
# The work directory of this run, resolved once: the last nonempty -w or -work-dir, else NXF_WORK, else work. A relative
# one is under <sample>/nextflow (and a relative GENOME_DIR under the current folder); then . and .. are dropped as
# text, as Nextflow does. That absolute path goes to validate-setup.sh as NXF_WORK and to Nextflow as its only -w (the
# -w and -work-dir given are left out of NFO, the options passed on), so Nextflow resolves nothing itself:
# NXF_FILE_ROOT, a user.dir in NXF_OPTS or a workDir in a -c config cannot move the tasks from the folder checked.
WD=${NXF_WORK:-} NFO=() prev=""
for a in "$@"; do
  case "$prev" in -w|-work-dir) [ -z "$a" ] || WD=$a; prev=""; continue ;; esac
  case "$prev $a" in "-ansi-log true"|"-ansi-log false") prev=""; continue ;; esac
  case "$a" in -w|-work-dir|-ansi-log) ;; *) NFO+=("$a") ;; esac
  prev=$a
done
[[ " $* " != *" -ansi-log "* || " $* " == *" -ansi-log false "* ]] || echo "NOTE: run-all.sh turns Nextflow's live display off (-ansi-log): it would stop the run. Nextflow prints one line per task."
case "${WD:=work}" in
  *://*|file:*) echo "ERROR: run-all.sh runs Nextflow's tasks on this computer: give -w or NXF_WORK a local folder, not ${WD}" >&2; exit 2 ;;
  /*) ;;
  *) WD="${S}/nextflow/${WD}" ;;
esac
[[ "$WD" = /* ]] || { a=$(pwd -P && printf x); WD="${a%$'\n'x}/${WD}"; }
a=""
while IFS= read -r -d / p; do case "$p" in ''|.) ;; ..) a=${a%/*} ;; *) a+="/$p" ;; esac; done < <(printf '%s/' "$WD")
WD=${a:-/}
# Only plain components below a trusted root are eligible for import.
plain_path() {
  local path=$1 component
  local -a parts
  IFS=/ read -r -a parts <<< "$2"
  for component in "${parts[@]}"; do
    [[ -n $component && $component != .. && $component != . ]] || return 1
    path+=/$component
    [ ! -L "$path" ] || return 1
  done
}
whole_record() {
  [ -f "$1" ] && awk -F'\t' '
    done { bad = 1 }
    $0 == "end" { done = 1; next }
    $0 == "unchecked" { next }
    { n = $1 == "bam" || $1 == "cram" ? 7 : 5; if (NF != n || $2 == "" || $3 !~ /^[0-9]+$/ || length($4) != 64 || length($5) != 64 || $NF == "") bad = 1; seen[$1]++ }
    END { exit !(done && !bad && seen["vcf"] == 1) }' "$1"
}
CALLED_FROM=$S/nextflow/called_from.tsv
# The partial stamps in called_from.tsv cannot establish ancestry; CALL_PROOF does.
effective_dir=""
# Keep only non-execution arguments in proof_args: resource/runtime flags (--max_cpus,
# --max_memory, --max_time, -w, -resume, report/trace flags, --tools, publish modes)
# and already-normalized --model_type / --capture_bed must not invalidate a valid proof.
proof_args=()
_pa_i=0
while (( _pa_i < ${#NFO[@]} )); do
  _pa_arg=${NFO[_pa_i]}
  case "$_pa_arg" in
    --max_cpus|--max_memory|--max_time|--publish_dir_mode|--publish_bam_mode|--tools|--outdir|--model_type|--capture_bed|-qs|-queue-size|-poll-interval|-name|-log)
      _pa_i=$((_pa_i + 2)) ;;
    --max_cpus=*|--max_memory=*|--max_time=*|--publish_dir_mode=*|--publish_bam_mode=*|--tools=*|--outdir=*|--model_type=*|--capture_bed=*|-w=*|-work-dir=*|-ansi-log=*|-qs=*|-queue-size=*|-poll-interval=*|-name=*|-N=*|-log=*|-resume=*|-with-report=*|-with-trace=*|-with-timeline=*|-with-dag=*|-with-weblog=*)
      _pa_i=$((_pa_i + 1)) ;;
    -N|-resume|-with-report|-with-trace|-with-timeline|-with-dag|-with-weblog)
      _pa_next=$((_pa_i + 1))
      if (( _pa_next < ${#NFO[@]} )) && [[ ${NFO[_pa_next]} != -* ]]; then _pa_i=$((_pa_i + 2))
      else _pa_i=$((_pa_i + 1)); fi ;;
    -q|-quiet|-dump-hashes|-dump-channels)
      _pa_i=$((_pa_i + 1)) ;;
    *)
      proof_args+=("$_pa_arg")
      _pa_i=$((_pa_i + 1)) ;;
  esac
done
unset _pa_i _pa_arg _pa_next
EXT_CONFIG_FLAG="" EXT_CONFIG_FIX="Pass explicit CLI flags (--model_type, --capture_bed, etc.) instead."
for a in ${NFO[@]+"${NFO[@]}"}; do
  case "$a" in
    -params-file|-params-file=*|-c|-c=*|-config|-config=*|-C|-C=*)
      EXT_CONFIG_FLAG=${a%%=*}
      break ;;
    # Nextflow would read this file, but the checks and the proof here read REF_FASTA.
    --reference|--reference=*)
      EXT_CONFIG_FLAG=--reference EXT_CONFIG_FIX="Set REF_FASTA to the reference FASTA instead."
      break ;;
  esac
done
PROOF_CAPTURE_BED=$RUN_CAPTURE
if [[ -n $PROOF_CAPTURE_BED && $PROOF_CAPTURE_BED != /* ]]; then PROOF_CAPTURE_BED=$S/nextflow/$PROOF_CAPTURE_BED; fi
PROOF_PAR_BED=""
if [ "$SEX" = male ]; then PROOF_PAR_BED=$PGP_ROOT/assets/par_grch38.bed; fi
PRE_CAPTURE_BED_SHA="" PRE_PAR_BED_SHA=""
call_binding() (
  set -o pipefail
  local key=$1 gen=$2 pair=$S/aligned/realigned/$1/$2/${SAMPLE}_sorted.bam file digest decode
  local mode=${3:-reuse}
  local capture_file=$PROOF_CAPTURE_BED par_bed=$PROOF_PAR_BED
  local receipt=$S/aligned/realigned/$1/.calls-$2.tsv r_line r_key r_gen r_bam_sha r_bai_sha r_src_sha
  local tab=$'\t' hdr_re row_re f_name f_sum r_rows=0
  local -a r_canon=()
  local -A r_call_sha=()
  local links=true
  local gv=${V%.vcf.gz}.g.vcf.gz
  [[ $key =~ ^[0-9a-f]{64}$ && $gen =~ ^g\.[a-zA-Z0-9]{8}$ ]] || exit 1
  if [ -n "$EXT_CONFIG_FLAG" ]; then exit 1; fi
  if [ "$RUN_MODEL" = WES ] && [ -z "$capture_file" ]; then exit 1; fi
  if [ "$mode" = issue ]; then
    if [ -n "$capture_file" ] && [[ ! $PRE_CAPTURE_BED_SHA =~ ^[0-9a-f]{64}$ ]]; then exit 1; fi
    if [ -n "$par_bed" ] && [[ ! $PRE_PAR_BED_SHA =~ ^[0-9a-f]{64}$ ]]; then exit 1; fi
  fi
  [ -d "$S" ] && [ ! -L "$S" ] && plain_path "$G" "$SAMPLE" || exit 1
  plain_path "$S" "aligned/realigned/$key/$gen" || exit 1
  plain_path "$S" "vcf" || exit 1
  [ -f "$receipt" ] && [ ! -L "$receipt" ] || exit 1
  hdr_re="^v1${tab}([0-9a-f]{64})${tab}(g\.[A-Za-z0-9]{8})${tab}([0-9a-f]{64})${tab}([0-9a-f]{64})${tab}([0-9a-f]{64})\$"
  row_re="^([^${tab}]+)${tab}([0-9a-f]{64})\$"
  {
    IFS= read -r r_line || exit 1
    [[ $r_line =~ $hdr_re ]] || exit 1
    r_canon=("$r_line")
    r_key=${BASH_REMATCH[1]} r_gen=${BASH_REMATCH[2]} r_bam_sha=${BASH_REMATCH[3]} r_bai_sha=${BASH_REMATCH[4]} r_src_sha=${BASH_REMATCH[5]}
    [[ $r_key == "$key" && $r_gen == "$gen" ]] || exit 1
    while IFS= read -r r_line || [ -n "$r_line" ]; do
      [[ $r_line =~ $row_re ]] || exit 1
      f_name=${BASH_REMATCH[1]} f_sum=${BASH_REMATCH[2]}
      case "$f_name" in
        "${SAMPLE}.vcf.gz"|"${SAMPLE}.vcf.gz.tbi"|"${SAMPLE}.g.vcf.gz"|"${SAMPLE}.g.vcf.gz.tbi"|"${SAMPLE}.g.vcf.gz.pair.tsv") ;;
        *) exit 1 ;;
      esac
      [[ -z ${r_call_sha[$f_name]+x} ]] || exit 1
      r_call_sha[$f_name]=$f_sum
      r_canon+=("$r_line")
      r_rows=$((r_rows + 1))
    done
  } < "$receipt"
  [ "$r_rows" -eq 5 ] || exit 1
  printf '%s\n' "${r_canon[@]}" | cmp -s - "$receipt" || exit 1
  whole_record "$CALLED_FROM" && ! grep -qx unchecked "$CALLED_FROM" &&
    grep -q "^${kind,,}"$'\t' "$CALLED_FROM" || exit 1
  decode=${alignment_options[cram_ref]:-}
  if [[ -n $decode && $decode != /* ]]; then decode=$S/nextflow/$decode; fi
  {
    printf '%s\0' v1 "$key" "$gen" "$SAMPLE" "$SEX" "$alignment" "$r_src_sha" "$RUN_MODEL" "$REGIONS" "$capture_file" \
      "${DV_GPU:-}" "$effective_aligner" "${alignment_options[cram_refget]:-false}" "${alignment_options[realign_trim]:-false}" "${proof_args[@]}"
    # An input can be a link: the digest is of the file behind it. What the run made cannot.
    # The images and the code are left out: an update changes what a new run would do, not which alignment these calls
    # came from. The PAR BED comes with the code, so its content counts and its folder does not.
    for file in "$alignment" "$fbi" "$fci" "$REF_FASTA" "$REF_FASTA.fai" "$decode" "${decode:+$decode.fai}" "$capture_file" -- \
        "$par_bed" "$pair" "$pair.bai" "$V" "$V.tbi" "$gv" "$gv.tbi" "$gv.pair.tsv"; do
      [ -n "$file" ] || continue
      if [ "$file" = -- ]; then links=false; continue; fi
      [[ -s $file && -f $file && -r $file ]] && { "$links" || [ ! -L "$file" ]; } || exit 1
      digest=$(_digest sha256 "$file") || exit 1
      [[ $digest =~ ^[0-9a-f]{64}$ ]] || exit 1
      if [ "$file" = "$alignment" ] && [ "$digest" != "$r_src_sha" ]; then exit 1; fi
      if [ "$file" = "$pair" ] && [ "$digest" != "$r_bam_sha" ]; then exit 1; fi
      if [ "$file" = "$pair.bai" ] && [ "$digest" != "$r_bai_sha" ]; then exit 1; fi
      if [ "$mode" = issue ]; then
        if [ -n "$capture_file" ] && [ "$file" = "$capture_file" ] && [ "$digest" != "$PRE_CAPTURE_BED_SHA" ]; then exit 1; fi
        if [ -n "$par_bed" ] && [ "$file" = "$par_bed" ] && [ "$digest" != "$PRE_PAR_BED_SHA" ]; then exit 1; fi
      fi
      case "$file" in
        "$V"|"$V.tbi"|"$gv"|"$gv.tbi"|"$gv.pair.tsv")
          [ "$digest" = "${r_call_sha[${file##*/}]:-}" ] || exit 1 ;;
      esac
      [ "$file" != "$par_bed" ] || file=par_bed
      printf '%s\0%s\0' "$file" "$digest"
    done
  } | _digest sha256 -
)
if [[ $input_mode == auto && -n $alignment && -n $fv && ( -e $CALL_PROOF || -L $CALL_PROOF ) ]]; then
  if [ -n "$EXT_CONFIG_FLAG" ]; then
    echo "ERROR: ${EXT_CONFIG_FLAG} cannot be used with automatic alignment recovery or recovery proof reuse. ${EXT_CONFIG_FIX}" >&2
    exit 2
  fi
  if [[ ! -f $CALL_PROOF || -L $CALL_PROOF ]] ||
     ! IFS=$'\t' read -r saved_key saved_gen saved_binding < "$CALL_PROOF" ||
     [[ ! $saved_binding =~ ^[a-f0-9]{64}$ ]] ||
     ! binding=$(call_binding "$saved_key" "$saved_gen") || [ "$binding" != "$saved_binding" ] ||
     ! printf '%s\t%s\t%s\n' "$saved_key" "$saved_gen" "$binding" | cmp -s - "$CALL_PROOF"; then
    echo 'ERROR: The VCF belongs to another or unverified alignment. Recovery proof is incomplete or stale.' >&2
    echo '  To reuse the calls, restore the files and options of the run that made them, and run again.' >&2
    # An incomplete mark stops a run with another --outdir too.
    if [ -z "$recovery" ]; then
      again="add INPUT=${kind,,} and --outdir with an empty folder"
      [ "$RUN_MODEL" != WES ] || again+=", and pass the --capture_bed of the exome kit"
      echo "  To call again, ${again}. The calls in ${S}/vcf stay." >&2
    fi
    if [ "$RUN_MODEL" = WES ] && [ -z "$PROOF_CAPTURE_BED" ]; then
      echo '  WES recovery proof requires an explicit --capture_bed path; pass --capture_bed on the command line.' >&2
    fi
    exit 1
  fi
  effective_dir=aligned/realigned/$saved_key/$saved_gen
  effective=$S/$effective_dir/${SAMPLE}_sorted.bam
  row=",,$effective,$effective.bai,$fv,$fvi"
  echo "Using verified calls from $effective_dir. Original input: $alignment"
fi
# recovery_calls_proven SAMPLE_OUT: true when SAMPLE_OUT/vcf holds only the five
# DeepVariant call files produced by an intact recovery generation for $alignment.
recovery_calls_proven() {
  local out=$1 calls=$1/vcf realigned=$1/aligned/realigned
  local src_sha receipt ver r_key key gen bam_sha bai_sha saved_src extra
  local rec rec_gen rec_sha rec_idx gen_dir manifest man_sha m_key m_idx m_bam m_bai
  local line_n f_name f_sum f_extra bad_rec entry name expected_sum seen matched=0
  local -A want_sha=()
  [ -n "$alignment" ] && [ -d "$out" ] && [ ! -L "$out" ] && [ -d "$calls" ] && [ ! -L "$calls" ] && [ -d "$realigned" ] && [ ! -L "$realigned" ] || return 1
  plain_path "$out" "aligned/realigned" || return 1
  plain_path "$out" "vcf" || return 1
  src_sha=$(_digest sha256 "$alignment") || return 1
  [[ $src_sha =~ ^[0-9a-f]{64}$ ]] || return 1
  for receipt in "$realigned"/*/.calls-g.*.tsv; do
    [ -f "$receipt" ] && [ ! -L "$receipt" ] || continue
    key=${receipt%/*}; key=${key##*/}
    [[ $key =~ ^[0-9a-f]{64}$ ]] || continue
    plain_path "$out" "aligned/realigned/$key" || continue
    IFS=$'\t' read -r ver r_key gen bam_sha bai_sha saved_src extra < "$receipt" || continue
    [[ $ver == v1 && $r_key == "$key" && $gen =~ ^g\.[a-zA-Z0-9]{8}$ && ${receipt##*/} == ".calls-$gen.tsv" &&
       $bam_sha =~ ^[0-9a-f]{64}$ && $bai_sha =~ ^[0-9a-f]{64}$ && $saved_src == "$src_sha" && -z ${extra:-} ]] || continue
    if [ -f "$realigned/$key/complete" ] && [ ! -L "$realigned/$key/complete" ]; then
      rec=$realigned/$key/complete
    elif [ -f "$realigned/$key/.pending-$gen" ] && [ ! -L "$realigned/$key/.pending-$gen" ]; then
      rec=$realigned/$key/.pending-$gen
    else
      continue
    fi
    IFS=$'\t' read -r rec_gen rec_sha rec_idx extra < "$rec" || continue
    [[ $rec_gen == "$gen" && $rec_sha =~ ^[0-9a-f]{64}$ && $rec_idx =~ ^[0-9a-f]{64}$ && -z ${extra:-} ]] || continue
    gen_dir=$realigned/$key/$gen
    plain_path "$out" "aligned/realigned/$key/$gen" || continue
    manifest=$gen_dir/manifest.json
    [ -f "$manifest" ] && [ ! -L "$manifest" ] &&
      [ -f "$gen_dir/${SAMPLE}_sorted.bam" ] && [ ! -L "$gen_dir/${SAMPLE}_sorted.bam" ] &&
      [ -f "$gen_dir/${SAMPLE}_sorted.bam.bai" ] && [ ! -L "$gen_dir/${SAMPLE}_sorted.bam.bai" ] &&
      [ -f "$gen_dir/${SAMPLE}_read_count.tsv" ] && [ ! -L "$gen_dir/${SAMPLE}_read_count.tsv" ] || continue
    man_sha=$(_digest sha256 "$manifest") || continue
    [ "$man_sha" = "$rec_sha" ] || continue
    m_key=$(sed -n 's/.*"key":"\([0-9a-f]\{64\}\)".*/\1/p' "$manifest")
    m_idx=$(sed -n 's/.*"index":"\([0-9a-f]\{64\}\)".*/\1/p' "$manifest")
    m_bam=$(sed -n 's/.*"bam":"\([0-9a-f]\{64\}\)".*/\1/p' "$manifest")
    m_bai=$(sed -n 's/.*"bai":"\([0-9a-f]\{64\}\)".*/\1/p' "$manifest")
    [[ $m_key == "$key" && $m_idx == "$rec_idx" && $m_bam == "$bam_sha" && $m_bai == "$bai_sha" ]] || continue
    want_sha=()
    line_n=0 bad_rec=""
    while IFS=$'\t' read -r f_name f_sum f_extra; do
      line_n=$((line_n + 1))
      [ "$line_n" -gt 1 ] || continue
      if [[ -n ${f_extra:-} || ! $f_sum =~ ^[0-9a-f]{64}$ ]]; then bad_rec=1; break; fi
      case "$f_name" in
        "${SAMPLE}.vcf.gz"|"${SAMPLE}.vcf.gz.tbi"|"${SAMPLE}.g.vcf.gz"|"${SAMPLE}.g.vcf.gz.tbi"|"${SAMPLE}.g.vcf.gz.pair.tsv")
          want_sha[$f_name]=$f_sum ;;
        *) bad_rec=1; break ;;
      esac
    done < "$receipt"
    [ -z "$bad_rec" ] && [ "${#want_sha[@]}" -eq 5 ] || continue
    seen=0 bad_rec=""
    while IFS= read -r -d '' entry; do
      name=${entry##*/}
      if [ "$name" = versions.yml ]; then
        [ -f "$entry" ] && [ ! -L "$entry" ] || { bad_rec=1; break; }
        continue
      fi
      expected_sum=${want_sha[$name]:-}
      if [ -z "$expected_sum" ] || [ ! -f "$entry" ] || [ -L "$entry" ] || [ "$(_digest sha256 "$entry")" != "$expected_sum" ]; then
        bad_rec=1; break
      fi
      seen=$((seen + 1))
    done < <(find "$calls" -mindepth 1 -maxdepth 1 -print0)
    if [ -z "$bad_rec" ] && [ "$seen" -eq 5 ]; then matched=$((matched + 1)); fi
  done
  [ "$matched" -eq 1 ]
}
proven_recovery_calls=""
if [[ $input_mode == auto && -n $alignment && -n $fv && -z $effective_dir ]] &&
   [ -d "$S" ] && [ ! -L "$S" ] && [ -d "$NF_OUTDIR/$SAMPLE" ] && [ ! -L "$NF_OUTDIR/$SAMPLE" ] &&
   plain_path "$S" "vcf" && plain_path "$NF_OUTDIR/$SAMPLE" "vcf" &&
   [ -f "$fv" ] && [ ! -L "$fv" ] && [ -f "$fvi" ] && [ ! -L "$fvi" ] &&
   [ "$S" -ef "$NF_OUTDIR/$SAMPLE" ] && [ "$S/vcf" -ef "$NF_OUTDIR/$SAMPLE/vcf" ] &&
   [[ $fv == "$V" && $fvi == "$VI" ]] &&
   recovery_calls_proven "$NF_OUTDIR/$SAMPLE"; then
  proven_recovery_calls=1
  fv="" fvi=""
  row="$f1,$f2,$fb,$fbi,,"
fi
decision=deferred
if ! on SKIP_VALIDATION; then
  CHECK_DIR=$(mktemp -d)
  check_input=$input_mode
  if [ "$input_mode" = auto ]; then
    if [ -n "$f1" ]; then check_input=fastq
    elif [ -z "$alignment" ]; then check_input=vcf
    elif [ -z "$fv" ]; then check_input=${kind,,}; fi
  fi
  check_kind=$kind
  [ -z "$effective_dir" ] || check_kind=BAM
  ALIGN_DIR="${effective_dir:-${ALIGN_DIR:-aligned}}" OWNGENOME_CHECK_DIR="$CHECK_DIR" MODEL_TYPE="$RUN_MODEL" INPUT="$check_input" NXF_WORK="$WD" FRESH_RUN="$fresh" \
    "${SCRIPT_DIR}/validate-setup.sh" "$SAMPLE" || { echo "ERROR: setup validation failed; fix the items above. To bypass: SKIP_VALIDATION=true $0 ${SAMPLE} ${SEX}" >&2; exit 1; }
  if "$probe" && [ -n "$alignment" ]; then
    reply=$(cat "$CHECK_DIR/alignment" 2>/dev/null || true)
    case "$reply" in
      "$check_kind"$'\tmatch') decision=match ;;
      "$check_kind"$'\trecover\tFirst difference: '?*)
        [[ $reply != *$'\n'* && ${reply#*$'\t'$'recover\t'} != *$'\t'* ]] || { echo 'ERROR: malformed alignment verdict.' >&2; exit 1; }
        decision=recover ;;
      *) echo 'ERROR: missing or malformed alignment verdict.' >&2; exit 1 ;;
    esac
  fi
fi
if [ "$decision" = recover ]; then
  calls=$NF_OUTDIR/$SAMPLE/vcf
  if [ -n "$fv" ] || [ -L "$calls" ] || { [ -d "$calls" ] && [ -n "$(ls -A "$calls")" ]; }; then
    if [ -n "$proven_recovery_calls" ]; then
      :
    elif [ -z "$fv" ] && recovery_calls_proven "$NF_OUTDIR/$SAMPLE"; then
      proven_recovery_calls=1
    else
      echo 'ERROR: The VCF belongs to another or unverified alignment. Choose BAM or CRAM alone to realign and call into an empty results folder, or choose VCF-only Path C.' >&2
      exit 1
    fi
  fi
fi
# publish_mode OPTION...: how Nextflow publishes the results. The last --publish_dir_mode counts.
publish_mode() {
  local a mode=copy prev=""
  for a in "$@"; do
    case "$a" in --publish_dir_mode=*) mode=${a#*=} ;; esac
    [ "$prev" != --publish_dir_mode ] || mode=$a
    prev=$a
  done
  printf '%s' "$mode"
}
# External Nextflow config or parameter files can override calling inputs (such as model_type or capture_bed) without the launcher seeing them.
if [[ ( $decision == recover || -n $proven_recovery_calls ) && -n $EXT_CONFIG_FLAG ]]; then
  echo "ERROR: ${EXT_CONFIG_FLAG} cannot be used with automatic alignment recovery. ${EXT_CONFIG_FIX}" >&2
  exit 2
fi
# The proof ties a recovered alignment to call files, and a symbolic link into work/ is none. Say so before the hours of work.
if [[ $decision != match && -n $alignment && -z $fv && $G -ef $NF_OUTDIR ]]; then
  mode=$(publish_mode ${NFO[@]+"${NFO[@]}"})
  case "$mode" in symlink|rellink)
    echo "ERROR: --publish_dir_mode ${mode} publishes the calls as links into work/, and calls from a recovered alignment must be files. Use copy (the default) or link." >&2
    [ "$decision" = recover ] || echo "  This run has not checked whether the alignment matches the reference. With that check (no SKIP_VALIDATION, and the .fai beside the reference), a matching alignment can use ${mode}." >&2
    exit 2 ;;
  esac
fi
# The sample's family (FAMILIES): the file is checked and the sex must be the one it gives, before anything runs.
FAM=""
famplan() {  # famplan [run_in options] -- [plan options]: og family plan on the FAMILIES file
  local o=(); while [ "$1" != -- ]; do o+=("$1"); shift; done; shift
  run_in ${o[@]+"${o[@]}"} --cpus 1 --memory 1g -v "${FAMILIES}:/pgp/families.tsv:ro" -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
    "$OG_IMAGE" /pgp-bin/og family plan --families /pgp/families.tsv "$@"
}
if [ -n "${FAMILIES:-}" ]; then
  [ -f "$FAMILIES" ] || { echo "ERROR: FAMILIES=${FAMILIES}: no such file (assets/families.example.tsv shows the format)" >&2; exit 2; }
  FAMILIES="$(cd "$(dirname "$FAMILIES")" && pwd)/$(basename "$FAMILIES")"
  FAM=$(famplan -- --sample "$SAMPLE" --sex "$SEX" --which) || { echo "ERROR: FAMILIES=${FAMILIES}: fix the file or the sex (above)." >&2; exit 2; }
  FAM=$(tail -n 1 <<< "$FAM")
  if [ -n "$FAM" ]; then echo "[Family] ${SAMPLE} is in family ${FAM} (${FAMILIES}): steps 38 and 39 are planned after the pipeline"
  else echo "[Family] ${SAMPLE} is in no family of ${FAMILIES}"; fi
fi
mkdir -p "${S}/nextflow" "$LOG_DIR"
write_run_manifest() {
  GENOME_DIR="$G" MODEL_TYPE="$RUN_MODEL" RUN_INPUT="$RUN_INPUT" INTERVALS="$REGIONS" bash "${PGP_ROOT}/bin/write_manifest.sh" "$SAMPLE" run-all.sh "$SEX"
}
LAST_RUN=$(cat "${LOG_DIR}/run_status.tsv" 2>/dev/null || true)
# It says how the files in the sample's folder were made, unless that run, or this one, publishes elsewhere.
if [ ! "$NF_OUTDIR" -ef "$G" ] || grep -q '^meta.command.* --outdir[ =]' <<< "$LAST_RUN"; then LAST_RUN=""; fi
RUN_ALL_STATUS_DIR=$(mktemp -d "$LOG_DIR/.run-status.XXXXXXXX")
STATUS="$RUN_ALL_STATUS_DIR/run_status.tsv"
publish_progress() {
  bash "$SCRIPT_DIR/publish-run.sh" progress "$S" "$OWNGENOME_RUN_ID" "$STATUS"
}
printf '# run-all.sh: when this run started and how each step ended\nmeta\tstarted_epoch\t%s\nmeta\tstarted_utc\t%s\nmeta\tdeclared_sex\t%s\nmeta\tswitches\t%s\n' \
  "$(date +%s)" "$(date -u '+%Y-%m-%d %H:%M:%S UTC')" "$SEX" "${SWITCHES[*]}" > "$STATUS"
[ -z "$RERUN_OF" ] || printf 'meta\trerun_of\t%s\n' "$RERUN_OF" >> "$STATUS"   # og recheck: this run is its replay
if [ "$SF_EXPLICIT" = true ]; then
  # The command itself can grant consent to readers of the fallback status.
  # Keep a legacy opt-out in that status until the opt-in can be committed.
  if [ "$(secondary_findings_setting "$S" "")" = false ]; then
    printf 'meta\tcpsr_secondary_findings\tfalse\n' >> "$STATUS"
  fi
else
  printf 'meta\tcommand\t%s\n' "$RERUN_CMD" >> "$STATUS"
  [ "$SF" != false ] || printf 'meta\tcpsr_secondary_findings\tfalse\n' >> "$STATUS"
fi
NF=() SEL=() RUNS=() KNOWN="" OPTIN=()  # every step of a default run: it runs, or it is skipped with the reason
declare -A TOOL_OF=()                   # step number -> its --tools name, for the steps that run
need() { local f; for f in "$@"; do [ -e "$f" ] || { echo "data not installed: ${f#"$G"/}"; return; }; done; }
optin() { [[ ",${T// /}," == *",$1,"* ]] && return 1; echo "opt-in: add $1 to TOOLS"; }  # prints why it is skipped
# exome_drops TOOL: 0 when an exome leaves TOOL out, as exome_dropped() of workflows/exome.nf decides: a name of its
# list, or survivor_merge when CNVpytor goes and fewer than two of its callers are left (Manta and Delly, planned before it).
exome_drops() {
  [ -n "$EXOME" ] || return 1
  if [ "$1" = survivor_merge ]; then
    local t=${TOOLS:-} c n=0
    exome_drops cnvpytor && { [ -z "$t" ] || [[ ",${t// /}," == *",cnvpytor,"* ]]; } || return 1
    for c in manta delly; do [[ " ${SEL[*]} " != *" ${c} "* ]] || n=$((n + 1)); done
    [ "$n" -lt 2 ]; return
  fi
  [[ " ${EXOME_TOOLS} " == *" $1 "* ]]
}
# old_result STEP [ROOT]: true when an earlier run left a file of STEP (assets/output_contract.tsv) in the sample's
# folder under ROOT (GENOME_DIR without it).
old_result() {
  local p
  while IFS= read -r p; do [ ! -s "${2:-$G}/${p//\{sample\}/$SAMPLE}" ] || return 0; done < <(awk -F'\t' -v s="$1" \
    '$1 == "file" && $3 == s && index($2, "{sample}/") == 1 && $2 !~ /[*]/ { print $2 }' "${PGP_ROOT}/assets/output_contract.tsv")
  return 1
}
# A run that was cut while it kept the results made with the reads: they go to their place before anything looks for them.
finish_kept || { echo "ERROR: an earlier run stopped while it moved results made with the reads to previous/, and this run could not finish that (see above). They are in the .kept-<step> folder there, under ${KEPT_ROOT}/${SAMPLE}/. Make those folders writable, then run the same command." >&2; exit 1; }
# The steps that need a BAM this run does not have, and whose earlier result stays.
KEPT_STEPS=()
# The steps that run from the VCF and take the reads as an extra, with an earlier result.
LESS_STEPS=() GONE_BAM=""
plan() {  # plan "STEP Label" TOOL [REASON] [ACTION]: 0 when TOOL runs
  local r=${3:-} t=${TOOLS:-}; KNOWN+=" $2"
  [[ -n "$NOBAM" || " 16 16b 10 20 21 04 19 15 22 08 09 09b 18 05 28 32 33 35 35b 37 45 46 47 49 50 52 53 " != *" ${1%% *} "* ]] || r="no BAM"
  [ -z "$t" ] || [[ ",${t// /}," == *",$2,"* ]] || r=${r:-not in TOOLS}
  # An exome does not run the step whatever else it lacks (main.nf drops it before it checks the data).
  if exome_drops "$2" && { [ -z "$t" ] || [[ ",${t// /}," == *",$2,"* ]]; }; then r="not run: exome"; fi
  if [ "$r" = "no BAM" ] && old_result "${1%% *}"; then r+=", old result kept"; KEPT_STEPS+=("${1%% *}"); fi
  if [ -z "$r" ] && [ -z "$NOBAM" ] && takes_reads "${1%% *}" && old_result "${1%% *}" "$KEPT_ROOT"; then LESS_STEPS+=("${1%% *}"); fi
  if [ -z "$r" ]; then SEL+=("$2") RUNS+=("${1%% *}") TOOL_OF[${1%% *}]=$2; printf '  %-28s %s\n' "$1" "${4:-runs}"; return 0; fi
  printf '  %-28s skipped    (%s)\n' "$1" "$r"; printf 'step\t%s\tskipped (%s)\n' "${1%% *}" "$r" >> "$STATUS"
  evmiss "$1" "$2" "$r"; return 1
}
# evmiss "STEP Label" TOOL REASON: with EVERYTHING=true, a skip for data that is not installed, or for X=none, stops
# the run before Nextflow (the list prints after the plan). A skip that comes from the input is not one of them.
evmiss() {
  local h=${EVHOW[$2]:-setup.sh}; [ "$h" != - ] || h=setup.sh
  [ -n "$EV" ] || return 0
  case "$3" in
    *=none) EVMISS+=("$1: $3: unset ${3%%=*}") ;;
    "data not installed"*|"not installed"*|"opt-in"*) EVMISS+=("$1: $3; install: $h") ;;
  esac
}
arg() { [ ! -e "$2" ] || NF+=("$1" "$2"); }  # arg --param FILE: pass FILE when it exists
CV="${G}/clinvar/clinvar_pathogenic_chr.vcf.gz" A="${G}/annotations" CAT=${EH_CATALOG:-}
# The catalog of steps 09 and 9b: STRchive's when setup.sh built it, as step 09
# picks it; EH_CATALOG=bundled or no STRchive file: the one inside the image,
# which step 09 reads there and the pipeline takes as a file. Its copy is
# named after the image tag, so an image bump extracts a fresh one.
STRCHIVE_CAT="${G}/reference/strchive-${STRCHIVE_VERSION}/catalog.json"
if [ -z "$CAT" ] && [ -s "$STRCHIVE_CAT" ]; then CAT=$STRCHIVE_CAT; fi
EH_TAG=${EXPANSIONHUNTER_IMAGE##*:} EH_TAG=${EH_TAG//\//_}
if [ -z "$CAT" ] || [ "$CAT" = bundled ]; then CAT="${G}/reference/expansionhunter_variant_catalog-${EH_TAG}.json"; fi
# Each run extracts to its own temporary file, so two runs after an image bump never share one.
[ "${EH_CATALOG:-bundled}" != bundled ] || [ "$CAT" = "$STRCHIVE_CAT" ] || [ -s "$CAT" ] || { CT=$(mktemp "${CAT}.XXXXXX") \
  && { { run_in "$EXPANSIONHUNTER_IMAGE" cat /usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json > "$CT" \
  && [ -s "$CT" ] && chmod 644 "$CT" && mv "$CT" "$CAT"; } || rm -f "$CT"; }; } || :
VEPW=$(need "${G}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt") SCORES=()
for s in whole_genome_SNVs.tsv.gz:cadd_snv gnomad.genomes.r4.0.indel.tsv.gz:cadd_indel spliceai_scores.raw.snv.hg38.vcf.gz:spliceai_snv \
         spliceai_scores.raw.indel.hg38.vcf.gz:spliceai_indel revel_grch38.tsv.gz:revel AlphaMissense_hg38.tsv.gz:alphamissense; do
  f="${A}/${s%%:*}"; [ -e "${f}.tbi" ] || f=${f/.raw./.masked.}
  [ ! -e "${f}.tbi" ] || SCORES+=("--${s#*:}" "$f" "--${s#*:}_index" "${f}.tbi")
done
# called_from.tsv: the files the calls in vcf/ belong to, one row each: kind, name, size, sha256 of the first and of the
# last MiB, and for the BAM or the CRAM the sample name in its header and its folder. No time, since a copy or a chmod changes it.
# The last line is "end". Without it, without the VCF or with a row cut short, the file counts as no record.
# A line "unchecked" stays when the VCF alone was replaced after a recorded run, until the calls are made again.
# called_from KIND...: the rows of the files that are there now. A run from FASTQ makes its BAM in aligned/.
called_from() {
  local kind f st dir=${ALIGN_DIR:-aligned}
  [ -z "$f1" ] || dir=aligned
  for kind in "$@"; do
    case "$kind" in cram) f=$CRAM ;; bam) f="${S}/${dir}/${SAMPLE}_sorted.bam" ;; vcf) f=$V ;; r1) f=${F}1.fastq.gz ;; r2) f=${F}2.fastq.gz ;; esac
    [ -f "$f" ] || continue
    st=$(input_stamp "$f") || return 1
    printf '%s\t%s' "$kind" "$(cut -f1,2,4,5 <<< "$st")"
    [[ $kind != bam && $kind != cram ]] || printf '\t%s\t%s' "$(bam_sample "$f")" "$dir"
    echo
  done
}
UNCHECKED=""
unchecked() {
  UNCHECKED=$'unchecked\n'
  echo "NOTE: ${1}nothing says which BAM or reads the calls in ${V} were made from; not checked. To settle it, call again with INPUT=bam."
}
save_called_from() { printf '%s\n%send\n' "$1" "$UNCHECKED" > "${CALLED_FROM}.part" && mv -f "${CALLED_FROM}.part" "$CALLED_FROM"; }
# In auto mode the calls of an earlier run are used again. Stop when the BAM or the reads beside them are another file and
# the VCF is not: the calls would not belong to the BAM or the reads. A folder of an earlier version has
# no record; there, a BAM or reads that came after the last run ended, beside a VCF that did not, stop it too.
check_called_from() {
  local now=$1 kind old new end t vt changed="" name="" old_fmt format old_sm new_sm
  if whole_record "$CALLED_FROM"; then
    if [ "$(awk '$1 == "vcf"' "$CALLED_FROM")" != "$(awk '$1 == "vcf"' <<< "$now")" ]; then
      unchecked "the VCF is another file than after the last run. "
      return 0
    fi
    ! grep -qx unchecked "$CALLED_FROM" || unchecked ""
    # The calls are of one alignment, so a CRAM is compared with the BAM recorded before it, and the reverse.
    for kind in 'bam|cram' r1 r2; do
      old=$(awk -F'\t' -v k="^($kind)\$" '$1 ~ k' "$CALLED_FROM") new=$(awk -F'\t' -v k="^($kind)\$" '$1 ~ k' <<< "$now")
      if [ -z "$old" ] || [ -z "$new" ] || [ "$(cut -f1-6 <<< "$old")" = "$(cut -f1-6 <<< "$new")" ]; then continue; fi
      # Another ALIGN_DIR is another alignment, so other bytes are expected there; another sample name, or none, is not.
      # Another format in place of the first is not taken on its name alone: SAME_PERSON says that it was converted.
      old_fmt=${old%%$'\t'*}
      format=${new%%$'\t'*}
      old_sm=$(cut -f6 <<< "$old")
      new_sm=$(cut -f6 <<< "$new")
      if [ "$old_fmt" = "$format" ] && [ "$(cut -f7 <<< "$old")" != "$(cut -f7 <<< "$new")" ] && [ "$new_sm" != - ] \
        && [ "$old_sm" = "$new_sm" ]; then
        echo "NOTE: this run reads the ${format^^} ${alignment}. The calls were made with the one in $(cut -f7 <<< "$old")/, another file with the same sample name '${new_sm}'."
        continue
      fi
      changed+=" $(cut -f2 <<< "$new")"
      if [ "$old_fmt" != "$format" ]; then
        if [[ -z $old_sm || $old_sm == - || -z $new_sm || $new_sm == - ]]; then
          name="The sample name in the ${format^^} is '${new_sm}' and was '${old_sm}' in the ${old_fmt^^}; both files must carry one known, matching sample name to switch formats."
        elif [[ $old_sm == *,* || $new_sm == *,* ]]; then
          name="The sample name in the ${format^^} is '${new_sm}' and was '${old_sm}' in the ${old_fmt^^}; both files must carry one known, matching sample name to switch formats."
        elif [ "$old_sm" != "$new_sm" ]; then
          name="The sample name in the ${format^^} is now '${new_sm}'; it was '${old_sm}'."
        fi
      else
        [ "$old_sm" = "$new_sm" ] || name="The sample name in the ${format^^} is now '${new_sm}'; it was '${old_sm}'."
      fi
    done
  else
    [ ! -e "$CALLED_FROM" ] || echo "NOTE: ${CALLED_FROM} is not complete, so it does not count."
    end=$(awk -F'\t' '$2 == "finished_utc" { t = $3 } END { print t }' "${S}/logs/run_status.tsv" 2>/dev/null) || end=""
    vt=$(changed_utc "$V")
    if [ -z "$end" ] || [ -z "$vt" ] || [[ "$vt" > "$end" ]]; then
      echo "NOTE: no record of the files the calls in ${V} were made from; not checked. This run writes it."
      return 0
    fi
    for t in "$alignment" "${F}1.fastq.gz" "${F}2.fastq.gz"; do
      [ ! -f "$t" ] || [ ! "$(changed_utc "$t")" \> "$end" ] || changed+=" ${t##*/}"
    done
    [ -z "$changed" ] || echo "NOTE: the sample name in ${alignment##*/} is '$(bam_sample "$alignment")'."
  fi
  [ -n "$changed" ] || return 0
  if on SAME_PERSON && [ -z "$name" ]; then
    echo "SAME_PERSON=true: the calls are kept, and${changed} recorded as the same person's."
    return 0
  fi
  {
    echo "ERROR: changed since the calls were made:${changed}. The calls in ${V} are of the file before."
    [ -z "$name" ] || echo "  ${name}"
    echo "  The calls and the file would not belong together. Nothing was changed."
    echo "  Start again in a new, empty results folder."
    if [ -z "$name" ]; then echo "  Or, only if it is the same person's file: set SAME_PERSON=true. The calls are kept."
    else echo "  SAME_PERSON=true does not help here, because the sample name is another one."; fi
  } >&2
  return 2
}
CALLED_NOW=""
if [ "$input_mode" = auto ] && [ -z "$recovery" ] && [ -n "$alignment" ] && [ "$fv" = "$V" ]; then
  mkdir -p "${S}/nextflow"
  CALLED_NOW=$(called_from "${kind,,}" vcf r1 r2) || { echo "ERROR: cannot read the BAM, the VCF or the reads of ${SAMPLE} (above)." >&2; exit 2; }
  check_called_from "$CALLED_NOW" || exit 2
fi
# A run that aligns writes aligned/<s>_sorted.bam, and one that calls writes vcf/<s>.vcf.gz and <s>.g.vcf.gz, over any file
# of that name. made_here FILE: true only with proof that an OwnGenome run made this very file. For a VCF or gVCF that is
# its sha256 in the pair record of the calling step, beside it or in that task's folder in work/. For a BAM it is the
# alignment task's own copy in work/, last written while the task ran: a published BAM can be a hard link, so a cp over one
# changes the copy in work/ too. In both cases the copy in work/ is the same file on disk, or every byte of the two is the
# same. The size and the ends are not enough: a user's BAM can differ in one read in the middle. A tool that fails proves
# nothing, and then the file counts as the user's. Nor do the folder, the name and a file beside it prove anything.
in_pair_record() {
  local n=5; [ "${1##*/}" != "${SAMPLE}.g.vcf.gz" ] || n=7
  [ -f "$2" ] && [ "$(sed -n 2p "$2")" = DeepVariant ] \
    && [[ "$(sed -n 4p "$2")" =~ ^Both\ outputs\ from\ this\ (Nextflow\ DEEPVARIANT\ task|step\ 03\ invocation)\  ]] \
    && has_sha256 "$1" "$(sed -n "${n}p" "$2")"
}
made_here() {
  local f=$1 w d pair="${SAMPLE}.g.vcf.gz.pair.tsv"
  [ -f "$f" ] || return 1
  if [[ "$f" != *.bam && ! -L "$f" ]] && in_pair_record "$f" "${f%/*}/${pair}"; then return 0; fi
  while IFS= read -r w; do
    d=${w%/*}
    if [[ "$f" != *.bam ]]; then in_pair_record "$f" "${d}/${pair}" || continue
    elif [[ ! -f "${d}/.exitcode" || ! -f "${d}/.command.begin" || "$w" -nt "${d}/.exitcode" || "$w" -ot "${d}/.command.begin" ]] \
      || ! grep -qE "^### name: [\"']([^\"']*:)?ALIGN_MINIMAP2[ \"']" "${d}/.command.run"; then continue; fi
    [ ! "$f" -ef "$w" ] || return 0
    [ ! -L "$f" ] && [ -f "$w" ] && [ ! -L "$w" ] && [ "$(file_bytes "$f")" = "$(file_bytes "$w")" ] || continue
    [[ "$f" != *.bam ]] || echo "Comparing ${f} with the copy of it in work/. This can take minutes."
    if cmp -s "$f" "$w"; then return 0; fi
  done < <(find "$WD" -type f -name "${f##*/}" 2>/dev/null)
  return 1
}
file_bytes() { if [ -f "$1" ] && [ ! -L "$1" ]; then wc -c < "$1" | tr -d ' '; else echo 0; fi; }
size_gb() { awk -v b="$1" 'BEGIN { printf "%.1f", b / 1e9 }'; }
# half_copied FILE: true when FILE is the first part of a copy in work/ of the same name: a run of ours was stopped while it
# copied. Every byte of FILE is compared with that part of the copy.
half_copied() {
  local f=$1 w n
  [ -f "$f" ] && [ ! -L "$f" ] || return 1
  n=$(file_bytes "$f")
  while IFS= read -r w; do
    [ "$(file_bytes "$w")" -gt "$n" ] || continue
    [ "$n" -gt 0 ] || return 0
    if head -c "$n" "$w" | cmp -s - "$f"; then return 0; fi
  done < <(find "$WD" -type f -name "${f##*/}" 2>/dev/null)
  return 1
}
# run_again FILE: the task in work/ that made a file of this name, and whose copy is this very file, runs again. A published
# file can be a hard link (or a symlink). Then what was written over this one is in the task's folder too, and a task from the
# cache would publish it again. Nextflow takes no task from the cache without its .exitcode and gives it a new folder, so
# that small file gets another name. No data file is changed or removed.
run_again() {
  local w d
  while IFS= read -r w; do
    d=${w%/*}
    [ "$1" -ef "$w" ] && [ -f "${d}/.exitcode" ] && [ -f "${d}/.command.run" ] || continue
    mv "${d}/.exitcode" "${d}/.exitcode.output-changed" || return 1
    echo "NOTE: ${w} is the same file on disk, so the task that made it runs again in a new folder. The space is free only when both names are deleted."
  done < <(find "$WD" -type f -name "${1##*/}" 2>/dev/null)
}
# set_aside FILE: rename it, with its index and pair record, into previous/<time>/ beside it.
set_aside() {
  local f=$1 to t="" x
  to=$(previous_dir "${f%/*}") || return 1
  for x in "$f" "${f}.bai" "${f}.tbi" "${f}.csi" "${f}.pair.tsv"; do
    [ -e "$x" ] || [ -L "$x" ] || continue
    run_again "$x" || return 1
    move_into "$to" "$x" || return 1
  done
  [[ "$f" != *.bam ]] || t=" It takes $(size_gb "$(file_bytes "${to}/${f##*/}")") GB; delete it when you no longer need it."
  echo "NOTE: ${f} is not known to be made by OwnGenome, and this run writes that name. It was moved to ${to}/.${t}"
}
# Without INPUT, a lab file a run would write over stops it. With INPUT the user has chosen, so the file goes to previous/.
# After a run of ours that did not finish, a file can be cut short or without its index: it is moved, and nothing stops.
keep_other_files() {
  local out="${NF_OUTDIR}/${SAMPLE}" f x i there half unfinished="" need=0 free files=() aside=() stop=()
  if [ -n "$recovery" ] || { [ -f "$SHEET" ] && ! pipeline_finished_without_failures "${S}/nextflow"; }; then unfinished=1; fi
  [ -z "$f1" ] || files+=("${out}/aligned/${SAMPLE}_sorted.bam")
  [ -n "$fv" ] || files+=("${out}/vcf/${SAMPLE}.vcf.gz" "${out}/vcf/${SAMPLE}.g.vcf.gz")
  local source
  for f in ${files[@]+"${files[@]}"}; do
    for x in "$f" "$f.bai" "$f.tbi" "$f.csi" "$f.pair.tsv"; do
      for source in "$f1" "$f2" "$fb" "$fbi" "$fc" "$fci" "$fv" "$fvi"; do
        if [ -n "$source" ] && [ "$x" -ef "$source" ]; then
          echo "ERROR: output aliases a selected input: $x" >&2; return 2
        fi
      done
    done
    there=""
    for x in "$f" "${f}.bai" "${f}.tbi" "${f}.csi" "${f}.pair.tsv"; do if [ -e "$x" ] || [ -L "$x" ]; then there=1; fi; done
    if [ -z "$there" ] || made_here "$f"; then continue; fi
    if [ -n "$proven_recovery_calls" ] && [[ $f == "${out}/vcf/"* ]]; then continue; fi
    i="${f}.tbi"; [[ "$f" != *.bam ]] || i="${f}.bai"
    half=""; ! half_copied "$f" || half=1
    if [ "$input_mode" != auto ] || [ -n "$unfinished" ] || { [ ! -e "$f" ] && [ ! -L "$f" ]; } || [ -n "$half" ]; then
      aside+=("$f")
      [[ "$f" != *.bam || -n "$half" ]] || need=$(file_bytes "$f")
    elif [ ! -e "$i" ]; then stop+=("${f} (its index ${i##*/} is missing)")
    elif [[ "$f" = *.bam && -f "$SHEET" ]]; then aside+=("$f") need=$(file_bytes "$f")  # an earlier run was here, but its work/ is gone: not sure
    else stop+=("$f"); fi
  done
  if [ "${#stop[@]}" -gt 0 ]; then
    {
      echo "ERROR: this run would write over files that OwnGenome is not known to have made:"
      printf '  %s\n' "${stop[@]}"
      echo "Nothing was changed. Three ways on:"
      echo "  1. To use a BAM or a VCF from there, add its index beside it (samtools index, or bcftools index -t)."
      echo "  2. Move the files to another folder."
      echo "  3. Choose the input: INPUT=fastq, INPUT=bam or INPUT=vcf. What that run would write over is moved to previous/ first."
    } >&2
    return 2
  fi
  if [ "$need" -gt 0 ]; then
    free=$(df -Pk "${out}/aligned" | awk 'NR == 2 { printf "%.0f", $4 * 1024 }')
    [ "${free:-0}" -ge "$need" ] || {
      echo "ERROR: ${out}/aligned/${SAMPLE}_sorted.bam ($(size_gb "$need") GB) would be kept in previous/, and that disk has $(size_gb "${free:-0}") GB free, too little for a new BAM. Nothing was changed. Free some space, or delete or move the old BAM." >&2
      return 2
    }
  fi
  for f in ${aside[@]+"${aside[@]}"}; do
    set_aside "$f" || { echo "ERROR: could not move ${f} to previous/. The run was not started." >&2; return 2; }
  done
}
if [ -z "$proven_recovery_calls" ] && [ "$decision" = deferred ] && [ -n "$alignment" ] && [ -z "$fv" ] &&
   [ -d "$NF_OUTDIR/$SAMPLE/vcf" ] && [ -n "$(ls -A "$NF_OUTDIR/$SAMPLE/vcf")" ] &&
   recovery_calls_proven "$NF_OUTDIR/$SAMPLE"; then
  proven_recovery_calls=1
  if [ -n "$EXT_CONFIG_FLAG" ]; then
    echo "ERROR: ${EXT_CONFIG_FLAG} cannot be used with automatic alignment recovery. ${EXT_CONFIG_FIX}" >&2
    exit 2
  fi
fi
keep_other_files || exit 2
NOBAM=${f1}${fb} GV="${S}/vcf/${SAMPLE}.g.vcf.gz" GCOL="" GROW=""
NOBAM+=$fc
# A row with a VCF, as main.nf marks it (vcf_input): og summary collect names a VCF whose header is not DeepVariant's a vendor VCF.
RUN_INPUT=reads; [ -z "$fv" ] || RUN_INPUT=vcf
if [ -n "$f1" ]; then
  echo "Starting from FASTQ: aligning and calling"
elif [ -n "$alignment" ] && [ -n "$fv" ]; then
  echo "Starting from the existing ${kind} and VCF: alignment and calling are reused"
  if [ -z "$recovery" ] && [ -f "$GV" ] && [ -f "${GV}.tbi" ] && [ -s "${GV}.pair.tsv" ]; then
    original_gvcf=$GV original_gvcf_index=${GV}.tbi
  fi
  if [ -n "$original_gvcf" ]; then
    GCOL=",gvcf,gvcf_index" GROW=",$original_gvcf,$original_gvcf_index"
    echo "NOTE: PharmCAT and PRS read its gVCF ($original_gvcf)."
  else
    echo "NOTE: starting from the existing VCF, without a companion gVCF with recorded provenance (${GV}). PharmCAT and PRS read its variant sites only. Set INPUT=bam to call again and write a gVCF."
  fi
elif [ -n "$alignment" ]; then
  echo "Starting from the existing ${kind}: calling variants"
else
  echo "Starting from the existing VCF: reusing variant calls"
fi
NOGV="no gVCF: ${GV#"$G"/}"
if [ "$input_mode" = vcf ] && [ -f "$GV" ]; then
  NOGV="INPUT=vcf: the gVCF beside the VCF is not read"
fi
if [ -n "$fc" ] && [ -z "$effective_dir" ]; then GCOL+=",cram,crai" GROW+=",$fc,$fci"; fi
printf 'sample,fastq_1,fastq_2,bam,bam_index,vcf,vcf_index,sex%s\n%s,%s,%s%s\n' "$GCOL" "$SAMPLE" "$row" "$SEX" "$GROW" > "$SHEET"
# Step 16 (indexcov) reads depth along the whole genome: main.nf runs it on a whole genome's BAM only.
if [ -n "$EXOME" ]; then printf 'step\t16\tskipped (not run: exome)\n' >> "$STATUS"
elif [ -n "$NOBAM" ]; then RUNS=(16)
elif old_result 16; then KEPT_STEPS+=(16); printf 'step\t16\tskipped (no BAM, old result kept)\n' >> "$STATUS"
else printf 'step\t16\tskipped (no BAM)\n' >> "$STATUS"; fi
# Steps 02 and 03 get a row only in a run that aligns or calls itself. A BAM or a VCF this run starts from is meant to be
# older than the run: with no row, the reports take it as it is.
if [ -n "$f1" ] || [ "$decision" = recover ]; then RUNS+=(02); TOOL_OF[02]=alignment; fi
[ -n "$fv" ] || { RUNS+=(03); TOOL_OF[03]=deepvariant; }
echo "[Steps] ${SAMPLE} (${SEX})"
for p in "07 PharmCAT:pharmcat" "27 CPIC lookup:cpic" "11 ROH:roh" "12 Mito haplogroup:mito_haplogroup" "16b mosdepth:mosdepth" \
         "10 TelomereHunter:telomere_hunter" "20 Mito variants (Mutect2):mito_variants" "04 Manta:manta" \
         "19 Delly:delly" "15 duphold:duphold" "22 SV consensus merge:survivor_merge" "28 MultiQC:multiqc"; do plan "${p%:*}" "${p##*:}" || true; done
plan "06 ClinVar screen" clinvar "$(need "$CV" "${CV}.tbi")" && NF+=(--clinvar "$CV" --clinvar_index "${CV}.tbi") \
  && { CC="${G}/clinvar/clinvar_conflicting_plp_chr.vcf.gz"; [ ! -s "${CC}.tbi" ] || arg --clinvar_conflicting "$CC"; }
H=$(data_file hla_dat || true) GT=$(data_file gencode_genes || true)
plan "08 HLA typing (T1K)" hla_typing "$(need "$H" "$GT")" && NF+=(--hla_dat "$H") \
  && if on KIR; then K="${G}/kir/IPD-KIR_${KIR_DB_RELEASE}/kir.dat"; if [ -s "$K" ]; then NF+=(--kir true --kir_dat "$K")
    else echo "  KIR typing skipped: data not installed: ${K#"$G"/} (setup.sh --kir-data)"
      [ -z "$EV" ] || EVMISS+=("08 KIR typing (KIR=true): data not installed: ${K#"$G"/}; install: setup.sh --kir-data"); fi; fi
[[ " ${SEL[*]} " != *" hla_typing "* ]] || ! on HLA_QC || { NF+=(--hla_qc true); echo "    (HLA_QC=true: OptiType checks T1K's HLA-A and HLA-B)"; }
plan "09 ExpansionHunter" expansion_hunter "$(need "$CAT")" && NF+=(--expansion_catalog "$CAT") && old_strchive_note "$CAT"
plan "09b Stranger" stranger "$(need "$CAT")" || true
plan "13 VEP" vep "$VEPW" && NF+=(--vep_cache "${G}/vep_cache") && arg --gnomad_constraint "${A}/gnomad_v4.1_constraint.tsv"
NOSCORE=$([ "${#SCORES[@]}" -gt 0 ] || echo 'data not installed: no score file in annotations/')
plan "30 vcfanno" vcfanno "${VEPW:+needs VEP, }${VEPW:-$NOSCORE}" && NF+=("${SCORES[@]}")
plan "23 Clinical filter" clinical_filter "${VEPW:+needs VEP, ${VEPW}}" || true
plan "31 slivar" slivar "${VEPW:+needs VEP, ${VEPW}}" || true
plan "17 CPSR" cpsr "$(need "${G}/vep_cache/homo_sapiens/${PCGR_VEP_CACHE_RELEASE}_GRCh38/info.txt" "${G}/pcgr_data/${PCGR_DATA_BUNDLE}/data")" \
  && NF+=(--pcgr_data "${G}/pcgr_data/${PCGR_DATA_BUNDLE}" --vep_cache_cpsr "${G}/vep_cache")
if [ "$SF" = false ] || [ -n "$SF_EXPLICIT" ]; then
  NF+=(--cpsr_secondary_findings "$SF")
fi
if [ "$SF" = false ]; then
  echo "    (CPSR_SECONDARY_FINDINGS=false: CPSR reports the cancer genes only)"
fi
plan "18 CNVpytor" cnvpytor "$(need "${G}/reference/cnvpytor/gc_hg38.pytor")" && NF+=(--cnvpytor_resources "${G}/reference/cnvpytor")
plan "05 AnnotSV" annotsv "$(need "${G}/annotsv_annotations/Annotations_Human/Genes/GRCh38")" && NF+=(--annotsv_annotations "${G}/annotsv_annotations")
plan "32 pypgx" pypgx "$(need "${G}/reference/pypgx-bundle")" && NF+=(--pypgx_bundle "${G}/reference/pypgx-bundle")
# Step 33 (sample identity, sex from the reads, nuclear contamination) with the two files setup.sh installs.
SQ="${G}/reference/somalier/sites.hg38.vcf.gz" VB="${G}/reference/verifybamid2" VP=1000g.phase3.100k.b38.vcf.gz.dat
plan "33 Sample identity and QC" sample_qc "$(need "$SQ" "${VB}/${VP}.UD" "${VB}/${VP}.mu" "${VB}/${VP}.bed")" \
  && NF+=(--somalier_sites "$SQ" --verifybamid2_panel "$VB")
CY="${G}/tools/cyrius-${CYRIUS_VERSION}" PS="${G}/reference/parascopy-${PARASCOPY_DATA_VERSION}"
# shellcheck source=lib/cyrius.sh
. "${SCRIPT_DIR}/lib/cyrius.sh"
# Step 21 runs when setup.sh --cyrius installed this version (whoever ran it accepted Cyrius's non-commercial licence).
CYOK=""
if cyrius_installed "${CY}/INSTALLED" "$PYTHON_IMAGE" "$(_digest sha256 "${SCRIPT_DIR}/cyrius-constraints.txt")"; then CYOK=yes; fi
# Explicit selection goes to the workflow even without an installation.
# Only a short-read row needs the install. Default selection stays opt-in.
if [ -z "$EV" ] && [[ ",${T// /}," == *",cyrius,"* ]]; then
  if [ -n "$CYOK" ]; then
    plan "21 Cyrius CYP2D6" cyrius && NF+=(--cyrius_install "$CY")
  elif plan "21 Cyrius CYP2D6" cyrius "" "platform check only"; then
    echo "    (Cyrius on short reads will record not_installed. Run scripts/setup.sh --cyrius.)"
  fi
else
  plan "21 Cyrius CYP2D6" cyrius "$([ -n "$CYOK" ] || if [ -e "${CY}/INSTALLED" ]; then
    echo "data not installed: ${CY#"$G"/} for this version (setup.sh --cyrius)"; else echo "not installed: setup.sh --cyrius (non-commercial licence)"; fi)" \
    && NF+=(--cyrius_install "$CY") && echo "    (planned because setup.sh --cyrius installed it; TOOLS without cyrius leaves it out)"
fi
plan "35 Parascopy SMN1/SMN2" parascopy "$(optin parascopy || need "${PS}/homology_table/GRCh38.bed.gz")" && NF+=(--parascopy_data "$PS") \
  && NF+=(--parascopy_population "${PARASCOPY_POPULATION:-EUR}")
# Step 35b reads PacBio HiFi reads only. og paraphase check-bam, which PARAPHASE_CHECK runs too, says whether every
# read group of the BAM is PL:PACBIO (exit 3: not). Another BAM is a skip, not a failed step; so is a FASTQ row, which
# the pipeline aligns as short reads. A check that cannot run leaves the step to PARAPHASE_CHECK.
hifi() {
  [ -n "$NOBAM" ] || return 0
  [ -n "$fb" ] || { echo 'not PacBio HiFi: a FASTQ row is aligned as short reads'; return 0; }
  local rc=0
  run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" /pgp-bin/og paraphase check-bam "/genome/${fb#"$G"/}" \
    > /dev/null 2>&1 || rc=$?
  [ "$rc" -ne 3 ] || echo 'not PacBio HiFi: a read group of the BAM is not PL:PACBIO'
}
plan "35b Paraphase (PacBio HiFi)" paraphase "$(optin paraphase || hifi)" && { [ -z "${PARAPHASE_REGIONS:-}" ] || NF+=(--paraphase_regions "$PARAPHASE_REGIONS"); }
# With --pgsc_calc the PRS task runs pgsc_calc offline, so Nextflow cannot fetch the nf-schema plugin pgsc_calc names:
# it must already be in the plugins folder of Nextflow's home. setup.sh installs it; when setup could not (Nextflow not
# installed yet, no network then, another NXF_HOME), it is installed here, before the run, as scripts/25-prs.sh does.
# If that fails too, --pgsc_calc is left out and the PRS task fetches the release and the plugin itself. That is for the
# copy setup.sh makes: a checkout chosen with PGSC_CALC_DIR runs or stops the run, and is never swapped for the release.
pgsc_plugin() {
  local root="${NXF_PLUGINS_DIR:-${NXF_HOME:-${HOME}/.nextflow}/plugins}" d
  d="${root}/nf-schema-${PGSC_CALC_NF_SCHEMA}"
  [ ! -d "$d" ] || return 0
  echo "    Installing the nf-schema ${PGSC_CALC_NF_SCHEMA} plugin pgsc_calc needs into ${d%/*} ..."
  NXF_VER=${NXF_VER:-$NEXTFLOW_VERSION} nextflow plugin install "nf-schema@${PGSC_CALC_NF_SCHEMA}" > /dev/null && [ -d "$d" ]
}
# The checkout PGSC_CALC_DIR chose; empty when it is not set, or when a --pgsc_calc option, which wins, names another.
PGSC_CHOSEN=${PGSC_CALC_DIR:-}
for a in ${NFO[@]+"${NFO[@]}"}; do case "$a" in --pgsc_calc|--pgsc_calc=*) PGSC_CHOSEN="" ;; esac; done
# The last --tools given replaces the list this script passes, as in Nextflow. One without prs runs no step 25, so
# nothing reads the checkout.
NF_TOOLS=prs prev=""
for a in ${NFO[@]+"${NFO[@]}"}; do
  case "$a" in --tools=*) NF_TOOLS=${a#*=} ;; esac
  [ "$prev" != --tools ] || NF_TOOLS=$a
  prev=$a
done
pgsc_checkout() {  # pass --pgsc_calc when the checkout and its plugin are there
  local pc=${PGSC_CALC_DIR:-${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}}
  if [ ! -f "${pc}/main.nf" ]; then
    [ -n "$PGSC_CHOSEN" ] || return 0
    echo "ERROR: PGSC_CALC_DIR=${pc} holds no main.nf, so it is not a pgsc_calc checkout (Nextflow did not start). Correct it, or unset it to use the release OwnGenome pins." >&2
    exit 2
  fi
  if pgsc_plugin; then NF+=(--pgsc_calc "$pc"); return 0; fi
  if [ -n "$PGSC_CHOSEN" ]; then
    printf '%s\n' "ERROR: PGSC_CALC_DIR=${pc} runs offline and needs the nf-schema ${PGSC_CALC_NF_SCHEMA} plugin, which could not be installed (Nextflow did not start)." \
      "  Install it with a network connection:  NXF_VER=${NXF_VER:-$NEXTFLOW_VERSION} nextflow plugin install nf-schema@${PGSC_CALC_NF_SCHEMA}" \
      "  Or unset PGSC_CALC_DIR to use the release OwnGenome pins." >&2
    exit 2
  fi
  echo "    WARNING: could not install the nf-schema ${PGSC_CALC_NF_SCHEMA} plugin; the PRS task fetches pgsc_calc and the plugin itself." >&2
}
plan "25 PRS" prs "$(need "$(compgen -G "${G}/prs_scores/*.txt.gz" | head -n 1 || echo "${G}/prs_scores/<PGS id>.txt.gz")")" && NF+=(--pgs_scoring "${G}/prs_scores") \
  && [[ ",${NF_TOOLS//[[:space:]]/}," == *,prs,* ]] && pgsc_checkout
# PRS_ACADEMIC=true scores the academic-only files that are installed.
# Everything requires each of them before the pipeline starts.
if [[ " ${SEL[*]} " == *" prs "* ]] && on PRS_ACADEMIC; then
  NF+=(--pgs_academic true)
  AM=""
  while read -r id; do
    [ -s "${G}/prs_scores/${id}.txt.gz" ] || AM+=" ${id}"
  done < <(awk -F'\t' '$1 == "pgs_id" { for (i = 1; i <= NF; i++) c[$i] = i; next }
    c["licence"] && $c["licence"] == "academic-research" {print $1}' "${PGP_ROOT}/assets/pgs_scores.tsv")
  if [ -n "$AM" ]; then
    echo "  Academic-only PGS scores skipped: data not installed:${AM} (setup.sh --prs-academic)"
    [ -z "$EV" ] || EVMISS+=("25 PRS academic-only scores (PRS_ACADEMIC=true): data not installed:${AM}; install: setup.sh --prs-academic")
  fi
fi
# Step 26 is pgsc_calc's projection inside the PRS run, with its panel and the site list setup.sh writes beside it.
PANEL=${ANCESTRY_PANEL:-${G}/reference/pgsc_calc/${PGSC_PANEL}.tar.zst}
plan "26 Ancestry (pgsc_calc)" ancestry "$(if [[ " ${SEL[*]} " != *" prs "* ]]; then echo 'needs PRS'; elif [ "$PANEL" = none ]; then echo 'ANCESTRY_PANEL=none'
  else need "$PANEL" "${PANEL%.tar.zst}_GRCh38_sites.tsv"; fi)" && NF+=(--ancestry_ref "$PANEL")
# Step 26b against the panel setup.sh --ancestry-fine-panel installs (model/DONE is written last).
AF=${ANCESTRY_FINE_DIR:-${G}/reference/ancestry_fine/${ANCESTRY_FINE_PANEL}}
plan "26b Fine-grained ancestry" ancestry_fine "$(if [ "$AF" = none ]; then echo 'ANCESTRY_FINE_DIR=none'; else need "${AF}/model/DONE"; fi)" \
  && NF+=(--ancestry_fine_panel "$AF")
YD="${G}/reference/yleaf-${YLEAF_DATA_VERSION}/data"
plan "37 Y haplogroup (Yleaf)" y_haplogroup "$(optin y_haplogroup || if [ "$SEX" = male ]; then need "${YD}/hg38/new_positions.txt"
  else echo 'female sample: no Y chromosome'; fi)" && NF+=(--yleaf_data "$YD")
# Step 40 reads the gVCF: a row that starts from a VCF without one beside it has none.
CS="${G}/reference/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz"
plan "40 Raw-data export" consumer_export "$(optin consumer_export || if [ -n "$fv" ] && [ -z "$GROW" ]; then echo "$NOGV"; else need "$CS"; fi)" \
  && NF+=(--consumer_sites "$CS")
# Step 41 (blood groups) is opt-in and listed only when TOOLS names it; without a BAM its RhD is not determined.
if [[ ",${T// /}," == *",bloodtype,"* ]]; then plan "41 Blood groups" bloodtype || true; else KNOWN+=" bloodtype"; fi
# Step 46 (Lp(a), the LPA KIV-2 count) is opt-in and listed only when TOOLS names it; it reads the BAM.
if [[ ",${T// /}," == *",lpa,"* ]]; then plan "46 Lp(a) KIV-2 count" lpa || true; else KNOWN+=" lpa"; fi
# Step 52 (MUC1 VNTR frameshifts, VNtyper) is opt-in and listed only when TOOLS names it; it reads the BAM.
if [[ ",${T// /}," == *",vntyper,"* ]]; then plan "52 MUC1 VNTR (VNtyper)" vntyper || true; else KNOWN+=" vntyper"; fi
# Step 49 (CHIP) is opt-in and listed only when TOOLS names it: Mutect2 on the BAM, with step 29's gnomAD, panel of normals and common sites when installed.
CG="${G}/reference/ensembl/Homo_sapiens.GRCh38.${ENSEMBL_GFF_RELEASE}.chr.gff3.gz"
if [[ ",${T// /}," == *",chip,"* ]]; then plan "49 CHIP (clonal blood cells)" chip "$(need "$CG")" && NF+=(--chip_gff "$CG") \
  && for r in chip_germline_resource:af-only-gnomad chip_pon:1000g_pon chip_common_sites:small_exac_common_3; do f="${G}/somatic/${r#*:}.hg38.vcf.gz"; [ ! -e "${f}.tbi" ] || arg "--${r%%:*}" "$f"; done
else KNOWN+=" chip"; fi
# Step 42 reads the gVCF only: DeepVariant writes one for a FASTQ or BAM row, a BAM+VCF row has one when it lies beside the VCF.
plan "42 Traits panel" traits "$([ -z "$fv" ] || [ -n "$GROW" ] || echo "$NOGV")" || true
# Step 43 against the table setup.sh --archaic builds (DONE is written last); the genes of its segments come from GENCODE.
# It reads the gVCF too (a site with no call is the reference only inside a reference block): with the table installed,
# a row that starts from a VCF without one beside it is skipped, as for step 42.
AR=${ARCHAIC_DIR:-${G}/reference/archaic/${ARCHAIC_DATA_VERSION}}
plan "43 Archaic ancestry (IBDmix)" archaic "$(if [ "$AR" = none ]; then echo 'ARCHAIC_DIR=none'
  elif [ -e "${AR}/DONE" ] && [ -n "$fv" ] && [ -z "$GROW" ]; then echo "$NOGV"; else need "${AR}/DONE"; fi)" \
  && NF+=(--archaic_data "$AR" --archaic_pop "${ARCHAIC_POP:-ALL}")
# All three consumers share the installed GENCODE annotation. ClinVar and
# archaic can also run without it, with gene attribution left unchecked.
case " ${SEL[*]} " in
  *" clinvar "*|*" hla_typing "*|*" archaic "*) [ ! -s "$GT" ] || NF+=(--hla_genes "$GT") ;;
esac
# Step 44 (ancient populations) is opt-in and listed only when TOOLS names it; it reads the gVCF and the panel
# setup.sh --ancient-panel builds (DONE is written last). ANCIENT_PANEL_DIR picks another panel.
AN=${ANCIENT_PANEL_DIR:-${G}/reference/ancient/aadr_${AADR_VERSION}}
if [[ ",${T// /}," == *",ancient,"* ]]; then
  plan "44 Ancient populations" ancient "$(if [ -n "$fv" ] && [ -z "$GROW" ]; then echo "$NOGV"; else need "${AN}/DONE"; fi)" \
    && NF+=(--ancient_panel "$AN")
else KNOWN+=" ancient"; fi
# Step 45 (Y-STR repeat counts) is opt-in and listed only when TOOLS names it; it reads chrY, so a female sample is skipped.
if [[ ",${T// /}," == *",y_str,"* ]]; then plan "45 Y-STR markers (HipSTR)" y_str "$([ "$SEX" = male ] || echo 'female sample: no Y chromosome')" || true
else KNOWN+=" y_str"; fi
# Step 47 (viral DNA in the unmapped reads) is opt-in and listed only when TOOLS names it; it reads the BAM.
VR=${VIRAL_REF:-${G}/reference/viral-${VIRAL_REF_VERSION}/viral_genomes.fa}
if [[ ",${T// /}," == *",viral,"* ]]; then plan "47 Viral DNA" viral "$(need "$VR")" \
  && NF+=(--viral_ref "$VR") || true; else KNOWN+=" viral"; fi
# Step 48 (Exomiser) runs when HPO names the symptoms, against the data setup.sh --exomiser-data installs.
ED="${G}/reference/exomiser-${EXOMISER_DATA_VERSION}"
if [ -n "${HPO:-}" ] || [[ ",${T// /}," == *",exomiser,"* ]]; then
  # A set HPO turns step 48 on even when TOOLS leaves exomiser out, as --hpo does in main.nf.
  if TOOLS=$([ -n "${HPO:-}" ] && echo exomiser || echo "${TOOLS:-}") plan "48 Exomiser (HPO terms)" exomiser "$([ -n "${HPO:-}" ] || echo 'HPO not set: HPO=HP:0001250,...'; [ -z "${HPO:-}" ] \
       || need "${ED}/${EXOMISER_DATA_VERSION}_hg38" "${ED}/${EXOMISER_DATA_VERSION}_phenotype")"; then
    NF+=(--hpo "$HPO" --exomiser_data "$ED")
  fi
else KNOWN+=" exomiser"; fi
# Step 50 (Alu, L1 and SVA insertions, MEGAnE) is opt-in and listed only when TOOLS names it; it reads the BAM.
MN=$(basename "$REF_FASTA"); MN=${MN%.gz}; MN=${MN%.*}; MK=${MEGANE_KMERS:-${G}/reference/megane/${MN}.mk}
case "$MK" in /*) ;; *) MK="${G}/${MK}" ;; esac
if [[ ",${T// /}," == *",mei,"* ]]; then plan "50 Mobile element insertions" mei "$(need "$MK" "${MK%.mk}.mi")" \
  && NF+=(--megane_kmers "$MK") || true; else KNOWN+=" mei"; fi
# Step 51 (mosaic chromosomal alterations, MoChA) is opt-in and listed only when TOOLS names it; it reads the VCF.
MD=${MOCHA_DATA:-${G}/reference/mocha-${MOCHA_PANEL_VERSION}}
if [[ ",${T// /}," == *",mocha,"* ]]; then plan "51 Mosaic alterations (MoChA)" mocha "$(need "${MD}/DONE")" \
  && NF+=(--mocha_data "$MD") || true; else KNOWN+=" mocha"; fi
# Step 53 (a second opinion at hard polymorphic genes, Locityper) is opt-in and listed only when TOOLS names it; it reads
# the BAM and the database setup.sh --locityper-data builds (DONE is written last). LOCITYPER_BG_REGION picks preproc's region.
LD=${LOCITYPER_DATA:-${G}/reference/locityper-${LOCITYPER_PANEL_VERSION}}
case "$LD" in /*) ;; *) LD="${G}/${LD}" ;; esac
if [[ ",${T// /}," == *",locityper,"* ]]; then plan "53 Hard loci (Locityper)" locityper "$(need "${LD}/DONE")" \
  && NF+=(--locityper_data "$LD") && { [ -z "${LOCITYPER_BG_REGION:-}" ] || NF+=(--locityper_bg_region "$LOCITYPER_BG_REGION"); } || true; else KNOWN+=" locityper"; fi
for t in ${T//,/ }; do [[ "${KNOWN} " == *" ${t} "* ]] || { echo "ERROR: unknown step '${t}' in TOOLS. Known:${KNOWN}" >&2; exit 2; }; done
# Step 4b (GRIDSS=true) runs after the pipeline, and GRIDSS needs the classic BWA index beside the reference, which
# setup.sh builds only when asked (--bwa-index): check it now, so the run stops here and not after hours of pipeline.
if [ -n "$EV" ] && [ -n "$NOBAM" ]; then for e in amb ann bwt pac sa; do [ -f "${REF_FASTA}.${e}" ] || {
  EVMISS+=("04b GRIDSS (GRIDSS=true): classic BWA index not installed: ${REF_FASTA#"$G"/}.${e}; install: ./scripts/setup.sh --bwa-index (docs/04b-gridss.md)"); break; }; done; fi
if [ "${#EVMISS[@]}" -gt 0 ]; then
  { echo "ERROR: EVERYTHING=true runs every optional step, and ${#EVMISS[@]} cannot run (Nextflow did not start):"; printf '  %s\n' "${EVMISS[@]}"
    echo "Install what is missing, or run without EVERYTHING=true to skip them."; } >&2
  # Nothing ran: the last run's status stays as it was (or there is none), and no run-finished event goes out.
  exit 2
fi
arg --cytoband "$(data_file cytoband || true)"; ! GEX=$(data_file gencode_exons) || NF+=(--gencode_exons "$GEX"); arg --delly_exclude "$(data_file delly_exclude || true)"; arg --manta_call_regions "${MANTA_CALL_REGIONS:-}"
# Step 20's annotation of the chrM calls (MITO_VARIANTS_ANNOTATE): ClinVar with its index, and gnomAD's chrM sites.
MC="${G}/clinvar/clinvar_chr.vcf.gz"; if [ -s "$MC" ] && [ -s "${MC}.tbi" ]; then NF+=(--mito_clinvar "$MC"); fi; arg --gnomad_mito "${G}/gnomad_mito/${GNOMAD_MITO_URL##*/}"
# Step 11's allele-frequency panel (ROH), with its .tbi: without both, bcftools roh uses 0.4 at every site.
RAF="${G}/roh_af/${ROH_AF_PANEL_URL##*/}"
ROH_LOCK_DIR=""
ROH_OVERRIDE=false
for a in "${NFO[@]}"; do
  case "$a" in --roh_af_panel|--roh_af_panel=*) ROH_OVERRIDE=true ;; esac
done
if [[ " ${SEL[*]} " == *" roh "* ]] && ! "$ROH_OVERRIDE" && [ -d "${RAF%/*}" ]; then
  exec 9<"${RAF%/*}"
  og_setup lock-roh "${RAF%/*}" <&9 >&2
  if [ -s "$RAF" ] && [ -s "${RAF}.tbi" ]; then
    ROH_LOCK_DIR=$(cd "${RAF%/*}" && pwd -P)
    NF+=(--roh_af_panel "$RAF")
  else
    exec 9<&-
  fi
fi
[ -z "$REGIONS" ] || NF+=(--intervals "$REGIONS")
# The CPUs and RAM the tasks get: the host's, or the container engine's when docker info reports less. Docker Desktop
# and colima run the containers in a VM, often smaller than the host; Nextflow books the host's RAM by default, and
# a task the VM cannot hold is killed (exit 137). Then the default caps are the engine's, and executor.config sets the
# pool Nextflow fills to it, so a task waits for room instead. Each executor setting in a later -c of the user's wins.
NC=$(getconf _NPROCESSORS_ONLN) EM="" EC="" EXC="${S}/nextflow/executor.config" EX=""
M=$(awk '/^MemTotal:/ {print int($2 / 1048576)}' /proc/meminfo 2>/dev/null || echo $(( $(sysctl -n hw.memsize 2>/dev/null || echo 0) / 1073741824 )))
read -r EM EC _ < <(docker info --format '{{.MemTotal}} {{.NCPU}}' 2>/dev/null) || true
if [[ "$EM" =~ ^[0-9]+$ ]] && [ $((EM / 1073741824)) -ge 1 ] && { [ "${M:-0}" -lt 1 ] || [ $((EM / 1073741824)) -lt "$M" ]; }; then M=$((EM / 1073741824)) EX=1; fi
if [[ "$EC" =~ ^[0-9]+$ ]] && [ "$EC" -ge 1 ] && [ "$EC" -lt "$NC" ]; then NC=$EC EX=1; fi
[[ " $* " == *" --max_cpus"* ]] || NF+=(--max_cpus "${USER_THREADS:-$NC}")
[[ " $* " == *" --max_memory"* ]] || [ "${M:-0}" -lt 1 ] || NF+=(--max_memory "${M}.GB")
if [ -n "$EX" ]; then
  # The pool never goes below a cap the user set (THREADS, --max_cpus, --max_memory): Nextflow refuses a task that asks
  # for more than the pool. A cap it cannot read (not whole CPUs, not whole GB) leaves that line out, as on the host.
  XC=$NC XM=$M UC=${USER_THREADS:-} UM="" prev="" GB_RE='^([0-9]+)[[:space:]]*\.?[[:space:]]*[Gg][Bb]?$'
  for a in "$@"; do
    case "$prev" in --max_cpus) UC=$a ;; --max_memory) UM=$a ;; esac
    case "$a" in --max_cpus=*) UC=${a#*=} ;; --max_memory=*) UM=${a#*=} ;; esac; prev=$a
  done
  if [ -n "$UC" ]; then if [[ "$UC" =~ ^[0-9]+$ ]]; then [ "$UC" -le "$XC" ] || XC=$UC; else XC=""; fi; fi
  if [ -n "$UM" ]; then if [[ "$UM" =~ $GB_RE ]]; then [ "${BASH_REMATCH[1]}" -le "${XM:-0}" ] || XM=${BASH_REMATCH[1]}; else XM=""; fi; fi
  { printf 'executor {\n'; [ -z "$XC" ] || printf '    cpus   = %s\n' "$XC"; [ "${XM:-0}" -lt 1 ] || printf "    memory = '%s GB'\n" "$XM"; printf '}\n'; } > "$EXC"
  XCS="${XC} CPUs" XMS="${XM} GB"; [ -n "$XC" ] || XCS="the host's CPUs"; [ "${XM:-0}" -ge 1 ] || XMS="the host's RAM"
  NF+=(-c "$EXC"); echo "[Resources] the container engine has less than this host: Nextflow books at most ${XCS} and ${XMS} (${EXC})"
  [ "$XC" = "$NC" ] && [ "$XM" = "$M" ] || echo "[Resources] the pool follows a task cap you set above the engine's ${NC} CPUs and ${M} GB, or one not in whole CPUs or GB: a task can then be killed inside the engine (exit 137)"
else rm -f "$EXC"; fi
# Publish the BAM and the CRAM by hard link when it is sure to work: the BAM is then stored once, not twice. Every other
# result is a copy: many steps run by hand write over their results, and through a link that changes the task's file in
# work/, which -resume would then take for the pipeline's own. Steps 02, 02a, 02b and 34 put a new BAM or CRAM in place.
# Nextflow does not fall back to a copy when a link fails; the run stops. So a link from work/ to the folder of the BAM is
# tried first. Linux by default lets a normal user link only their own files (fs.protected_hardlinks is 1): then
# bam_can_link must hold too, unless you are root.
# The probe only sees the default work/: with -w, -work-dir, NXF_WORK, or a -c/-config that may set workDir, keep the copy.
# A -params-file may set either publish mode, and Nextflow puts a -- option above it: with one, add nothing.
#
# bam_can_link FOLDER: true when a file that a task writes in work/ is yours and can be linked into FOLDER. It is false on
# any doubt: an engine that maps users to other accounts (rootless Docker), a BAM or CRAM of somebody else in work/ from
# an earlier run, or a Nextflow config of yours, which can move work/ or change the user of the tasks.
bam_can_link() (
  w="${S}/nextflow/work" to=$1; shift
  [ -z "${NXF_CONFIG_FILE:-}" ] && [ ! -e "${NXF_HOME:-${HOME:-}/.nextflow}/config" ] \
    && [ ! -e "${S}/nextflow/nextflow.config" ] && [[ " $* " != *" -C "* ]] || exit 1
  other=$(find "$w" -type f "(" -name '*.bam' -o -name '*.cram' ")" ! -user "$(id -u)" -print -quit 2>/dev/null) && [ -z "$other" ] || exit 1
  p=$(mktemp -d "${w}/.pgp-link-probe.XXXXXX") || exit 1
  trap 'rm -rf "$p"' EXIT
  CONTAINER_ENGINE=docker
  run_in "$OG_IMAGE" sh -c ": > '/genome/${SAMPLE}/nextflow/work/${p##*/}/bam'" >/dev/null 2>&1 || exit 1
  ln "${p}/bam" "${to}/.pgp-link-probe.$$" 2>/dev/null || exit 1
  rm -f "${to}/.pgp-link-probe.$$"
)
if [[ " $* " != *" --publish_dir_mode"* && " $* " != *" --publish_bam_mode"* && " $* " != *" -w "* && " $* " != *" -work-dir"* && " $* " != *" -c "* \
   && " $* " != *" -config "* && " $* " != *" -params-file "* ]] && [ -z "${NXF_WORK:-}" ]; then
  LP="${S}/nextflow/work/.pgp-link-probe.$$" BAM_TO="${NF_OUTDIR%/}/${SAMPLE}/aligned"
  while [ ! -d "$BAM_TO" ]; do BAM_TO=${BAM_TO%/*}; BAM_TO=${BAM_TO:-/}; done   # not made yet: the folder it will be in
  mkdir -p "${S}/nextflow/work" && : > "$LP" && ln "$LP" "${BAM_TO}/.pgp-link-probe.$$" 2>/dev/null && rm -f "${BAM_TO}/.pgp-link-probe.$$" \
    && { [ "$(id -u)" -eq 0 ] || [ "$(cat /proc/sys/fs/protected_hardlinks 2>/dev/null)" = 0 ] || bam_can_link "$BAM_TO" "$@"; } \
    && NF+=(--publish_bam_mode link)
  rm -f "$LP"
fi
for v in cram_ref cram_refget realign_trim; do
  if [[ -n ${alignment_options[$v]+x} ]]; then NF+=("--$v" "${alignment_options[$v]}"); fi
done
if on SKIP_TRIM; then NF+=(--skip_trim true); fi
# DV_GPU=1: the check pulls the GPU image and stops here (exit 2) when Docker cannot give it a GPU, not hours into the
# run. Nextflow (26.10 or newer) gives each DeepVariant task one GPU of CUDA_VISIBLE_DEVICES, so two samples never share one.
# A row with a VCF (fv) reuses it: DeepVariant does not run, so there is nothing to check.
if on DV_GPU && [ -n "$fv" ]; then
  echo "[GPU] DV_GPU=1: DeepVariant does not run (the VCF is reused), so no GPU is needed."
elif on DV_GPU; then
  echo "[GPU] DeepVariant's call_variants runs on the GPU (DV_GPU=1):"
  require_nvidia_gpu "$DEEPVARIANT_GPU_IMAGE"
  NF+=(--deepvariant_gpu true)
  export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-$NVIDIA_GPU_INDICES}
  echo "  CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES}"
fi
for v in TIDDIT:04a-tiddit GRIDSS:04b-gridss IMPUTATION:14-imputation-prep SOMATIC:29-mutect2-somatic; do if on "${v%%:*}"; then OPTIN+=("${v#*:}.sh"); fi; done
for c in ${C//,/ }; do OPTIN+=("$(cd "$SCRIPT_DIR" && compgen -G "03[a-d]-${c}*.sh")") || { echo "ERROR: unknown caller '${c}' in EXTRA_CALLERS (gatk, freebayes, strelka2, octopus)" >&2; exit 2; }; done
# A caller without a BAM writes no VCF (it is skipped below). A run from FASTQ makes the BAM first; with INPUT=vcf the
# callers still read a BAM that is there.
CALLERS_RUN=""; if [ -n "$NOBAM" ] || [ -e "$B" ]; then CALLERS_RUN=1; fi
if ! on BENCHMARK; then :; elif [ -n "$C" ] && [ -n "$CALLERS_RUN" ] || compgen -G "${S}/vcf_*/${SAMPLE}.vcf.gz" >/dev/null || [ -f "${S}/vcf_strelka2/results/variants/variants.vcf.gz" ]; then OPTIN+=(benchmark-variants.sh)
else echo "  benchmark-variants skipped (only one caller VCF$(if [ -n "$CALLERS_RUN" ]; then echo ': set EXTRA_CALLERS, or run a 03a-03d script first'; elif [ -n "$C" ]; then echo ': EXTRA_CALLERS need a BAM'; fi))"; fi
[ -z "${MAX_JOBS:-}" ] || echo "NOTE: MAX_JOBS is no longer read. --max_cpus (THREADS) and --max_memory cap each task; Nextflow fills the machine's CPUs and RAM."
[ -z "${ANCESTRY:-}" ] || echo "NOTE: ANCESTRY is no longer read: step 26 runs in the pipeline whenever the ancestry panel is installed (setup.sh --ancestry-panel)."
export NXF_VER=${NXF_VER:-$NEXTFLOW_VERSION}
# The live site (docs/live-site.md). Nextflow's weblog is the nf-weblog plugin, which Nextflow 26.10 loads only when
# a config names it, so the block lives in a config of this run's own, passed only when OWNGENOME_LIVE_URL is set: a run
# without it neither downloads the plugin nor warns about an unknown weblog scope. The pin is NF_WEBLOG_PLUGIN in versions.env.
if [ -n "${OWNGENOME_LIVE_URL:-}" ]; then
  export OWNGENOME_LIVE_URL OWNGENOME_LIVE_RUN=$SAMPLE
  # The weblog sends the token as its HTTP Basic password, read by Nextflow from OWNGENOME_LIVE_TOKEN as it starts: the
  # config and the plugin's log line (which names its URL) hold no token.
  LC="${S}/nextflow/live.config" BT=""
  [ -z "${OWNGENOME_LIVE_TOKEN:-}" ] || BT="    basicToken = \"og:\${env('OWNGENOME_LIVE_TOKEN')}\""$'\n'
  rm -f "$LC"
  (umask 077; printf "plugins {\n    id '%s'\n}\nweblog {\n    enabled = true\n    url     = '%s'\n%s}\n" "$NF_WEBLOG_PLUGIN" \
    "${OWNGENOME_LIVE_URL}/ingest/${SAMPLE}" "$BT" > "$LC")
  unset LC BT
  NF+=(-c "${S}/nextflow/live.config")
  echo "Live site: messages go to ${OWNGENOME_LIVE_URL}/ingest/${SAMPLE} (${NF_WEBLOG_PLUGIN}, downloaded by Nextflow on first use)"
  # The address the browser opens (the site's own, not the ingest port), when the launcher knows it.
  [ -z "${OWNGENOME_LIVE_PAGE_URL:-}" ] || echo "Live site: this run's page is ${OWNGENOME_LIVE_PAGE_URL%/}/runs/${SAMPLE}/"
else
  rm -f "${S}/nextflow/live.config"
fi
live_step() { live_post "$SAMPLE" "{\"event\":\"pgp_step\",\"step\":\"$1\",\"state\":\"$2\",\"utcTime\":\"$(date -u +%Y-%m-%dT%H:%M:%SZ)\",\"runId\":\"$OWNGENOME_RUN_ID\"}"; }
echo "[Nextflow ${NXF_VER}] launch directory ${S}/nextflow: .nextflow.log, and every task's files under work/"
# Stage both opt-in writes before replacing either preference. Publish to the
# primary sample last and restore the output copy if that final write fails.
commit_secondary_findings_opt_in() {
  local primary_dir output_dir LC_ALL=C
  mkdir -p "$SF_DIR" || return 1
  primary_dir=$(cd "$S" && pwd -P) || return 1
  output_dir=$(cd "$SF_DIR" && pwd -P) || return 1
  # Another launcher can use the same two directories in reverse order.
  if [ "$primary_dir" -ef "$output_dir" ]; then
    with_secondary_findings_lock "$primary_dir" write_secondary_findings_opt_in
  elif [[ "$primary_dir" < "$output_dir" ]]; then
    with_secondary_findings_lock "$primary_dir" with_secondary_findings_lock "$output_dir" write_secondary_findings_opt_in
  else
    with_secondary_findings_lock "$output_dir" with_secondary_findings_lock "$primary_dir" write_secondary_findings_opt_in
  fi
}

# shellcheck disable=SC2329  # callback under the preference locks
write_secondary_findings_opt_in() (
  local name=.owngenome-secondary-findings primary custom="" previous=false primary_rev output_rev
  primary_rev=$(secondary_findings_revision "$S") || return 1
  output_rev=$(secondary_findings_revision "$SF_DIR") || return 1
  # A replacement with the same bytes can still be a newer opt-out.
  if [ "$primary_rev" != "$SF_PRIMARY_REV" ] || [ "$output_rev" != "$SF_OUTDIR_REV" ]; then
    return 3
  fi
  primary=$(mktemp -d "$S/$name.XXXXXXXX") || return 1
  trap 'rm -rf "$primary"; [ -z "$custom" ] || rm -rf "$custom"' EXIT
  printf 'true\n' > "$primary/next" && chmod 644 "$primary/next" || return 1
  if [ ! "$SF_DIR" -ef "$S" ]; then
    custom=$(mktemp -d "$SF_DIR/$name.XXXXXXXX") || return 1
    if [[ -e "$SF_DIR/$name" || -L "$SF_DIR/$name" ]]; then
      [ -f "$SF_DIR/$name" ] && cp -pP "$SF_DIR/$name" "$custom/previous" || return 1
      previous=true
    fi
    printf 'true\n' > "$custom/next" && chmod 644 "$custom/next" || return 1
  fi
  [ ! -d "$S/$name" ] || return 1
  if [ -n "$custom" ]; then
    mv -f "$custom/next" "$SF_DIR/$name" || return 1
  fi
  if ! mv -f "$primary/next" "$S/$name"; then
    if [ -n "$custom" ]; then
      if "$previous"; then
        mv -f "$custom/previous" "$SF_DIR/$name" || echo "ERROR: Cannot restore $SF_DIR/$name" >&2
      else
        rm -f "$SF_DIR/$name" || echo "ERROR: Cannot remove $SF_DIR/$name" >&2
      fi
    fi
    return 1
  fi
)
OWNGENOME_RUN_ID=$(od -An -N16 -tx1 /dev/urandom | tr -d '[:space:]')
export OWNGENOME_RUN_ID
# The folder in another --outdir is this run's from here on, or the run stops with nothing changed.
RUN_ALL_CLAIM="$NF_OUTDIR/$SAMPLE/.owngenome-open-run"
open_run_claim "$S" "$OWNGENOME_RUN_ID" "$NF_OUTDIR" || exit 1
# The manifest names the databases and images this run uses. It is written only now, after every check that can stop
# the run (input, TOOLS, DV_GPU's GPU): a run stopped by one keeps the last run's manifest beside its results and status,
# so og recheck still sees a newer installed release (ClinVar) as pending.
write_run_manifest || echo "WARNING: could not write ${S}/run_manifest.tsv"
# Every step that will run, before it starts: 'planned' until its result row (og run state shows the run as it goes).
for n in "${RUNS[@]}" "${OPTIN[@]}"; do n=${n%%-*}; [[ "$n" != [0-9]* ]] || printf 'step\t%s\tplanned\n' "$n" >> "$STATUS"; done
bash "$SCRIPT_DIR/publish-run.sh" start "$S" "$OWNGENOME_RUN_ID"
RUN_ALL_STARTED=true
# Nextflow can overwrite linked attachments in a custom output directory.
# Retire its previous report before the driver can publish any new files.
if [ ! "$SF_DIR" -ef "$S" ]; then
  mkdir -p "$SF_DIR"
  bash "$SCRIPT_DIR/publish-run.sh" start "$SF_DIR" "$OWNGENOME_RUN_ID"
  CUSTOM_PUBLICATION=$SF_DIR
fi
publish_progress
ROUTE_FILE="$S/nextflow/alignment-route.tsv"
rm -f "$ROUTE_FILE"
FT="${S}/nextflow/failed_tasks.tsv" PT="${S}/nextflow/process_status.tsv"; rm -f "$FT" "$PT"  # main.nf writes both as the run ends
# An earlier run's OwnHealth file goes before any result changes, so a run cut short never leaves it beside new results.
rm -f "${S}/facts/${SAMPLE}_genome_facts.json"
# nflog_id FILE: the log's inode, size and mtime (GNU stat, else BSD stat), empty with no file. Nextflow moves the
# last run's log to .nextflow.log.1 and starts a new file, so a log whose identity changed is this run's. Comparing
# mtimes instead ties when the log is written in the same clock tick as a marker.
nflog_id() { stat -c '%i %s %Y' "$1" 2>/dev/null || stat -f '%i %z %m' "$1" 2>/dev/null || true; }
# A copied result has its work file's mode. New tasks set it (nextflow.config); a cached task of an earlier version does not. Links are skipped: the file behind one can be yours.
# Only this user's files in the folders of tasks are changed (two hex characters, then 30, with Nextflow's script inside): -w can be a folder with other files in it.
# A task's file that an earlier run published by link is one file with
# the result, and Nextflow does not publish it again over itself: a step run by hand that writes over the result would
# change work/ too. So the task's file is replaced by a private copy, whatever its rights, with the same time: -resume still
# knows it and the other link keeps its rights. An aligned BAM or CRAM in the results gets no copy (Nextflow does not
# publish it again while size and time are the same) and is never changed, because it can be your own file: a warning says
# how to close it when others can read it.
mode=$(publish_mode ${NF[@]+"${NF[@]}"} ${NFO[@]+"${NFO[@]}"})
inode() { stat -c '%d:%i' "$1" 2>/dev/null || stat -f '%d:%i' "$1" 2>/dev/null || true; }
if [[ "$mode" != *link ]]; then
  declare -A linked=() whole=()   # this user's results with a second name, by inode
  for r in "$S" "$SF_DIR"; do
    for p in "$r"/*; do
      [ "${p##*/}" != nextflow ] || continue
      while IFS= read -r -d '' f; do
        i=$(inode "$f"); [ -n "$i" ] || continue
        case "$f" in "$r"/aligned/*.bam|"$r"/aligned/*.cram) whole[$i]=$f ;; *) linked[$i]=1 ;; esac
      done < <(find -H "$p" -type f -links +1 -user "$(id -u)" -print0 2>/dev/null)
    done
  done
  for d in "$WD"/[0-9a-f][0-9a-f]/*/; do
    d=${d%/}; [[ "${d##*/}" =~ ^[0-9a-f]{30}$ && ! -L "$d" && ! -L "${d%/*}" && -f "${d}/.command.run" ]] || continue
    find "$d" -user "$(id -u)" "(" -type d -o -type f -links 1 ")" -exec chmod go-rwx {} + 2>/dev/null || true
    [ $((${#linked[@]} + ${#whole[@]})) -gt 0 ] || continue
    while IFS= read -r -d '' f; do
      i=$(inode "$f"); [ -n "$i" ] || continue
      if [ -n "${whole[$i]+x}" ]; then
        [ -z "${whole[$i]}" ] || [ -z "$(find "$f" "(" -perm -040 -o -perm -004 ")")" ] || printf 'WARNING: the rights of %s let other users read it. Nothing was changed. To close it: chmod go-rwx %q\n' "${whole[$i]}" "${whole[$i]}" >&2
        whole[$i]=""; continue
      fi
      [ -n "${linked[$i]:-}" ] || continue
      t=""
      { t=$(mktemp "${d}/.private-copy.XXXXXXXX") && cp -p "$f" "$t" && chmod go-rwx "$t" && mv -f "$t" "$f"; } \
        || { [ -z "$t" ] || rm -f "$t"; echo "WARNING: could not make a private copy of ${f}: its result stays one file with it, with the rights it has now" >&2; }
    done < <(find "$d" -user "$(id -u)" -type f -links +1 -print0 2>/dev/null)
  done
fi
# -ansi-log false: Nextflow is in the background of the terminal (run_nextflow gives it its own process group). Its
# coloured display changes the terminal's settings, and the kernel stops a background process that does so: no task starts.
# Until the driver logs its resolved --max_time, use the default task time plus the margin.
# What the run reads is stamped before it starts, and what it makes after it ended. The record then names the files the
# calls are from, also when one was replaced in between.
RUN_READS=(r1 r2) RUN_MAKES=()
if [ -n "$f1" ]; then RUN_MAKES+=(bam); else RUN_READS+=("${kind,,}"); fi
if [ -n "$fv" ]; then RUN_READS+=(vcf); else RUN_MAKES+=(vcf); fi
[ -z "$NOBAM" ] || [ -n "$CALLED_NOW" ] || CALLED_NOW=$(called_from "${RUN_READS[@]}") || CALLED_NOW=""
if [[ -z $fv && $G -ef $NF_OUTDIR ]]; then
  if [ -n "$PROOF_CAPTURE_BED" ] && [[ -s $PROOF_CAPTURE_BED && -f $PROOF_CAPTURE_BED && -r $PROOF_CAPTURE_BED ]]; then
    PRE_CAPTURE_BED_SHA=$(_digest sha256 "$PROOF_CAPTURE_BED" 2>/dev/null) || PRE_CAPTURE_BED_SHA=""
  fi
  if [ -n "$PROOF_PAR_BED" ] && [[ -s $PROOF_PAR_BED && -f $PROOF_PAR_BED && ! -L $PROOF_PAR_BED && -r $PROOF_PAR_BED ]]; then
    PRE_PAR_BED_SHA=$(_digest sha256 "$PROOF_PAR_BED" 2>/dev/null) || PRE_PAR_BED_SHA=""
  fi
fi
rc=0 NFLOG="${S}/nextflow/.nextflow.log"; NFLOG_BEFORE=$(nflog_id "$NFLOG")
# Without the BAM these steps would write over fuller files of an earlier run.
set_aside_steps "$LAST_RUN" ${LESS_STEPS[@]+"${LESS_STEPS[@]}"} || exit 1
# From here a run that is cut off can leave half-written files, and the record says so to the next one.
open_run_begin "$S" "$OWNGENOME_RUN_ID" "$NF_OUTDIR" || { echo "ERROR: Cannot write the record of this run in $S/nextflow" >&2; exit 1; }
RUN_ALL_CLAIM=""
OWNGENOME_ROH_LOCK_DIR="$ROH_LOCK_DIR" OWNGENOME_DEFER_SECONDARY_FINDINGS=true run_nextflow "${S}/nextflow" "$((172800 + STALL_GRACE_SECONDS))" "$NF_OUTDIR" "$SAMPLE" "$STALL_GRACE_SECONDS" run "${PGP_ROOT}/main.nf" -ansi-log false -profile docker "${resume[@]}" -w "$WD" --input "$SHEET" --reference "$REF_FASTA" \
  --outdir "$G" --tools "$(IFS=,; echo "${SEL[*]}")" "${NF[@]}" ${NFO[@]+"${NFO[@]}"} || rc=$?
for n in ${ASIDE_STEPS[@]+"${ASIDE_STEPS[@]}"}; do if put_back "$n"; then echo "NOTE: step ${n} wrote nothing, so its files of the earlier run are back in place."; ASIDE_UNSURE="${ASIDE_UNSURE/ $n/}"; fi; done
if [ -n "$ROH_LOCK_DIR" ]; then exec 9<&-; fi
# Nextflow has ended, and run_nextflow marked the outputs if they are incomplete. Without that mark the record stays.
if ! "$NEXTFLOW_OUTPUTS_UNSAFE" || [ -e "$sentinel" ]; then open_run_end "$S"; fi
# A route belongs to this launch only. A pending or incomplete plan must
# remain visible after an abort, even when the reference index was installed.
alignment_route="" route_ok=true handoff="$effective_dir" route_key="" generation="" route_groups=0
read_route() {
  local run id extra
  [ -f "$ROUTE_FILE" ] && [ ! -L "$ROUTE_FILE" ] || return 1
  awk -F '\t' 'NR==1 && $0!="run\tsample\troute\tkey\tgeneration\tbam\tbai\tbam_sha256\tbai_sha256\tgroups" {bad=1}
    NF!=10 {bad=1} END {exit (NR!=2 || bad)}' "$ROUTE_FILE" || return 1
  IFS=$'\t' read -r run id alignment_route route_key generation route_bam route_bai bh ih route_groups extra < <(sed -n '2p' "$ROUTE_FILE") || return 1
  [[ $run == "$OWNGENOME_RUN_ID" && $id == "$SAMPLE" && -z $extra ]] || return 1
  case "$alignment_route" in
    bam) [[ -n $fbi$effective_dir && $decision != recover ]]; return ;;
    private) [[ -n $fb && -z $fbi && $decision != recover ]] || return 1 ;;
    cram) [[ -n $fc && $decision != recover ]] || return 1 ;;
    hit|miss)
      [[ $decision != match && -z $fv && $route_key =~ ^[0-9a-f]{64}$ && $generation =~ ^g\.[[:alnum:]]{8}$ ]] || return 1
      [[ $alignment_route != miss || $route_groups =~ ^[1-9][0-9]*$ ]] || return 1 ;;
    *) return 1 ;;
  esac
  [[ $bh =~ ^[0-9a-f]{64}$ && $ih =~ ^[0-9a-f]{64}$ && $route_bai == "$route_bam.bai" ]]
}
# Serialize space checks with other recoveries writing to this filesystem.
copy_pair() (
  local path=$1 dir=$2 bytes free
  LOCK_NOWAIT=true lock_acquire "$G/.realign-space.lock" || exit 1
  trap 'lock_release "$G/.realign-space.lock"' EXIT
  bytes=$(( $(file_bytes "$path") + $(file_bytes "$path.bai") ))
  (( bytes > 0 )) || exit 1
  free=$(df -Pk "$dir" | awk 'NR==2 {print $4}') || exit 1
  if [[ ! $free =~ ^[0-9]+$ ]] || (( free * 1024 < bytes * 6 / 5 )); then
    echo "ERROR: private alignment needs $((bytes * 6 / 5)) bytes, ${free:-0} KiB available." >&2; exit 1
  fi
  # shellcheck disable=SC2016 # inner bash expands $1
  run_in -v "$path:/source/input.bam:ro" -v "$path.bai:/source/input.bam.bai:ro" -v "$dir:/private" \
    "$SAMTOOLS_IMAGE" bash -euc 'set -C; cat /source/input.bam > "$1"; cat /source/input.bam.bai > "$1.bai"' \
    copy "/private/${SAMPLE}_sorted.bam" || exit 1
)
import_pair() {
  local root=$NF_OUTDIR/$SAMPLE base relative path dest dir x
  case "$alignment_route" in
    hit|miss)
      relative="aligned/realigned/$route_key/$generation"
      [ "$route_bam" = "$relative/${SAMPLE}_sorted.bam" ] || return 1 ;;
    private|cram)
      root=$WD
      base=${route_bam%/*}
      if [ "$alignment_route" = private ]; then
        [[ $route_bam == */private/"${SAMPLE}_sorted.bam" ]] || return 1
        base=${base%/private}
      else
        [[ $route_bam == */"${SAMPLE}_from_cram.bam" ]] || return 1
      fi
      [[ $base =~ ^[0-9a-f]{2}/[0-9a-f]{30}$ ]] || return 1
      route_key=$bh ;;
    *) return 1 ;;
  esac
  [ ! -L "$root" ] && plain_path "$root" "$route_bam" || return 1
  path=$root/$route_bam
  for x in "$path" "$path.bai"; do
    [[ -f $x && -s $x && ! -L $x && ! $x -ef $alignment && ! $x -ef $fbi && ! $x -ef $fci ]] || return 1
  done
  [[ ! $path -ef $path.bai ]] && same_bytes "$path" "$bh" && same_bytes "$path.bai" "$ih" || return 1
  if [ "$root" -ef "$S" ] && [ -n "${relative:-}" ]; then handoff=$relative; return 0; fi
  base="aligned/realigned/$route_key"
  [ ! -L "$S" ] && plain_path "$S" "$base" && mkdir -p "$S/$base" || return 1
  dir=$(mktemp -d "$S/$base/g.XXXXXXXX") || return 1
  dest=$dir/${SAMPLE}_sorted.bam
  if ! {
    if ln "$path" "$dest" 2>/dev/null; then ln "$path.bai" "$dest.bai"; else copy_pair "$path" "$dir"; fi &&
      same_bytes "$dest" "$bh" && same_bytes "$dest.bai" "$ih"
  }; then
    rm -rf "$dir"
    return 1
  fi
  handoff=${dir#"$S"/}
}
if [ -n "$alignment" ]; then
  if [ -e "$ROUTE_FILE" ] || [ "$decision" = recover ] || [ -z "$fbi$effective_dir" ] ||
      awk -F'\t' '$1 ~ /(^|:)(ALIGNMENT_PRECHECK|VERIFY_REALIGN|RECOVER_READS)$/ && $2+$3+$4+$5+$6 {found=1} END {exit !found}' "$PT" 2>/dev/null; then
    read_route || route_ok=false
    if ! "$route_ok" || [[ $alignment_route == hit || $alignment_route == miss || $alignment_route == pending ]]; then
      if [[ -z ${TOOL_OF[02]:-} ]]; then RUNS+=(02); TOOL_OF[02]=alignment; fi
      if "$NEXTFLOW_OUTPUTS_UNSAFE"; then printf 'step\t02\tnot finished\n' >> "$STATUS"; fi
    fi
  fi
fi
if "$NEXTFLOW_OUTPUTS_UNSAFE"; then exit "$rc"; fi
# A step's result is what Nextflow says of its tool's processes in this run. 'failed': a task failed (a report-only
# tool's failure is ignored by the pipeline, which goes on; any other stops it). 'ok': the pipeline ended well, or it
# stopped and process_status.tsv shows every process of the tool with a task that completed or came from the cache
# (-resume: the same inputs and code, so the result is this run's even when its file is older) and none left
# unfinished. 'not finished': the pipeline stopped before that, or says that it ended well while the table shows a part
# of the step unfinished or without a task. Stranger reads ExpansionHunter's calls, so it does not
# run when ExpansionHunter failed. 'ok' also takes a finished or cached task of each process that writes the step's
# result (the producers in assets/steps.tsv). main.nf gives PharmCAT, CPIC and PyPGx no task for a genotyping array VCF
# without --allow_unfiltered true, and the pipeline still ends well, with PyPGx's depth check done from the BAM: then
# steps 07, 27 and 32 are 'skipped', because the reports take the file of an 'ok' step as this run's, and an earlier
# run's medicines would look current. main.nf writes the table as the run ends. A table with one wrong
# row is believed in no row (process_table_whole, lib/common.sh). When it is missing or not whole after a run that ended
# well, nothing shows which tasks ran: every step is then 'not finished' and the run fails.
# tool_of PROCESS: the selected tool the process belongs to, by name: the tool's own (PRS: prs) or the tool's plus _<part>
# (PRS_SUMMARY, CPIC_LOOKUP: cpic). Y_STR is step 45's, Yleaf's three are the other Y_*, the SV merge's SURVIVOR_*, the mito haplogroup's chrM
# extraction and haplocheck are step 12's, T1K's index build, the KIR pass (KIR=true) and OptiType (HLA_QC=true) are step 08's, somalier's and
# VerifyBamID2's are step 33's (sample_qc); indexcov is step 16, minimap2 and its checks are step 02 (alignment). The mtDNA deletions are step 20's, the phase of the
# compound-het pairs and of the SNVs that share a codon are step 31's, PGX_CONSENSUS writes the calls PharmCAT reads, and CYP2D6_DEPTH runs for pypgx or Cyrius.
tool_of() {
  local p=${1##*:} t best=""; p=${p,,}
  case "$p" in y_str) echo y_str; return ;; y_*) echo y_haplogroup; return ;; survivor_*) echo survivor_merge; return ;;
    mito_extract_chrm|haplocheck) echo mito_haplogroup; return ;; t1k_build|kir_build|kir_typing|hla_qc|hla_qc_reads) echo hla_typing; return ;;
    minimap2_index|align_minimap2|cram_to_bam|alignment_precheck|private_bai|probe_cram_ref|fetch_cram_ref|recover_reads|realign_*|bwa_realign_*|finalize_realign|verify_realign|publish_realign) echo alignment; return ;;
    mito_deletions) echo mito_variants; return ;; comphet_phase|codon_phase) echo slivar; return ;; pgx_consensus) echo pharmcat; return ;;
    cyp2d6_depth) if [[ " ${SEL[*]} " == *" pypgx "* ]]; then echo pypgx; else echo cyrius; fi; return ;;
    somalier|somalier_relate|verifybamid2) echo sample_qc; return ;; esac
  for t in "${SEL[@]}" indexcov; do if [[ "$p" == "$t" || "$p" == "${t}_"* ]] && [ "${#t}" -gt "${#best}" ]; then best=$t; fi; done
  echo "${best:-$p}"
}
# The console names a process only when this run's .nextflow.log shows its task failing: "Error executing process >
# 'NAME (tag)'" when it stopped the pipeline, "Process `NAME (tag)` terminated ... -- Error is ignored" when the pipeline
# went on. With no log from this run, failed_tasks.tsv alone names it. STOPPED: the processes that stopped the pipeline.
# A pipeline that failed with none (an error outside every task, such as a file it could not write) is not blamed on a
# step that was only skipped: the closing message quotes the log's first ERROR instead.
NFLOG_NEW=false NFLOG_AFTER=$(nflog_id "$NFLOG"); [ -z "$NFLOG_AFTER" ] || [ "$NFLOG_AFTER" = "$NFLOG_BEFORE" ] || NFLOG_NEW=true
log_shows_failed() {  # log_shows_failed PROCESS STATUS
  "$NFLOG_NEW" || return 0
  awk -v p="$1" -v st="$2" 'st == "failed" && (index($0, "Error executing process > \047" p "\047") || index($0, "Error executing process > \047" p " (")) ||
    st != "failed" && index($0, " -- Error is ignored") && (index($0, "`" p "`") || index($0, "`" p " (")) {f = 1; exit} END {exit !f}' "$NFLOG"
}
declare -A BAD=() OPEN=() LEFT=() MADE=() PRODUCERS=(); failed=0 STOPPED=() TABLE=false
while IFS=$'\t' read -r p st; do
  [ "$p" != process ] && [ -n "$p" ] || continue
  t=$(tool_of "$p") named=false; ! log_shows_failed "$p" "$st" || named=true
  [ "$st" != failed ] || ! "$named" || STOPPED+=("${p##*:}")
  p=${p##*:}
  [[ " ${SEL[*]} " == *" ${t} "* ]] || { ! "$named" || echo "  ${p}: ${st}" >&2; continue; }
  BAD[$t]=1 failed=1 rest=$(IFS=,; echo "${SEL[*]}"); rest=",${rest},"; rest=${rest/,${t},/,}; rest=${rest#,}
  "$named" || continue
  if [ "$st" = ignored ] && [ "$rc" -ne 0 ]; then
    echo "  ${t} (${p}) failed, skipped: the pipeline went on without it. See ${NFLOG}." >&2
  else
    echo "  ${t} (${p}) failed$([ "$st" != ignored ] || echo ', skipped'): see ${NFLOG}. To run without it: TOOLS=${rest%,}" >&2
  fi
done < <(cat "$FT" 2>/dev/null)
# A process with no task had not started, except haplocheck without step 20's Mutect2 calls and those in IDLE_PROCESSES
# (lib/common.sh), where pipeline_results_whole reads the same table without this script: change both. LEFT: a task was
# left unfinished. A failure that
# only this table shows (failed_tasks.tsv is missing, or names no selected tool) is named here.
AGAIN="Run the same command again."; [ -n "$recovery" ] || AGAIN="Run the same command again: -resume keeps what is done."
NF_IDLE_PROCESSES=$(pipeline_idle_processes)
MITO_ROW=$(awk -F'\t' '$1 ~ /(^|:)MITO_VARIANTS$/ && $2 + $3 > 0' "$PT" 2>/dev/null) || MITO_ROW=""
while IFS=$'\t' read -r p st; do
  t=$(tool_of "$p"); case "$st" in
    bad) [ -n "${BAD[$t]:-}" ] || [ "$rc" -ne 0 ] || echo "ERROR: the pipeline ended well, but ${PT} shows a failed task of ${p##*:}. See ${NFLOG}. ${AGAIN}" >&2
      BAD[$t]=1 failed=1 ;;
    fin) ;; open) OPEN[$t]=1 LEFT[$t]=1 ;;
    *) [[ "$NF_IDLE_PROCESSES" == *" ${p##*:} "* ]] || [[ "${p##*:}" == HAPLOCHECK && ( " ${SEL[*]} " != *" mito_variants "* || -n "${BAD[mito_variants]:-}" || -z "$MITO_ROW" ) ]] || OPEN[$t]=1 ;; esac
  TABLE=true; [ "$st" != fin ] || MADE[${p##*:}]=1
done < <(! process_table_whole "$PT" || awk -F'\t' 'NR > 1 {print $1 "\t" ($4 + $5 > 0 ? "bad" : $6 > 0 ? "open" : $2 + $3 > 0 ? "fin" : "none")}' "$PT")
while IFS=$'\t' read -r n p; do PRODUCERS[$n]=$p; done < <(awk -F'\t' '/^#/ {next} !c {for (i = 1; i <= NF; i++) if ($i == "producers") c = i; next} {print $1 "\t" $c}' "${PGP_ROOT}/assets/steps.tsv")
# RUNS includes 02 only when this run aligns reads and 03 only when it calls variants, so with no task they are not skipped.
# Other inputs reuse those files, so the shared table leaves their producers empty.
PRODUCERS[02]=ALIGN_MINIMAP2
PRODUCERS[03]=DEEPVARIANT
# ALIGN_MINIMAP2 and its index are idle for recovered reads. Count the
# shards, including cached tasks. An empty or aborted publication never passes.
ext_config_refused=false
if [ -n "$alignment" ] && { [ -n "$alignment_route" ] || ! "$route_ok"; }; then
  case "$alignment_route" in
    hit) PRODUCERS[02]=ALIGNMENT_PRECHECK,VERIFY_REALIGN ;;
    miss) PRODUCERS[02]=ALIGNMENT_PRECHECK,RECOVER_READS,REALIGN_RG,FINALIZE_REALIGN,VERIFY_REALIGN,PUBLISH_REALIGN ;;
  esac
  if [[ $alignment_route == hit || $alignment_route == miss || $alignment_route == pending ]]; then
    [ -n "${LEFT[alignment]:-}" ] || unset 'OPEN[alignment]'
    if [ "$alignment_route" = miss ] && ! awk -F'\t' -v n="$route_groups" '$1 ~ /(^|:)REALIGN_RG$/ {sum+=$2+$3} END {exit !(n>0 && sum==n)}' "$PT"; then route_ok=false; fi
  fi
  if [ "$rc" -eq 0 ] && [ -z "${MADE[ALIGNMENT_PRECHECK]:-}" ]; then route_ok=false; fi
  if [ "$rc" -eq 0 ] && "$route_ok" && [ "$alignment_route" != bam ]; then
    if [[ ( $alignment_route == hit || $alignment_route == miss ) && -n $EXT_CONFIG_FLAG ]]; then
      echo "ERROR: ${EXT_CONFIG_FLAG} cannot be used with automatic alignment recovery. ${EXT_CONFIG_FIX}" >&2
      if [ "$G" -ef "$NF_OUTDIR" ]; then rm -f "$CALL_PROOF"; fi
      OPEN[alignment]=1 failed=1 OPTIN=()
      ext_config_refused=true
    else
      case "$alignment_route" in
        cram) [ -n "${MADE[CRAM_TO_BAM]:-}" ] || route_ok=false ;;
        private) [ -n "${MADE[PRIVATE_BAI]:-}" ] || route_ok=false ;;
      esac
      import_pair || route_ok=false
    fi
  fi
  if ! "$route_ok"; then
    echo 'ERROR: missing, stale or incomplete alignment route. Cannot use the original alignment for follow-up calls.' >&2
    OPEN[alignment]=1 failed=1 OPTIN=()
  fi
fi
if [ "$rc" -eq 0 ] && ! "$TABLE"; then
  failed=1
  echo "ERROR: the pipeline ended well, but ${PT} is missing or not whole, so nothing shows which steps ran. They count as not finished, and the reports take their files as an earlier run's. See ${NFLOG}. ${AGAIN}" >&2
fi
# made STEP: each process that writes the step's result had a task that finished or came from the cache. 2: none had.
made() {
  local p n=0 want=0; for p in ${PRODUCERS[$1]//,/ }; do want=$((want + 1)); [ -z "${MADE[$p]:-}" ] || n=$((n + 1)); done
  [ "$n" -gt 0 ] || return 2
  [ "$n" -eq "$want" ]
}
step02=""
for n in "${RUNS[@]}"; do
  t=${TOOL_OF[$n]:-indexcov}; [ "$t" != ancestry ] || t="prs"  # step 26 is computed inside the PRS run
  r="not finished" part=0; made "$n" || part=$?
  if [ "$part" -eq 0 ] && [ -z "${OPEN[$t]:-}" ]; then r=ok
  elif [ "$part" -eq 2 ] && [ "$rc" -eq 0 ] && "$TABLE" && [ -z "${LEFT[$t]:-}" ] && [[ "$n" != 0[23] || -z "${OPEN[$t]:-}" ]]; then
    r="skipped (no task ran)"
    if [ "$n" = 02 ] && [ -n "$alignment" ]; then r="not finished"; fi
    case "$n" in 07|27|32) if "$NFLOG_NEW" && grep -qF ' is a genotyping array VCF (' "$NFLOG"; then r="skipped (genotyping array VCF: runs only with --allow_unfiltered true)"; fi ;; esac
  fi
  [ -z "${BAD[$t]:-}" ] || r=failed
  if [ "$r" = "not finished" ] && [ "$rc" -eq 0 ] && "$TABLE"; then
    failed=1
    # A refused flag has its own error, and the same command would be refused again.
    [ "$n" = 02 ] && "$ext_config_refused" ||
      echo "ERROR: the pipeline ended well, but ${PT} shows a part of step ${n} that did not finish. The step counts as not finished. ${AGAIN}" >&2
  fi
  [ "$t" != stranger ] || [ -z "${BAD[expansion_hunter]:-}" ] || r="skipped (expansion_hunter failed)"
  printf 'step\t%s\t%s\n' "$n" "$r" >> "$STATUS"
  [ "$n" != 02 ] || step02=$r
done
# The follow-up scripts read the alignment, and an earlier run's BAM can still be there. So they wait for a whole step 02,
# from reads too. Another step that failed does not stop them.
if [ -n "${TOOL_OF[02]:-}" ] && [ "$step02" != ok ]; then OPTIN=(); fi
# An incomplete mark goes only now, when each step's processes are known: a step that failed, or has only a part of its
# result, can still have half of an earlier run's file in place.
if [ "$rc" -eq 0 ] && [ -n "$recovery" ]; then
  if [ "$failed" -ne 0 ] || ! pipeline_results_whole "${S}/nextflow"; then
    echo "ERROR: Fresh recovery did not confirm completion of all tasks, so the outputs stay marked as incomplete. See ${S}/nextflow/.nextflow.log." >&2
  else
    clear_incomplete_pipeline_outputs "$NF_OUTDIR" "$SAMPLE" "$recovery" || exit 1
  fi
fi
require_complete_pipeline_outputs "$NF_OUTDIR" "$SAMPLE" || exit 1
# The record goes with the calls this run made or used; INPUT=vcf reads no BAM, so it says nothing about one, and a run
# with another --outdir wrote no calls here.
if [ "$rc" -eq 0 ] && "$route_ok" && [ -n "$NOBAM" ] && [ -f "$V" ] && [ "$G" -ef "$NF_OUTDIR" ]; then
  if [ -n "$CALLED_NOW" ] && CALLED_MADE=$(called_from ${RUN_MAKES[@]+"${RUN_MAKES[@]}"}); then
    save_called_from "${CALLED_NOW}${CALLED_MADE:+$'\n'$CALLED_MADE}"
    [ "$(called_from "${RUN_READS[@]}" | sort)" = "$(sort <<< "$CALLED_NOW")" ] \
      || echo "NOTE: a BAM, VCF or FASTQ file of ${SAMPLE} changed while the run went on. The calls count as made from the file that was there at the start."
  else rm -f "$CALLED_FROM"; fi
fi
# The proof needs the alignment and the calls whole, and no more: a failed optional step stays a failure of its own.
if [[ $rc == 0 && $route_ok == true && -z $fv && $G -ef $NF_OUTDIR ]]; then
  if [[ $alignment_route == hit || $alignment_route == miss ]]; then
    if [ -n "$EXT_CONFIG_FLAG" ]; then
      "$ext_config_refused" || echo "ERROR: ${EXT_CONFIG_FLAG} cannot be used with automatic alignment recovery. ${EXT_CONFIG_FIX}" >&2
      rm -f "$CALL_PROOF"
      failed=1 OPTIN=()
    elif [ "$RUN_MODEL" = WES ] && [ -z "$PROOF_CAPTURE_BED" ]; then
      echo 'ERROR: cannot bind a WES recovery proof without an explicit --capture_bed path; pass --capture_bed on the command line.' >&2
      rm -f "$CALL_PROOF"
      failed=1 OPTIN=()
    elif ! made 02 || ! made 03 || [[ -n ${OPEN[alignment]:-}${BAD[alignment]:-}${OPEN[deepvariant]:-}${BAD[deepvariant]:-} ]] || ! current=$(called_from "${RUN_READS[@]}") || [ "$current" != "$CALLED_NOW" ] ||
       ! binding=$(call_binding "$route_key" "$generation" issue); then
      echo 'ERROR: cannot bind the recovered alignment to its completed calls.' >&2
      failed=1 OPTIN=()
    else
      printf '%s\t%s\t%s\n' "$route_key" "$generation" "$binding" > "$RUN_ALL_STATUS_DIR/calls"
      mv -f "$RUN_ALL_STATUS_DIR/calls" "$CALL_PROOF"
    fi
  elif [ -n "${MADE[DEEPVARIANT]:-}" ]; then rm -f "$CALL_PROOF"; fi
fi
if [ "$G" != "$NF_OUTDIR" ]; then require_complete_pipeline_outputs "$G" "$SAMPLE" || exit 1; fi
# Start and task failures leave both saved choices intact. Publish the opt-in
# only after Nextflow has completed without a failed or ignored selected task,
# so the reports of this successful pipeline can use the new choice.
if [ "$SF_EXPLICIT" = true ] && [ "$rc" -eq 0 ] && [ "$failed" -eq 0 ]; then
  accepted_status="$RUN_ALL_STATUS_DIR/accepted.tsv"
  awk -F '\t' '$1 != "meta" || $2 != "cpsr_secondary_findings"' "$STATUS" > "$accepted_status"
  printf 'meta\tcommand\t%s\n' "$RERUN_CMD" >> "$accepted_status"
  opt_in_rc=0
  commit_secondary_findings_opt_in || opt_in_rc=$?
  case "$opt_in_rc" in
    0) STATUS=$accepted_status ;;
    3) echo "Secondary findings: kept the preference saved during the run." ;;
    *) echo "ERROR: Could not save the secondary-findings opt-in." >&2; exit 1 ;;
  esac
fi
# The reports are written after a failed pipeline too: they show what finished and mark older results stale.
# first_nf_error: "line N: MESSAGE" of the first ERROR in this run's .nextflow.log, past main.nf's own "Pipeline failed"
# (an error with no message of its own, "@unknown", takes the exception on the next line, or stays "@unknown" on the
# last line). The date before the time is matched as any word, so a month name in another language matches too.
first_nf_error() {
  "$NFLOG_NEW" || return 0
  awk 'n { sub(/^[ \t]+/, ""); print "line " n ": " substr($0, 1, 300); n = 0; exit }
    /^[^ ]+ [0-9][0-9]:[0-9:.]+ \[[^]]*\] ERROR / { m = $0; sub(/^[^]]*\] ERROR +[^ ]+ - /, "", m)
      if (m ~ /^Pipeline failed/) next; if (m == "" || m == "@unknown") { n = NR; next } print "line " NR ": " substr(m, 1, 300); exit }
    END { if (n) print "line " n ": @unknown" }' "$NFLOG"
}
# A failed pipeline whose log (this run's) shows no task stopping it failed outside every task: say so, and quote the
# log's first ERROR when it has one. With no log from this run, or a task that stopped it, the steps above say why.
nf_error="" outside=false
if [ "$rc" -ne 0 ] && "$NFLOG_NEW" && [ "${#STOPPED[@]}" -eq 0 ] && ! grep -q 'Error executing process > ' "$NFLOG"; then
  outside=true nf_error=$(first_nf_error) || nf_error=""
fi
if "$outside"; then
  where="See ${NFLOG}."; [ -z "$nf_error" ] || where="The first error in ${NFLOG} is at ${nf_error}"
  { echo "ERROR: the pipeline failed (exit ${rc}), and no step's task stopped it. ${where}"
    echo "  Leaving a step out of TOOLS does not fix this. Fix the cause and run the same command; -resume reruns only what did not finish. Writing the reports of what finished."; } >&2
  OPTIN=()
elif [ "$rc" -ne 0 ]; then
  echo "ERROR: the pipeline failed (exit ${rc}): see above and ${NFLOG}. Fix the cause and run the same command; -resume reruns only what did not finish. Writing the reports of what finished." >&2; OPTIN=()
fi
# Steps 38 and 39 for the sample's family, after the pipeline and the opt-in scripts and before the reports (so they
# show this run's couple table), as og family plan decides from what is under GENOME_DIR now: each member's
# gVCF (with its index) and step 06's ClinVar hits, and step 26b's panel for the shared segments.
family_steps() {
  [ -n "$FAM" ] && [ "$rc" -eq 0 ] || return 0
  HG=() HC=()
  for f in "$G"/*/vcf/*.g.vcf.gz; do m=${f#"$G"/}; m=${m%%/*}; [ "$f" != "${G}/${m}/vcf/${m}.g.vcf.gz" ] || [ ! -f "${f}.tbi" ] || [ ! -s "${f}.pair.tsv" ] || HG+=("$m"); done
  for f in "$G"/*/clinvar/*_clinvar_hits.vcf; do m=${f#"$G"/}; m=${m%%/*}; [ "$f" != "${G}/${m}/clinvar/${m}_clinvar_hits.vcf" ] || [ ! -f "$f" ] || HC+=("$m"); done
  IBD=no; [ "$AF" = none ] || { [ -s "${AF}/panel/DONE" ] && [ -d "${AF}/maps" ] && IBD=yes; } || true
  FP="${G}/${FAM}/family_plan.tsv"; mkdir -p "${G}/${FAM}"
  echo "[Family] ${FAM}: ${FP}"
  famplan --rw "${G}/${FAM}" -- --family "$FAM" --have-gvcf ${HG[@]+"${HG[@]}"} --have-clinvar ${HC[@]+"${HC[@]}"} \
    --ibd-panel "$IBD" --out "/genome/${FAM}/family_plan.tsv" || {
    # never act on an older family_plan.tsv: the family steps wait for a plan that worked
    echo "  FAILED: og family plan; steps 38 and 39 not run" >&2; failed=1
    printf 'step\t%s\tskipped (og family plan failed)\n' 38 39 >> "$STATUS"; return 0; }
  # decision<TAB>reason of step 38 (the joint call) and step 39 (a couple that runs, else the first couple)
  d38=$(awk -F'\t' '$2 == "joint_call" {print $4 "\t" $5; exit}' "$FP" 2>/dev/null)
  d39=$(awk -F'\t' '$2 == "couple_carrier" {r = r ? r : $4 "\t" $5; if ($4 == "runs") {r = $4 "\t" $5; exit}} END {print r}' "$FP" 2>/dev/null)
  famstep() {  # famstep STEP SCRIPT: run the family step's script on the family, record ok or failed
    local r=ok; printf 'step\t%s\tplanned\n' "$1" >> "$STATUS"; echo "[${2%.sh}] ${FAM}, log: ${LOG_DIR}/${2%.sh}.log"
    bash "${SCRIPT_DIR}/$2" "$FAM" "$FAMILIES" > "${LOG_DIR}/${2%.sh}.log" 2>&1 || { r=failed failed=1; echo "  FAILED"; }
    printf 'step\t%s\t%s\n' "$1" "$r" >> "$STATUS"
    [ "$r" = ok ] || [ "$1" != 38 ] || d39=$'skipped\tstep 38 failed, and the couple screen starts only after the family check passed'
  }
  case "${d38%%$'\t'*}" in
    runs) famstep 38 38-family.sh ;;
    waiting) printf 'step\t38\tskipped (waiting: %s)\n' "${d38#*$'\t'}" >> "$STATUS"; echo "  38 Family: waiting: ${d38#*$'\t'}" ;;
    *) printf 'step\t38\tskipped (%s)\n' "${d38#*$'\t'}" >> "$STATUS"; echo "  38 Family: skipped: ${d38#*$'\t'}" ;;
  esac
  case "${d39%%$'\t'*}" in
    runs) famstep 39 39-couple.sh ;;
    waiting) printf 'step\t39\tskipped (waiting: %s)\n' "${d39#*$'\t'}" >> "$STATUS"; echo "  39 Couple carrier screen: waiting: ${d39#*$'\t'}" ;;
    *) printf 'step\t39\tskipped (%s)\n' "${d39#*$'\t'}" >> "$STATUS"; echo "  39 Couple carrier screen: skipped: ${d39#*$'\t'}" ;;
  esac
}
publish_progress
# The OwnHealth file reads summary.json, which both report scripts write, so it is written only after both ended well.
report=ok facts=skipped
for sc in "${OPTIN[@]}" 24-html-report.sh generate-report.sh ownhealth-facts.sh; do
  [ "$sc" != ownhealth-facts.sh ] || [ "$report" = ok ] || { echo "[ownhealth-facts] skipped: ${bad} failed, so summary.json may be an earlier run's; an earlier run's OwnHealth file was removed"; continue; }
  [ "$sc" != 24-html-report.sh ] || family_steps
  [ "$sc" != 24-html-report.sh ] || HLA_DAT="${H:-}" write_run_manifest || true
  if [[ "$sc" == [0-9]*-*.sh && "$sc" != 24-* ]]; then live_step "${sc%%-*}" started; fi
  # The alternative callers call an exome the way the pipeline did: MODEL_TYPE and CAPTURE_BED (Strelka2's exome mode).
  # Nextflow resolves a relative --capture_bed from its launch directory (${S}/nextflow).
  # OG_RUN_COMMAND: this command, for the note of a step that keeps an old result (lib/kept-result.sh), shown here too.
  # OG_NO_BAM: this run has no BAM, so such a step without a finished result is skipped; by hand it stops on the missing BAM.
  cm=()
  case "$sc" in 03[a-d]-*|04[ab]-*|29-*) cm=(OG_RUN_COMMAND="$RERUN_CMD"); [ -n "$NOBAM" ] || cm+=(OG_NO_BAM=skip) ;; esac
  if [[ $sc == 03[a-d]-* || $sc == 04[ab]-* || $sc == 29-* ]] && [ -n "$handoff" ]; then
    cm+=(ALIGN_DIR="$handoff")
  fi
  if [[ "$sc" == 03[a-d]-*.sh ]]; then
    cap=$RUN_CAPTURE
    case "$cap" in ''|/*) ;; *) cap="${S}/nextflow/${cap}" ;; esac
    cm+=(MODEL_TYPE="$RUN_MODEL" CAPTURE_BED="$cap")
    [ -z "$ONLY_29" ] || cm+=(INTERVALS=)
  fi
  r=ok; echo "[${sc%.sh}] log: ${LOG_DIR}/${sc%.sh}.log"; env ${cm[@]+"${cm[@]}"} bash "${SCRIPT_DIR}/${sc}" "$SAMPLE" > "${LOG_DIR}/${sc%.sh}.log" 2>&1 || { r=failed failed=1; echo "  FAILED"; }
  st=$r
  if [ ${#cm[@]} -gt 0 ]; then
    sed -n 's/^NOTE: kept, inputs unknown/  &/p' "${LOG_DIR}/${sc%.sh}.log"
    ! grep -q '^NOTE: kept, inputs unknown: there is no BAM' "${LOG_DIR}/${sc%.sh}.log" || { st="skipped (no BAM, old result kept)"; GONE_BAM=1; }
    if grep '^SKIPPED: there is no BAM' "${LOG_DIR}/${sc%.sh}.log" | sed 's/^/  /' | grep .; then st="skipped (no BAM)"; fi
  fi
  case $sc in 24-html-report.sh|generate-report.sh) [ "$r" = ok ] || { [ "$report" = failed ] || bad=$sc; report=failed; } ;; ownhealth-facts.sh) facts=$r ;; esac
  if [[ "$sc" == [0-9]*-*.sh && "$sc" != 24-* ]]; then printf 'step\t%s\t%s\n' "${sc%%-*}" "$st" >> "$STATUS"; publish_progress; live_step "${sc%%-*}" "$st"; fi
done
if [ ${#KEPT_STEPS[@]} -gt 0 ]; then
  if [ -f "$B" ]; then how="run without INPUT=vcf"; else how="put the BAM and its index back at ${B}, then run"; fi
  echo "NOTE: kept, inputs unknown: this run has no BAM, so these steps did not run and their results of an earlier run stay as they are: ${KEPT_STEPS[*]}. To refresh them, ${how}: ${RERUN_CMD/INPUT=vcf /}"
  GONE_BAM=1
fi
# An earlier run had the reads. The steps that take them as an extra ran without.
for n in ${LESS_STEPS[@]+"${LESS_STEPS[@]}"}; do [ -z "$(previous_of_step "$n")" ] || GONE_BAM=1; done
if [ -n "$GONE_BAM" ] && [ ${#LESS_STEPS[@]} -gt 0 ]; then
  echo "NOTE: run without the reads, so their results hold less than those of a run with the BAM: ${LESS_STEPS[*]}. Once the BAM and its index are back, the same command makes them again with the reads."
  for n in "${LESS_STEPS[@]}"; do d=$(previous_of_step "$n"); [ -z "$d" ] || echo "  step ${n}: the files of the earlier run are in ${d}"; done
  [ -z "$ASIDE_UNSURE" ] || echo "  moved there in this run without knowing if they were made with the reads, because neither the files nor the last run say it: step${ASIDE_UNSURE}"
fi
[ "$rc" -eq 0 ] || exit "$rc"
[ "$facts" = ok ] && oh=", the OwnHealth file ${S}/facts/${SAMPLE}_genome_facts.json" || oh="; the OwnHealth file was not written (${facts})"
# report_file NAME FILE: where the report is, or that this run did not write it. Both reports are always published with their
# summary.json (write_reports in lib/common.sh), so they are of the run whose id it holds.
report_file() {
  if [ -e "$2" ] && [ ! -e "${S}/logs/.report-unfinished" ] && grep -q "\"run_id\": *\"${OWNGENOME_RUN_ID}\"" "${S}/summary.json" 2>/dev/null; then echo "the $1 $2"; else echo "the $1 was not written"; fi
}
echo "Done: results in ${S}/, $(report_file "HTML report" "${S}/${SAMPLE}_report.html"), $(report_file "text report" "${S}/${SAMPLE}_report.txt")${oh}"
exit "$failed"
