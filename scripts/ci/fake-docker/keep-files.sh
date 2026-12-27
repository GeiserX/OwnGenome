# shellcheck shell=bash
# For the cases about files a run of run-all.sh would write over (tests/fake-docker/run-all-keep-*.sh). Sourced after lib.sh.
: "${CASE_WORK:?}" "${FAKE_DOCKER_LOG:?}" "${SCRIPTS:?}"   # from lib.sh
export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
seed_reference "$G"
seed_clinvar "$G"
use_output_hook
row() { sed -n 2p "${G}/$1/nextflow/samplesheet.csv"; }
calls() { grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG" || true; }

# This nextflow publishes as the real one does: a FASTQ row replaces the BAM, the VCF
# and the gVCF, a BAM row the VCF and the gVCF, each with its index and with the pair
# record of the DeepVariant step. publish-only, when there, names what it publishes
# before it is stopped, and publish-cut the file it was copying then: half of it is
# there. The task folders in work/ keep the files, and a task whose files or whose
# .exitcode are not all there runs again in a new folder, as in a real run. tasks.run
# gets the name of each task that ran. pipeline.bam, when there, is the BAM that the alignment writes.
mkdir -p "${CASE_WORK}/publish"
cat > "${CASE_WORK}/publish/nextflow" <<'NF'
#!/usr/bin/env bash
set -euo pipefail
FAKE_NEXTFLOW_NO_TABLE=1 "${REAL_FAKE_NEXTFLOW:?}" "$@"   # a run that is stopped leaves no process_status.tsv
[ "${1:-}" != -version ] || exit 0
sheet="" out="" work="" mode=link
while [ $# -gt 1 ]; do
  case "$1" in --input) sheet=$2 ;; --outdir) out=$2 ;; -w|-work-dir) work=$2 ;; --publish_dir_mode) mode=$2 ;; esac
  shift
done
IFS=, read -r s f1 _ bam _ vcf _ < <(sed -n 2p "$sheet")
put() {  # put TASK DIR FILE...: publish FILEs of the task into DIR
  local t=$1 d="${out}/${s}/$2" f; shift 2
  mkdir -p "$d"
  for f in "$@"; do
    [ ! -s "${CASE_WORK}/publish-only" ] || grep -qx "$f" "${CASE_WORK}/publish-only" || continue
    rm -f "${d}/${f}"
    if grep -qsx "$f" "${CASE_WORK}/publish-cut"; then head -c "$(($(wc -c < "${t}/${f}") / 2))" "${t}/${f}" > "${d}/${f}"; exit 3; fi
    case "$mode" in copy) cp "${t}/${f}" "${d}/${f}" ;; symlink) ln -s "${t}/${f}" "${d}/${f}" ;; *) ln "${t}/${f}" "${d}/${f}" ;; esac
  done
}
# task XX NAME FILE...: t is the folder of this task; status 1 when it is new and has to be filled, 0 when it is cached
task() {
  local x=$1 name=$2 n=0 f; shift 2
  while :; do
    t="${work}/${x}/$(printf '%030d' "$n")"; [ -d "$t" ] || break
    n=$((n + 1))
    [ -f "${t}/.exitcode" ] || continue
    for f in "$@"; do [ -e "${t}/${f}" ] || continue 2; done
    return 0
  done
  mkdir -p "$t"; printf '#!/bin/bash\n### ---\n### name: "UPSTREAM:%s (%s)"\n' "$name" "$s" > "${t}/.command.run"; : > "${t}/.command.begin"
  echo "$name" >> "${CASE_WORK}/tasks.run"
  return 1
}
if [ -n "$f1" ]; then
  task aa ALIGN_MINIMAP2 "${s}_sorted.bam" "${s}_sorted.bam.bai" || { cat "${CASE_WORK}/pipeline.bam" 2>/dev/null > "${t}/${s}_sorted.bam" || echo 'BAM of the pipeline' > "${t}/${s}_sorted.bam"; echo bai > "${t}/${s}_sorted.bam.bai"; echo 0 > "${t}/.exitcode"; }
  put "$t" aligned "${s}_sorted.bam" "${s}_sorted.bam.bai"
fi
if [ -z "$vcf" ]; then
  if ! task bb DEEPVARIANT "${s}.vcf.gz" "${s}.vcf.gz.tbi" "${s}.g.vcf.gz" "${s}.g.vcf.gz.tbi"; then
    for f in "${s}.vcf.gz" "${s}.vcf.gz.tbi" "${s}.g.vcf.gz" "${s}.g.vcf.gz.tbi"; do echo "pipeline ${f}" > "${t}/${f}"; done
    (cd "$t"; bash "${REPO_ROOT}/scripts/lib/input-validation.sh" record-pair DeepVariant x "Both outputs from this Nextflow DEEPVARIANT task (WGS)" \
      "${s}.vcf.gz" "${s}.vcf.gz.tbi" "${s}.g.vcf.gz" "${s}.g.vcf.gz.tbi" > "${s}.g.vcf.gz.pair.tsv")
    echo 0 > "${t}/.exitcode"
  fi
  put "$t" vcf "${s}.vcf.gz" "${s}.vcf.gz.tbi" "${s}.g.vcf.gz" "${s}.g.vcf.gz.tbi" "${s}.g.vcf.gz.pair.tsv"
fi
[ ! -s "${CASE_WORK}/publish-only" ] || exit 3
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nDEEPVARIANT\t1\t0\t0\t0\t0\n' > process_status.tsv
NF
chmod +x "${CASE_WORK}/publish/nextflow"
REAL_FAKE_NEXTFLOW=$(command -v nextflow); export REAL_FAKE_NEXTFLOW
export PATH="${CASE_WORK}/publish:${PATH}"

# sample NAME WHAT...: a folder with the reads (fq), and the lab's files: bam, vcf, gvcf, and their indexes bai, tbi, gtbi
sample() {
  local s=$1 w; shift
  S1="${G}/${s}" B="${G}/${s}/aligned/${s}_sorted.bam" V="${G}/${s}/vcf/${s}.vcf.gz" GV="${G}/${s}/vcf/${s}.g.vcf.gz"
  mkdir -p "${S1}/fastq" "${S1}/aligned" "${S1}/vcf"
  for w in "$@"; do
    case "$w" in
      fq) for r in R1 R2; do echo placeholder > "${S1}/fastq/${s}_${r}.fastq.gz"; done ;;
      bam) echo 'lab BAM' > "$B" ;; bai) echo 'lab bai' > "${B}.bai" ;;
      vcf) echo 'lab VCF' > "$V" ;; tbi) echo 'lab tbi' > "${V}.tbi" ;;
      gvcf) echo 'lab gVCF' > "$GV" ;; gtbi) echo 'lab gtbi' > "${GV}.tbi" ;;
    esac
  done
}
holds() { [ "$(cat "$1" 2>/dev/null)" = "$2" ]; }
stops() {  # stops NAME SAMPLE FILE TEXT...: the run stops, names each FILE, and leaves its bytes
  local name=$1 s=$2 n; shift 2; n=$(calls)
  run_rc "$name" "${SCRIPTS}/run-all.sh" "$s" male
  while [ $# -gt 0 ]; do
    holds "$1" "$2" || bad+="${name}: ${1##*/} was '$2' and is now '$(cat "$1" 2>/dev/null)'"$'\n'
    grep -qF "  $1" "${CASE_WORK}/${name}.out" || bad+="${name}: does not name ${1##*/}"$'\n'
    shift 2
  done
  [ "${RC:?}" -eq 2 ] && [ "$(calls)" -eq "$n" ] || bad+="${name}: exit ${RC}, nextflow started $(($(calls) - n)) times"$'\n'
}
aside() { { compgen -G "${1%/*}/previous/*/${1##*/}" || true; } | LC_ALL=C sort; }  # oldest first; compgen does not sort
moved() {  # moved NAME FILE TEXT TIMES: TIMES copies in previous/, the last one TEXT, and FILE is the pipeline's
  local all; all=$(aside "$2")
  [ "$(grep -c . <<< "$all")" -eq "$4" ] || fail "$1: $4 copies of ${2##*/} expected in previous/: ${all:-none}"
  holds "$(tail -1 <<< "$all")" "$3" || fail "$1: previous/ does not hold '$3' for ${2##*/}"
  ! holds "$2" "$3" || fail "$1: ${2##*/} is still the lab's"
}
quiet() { output_lacks "$1" 'moved to|would write over'; [ -z "$(find "$S1" -name previous)" ] || fail "$1: made a previous/"; }
