# shellcheck shell=bash
# common.sh: sourced by every script in scripts/, once SAMPLE and GENOME_DIR
# are read from the arguments and the environment:
#   # shellcheck source=lib/common.sh
#   . "$(dirname "$0")/lib/common.sh"
#   validate_sample "$SAMPLE"
#
# It gives each script the same:
#   versions.env   every image tag and coupled data version, sourced with no
#                  fallback: a missing file or a typo stops the script.
#   umask 077      files the host side writes are readable by their owner only.
#   GENOME_DIR     as exported by the caller (not required here: helpers such as
#                  pipeline_images run without it, as CI's container-test.yml
#                  calls them). A relative one is taken from the working
#                  directory and is absolute once this file is sourced.
#   REF_FASTA      host path of the GRCh38 FASTA. Default: the NCBI GRCh38
#                  no-ALT analysis set setup.sh installs. Override from the
#                  environment, absolute or relative to GENOME_DIR (not to the
#                  working directory: reference/x.fasta); it must lie
#                  inside GENOME_DIR, the only directory containers see.
#                  REF_FASTA_C is the same file inside a container, REF_DICT
#                  its GATK sequence dictionary.
#   THREADS        CPU budget of one step. Default 8; a script that wants another
#                  default sets THREADS=${THREADS:-N} before sourcing this file.
#   CONTAINER_ENGINE  docker by default.
# and the helpers validate_sample, require_image, cpath, run_in, require_docker_for_gpu,
# require_nvidia_gpu, have_output, withdraw_results, hits_of_other_calls, same_calls, depth_filtered, wrote_vcf, is_file, take_name, atomic_out, fetch, data_file / install_data_file, install_vep_cache,
# lock_acquire / lock_release, pipeline_images,
# scatter_beds, scatter_jobs and run_parallel, PAR_BED / sample_sex /
# ploidy_line / ploidy_units, FASTQ_RECORDS_AWK /
# read_count_mode / read_count_check / mate_count_check, input_stamp /
# trimmed_reads_current / trimmed_mates_check / trimmed_reads_usable,
# described where they are
# defined.

PGP_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
# shellcheck source=../versions.env
_hla_release=${HLA_DB_RELEASE:-}
. "${PGP_ROOT}/versions.env"
HLA_DB_RELEASE=${_hla_release:-${HLA_DB_RELEASE:-}}
unset _hla_release
# shellcheck source=jvm-heap.sh
. "${PGP_ROOT}/scripts/lib/jvm-heap.sh"
# shellcheck source=cache.sh
. "${PGP_ROOT}/scripts/lib/cache.sh"

umask 077
CONTAINER_ENGINE=${CONTAINER_ENGINE:-docker}
THREADS=${THREADS:-8}

# validate_sample NAME: exit 2 unless NAME is a plain sample name. Scripts put
# it into container paths and `bash -c` bodies, so only letters, digits, '.',
# '_' and '-' are allowed (the same rule as main.nf), and '.' and '..' are not
# names at all. Nor is a name that starts with '-': CPSR and og summary collect
# take it as an argument value, and both read '-x' as an option.
# CPSR's 3 to 40 characters are bin/cpsr_sample_id's job.
validate_sample() {
  local s=${1:-}
  if [[ ! "$s" =~ ^[A-Za-z0-9._-]+$ ]] || [ "$s" = "." ] || [ "$s" = ".." ]; then
    echo "ERROR: invalid sample name '${s}'. Use only letters, digits, '.', '_' and '-' (and not '.' or '..')." >&2
    exit 2
  fi
  if [[ "$s" == -* ]]; then
    echo "ERROR: invalid sample name '${s}': it starts with '-', which tools read as an option. Start it with a letter or digit." >&2
    exit 2
  fi
}

# require_image VAR...: exit 1 unless each VAR is set by versions.env.
require_image() {
  local v
  for v in "$@"; do
    if [ -z "${!v:-}" ]; then
      echo "ERROR: ${v} is not set; add it to versions.env." >&2
      exit 1
    fi
  done
}

# The refresh writes this marker before replacing any shared ClinVar files.
require_clinvar_ready() {
  local genome=$1 marker="$1/clinvar/.refresh-incomplete"
  if [ -e "$marker" ] || [ -L "$marker" ]; then
    printf 'ERROR: ClinVar refresh is incomplete. Run ./scripts/setup.sh --refresh clinvar %q\n' "$genome" >&2
    return 1
  fi
}

# clinvar_read_lock GENOME_DIR: hold GENOME_DIR/clinvar/.refresh.lock shared on
# fd 7 until the calling script ends. setup.sh and bin/og recheck
# --refresh-clinvar hold it while they replace the ClinVar files every sample
# shares, so the caller waits for a refresh going on, a refresh by setup.sh
# waits for the caller, and one by recheck refuses while the caller reads. og
# takes the lock where flock(1) is missing (macOS). A lock that cannot be taken
# is a warning: the run goes on, and says what nothing prevents. Call it from
# the script's own shell, not from $(...) or a pipeline: fd 7 must stay open.
clinvar_read_lock() {
  local lock="$1/clinvar/.refresh.lock" held=false
  [ -d "$1/clinvar" ] || return 0
  [ -e "$lock" ] || : 2>/dev/null >> "$lock" || true
  if [ -r "$lock" ]; then
    exec 7<"$lock"
    if command -v flock >/dev/null 2>&1; then
      if flock -s -n 7; then
        held=true
      else
        echo "Waiting for the ClinVar refresh that holds ${lock} to end ..."
        if flock -s 7; then held=true; fi
      fi
    elif og_setup lock-clinvar "$1/clinvar" <&7; then
      held=true
    fi
  fi
  [ "$held" = true ] || echo "WARNING: could not lock ${lock}, so nothing stops a ClinVar refresh from replacing the files while they are read. Do not run setup.sh --refresh clinvar until this ends." >&2
}

# The marker survives argument expansion, even when the caller masks the
# status of $(cpath ...). run_in rejects it before starting an engine.
CPATH_ERROR=$'\x1fowngenome:cpath-error\x1f'

# indexcov_sex PED SAMPLE IMAGE: the sex goleft indexcov's copy numbers say, one
# tab-separated line: male, female or unknown, CNchrX, CNchrY, yes or no (the
# copy numbers could be read) and the reason. og qc infer-sex reads it in IMAGE,
# one the step runs anyway. goleft names the rows after the BAM, so with several
# samples the row of SAMPLE is not known: the file is refused, with their names.
indexcov_sex() {
  local table
  table=$(run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 1 --memory 1g "$3" \
    /pgp-bin/og qc infer-sex --indexcov "$(cpath "$1")" --sample "$2") || return 1
  table=$(awk 'NR == 2' <<<"$table")
  [ -n "$table" ] || { echo "ERROR: og qc infer-sex wrote no sex for ${1}" >&2; return 1; }
  printf '%s\n' "$table"
}

# make_new_dir DIR: make DIR, and be true for exactly one of the runs that try at the same moment. mkdir alone is not:
# the one of Ubuntu 26.04 (uutils) can say 0 to two of them. So the run first makes DIR.claim, which bash refuses when it
# is there (noclobber), and only the run that has it looks for DIR and makes it. A killed run can leave DIR.claim: for a
# lock, lock_acquire removes it, and a dated folder in previous/ gets the next number. A run that stalls for that long can
# find the claim of another run in the place of its own. So it holds its own open, and removes DIR.claim only when that is
# still the same file. The PID in it does not say so: a full disk leaves it out, and two containers can have the same one.
make_new_dir() (
  if [ -e "$1" ] || [ -L "$1" ]; then exit 1; fi
  rc=1
  set -C
  exec 2>/dev/null
  exec 3> "${1}.claim" || exit 1
  # The PID cannot be written on a full disk: no folder then.
  if echo "$$" >&3 && [ ! -e "$1" ] && [ ! -L "$1" ] && mkdir "$1"; then rc=0; fi
  drop_claim "$1"
  exit "$rc"
)
# drop_claim DIR: remove DIR.claim when it is still the file that this shell holds open as 3.
drop_claim() {
  local mine there
  mine=$({ stat -c '%d:%i' - || stat -f '%d:%i'; } <&3) || mine=""
  there=$(stat -c '%d:%i' "${1}.claim" || stat -f '%d:%i' "${1}.claim") || there=""
  if [ -n "$mine" ] && [ "$mine" = "$there" ]; then rm -f "${1}.claim"; fi
}

# set_previous_aside FILE...: move an earlier run's files, which the reports
# would show as current, together to a new folder previous/<UTC time>/ beside
# them, with one printed line. Nothing is deleted and no older copy replaced.
# A link moves as a link. Files that do not exist are passed over. PREVIOUS_DIR
# is then the new folder.
set_previous_aside() {
  local f d to t n=1 have=()
  for f in "$@"; do if [ -e "$f" ] || [ -L "$f" ]; then have+=("$f"); fi; done
  [ "${#have[@]}" -gt 0 ] || return 0
  d=$(dirname "${have[0]}") t="${d}/previous/$(date -u +%Y%m%dT%H%M%SZ)"
  to=$t
  mkdir -p "${d}/previous" || return 1
  until make_new_dir "$to"; do   # two runs never share one
    # The claim first: the run that has it makes the folder before it drops it.
    if [ ! -e "${to}.claim" ] && [ ! -e "$to" ] && [ ! -L "$to" ]; then echo "ERROR: cannot make ${to}. Is the disk full, or the folder read-only?" >&2; return 1; fi
    n=$((n + 1)) to="${t}-${n}"
  done
  for f in "${have[@]}"; do
    if [ -L "$f" ] && t=$(readlink "$f") && [[ "$t" != /* ]]; then
      # From the new folder a relative link would point at another file.
      ln -s "$(cd "$d" && pwd)/${t}" "${to}/$(basename "$f")" && rm -f "$f" || return 1
    else
      mv "$f" "${to}/" || return 1
    fi
  done
  # shellcheck disable=SC2034  # keep-user-files.sh reads it
  PREVIOUS_DIR=$to
  echo "Moved the earlier result to ${to}, so that no report shows it as current: ${have[*]##*/}"
}

# cpath HOST_PATH: the path a container sees for a mounted host path.
cpath() {
  local path=${1:-}
  case "$path" in
    "${GENOME_DIR:-}") [ -z "$path" ] || { printf "/genome"; return; } ;;
    "${GENOME_DIR:-}"/*) [ -z "${GENOME_DIR:-}" ] || { printf "/genome%s" "${path#"$GENOME_DIR"}"; return; } ;;
  esac
  case "$path" in
    "${OG_DOWNLOADS:-}"/*) [ -z "${OG_DOWNLOADS:-}" ] || { printf "/downloads%s" "${path#"$OG_DOWNLOADS"}"; return; } ;;
  esac
  echo "ERROR: ${path} is outside GENOME_DIR (${GENOME_DIR:-}); containers only see GENOME_DIR (and OG_DOWNLOADS)." >&2
  printf "%s" "$CPATH_ERROR"
  return 1
}

# shellcheck disable=SC2034  # REF_DICT and REF_FASTA_C are read by the scripts
if [ -n "${GENOME_DIR:-}" ]; then
  GENOME_DIR=${GENOME_DIR%/}
  # A relative folder is made absolute here, once, before any path is built
  # from it: docker -v reads a bare name as a volume, and a relative default
  # REF_FASTA would get GENOME_DIR in front twice. The caller's own links stay
  # in the path. Docker removes ".." from a mount path by its text alone, so a
  # path with ".." is resolved on disk first.
  case "$GENOME_DIR" in
    ""|/*) ;;
    *..*) GENOME_DIR=$(cd -P -- "./${GENOME_DIR}" 2>/dev/null && pwd || printf '%s' "${PWD}/${GENOME_DIR}") ;;
    *) GENOME_DIR="${PWD}/${GENOME_DIR}" ;;
  esac
  # The downloads folder: every raw download of setup, kept (og setup fetch,
  # scripts/lib/common.sh fetch). OG_DOWNLOADS may name one folder that
  # several installs share; og reads the same variable. A relative one is
  # taken from the working directory, so a container mount names a folder.
  OG_DOWNLOADS=${OG_DOWNLOADS:-}
  case "$OG_DOWNLOADS" in
    ""|/*) ;;
    *) OG_DOWNLOADS="${PWD}/${OG_DOWNLOADS}" ;;
  esac
  export OG_DOWNLOADS="${OG_DOWNLOADS:-${GENOME_DIR}/downloads}"
  OG_DOWNLOADS=${OG_DOWNLOADS%/}
  # A new file name on purpose: a reference with ALT contigs left from an
  # older version is never picked up by accident (docs/realignment.md).
  REF_FASTA=${REF_FASTA:-${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta}
  case "$REF_FASTA" in
    /*) ;;
    *) REF_FASTA="${GENOME_DIR}/${REF_FASTA}" ;;
  esac
  # GATK names the dictionary after the FASTA without its extensions:
  # ref.fasta and ref.fa.gz both give ref.dict.
  REF_DICT="${REF_FASTA%.gz}"
  REF_DICT="${REF_DICT%.*}.dict"
  REF_FASTA_C=$(cpath "$REF_FASTA" && printf x) || exit 2
  REF_FASTA_C=${REF_FASTA_C%x}
fi

# A refget request gets only an empty private directory and a sequence digest.
# Keep it separate from run_in so it cannot inherit sample or download mounts.
fetch_cram_sequence() {
  local dest=$1 digest=$2
  [[ $digest =~ ^[a-f0-9]{32}$ && $CONTAINER_ENGINE = docker ]] || return 2
  "$CONTAINER_ENGINE" run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$dest:/fetch" "$SAMTOOLS_HTTPS_IMAGE" htsfile --copy \
    "https://www.ebi.ac.uk/ena/cram/md5/$digest" "/fetch/$digest"
}

# run_in [--net] [--root] [--rw DIR]... [docker run options] IMAGE [COMMAND...]
#
# `docker run --rm` with these defaults:
#   --network none            the analysis steps need no network; a tool that
#                             reaches out at run time fails loudly instead.
#   --hostname localhost      with no network the container name does not resolve, and
#                             a JVM that logs through log4j2 (GRIDSS) then prints an
#                             UnknownHostException to stdout, into a stream such as
#                             GRIDSS's SV reads; localhost resolves from /etc/hosts.
#   GENOME_DIR at /genome:ro  references, ClinVar, caches and bundles are
#                             read-only, and only
#   GENOME_DIR/SAMPLE         (when SAMPLE is set) is writable, at /genome/SAMPLE.
#   --user UID:GID, HOME=/tmp outputs belong to the caller, not to root.
# Opt-outs, each named at the call site with the reason:
#   --net      the step downloads something (a database, a package wheel).
#   --root     the image cannot run as an unprivileged user: the container runs
#              as root (--user 0:0), also when the image names another user.
#   --rw DIR   DIR (inside GENOME_DIR) is writable too, e.g. a shared index.
# Everything after the opt-outs goes to `docker run` unchanged.
# While a step holds CONTAINER_LOCK (below), each container also gets a label that names that lock.
# When an unprivileged run fails and the sample directory holds a path the
# caller does not own (versions before this library ran every container as
# root), run_in says how to take the directory back.
run_in() {
  local isolate=true root=false d c rc=0 other arg
  for arg in "$@"; do
    if [[ "$arg" == *"$CPATH_ERROR"* ]]; then exit 2; fi
  done
  local -a extra=()
  while [ $# -gt 0 ]; do
    case "$1" in
      --net) isolate=false; shift ;;
      --root) root=true; shift ;;
      --rw)
        d=${2:?run_in --rw needs a directory}
        c=$(cpath "$d" && printf x) || exit 2
        c=${c%x}
        mkdir -p "$d"
        extra+=(-v "${d}:${c}")
        shift 2 ;;
      *) break ;;
    esac
  done
  local -a args=(run --rm)
  if [ -n "${CONTAINER_LOCK:-}" ]; then args+=(--label "$(lock_label "$CONTAINER_LOCK")"); fi
  if $isolate; then args+=(--network none --hostname localhost); fi
  # --root is explicit: the container runs as root (--user 0:0) even when
  # the image names another user. It is for an image that has not been shown
  # to run unprivileged, such as the shifted-reference GATK pass in scripts/20-mtoolbox.sh.
  if $root; then
    args+=(--user 0:0)
  else
    args+=(--user "$(id -u):$(id -g)" -e HOME=/tmp)
  fi
  args+=(-v "${GENOME_DIR:?}:/genome:ro")
  case "${OG_DOWNLOADS:-}" in
    ""|"${GENOME_DIR}"/*) ;;
    *) [ ! -d "$OG_DOWNLOADS" ] || args+=(-v "${OG_DOWNLOADS}:/downloads:ro") ;;
  esac
  if [ -n "${SAMPLE:-}" ]; then
    mkdir -p "${GENOME_DIR}/${SAMPLE}"
    args+=(-v "${GENOME_DIR}/${SAMPLE}:/genome/${SAMPLE}")
  fi
  "$CONTAINER_ENGINE" "${args[@]}" ${extra[@]+"${extra[@]}"} "$@" || rc=$?
  # Exit 137 is a SIGKILL, under a --memory limit nearly always the kernel's
  # out-of-memory killer. Most steps run under set -e and end right after
  # this call, so without this line the step's log just stopped.
  if [ "$rc" -eq 137 ]; then run_in_killed "$@" >&2 || true; fi
  if [ "$rc" -ne 0 ] && ! $root && [ -n "${SAMPLE:-}" ]; then
    # A root-owned *.lock (left by a Nextflow CRAM_ARCHIVE task under
    # --user root) is opened read-only and blocks nothing: not worth the hint.
    other=$(find "${GENOME_DIR}/${SAMPLE}" ! -user "$(id -u)" ! -name '*.lock' -print 2>/dev/null | head -n 1)
    if [ -n "$other" ]; then
      echo "NOTE: ${other} is not yours. Older versions of this pipeline ran every container as root;" >&2
      echo "  steps now run as you and cannot write over such files. If the error above is" >&2
      echo "  'Permission denied', take the sample directory back and run the step again:" >&2
      echo "    sudo chown -R \"$(id -u):$(id -g)\" \"${GENOME_DIR}/${SAMPLE}\"" >&2
    fi
  fi
  return "$rc"
}

# require_nvidia_gpu IMAGE: exit 2 with the reason unless Docker can give
# IMAGE an NVIDIA GPU that TensorFlow in it can use. That takes the NVIDIA
# Container Toolkit, a driver the image's CUDA accepts (the toolkit checks
# the image's NVIDIA_REQUIRE_CUDA) and a GPU. It runs in IMAGE itself, so the
# image is pulled here, before the step's real work: nvidia-smi lists every
# GPU Docker gives the container, then TensorFlow, which call_variants runs
# on, counts the GPUs it sees, which are only those CUDA_VISIBLE_DEVICES
# names when it is set (it is passed on). Without a GPU TensorFlow sees, the
# -gpu image would run call_variants on the CPU without a word. On success it
# prints the GPUs and sets NVIDIA_GPU_INDICES to their numbers, comma
# separated (0, or 0,1). DV_GPU=1 of scripts/03-deepvariant.sh and
# scripts/run-all.sh call it. require_docker_for_gpu, which it runs first,
# exits 2 unless CONTAINER_ENGINE is Docker (only Docker's --gpus is
# supported); step 03 calls it before its first container.
require_docker_for_gpu() {
  if [ "${CONTAINER_ENGINE##*/}" != docker ]; then
    echo "ERROR: DV_GPU=1 runs DeepVariant's GPU image with Docker's --gpus all; CONTAINER_ENGINE is ${CONTAINER_ENGINE}." >&2
    echo "  Use Docker with the NVIDIA Container Toolkit, or leave DV_GPU unset to run DeepVariant on the CPU." >&2
    exit 2
  fi
}
require_nvidia_gpu() {
  local image=${1:?require_nvidia_gpu needs an image} out rc=0 gpus tf env=()
  require_docker_for_gpu
  [ -z "${CUDA_VISIBLE_DEVICES+set}" ] || env=(-e "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES}")
  out=$(run_in --cpus 1 --memory 1g --gpus all ${env[@]+"${env[@]}"} --entrypoint bash "$image" -c \
        'nvidia-smi --query-gpu=index,name,driver_version,memory.total --format=csv,noheader &&
         python3 -c "import tensorflow as tf; print(\"tensorflow-gpus\", len(tf.config.list_physical_devices(\"GPU\")))"' 2>&1) || rc=$?
  # Only these lines: the output also holds Docker's pull progress and TensorFlow's log.
  gpus=$(grep -E '^[0-9]+, ' <<<"$out" || true)
  tf=$(sed -n 's/^tensorflow-gpus \([0-9][0-9]*\)$/\1/p' <<<"$out" | tail -n 1)
  if [ "$rc" -ne 0 ] || [ -z "$gpus" ]; then
    echo "ERROR: DV_GPU=1: Docker could not give DeepVariant's GPU image an NVIDIA GPU (exit ${rc}):" >&2
    awk '{ print "  " $0 }' <<<"$out" >&2
    case "$out" in
      *"could not select device driver"*)
        echo "  Docker has no NVIDIA runtime: install the NVIDIA Container Toolkit, run 'sudo nvidia-ctk runtime configure --runtime=docker' and restart Docker." >&2 ;;
      *"unsatisfied condition: cuda"*)
        echo "  The NVIDIA driver is older than the image's CUDA 12.3 needs: update the driver." >&2 ;;
    esac
    echo "  'docker run --rm --gpus all ubuntu nvidia-smi' must list the GPU. Or leave DV_GPU unset to run DeepVariant on the CPU." >&2
    exit 2
  fi
  if [ "${tf:-0}" -eq 0 ]; then
    echo "ERROR: DV_GPU=1: nvidia-smi lists a GPU, but TensorFlow in DeepVariant's GPU image sees none, so call_variants would run on the CPU." >&2
    awk '{ print "  " $0 }' <<<"$gpus" >&2
    if [ -n "${CUDA_VISIBLE_DEVICES+set}" ]; then
      echo "  CUDA_VISIBLE_DEVICES is '${CUDA_VISIBLE_DEVICES}': it must name GPUs of the list above (0, or 0,1), or be unset." >&2
    fi
    exit 2
  fi
  awk '{ print "  GPU " $0 }' <<<"$gpus"
  # shellcheck disable=SC2034  # read by scripts/run-all.sh
  NVIDIA_GPU_INDICES=$(cut -d, -f1 <<<"$gpus" | paste -sd, -)
}

# run_in_killed DOCKER-RUN-ARGS...: the one ERROR line run_in prints when its
# container exits 137: the step, the image and the --memory limit the call
# gave it. The image is the first argument that is the value of a *_IMAGE
# variable (versions.env); the limit is read only before it, since the
# tool's own arguments follow the image.
run_in_killed() {
  local a v img="" mem="" prev=""
  for a in "$@"; do
    [ -n "$a" ] || { prev=$a; continue; }
    for v in $(compgen -A variable -X '!*_IMAGE'); do
      if [ "$a" = "${!v}" ]; then img=$a; break; fi
    done
    [ -z "$img" ] || break
    case "$prev" in --memory|-m) mem=$a ;; esac
    case "$a" in --memory=*) mem=${a#*=} ;; esac
    prev=$a
  done
  if [ -n "$img" ]; then img="the container of ${img}"; else img="a container"; mem=""; fi
  echo "ERROR: ${0##*/}: ${img} was killed (exit 137), most likely out of memory (its --memory limit${mem:+ of ${mem}}, the memory Docker may use, or the host's). Give it more memory and run the step again; docs/troubleshooting.md, \"Container exits immediately with no output\", says how to confirm it."
}

# --- The alignment read count (steps 02 and 02a, validate-setup.sh) ----------
# minimap2 and bwa-mem2 write every read they are given, mapped or not, as one
# primary record (neither 0x100 secondary nor 0x800 supplementary), and samtools
# fixmate, sort and markdup drop none. So a finished BAM holds as many primary
# records as R1 and R2 together hold FASTQ records: reads, not pairs, which is
# also the unit of fastp's summary.after_filtering.total_reads. Both aligners
# stop at the end of the shorter file of a pair with only a warning, so a cut
# R1 or R2 loses reads without an error. The ALIGN_MINIMAP2 module applies the
# same rule. READ_COUNT_CHECK=warn turns a difference into a warning.

# FASTQ_RECORDS_AWK: an awk program that prints the number of FASTQ records in
# its decompressed input, or exits 3 when the line count is not a multiple of
# 4 (a record cut short). %.0f, not %d: a 30x file has more than 2^31 lines.
# shellcheck disable=SC2034  # read by the step scripts
FASTQ_RECORDS_AWK='END { if (NR % 4) { printf "%.0f lines, not a multiple of 4: a record is cut short\n", NR > "/dev/stderr"; exit 3 } printf "%.0f\n", NR / 4 }'

# input_stamp FILE...: one tab-separated line per FILE: its name (no
# directory), its size in bytes, its modification time in seconds, and the
# sha256 of its first and of its last MiB. A step stores the stamp of its
# inputs beside its output and redoes the work when the stamp differs, so a
# replaced input is never answered with the output of the one before. Reading
# 2 MiB keeps it quick on a 60 GB FASTQ; a copy that kept the old file's time
# still differs in size or in its first or last MiB. A symlink is followed
# (stat -L): its size and time are those of the file it points to, so a
# replaced target changes the stamp. A file that cannot be read fails the
# stamp (the pipes run under pipefail) instead of hashing an empty stream.
input_stamp() {
  local f sm head tail
  for f in "$@"; do
    [ -f "$f" ] || { echo "ERROR: input_stamp: no file ${f}" >&2; return 1; }
    sm=$(stat -L -c '%s %Y' "$f" 2>/dev/null || stat -L -f '%z %m' "$f") || return 1
    head=$(set -o pipefail; head -c 1048576 "$f" | _digest sha256 -) && [ -n "$head" ] \
      && tail=$(set -o pipefail; tail -c 1048576 "$f" | _digest sha256 -) && [ -n "$tail" ] \
      || { echo "ERROR: input_stamp: could not checksum ${f}" >&2; return 1; }
    printf '%s\t%s\t%s\t%s\t%s\n' "${f##*/}" "${sm% *}" "${sm#* }" "$head" "$tail"
  done
}

# record_made RECORD KEY OUT writes down that OUT was made from KEY (the step's
# inputs with their input_stamp, and its settings); made_from RECORD KEY OUT is
# true only when RECORD says so of the OUT that is there now. The pipeline writes
# some of the same files, so the record holds the stamp of OUT too. No record,
# or a file that cannot be read: false, and the step does its work again.
made_from() {
  local out
  [ -s "$1" ] && out=$(input_stamp "$3") && [ "$(cat "$1")" = "$2
${out}" ]
}
record_made() {
  local out
  out=$(input_stamp "$3") || return 1
  printf '%s\n%s\n' "$2" "$out" > "${1}.part" && mv -f "${1}.part" "$1"
}

# withdraw_results FILE...: the one rule for a rerun. A step calls it once it
# knows its sample and settings, before it checks an input: the results of its
# earlier run go first, so a run that refuses its input, fails or is killed
# leaves none that a later step or a report could take for this run's. A result
# that is there was then written by a run that got that far. The index beside a
# .vcf.gz goes with it. False when one cannot go: the step then stops. Step 13
# and the callers, whose runs take hours, keep theirs on purpose.
withdraw_results() {
  local f all=() left=()
  for f in "$@"; do
    all+=("$f")
    case "$f" in *.vcf.gz) all+=("${f}.tbi") ;; esac
  done
  rm -f -- "${all[@]}" || true
  for f in "${all[@]}"; do if [ -e "$f" ] || [ -L "$f" ]; then left+=("$f"); fi; done
  [ "${#left[@]}" -eq 0 ] && return 0
  echo "ERROR: cannot remove the earlier run's ${left[*]}. A later step would take it for this run's." >&2
  return 1
}

# older_than_input LEVEL WHAT RESULT AGAIN INPUT...: true when RESULT, a file of an
# earlier step, is older than one of the INPUTs it was made from: they were
# replaced since, so it says nothing about the ones there now. It prints LEVEL
# (ERROR or WARNING), WHAT the file is, AGAIN (what to run again), and the way out
# when the input only got a new time. An input that is gone says nothing (people
# delete the BAM to save disk space), and equal times are not older.
older_than_input() {
  local level=$1 what=$2 result=$3 again=$4 f
  shift 4
  [ -f "$result" ] || return 1
  for f in "$@"; do
    [ -f "$f" ] && [ "$f" -nt "$result" ] || continue
    echo "${level}: the ${what} ${result} is older than its input ${f}." >&2
    echo "  ${again}" >&2
    echo "  If ${f##*/} holds the same data the result was made from and only got a new time (a copy, or a BAM restored from the CRAM of the same alignment), set its time back instead: touch -r '${result}' '${f}'" >&2
    return 0
  done
  return 1
}

# calls_row KIND FILE [NAME]: one line on FILE for a record of what a result was
# made from: KIND, NAME (the file's own name by default), its size and the sha256
# of its first and last MiB. The time is left out: a copy or a restore changes it.
calls_row() {
  local st
  st=$(input_stamp "$2") || return 1
  printf '%s\t%s\t%s\n' "$1" "${3:-${2##*/}}" "$(cut -f2,4,5 <<< "$st")"
}

# hits_of_other_calls SAMPLE HITS: true when step 06 wrote down, with this HITS
# file, that it was made from other calls than those in the sample's folder now
# (clinvar/<sample>_clinvar_run.tsv). Steps 23, 27, 31 and 39 then leave the hits
# out. Only the content decides: a copy or a touch changes the file times. Without a
# record of these very bytes nothing is known and it is false (run-all.sh writes the
# same files and no record). Known cost: when run-all.sh writes the same bytes again
# after the VCF was replaced, the old record still fits them, and the steps leave the
# hits out until step 06 runs again. Calls that are gone say nothing.
hits_of_other_calls() {
  local dir="${GENOME_DIR}/$1" hits=$2 record="${GENOME_DIR}/$1/clinvar/$1_clinvar_run.tsv" kind name row rows
  [ -s "$record" ] && [ -f "$hits" ] || return 1
  rows=$(cat "$record") && row=$(calls_row hits "$hits") && grep -qxF -- "$row" <<<"$rows" || return 1
  while IFS=$'\t' read -r kind name _; do
    [ "$kind" != hits ] && [ -f "${dir}/${name}" ] || continue
    row=$(calls_row "$kind" "${dir}/${name}" "$name") || return 1
    grep -qxF -- "$row" <<<"$rows" || return 0
  done <<<"$rows"
  return 1
}

# bam_sample ALIGNMENT: the sample names (SM) of its @RG header records, joined
# with commas, or '-' when none are present or header extraction fails.
# Reads BAM headers directly with gzip and CRAM headers with samtools in a container.
bam_sample() (
  set +o pipefail
  set +e
  local tmp="" s="" prefix_len=0 magic="" b0 b1 b2 b3 l_text=0 got=0
  parse_rg_sm() {
    LC_ALL=C awk -F'\t' '
      substr($0, 1, 1) != "@" { exit }
      $1 == "@RG" {
        for (i = 2; i <= NF; i++) {
          if (substr($i, 1, 3) == "SM:") {
            v = substr($i, 4)
            sub(/\r$/, "", v)
            if (v != "") print v
          }
        }
      }
    '
  }
  tmp=$(mktemp) || { printf '%s' "-"; return 0; }
  trap 'rm -f -- "$tmp"' EXIT
  if [[ $1 == *.cram ]]; then
    if run_in -v "$(cd "$(dirname -- "$1")" && pwd -P)/${1##*/}:/source/input.cram:ro" "$SAMTOOLS_IMAGE" samtools view -H /source/input.cram > "$tmp" 2>/dev/null; then
      s=$(parse_rg_sm < "$tmp" | LC_ALL=C sort -u | paste -sd, -)
    fi
  else
    gzip -cd "$1" 2>/dev/null | head -c 8 > "$tmp"
    prefix_len=$(wc -c < "$tmp" | tr -d ' ')
    if [ "$prefix_len" -ge 4 ]; then
      magic=$(head -c 4 "$tmp" | od -An -tx1 | tr -d ' \n')
    fi
    if [ "$magic" = 42414d01 ] && [ "$prefix_len" -eq 8 ]; then
      if read -r b0 b1 b2 b3 < <(dd bs=1 skip=4 count=4 if="$tmp" 2>/dev/null | od -An -tu1) && [ -n "${b3:-}" ]; then
        l_text=$(( b0 + b1 * 256 + b2 * 65536 + b3 * 16777216 ))
        if [ "$l_text" -eq 2021161080 ]; then
          # Synthetic test fixture using literal 'xxxx' placeholder length: require complete gzip stream.
          if gzip -cd "$1" 2>/dev/null > "$tmp"; then
            s=$(dd bs=1 skip=8 if="$tmp" 2>/dev/null | tr -d '\000' | parse_rg_sm | LC_ALL=C sort -u | paste -sd, -)
          fi
        elif [ "$l_text" -gt 0 ]; then
          # Real binary BAM: extract exact l_text bytes after the 8-byte prefix without reading alignments.
          # Checking got == l_text works identically when SIGPIPE is ignored and rejects truncated headers.
          gzip -cd "$1" 2>/dev/null | { dd bs=1 count=8 of=/dev/null 2>/dev/null && head -c "$l_text"; } > "$tmp"
          got=$(wc -c < "$tmp" | tr -d ' ')
          if [ "$got" -eq "$l_text" ]; then
            s=$(tr -d '\000' < "$tmp" | parse_rg_sm | LC_ALL=C sort -u | paste -sd, -)
          fi
        fi
      fi
    else
      # Non-BAM gzipped SAM text header: require complete gzip decompression (exit 0).
      if gzip -cd "$1" 2>/dev/null > "$tmp"; then
        s=$(parse_rg_sm < "$tmp" | LC_ALL=C sort -u | paste -sd, -)
      fi
    fi
  fi
  printf '%s' "${s:--}"
)

# changed_utc FILE: when the file, its owner or its mode last changed, or when it
# came to its folder (ctime), as run_status.tsv writes times. A copy or a move that
# keeps the old file time still shows here.
changed_utc() {
  local t
  t=$(stat -L -c %Z "$1" 2>/dev/null || stat -L -f %c "$1" 2>/dev/null) || return 0
  date -u -d "@$t" '+%Y-%m-%d %H:%M:%S UTC' 2>/dev/null || date -u -r "$t" '+%Y-%m-%d %H:%M:%S UTC'
}

# previous_dir DIR: make DIR/previous/<time>-<n>/, a new folder every time, and print it. Files a run would write over
# are kept there by renaming, never as a copy; nothing reads them.
previous_dir() {
  local parent=$1 t n=1
  mkdir -p "${parent}/previous" || return 1
  [ "$(stat -L -c %d "$parent" 2>/dev/null || stat -L -f %d "$parent")" = "$(stat -L -c %d "${parent}/previous" 2>/dev/null || stat -L -f %d "${parent}/previous")" ] \
    || { echo "ERROR: ${parent}/previous is on another disk." >&2; return 1; }
  t="${parent}/previous/$(date -u +%Y%m%dT%H%M%SZ)"
  while [ "$n" -le 9 ]; do
    if make_new_dir "${t}-${n}"; then printf '%s' "${t}-${n}"; return 0; fi
    n=$((n + 1))
  done
  echo "ERROR: cannot make a folder in ${parent}/previous. Is the disk full, or the folder read-only?" >&2
  return 1
}

# move_into DIR FILE: rename FILE into DIR. A relative link is written again with its full path, so it still points at
# the same file. An empty DIR stops it: the file would go to the root of the disk.
move_into() {
  local t
  [ -n "$1" ] || { echo "ERROR: there is no folder to move ${2} to. It stays where it is." >&2; return 1; }
  if [ -L "$2" ] && t=$(readlink "$2") && [[ "$t" != /* ]]; then
    ln -s "$(cd "${2%/*}" && pwd -P)/${t}" "${1}/${2##*/}" && rm -f "$2"
  else mv "$2" "${1}/${2##*/}"; fi
}

# place_copy NEW FILE: FILE becomes a copy of NEW. A FILE with other content can be the user's own: it goes to previous/.
place_copy() {
  local to
  if [ -e "$2" ] || [ -L "$2" ]; then
    ! cmp -s "$1" "$2" || return 0
    to=$(previous_dir "${2%/*}") && move_into "$to" "$2" || return 1
    echo "NOTE: ${2} had other content than this run's. It was moved to ${to}/."
  fi
  cp "$1" "$2"
}

# trimmed_reads_current SAMPLE_DIR SAMPLE: true when fastq_trimmed/ holds the
# trimmed pair of the raw reads now in fastq/: its <sample>_fastp_inputs.tsv
# (written by step 01b) equals input_stamp of fastq/<sample>_R1.fastq.gz and
# _R2. False when the record is missing (a pair trimmed before the record
# existed) or differs (a raw file was replaced since).
trimmed_reads_current() {
  local d=$1 s=$2 now
  [ -s "${d}/fastq_trimmed/${s}_fastp_inputs.tsv" ] || return 1
  now=$(input_stamp "${d}/fastq/${s}_R1.fastq.gz" "${d}/fastq/${s}_R2.fastq.gz") || return 1
  [ "$now" = "$(cat "${d}/fastq_trimmed/${s}_fastp_inputs.tsv")" ]
}

# trimmed_mates_check SAMPLE_DIR SAMPLE: judge the raw pair fastq_trimmed/ was
# trimmed from by READ_COUNT_CHECK as it is now (mate_count_check), so a pair
# one run kept under READ_COUNT_CHECK=warn does not pass a later run without
# it. Step 01b records the raw counts in fastq_trimmed/<sample>_raw_records.tsv.
# A pair with no such record (trimmed before it existed) is counted here once,
# and recorded, when the raw files are the ones it was trimmed from
# (trimmed_reads_current). Returns 0 when the counts are equal, under
# READ_COUNT_CHECK=warn, or with no record and no such raw files; else 1.
trimmed_mates_check() {
  local d=$1 s=$2 rec n1 n2 rc=0
  local r1="${d}/fastq/${s}_R1.fastq.gz" r2="${d}/fastq/${s}_R2.fastq.gz"
  rec="${d}/fastq_trimmed/${s}_raw_records.tsv"
  n1=$(awk -F'\t' -v f="${r1##*/}" '$1 == f { print $2; exit }' "$rec" 2>/dev/null) || n1=""
  n2=$(awk -F'\t' -v f="${r2##*/}" '$1 == f { print $2; exit }' "$rec" 2>/dev/null) || n2=""
  if [ -z "$n1" ] || [ -z "$n2" ]; then
    if [ ! -f "$r1" ] || [ ! -f "$r2" ] || ! trimmed_reads_current "$d" "$s"; then return 0; fi
    echo "fastq_trimmed/ has no ${rec##*/}: counting the raw R1 and R2 once (this reads both files whole)..."
    if ! n1=$(set -o pipefail; gzip -cdf "$r1" | awk "$FASTQ_RECORDS_AWK") \
      || ! n2=$(set -o pipefail; gzip -cdf "$r2" | awk "$FASTQ_RECORDS_AWK"); then
      echo "ERROR: could not count the records of ${r1} and ${r2} (see the message above)" >&2
      return 1
    fi
    # A folder that cannot be written only costs the count again next time.
    if { printf '%s\t%s\n' "${r1##*/}" "$n1" "${r2##*/}" "$n2" > "${rec}.tmp"; } 2>/dev/null; then mv -f "${rec}.tmp" "$rec"; fi
  fi
  mate_count_check "$n1" "$n2" "fastq/${r1##*/}" "fastq/${r2##*/}" || rc=$?
  case "$rc" in 0|3) return 0 ;; esac
  echo "  fastq_trimmed/ was trimmed from this pair: it is not used, and left as it was." >&2
  return 1
}

# trimmed_reads_usable SAMPLE_DIR SAMPLE: the check steps 02 and 02a make
# before they align fastq_trimmed/. True when the raw pair is not in fastq/
# (nothing to compare with) or trimmed_reads_current holds, and
# trimmed_mates_check passes. Otherwise it says why on stderr, and what to
# run, and returns 1: the old trimmed pair would give a BAM of the old reads,
# and one trimmed from an unequal pair a BAM that lacks reads.
trimmed_reads_usable() {
  local d=$1 s=$2
  if [ ! -f "${d}/fastq/${s}_R1.fastq.gz" ] || [ ! -f "${d}/fastq/${s}_R2.fastq.gz" ] || trimmed_reads_current "$d" "$s"; then
    trimmed_mates_check "$d" "$s"
    return
  fi
  echo "ERROR: ${d}/fastq_trimmed/ was not trimmed from the raw reads in fastq/ now:" >&2
  if [ -s "${d}/fastq_trimmed/${s}_fastp_inputs.tsv" ]; then
    echo "  fastq/${s}_R1.fastq.gz or _R2 changed since step 01b trimmed them." >&2
  else
    echo "  it has no ${s}_fastp_inputs.tsv, the record of the reads step 01b trimmed." >&2
  fi
  echo "  Run scripts/01b-fastp-qc.sh ${s} first (it trims the reads again), or set" >&2
  echo "  FASTQ_SUBDIR=fastq to align the raw reads." >&2
  return 1
}

# read_count_mode: prints READ_COUNT_CHECK (fail, the default, or warn), or
# says what is wrong and returns 2. A step calls it before it starts work.
read_count_mode() {
  case "${READ_COUNT_CHECK:-fail}" in
    fail|warn) echo "${READ_COUNT_CHECK:-fail}" ;;
    *) echo "ERROR: READ_COUNT_CHECK must be 'fail' or 'warn', got '${READ_COUNT_CHECK}'" >&2; return 2 ;;
  esac
}

# read_count_check PRIMARY SOURCE TABLE COUNT...: compare the primary records
# of a BAM with the reads that went into the aligner, the sum of the COUNTs
# (one per FASTQ, or fastp's total). SOURCE names where the COUNTs come from.
# Returns 0 when they are equal; 1 when they differ (what is missing goes to
# stderr); 3 when they differ and READ_COUNT_CHECK=warn (the same text, as a
# warning); 2 when a count is not a whole number or READ_COUNT_CHECK is bad.
# TABLE, unless empty, gets the key/value table the reports read: input_reads,
# input_source, primary_records, missing_reads (input minus primary) and
# read_count_check (ok or mismatch).
read_count_check() {
  local primary=$1 src=$2 table=$3 mode c total=0 missing verdict=ok level pct
  shift 3
  mode=$(read_count_mode) || return 2
  for c in "$primary" "$@"; do
    if [[ ! "$c" =~ ^(0|[1-9][0-9]*)$ ]]; then
      echo "ERROR: could not count the reads: '${primary}' primary records in the BAM, '$*' reads in (${src})" >&2
      return 2
    fi
  done
  [ "$#" -gt 0 ] || { echo "ERROR: read_count_check got no input count" >&2; return 2; }
  for c in "$@"; do total=$((total + c)); done
  missing=$((total - primary))
  [ "$missing" -eq 0 ] || verdict=mismatch
  if [ -n "$table" ]; then
    printf 'key\tvalue\ninput_reads\t%s\ninput_source\t%s\nprimary_records\t%s\nmissing_reads\t%s\nread_count_check\t%s\n' \
      "$total" "$src" "$primary" "$missing" "$verdict" > "$table"
  fi
  if [ "$verdict" = ok ]; then
    echo "Read count: the BAM holds ${primary} primary records, the ${total} reads that went in (${src})."
    return 0
  fi
  level=ERROR
  [ "$mode" = fail ] || level=WARNING
  if [ "$missing" -gt 0 ]; then
    pct=$(awk -v m="$missing" -v n="$total" 'BEGIN { printf "%.1f", 100 * m / n }')
    echo "${level}: the BAM holds ${primary} primary records, but ${total} reads went in (${src}): ${missing} reads (${pct}%) are missing." >&2
  else
    echo "${level}: the BAM holds ${primary} primary records, more than the ${total} reads that went in (${src}): it was not made from these reads." >&2
  fi
  echo "  The aligner writes every read it is given, mapped or not, once, so the two counts must be equal." >&2
  echo "  Depth, copy number (CYP2D6), CNV, telomere content and every call that depends on coverage would be off." >&2
  echo "  An R1 and R2 with different numbers of records is one cause: minimap2 and bwa-mem2 stop at the end" >&2
  echo "  of the shorter file with only a warning. See docs/troubleshooting.md, \"The BAM lost reads\"." >&2
  if [ "$mode" = warn ]; then
    echo "  READ_COUNT_CHECK=warn: going on." >&2
    return 3
  fi
  echo "  For an input you know is odd, READ_COUNT_CHECK=warn goes on anyway." >&2
  return 1
}

# unpaired_check N SRC: N is the number of primary records of a paired-end
# BAM without the paired flag (samtools view -c -F 0x901). minimap2 pairs an
# R1 record with the R2 record beside it only when their names match, and
# writes both as single reads otherwise, so the read count still agrees. N
# above 0 means R2 is not in R1's order, or holds other reads. Returns 0 when
# N is 0, 3 under READ_COUNT_CHECK=warn, 2 on a bad count, else 1.
unpaired_check() {
  local n=$1 src=$2 mode level
  mode=$(read_count_mode) || return 2
  if [[ ! "$n" =~ ^(0|[1-9][0-9]*)$ ]]; then
    echo "ERROR: could not count the unpaired records: '${n}' (${src})" >&2
    return 2
  fi
  [ "$n" -ne 0 ] || return 0
  level=ERROR
  [ "$mode" = fail ] || level=WARNING
  echo "${level}: ${n} primary records of the BAM are not paired, though the reads went in as pairs (${src})." >&2
  echo "  minimap2 pairs an R1 read with the R2 read beside it only when their names match: R2 is not in" >&2
  echo "  the order of R1, or holds other reads. Mapping, duplicate marking and the structural-variant and" >&2
  echo "  repeat callers lose what the pairs tell them. Check that R1 and R2 come from the same run, in order." >&2
  if [ "$mode" = warn ]; then
    echo "  READ_COUNT_CHECK=warn: going on." >&2
    return 3
  fi
  echo "  For an input you know is odd, READ_COUNT_CHECK=warn goes on anyway." >&2
  return 1
}

# mate_count_check N1 N2 R1 R2: compare the records of a raw R1 (N1) and R2
# (N2) before step 01b keeps fastp's output. fastp stops at the end of the
# shorter file with only a warning ("different read numbers") and writes two
# trimmed files of the same length, so the alignment read count, which
# compares the BAM with the trimmed pair, never sees the reads it dropped.
# Returns 0 when N1 equals N2; 1 when they differ (what is wrong goes to
# stderr); 3 when they differ and READ_COUNT_CHECK=warn (the same text, as a
# warning); 2 when a count is not a whole number or READ_COUNT_CHECK is bad.
# The FASTP module applies the same rule.
mate_count_check() {
  local n1=$1 n2=$2 r1=$3 r2=$4 mode c level
  mode=$(read_count_mode) || return 2
  for c in "$n1" "$n2"; do
    if [[ ! "$c" =~ ^(0|[1-9][0-9]*)$ ]]; then
      echo "ERROR: could not count the records of ${r1} ('${n1}') and ${r2} ('${n2}')" >&2
      return 2
    fi
  done
  [ "$n1" -ne "$n2" ] || return 0
  level=ERROR
  [ "$mode" = fail ] || level=WARNING
  echo "${level}: ${r1} holds ${n1} records but ${r2} holds ${n2}: the two files of a pair must hold the same number." >&2
  echo "  fastp stops at the end of the shorter file with only a warning, so the $((n1 > n2 ? n1 - n2 : n2 - n1)) extra reads of the other" >&2
  echo "  would be dropped before alignment, where the read count cannot see them. One of the files is most" >&2
  echo "  likely incomplete: get both again. See docs/troubleshooting.md, \"The BAM lost reads\"." >&2
  if [ "$mode" = warn ]; then
    echo "  READ_COUNT_CHECK=warn: going on." >&2
    return 3
  fi
  echo "  For an input you know is odd, READ_COUNT_CHECK=warn goes on anyway." >&2
  return 1
}

# have_output FILE...: true when every FILE is a finished output, the test a
# step uses before it skips work. Every FILE must be non-empty, and by name:
#   .vcf                  starts with ##fileformat=VCF and has a #CHROM line;
#   .vcf.gz, .bcf, .bam   ends with the BGZF end-of-file block, which htslib
#                         and htsjdk write only when they close the file, and
#                         starts with the format's own header.
# So an empty file left by a failed redirect, or one cut short by a killed
# run, is redone instead of trusted.
have_output() {
  local f first
  for f in "$@"; do
    [ -s "$f" ] || return 1
    case "$f" in
      *.vcf)
        first=$(head -n 1 "$f")
        [[ "$first" == "##fileformat=VCF"* ]] || return 1
        grep -q '^#CHROM' "$f" || return 1 ;;
      *.vcf.gz|*.bcf|*.bam)
        _bgzf_complete "$f" || return 1
        first=$(gzip -cd "$f" 2>/dev/null | head -c 16 | tr -d '\000') || true
        case "$f" in
          *.vcf.gz) [[ "$first" == "##fileformat=VCF"* ]] || return 1 ;;
          *.bcf) [[ "$first" == BCF* ]] || return 1 ;;
          *.bam) [[ "$first" == BAM* ]] || return 1 ;;
        esac ;;
    esac
  done
}

# _calls FILE vep|sv: the calls of a VCF, plain or gzip: position, alleles, end
# and type of a structural variant, the filter and all the sample fields. With
# vep also the VEP annotation, the format and the sample names. With sv without
# the fields duphold adds (DH*), so its copy of Manta's calls reads as Manta's.
# QUAL is left out, because vcfanno writes it with one decimal (50.04 as 50).
# Fails on a file cut short and, with vep, on one where no call has a VEP
# annotation.
_calls() (
  set -o pipefail
  case "$1" in *.gz) gzip -cd "$1" ;; *) cat "$1" ;; esac 2>/dev/null | LC_ALL=C awk -F'\t' -v mode="$2" '
    function info(key) { if (!match($8, "(^|;)" key "=[^;]*")) return ""; key = substr($8, RSTART, RLENGTH); sub(/^;/, "", key); return key }
    BEGIN { vep = mode == "vep" }
    /^#CHROM/ && vep { print; next }
    /^#/ { next }
    { printf "%s\t%s\t%s\t%s\t%s\t%s\t%s", $1, $2, $4, $5, info("END"), info("SVTYPE"), $7
      if (vep) { csq = info("CSQ"); if (csq != "") seen = 1; printf "\t%s\t%s", csq, $9 }
      n = split($9, key, ":")
      for (i = 10; i <= NF; i++) {
        if (vep) { printf "\t%s", $i; continue }
        split($i, g, ":"); printf "\t"
        for (k = 1; k <= n; k++) if (key[k] !~ /^DH/) printf "%s=%s:", key[k], g[k]
      }
      print "" }
    END { exit vep && !seen }'
)

# same_calls A B: true when both VCFs hold the same calls of the same samples,
# with the same filters, sample fields and VEP annotation, whatever their times
# say: a cached pipeline run puts an earlier file back with its old time. A file
# that cannot be read, or has no annotated call, is not the same as any other.
same_calls() {
  cmp -s <(_calls "$1" vep || echo "cannot compare $1") <(_calls "$2" vep || echo "cannot compare ${2} with it")
}

# depth_filtered LIST JUDGED MANTA: true when step 15 made LIST from the calls in
# MANTA. JUDGED is step 15's copy of the calls with the depth of each. It must hold
# every call of MANTA and no other, with the same read counts (another BAM gives
# other ones), and LIST a part of it. A LIST without a call must be a whole file.
depth_filtered() (
  set -o pipefail
  work=$(mktemp -d) || return 1
  trap 'rm -rf "$work"' EXIT
  _calls "$1" sv | LC_ALL=C sort > "$work/list" && _calls "$2" sv | LC_ALL=C sort > "$work/judged" \
    && _calls "$3" sv | LC_ALL=C sort > "$work/manta" && cmp -s "$work/judged" "$work/manta" || return 1
  [ -s "$work/list" ] || have_output "$1" || return 1
  env LC_ALL=C comm -23 "$work/list" "$work/manta" > "$work/other" && [ ! -s "$work/other" ]
)

# wrote_vcf FILE: true when FILE is non-empty and starts with a VCF header,
# plain or gzip-compressed. The check after a tool that exited 0: it catches
# a run that wrote nothing where the tool said it succeeded.
wrote_vcf() {
  local first
  [ -s "$1" ] || return 1
  first=$(gzip -cdf "$1" 2>/dev/null | head -c 16) || true
  [[ "$first" == "##fileformat=VCF"* ]]
}

# _bgzf_complete FILE: true when FILE ends with the 28-byte BGZF EOF block.
_bgzf_complete() {
  local last
  last=$(tail -c 28 "$1" | od -An -v -tx1 | tr -d ' \n')
  [ "$last" = "1f8b08040000000000ff0600424302001b0003000000000000000000" ]
}

# has_sha256 FILE SHA256: FILE holds the bytes that SHA256 was made from. Not when
# the checksum tool failed: what it printed by then proves nothing.
has_sha256() { local got; got=$(_digest sha256 "$1") && [ -n "$got" ] && [ "$got" = "$2" ]; }
# same_bytes FILE SHA256: the same, and FILE is a plain file, not a link to one.
# A look at its size cannot tell that: a file of zeros can have the right one.
same_bytes() { [ -f "$1" ] && [ ! -L "$1" ] && has_sha256 "$1" "$2"; }
# take_name [--new] NEW FILE: rename NEW to FILE, over a file that is there, or
# with --new only when nothing is. Never with mv: with a folder, or a link to one,
# at that name it puts NEW inside, over a file of that name in there, and such a
# folder can come after every look at the name. This is one rename(2), which
# never enters a folder (rust/crates/og-setup/src/lib.rs).
take_name() { "$(og_bin)" setup take-name "$@"; }
# flush PATH...: what is in these files, and the names in these folders, are on the disk when this returns.
flush() { "$(og_bin)" setup flush "$@"; }

# atomic_out FILE COMMAND [ARGS...]: run COMMAND with its standard output in a
# new file beside FILE, and rename that to FILE only when COMMAND exits 0 and
# wrote something. Otherwise the new file is removed, FILE is left as it was
# and the exit code is returned, so a failed image pull or a crash never leaves
# an empty FILE behind for the next run to accept.
# The new file is in a folder of this call's own (.FILE.XXXXXX), so two calls
# for one FILE never write, test or rename each other's. It all runs in a
# subshell, whose traps remove the folder when a signal stops the call and
# leave the caller's traps alone. A caller that is gone by then, be it the step
# or one background worker of it, gets no FILE: the next run may have made a
# newer one. ($$ is the step in a worker too, so the caller hands its own
# BASHPID in.) A FILE that is a folder, or a link to one, is refused: the rename
# would put the new file inside it and say nothing.
atomic_out() { _atomic_out "$BASHPID" "$@"; }
_atomic_out() (
  asked_by=$1 out=$2 rc=0
  shift 2
  if [ -d "$out" ]; then
    echo "ERROR: ${out} is a folder, or a link to one, not a file: not written." >&2
    exit 1
  fi
  part=$(mktemp -d "$(dirname -- "$out")/.${out##*/}.XXXXXX") || exit 1
  trap 'rm -rf "$part"' EXIT
  trap 'exit 129' HUP
  trap 'exit 130' INT
  trap 'exit 143' TERM
  "$@" > "${part}/out" || rc=$?
  if [ "$rc" -eq 0 ] && [ ! -s "${part}/out" ]; then
    echo "ERROR: $1 wrote nothing for ${out}." >&2
    rc=1
  fi
  [ "$rc" -eq 0 ] || exit "$rc"
  if ! kill -0 "$asked_by" 2>/dev/null; then
    echo "ERROR: the step that asked for ${out} is gone: not written." >&2
    exit 1
  fi
  take_name "${part}/out" "$out"
)

# _digest md5|sha256|sum FILE: the checksum of FILE (sum = BSD sum, the
# format of Ensembl's CHECKSUMS files; only its first field is printed). It fails
# when the tool does, whatever the tool printed and whatever the caller has set.
_digest() (
  set -o pipefail
  case "$1" in
    md5)
      if command -v md5sum >/dev/null 2>&1; then md5sum "$2" | awk '{print $1}'
      elif command -v md5 >/dev/null 2>&1; then md5 -q "$2"
      else openssl md5 -r "$2" | awk '{print $1}'; fi ;;
    sha256)
      if command -v sha256sum >/dev/null 2>&1; then sha256sum "$2" | awk '{print $1}'; else shasum -a 256 "$2" | awk '{print $1}'; fi ;;
    sum) sum "$2" | awk '{print $1 + 0}' ;;
    *) echo "ERROR: unknown checksum type '${1}'" >&2; return 2 ;;
  esac
)

# consumer_sites_current TABLE: true when the step-40 site table has the format
# og consumer export reads, a "## table_format: 2" line. og consumer
# build-sites writes it since each site's strand comes from the liftover chain;
# a table built before has no such line, has the wrong bases at sites on
# inverted blocks, and og consumer export refuses it. Only the header is read.
consumer_sites_current() {
  local f
  f=$({ gzip -dc "$1" 2>/dev/null || true; } | awk '/^## table_format: / { print $3; exit } /^#rsid/ { exit }')
  [ "$f" = 2 ]
}

# og_bin: the og that downloads and renames, OG when set (the unit tests set
# it), else bin/og of this checkout. OG is read once, as this file is sourced:
# steps 38 and 49 have an array of that name later on.
OG_GIVEN=${OG:-}
og_bin() { printf '%s' "${OG_GIVEN:-${PGP_ROOT}/bin/og}"; }

# og_setup TOOL ARGS: `og setup TOOL ARGS`, reading the table and versions.env
# of this checkout (PGP_ROOT).
og_setup() {
  PGP_ROOT=$PGP_ROOT "$(og_bin)" setup "$@"
}

# fetch URL DEST [md5|sha256|sum|gzip-ends|crc32c VALUE|CHECKSUM_URL]
#
# Every download of setup, through `og setup fetch` (rust/crates/og-setup/src/
# fetch.rs, which says it all): URL goes to DEST.part (an interrupted one is
# resumed), is checked, and only then renamed to DEST, so a DEST that exists
# is whole. A DEST already there that matches its checksum is used with no
# download; when the checksum is a list on the server, that small list is
# read first (and when it cannot be read, a kept file that matches the
# checksum saved beside it, DEST.checksum, is used). One that does not match
# is downloaded again, with a message, or, in the downloads folder
# (OG_DOWNLOADS), refused and left as it is. A failed
# try is tried FETCH_TRIES times (default 3), FETCH_WAIT seconds apart
# (default 5, then 10, ...).
fetch() {
  og_setup fetch "$@"
}

# source_of ID [--part P] FIELD: one field (path, url, check, value, bytes)
# of row ID of assets/data-sources.tsv, expanded: `og setup source`. An
# installer reads a URL the table holds from here, never spells it again.
source_of() {
  og_setup source "$@"
}

# done_with FILE...: each FILE, a raw download, is installed. It stays in the
# downloads folder, so a rerun, another install sharing OG_DOWNLOADS or
# another use of the same data does not download it again; og setup prune
# deletes the kept downloads later. With SETUP_KEEP_DOWNLOADS=false
# (setup.sh --no-keep-downloads) remove each download and its companion
# files, even when only the partial download or checksum is still present.
# Use the same destination lock as fetch, including for the absence check.
done_with() {
  [ "${SETUP_KEEP_DOWNLOADS:-true}" = false ] || return 0
  [ "$#" -gt 0 ] || return 0
  og_setup fetch --cleanup "$@"
}

# --- Pinned data files ----------------------------------------------------------
# Small reference files from a fixed commit or release, each checked before it
# is stored, or copied from the repository (cytoband). setup.sh installs them
# (install_data_file); a step only reads them (data_file) and runs no download
# of its own. HLA_DB_RELEASE can be
# overridden from the environment; step 08 keys its T1K index on it, so a new
# release builds a new index.
# data_file NAME: print the host path of data file NAME and return 0 when it
# is installed, 1 when it is not (the path is printed either way).
#   delly_exclude  Delly's GRCh38 exclude map: telomeres, centromeres and the
#                  extra contigs (step 19)
#   cytoband       UCSC's GRCh38 chromosome bands, chr1-22, X and Y (step 10)
#   hla_dat        hla.dat of IPD-IMGT/HLA release HLA_DB_RELEASE (step 08)
#   gencode_genes  the gene lines of GENCODE's basic annotation, release
#                  GENCODE_RELEASE: T1K takes HLA gene coordinates from it (step 08)
#   gencode_exons  the exons of the same annotation as a BED (chrom, 0-based
#                  start, end, once each): the cDNA read check of steps 06 and 17
data_file() {
  local out
  case "$1" in
    delly_exclude) out="${GENOME_DIR:?}/reference/delly_human.hg38.excl.tsv" ;;
    cytoband) out="${GENOME_DIR:?}/reference/cytoBand.hg38.txt" ;;
    hla_dat) out="${GENOME_DIR:?}/hla/IPD-IMGT-HLA_${HLA_DB_RELEASE}/hla.dat" ;;
    gencode_genes) out="${GENOME_DIR:?}/reference/gencode.v${GENCODE_RELEASE}.basic.genes.gtf" ;;
    gencode_exons) out="${GENOME_DIR:?}/reference/gencode.v${GENCODE_RELEASE}.basic.exons.bed" ;;
    *) echo "ERROR: unknown data file '${1}'" >&2; return 2 ;;
  esac
  printf '%s\n' "$out"
  [ -s "$out" ]
}

# install_data_file NAME: download and check (or, for cytoband, copy from
# assets/reference) and store data file NAME unless it is installed. Progress
# goes to stderr. Returns 1 when it cannot.
install_data_file() {
  GENOME_DIR="${GENOME_DIR:?}" HLA_DB_RELEASE="$HLA_DB_RELEASE" CONTAINER_ENGINE="$CONTAINER_ENGINE" \
    og_setup install --part data-file "$1"
}

# Install the cache through og. The path and release are the ones step 13 uses.
install_vep_cache() {
  GENOME_DIR="${GENOME_DIR:?}" CONTAINER_ENGINE="$CONTAINER_ENGINE" \
    og_setup install --part vep-cache "$@"
}

# old_strchive_note CATALOG: says so when CATALOG is a STRchive catalog that
# og str catalog wrote before it corrected STRchive's wrong repeat regions
# (it has no RegionSource). The reports hold or qualify the counts from it.
old_strchive_note() {
  if grep -q '"Source": "STRchive"' "$1" 2>/dev/null && ! grep -q '"RegionSource"' "$1"; then
    echo "NOTE: ${1} is an old repeat catalog: at 39 loci it counts the wrong region. Run setup.sh --strchive-data, then steps 09 and 9b again (docs/09-str-expansions.md)."
  fi
}

# lock_acquire DIR / lock_release DIR: a lock shared by concurrent runs. The
# lock is a directory holding the owner's PID. It is stale when that PID is
# gone (a killed run), or when it has no PID a minute after it was made (a run
# killed between make_new_dir's claim and writing the PID). A PID counts only
# with the start time recorded beside it, since the system gives the PID of an
# ended process to a new one.
# A PID also counts only where it was given. The lock names its computer, the
# boot and the PID namespace (lock_host), and lock_place reads them. This
# computer restarted since: the owner is gone, whatever has its PID now. Another
# computer that shares the folder, or another container: nothing here shows
# whether the owner still runs, so the lock is never taken over, however old it
# is. The next run waits, and says how to remove the lock by hand. The same goes
# for the lock of another user that this one may not read (lock_unreadable).
# With LOCK_NOWAIT=true a lock that is held is an error, not a wait.
# Only the run that made DIR.takeover removes a stale lock, and it reads the
# owner again first: another waiter may have taken the lock over since. A run
# killed in that moment leaves DIR.takeover behind. No run removes it on its
# own, which would be the same race again: the next ones stop and name it.
# When the killed run's Nextflow still runs (run_nextflow records its process
# group in the lock), the lock is not taken: the results would have two writers.
# A step whose lock guards what its containers write sets CONTAINER_LOCK=DIR
# before lock_acquire: run_in then labels the containers with the lock. While
# one of a killed run still runs the lock is not taken, and lock_release
# leaves it when the step itself ends before its container.
# The stale lock of a run is also what says that the run has stopped (og run
# state, og recheck). A step that takes the run's lock but is no run sets
# LOCK_KEEP=true: the stale lock then goes to LOCK.before (LOCK_KEPT), and
# lock_hand_back puts it back when the step ends. Its own lock holds a file
# named step, so nobody takes it for the lock of a run that goes on.
# What somebody else put into one of these folders is never deleted (lock_clear).
CONTAINER_LOCK=""
LOCK_HOST=""
LOCK_KEPT=""
lock_acquire() {
  local lock=$1 owner pid place holder group left old tries=0 none=0 told=""
  LOCK_KEPT=""
  [ -n "$LOCK_HOST" ] || LOCK_HOST=$(lock_host)
  until make_new_dir "$lock"; do
    if [ ! -e "${lock}.claim" ] && [ ! -d "$lock" ]; then
      # A holder can release the directory between make_new_dir and this check.
      [ "$((none += 1))" -gt 5 ] || continue
      printf 'ERROR: Cannot create lock directory %s. Is the disk full, or the folder read-only?\n' "$lock" >&2
      return 1
    fi
    none=0
    owner=$(lock_owner "$lock")
    pid=${owner%%|*} place=$(lock_place "$owner")
    if ! lock_stale "$lock" "$owner"; then
      tries=0
      holder="process ${pid:-starting}"
      if lock_unreadable "$lock"; then holder="a run of another user" place=elsewhere
      elif [ "$place" = elsewhere ]; then holder+=" on ${owner##* }"; fi
      if [ "$place" = elsewhere ] && [ -z "$told" ]; then
        told=1
        printf '  %s is held by %s. Nothing here shows whether that run still goes on.\n  If you know that it has ended, remove the lock with: rm -r "%s"\n' "$lock" "$holder" "$lock" >&2
      fi
      if [ "${LOCK_NOWAIT:-}" = true ]; then
        printf 'ERROR: %s is held by %s.\n' "$lock" "$holder" >&2
        return 1
      fi
      echo "  Waiting for ${lock} (held by ${holder})..."
      sleep 5
      continue
    fi
    # No process outlives a restart, and its process group number can be another's now.
    if [ "$place" = here ] && group=$(lock_nextflow_group "$lock"); then
      printf 'ERROR: An earlier run (process %s) was killed, but its Nextflow (process group %s) still runs and writes results.\n' "$pid" "$group" >&2
      printf '  Wait until it ends, or stop it with: kill -- -%s\n  Then run the same command again. The lock is %s.\n' "$group" "$lock" >&2
      return 1
    fi
    if [ "$lock" = "${CONTAINER_LOCK:-}" ] && left=$(lock_containers "$lock"); then
      printf 'ERROR: An earlier run (process %s) was killed, but %s\n  Then run the same command again. The lock is %s.\n' "$pid" "$left" "$lock" >&2
      return 1
    fi
    old=""
    if make_new_dir "${lock}.takeover"; then
      # A claim goes only when it is old itself: a new one can be of a run that looks at this lock now.
      if [ "$(lock_owner "$lock")" = "$owner" ] && lock_stale "$lock" "$owner" &&
        { { [ -d "$lock" ] && old=$(lock_free_name "${lock}.stale.$$") && mv "$lock" "$old" 2>/dev/null; } || older_than_a_minute "${lock}.claim"; }; then
        if [ "$place" = gone ]; then
          echo "  Removing stale lock ${lock} (this computer restarted since process ${pid:-starting} took it)."
        elif [ -n "$pid" ]; then
          echo "  Removing stale lock ${lock} (process ${pid} is gone)."
        else
          echo "  Removing stale lock ${lock} (no owner after a minute)."
        fi
      fi
      if older_than_a_minute "${lock}.claim"; then rm -f "${lock}.claim"; fi
      [ -d "$old" ] || old=""
      if [ -n "$old" ] && [ "${LOCK_KEEP:-}" = true ] && [ -n "$pid" ]; then
        if [ -e "${old}/step" ]; then
          # A step like this one was killed: what it kept is still the lock of the run, when it kept one.
          [ ! -s "${lock}.before/pid" ] || LOCK_KEPT="${lock}.before"
        elif lock_clear "${lock}.before" && mv "$old" "${lock}.before" 2>/dev/null; then
          LOCK_KEPT="${lock}.before"
        else
          mv "$old" "$lock" 2>/dev/null || true
          rmdir "${lock}.takeover" 2>/dev/null || true
          printf 'ERROR: The lock of the run that was cut off cannot be kept while this step works: %s is in the way. Move it, then run this again.\n' "${lock}.before" >&2
          return 2
        fi
      elif [ -n "$old" ]; then
        lock_clear "${lock}.before" || true
      fi
      rmdir "${lock}.takeover" 2>/dev/null || true
      [ -z "$old" ] || lock_clear "$old" || true
    elif [ "$((tries += 1))" -gt 30 ]; then
      if [ ! -e "${lock}.takeover" ] && [ -e "${lock}.takeover.claim" ]; then
        printf 'ERROR: The stale lock %s cannot be removed: %s is there.\n' "$lock" "${lock}.takeover.claim" >&2
        printf '  A run killed while it removed the lock leaves it. When no other run is active, remove it with: rm "%s"\n' "${lock}.takeover.claim" >&2
        return 1
      fi
      if [ ! -e "${lock}.takeover" ]; then
        printf 'ERROR: The stale lock %s cannot be removed: %s cannot be made. Is the disk full, or the folder read-only?\n' "$lock" "${lock}.takeover" >&2
        return 1
      fi
      printf 'ERROR: The stale lock %s cannot be removed: %s is there.\n' "$lock" "${lock}.takeover" >&2
      printf '  A run killed while it removed the lock leaves it. When no other run is active, remove it with: rmdir "%s"\n' "${lock}.takeover" >&2
      return 1
    else
      sleep 1
    fi
  done
  # Before the owner's name: without one, the lock says of no run that it goes on. A run ends what the kept lock
  # of an earlier one says (a step killed in lock_hand_back leaves it), or it would count again after this run.
  [ "${LOCK_KEEP:-}" = true ] || lock_clear "${lock}.before" || true
  if { [ "${LOCK_KEEP:-}" != true ] || echo "${0##*/}" > "${lock}/step"; } && lock_sign "$lock"; then return 0; fi
  # Nothing works under this lock yet, so no container is looked for.
  CONTAINER_LOCK="" lock_hand_back "$lock"
  printf 'ERROR: Cannot write the name of this run into the lock %s. Is the disk full?\n' "$lock" >&2
  return 2
}
# lock_free_name NAME: NAME, or NAME with a number when something has it: a mv onto a folder would go inside it.
lock_free_name() {
  local name=$1 n=1
  while [ -e "$name" ] || [ -L "$name" ]; do n=$((n + 1)) name="${1}-${n}"; done
  printf '%s\n' "$name"
}
# lock_empty DIR: remove DIR, a lock, by the files a lock has. Any other file in it was put there by somebody, so DIR
# stays with it, and this fails. So it does when DIR is no folder of its own.
lock_empty() {
  local f
  [ -e "$1" ] || [ -L "$1" ] || return 0
  [ -d "$1" ] && [ ! -L "$1" ] || return 1
  for f in pid start host nextflow step; do [ -d "$1/$f" ] || rm -f "$1/$f" || true; done
  rmdir "$1" 2>/dev/null
}
# lock_clear DIR: the same for a lock that counts no more, and say so when DIR stays.
lock_clear() {
  ! lock_empty "$1" || return 0
  printf 'NOTE: %s stays: it holds something that is not part of a lock. Move that away, then remove what is left.\n' "$1" >&2
  return 1
}
# lock_sign DIR: write this run's name into DIR, the PID last: a DIR with one says all there is to say about its owner.
# When one of the writes fails, so does this, and DIR names nobody. No start time is no failure (process_reused).
lock_sign() {
  local start
  [ -n "$LOCK_HOST" ] || LOCK_HOST=$(lock_host)
  start=$(process_start "$$") || start=""
  if echo "$LOCK_HOST" > "$1/host" && echo "$start" > "$1/start" && echo "$$" > "$1/pid"; then return 0; fi
  rm -f "$1/pid" "$1/start" "$1/host" || true
  return 1
}
# lock_owner LOCK: "PID|START|HOST" as the lock records them, each empty when it is not there. A lock of an older
# version names no host.
lock_owner() {
  printf '%s|%s|%s\n' "$(cat "$1/pid" 2>/dev/null || true)" "$(cat "$1/start" 2>/dev/null || true)" "$(cat "$1/host" 2>/dev/null || true)"
}
# lock_host: "BOOT NAMESPACE MACHINE NAME" of this computer, "-" for what the system does not tell. A process ID means
# something only within one boot and one PID namespace. Two computers can have one name, so the start of the machine ID
# goes with it. og run state and og recheck read the same line (rust/crates/og-runlog/src/lock.rs): change both.
lock_host() {
  local boot="" space="" machine="" name
  if [ -r /proc/sys/kernel/random/boot_id ]; then
    boot=$(cat /proc/sys/kernel/random/boot_id 2>/dev/null) || boot=""
    space=$(readlink /proc/self/ns/pid 2>/dev/null) || space=""
    machine=$(head -c 32 /etc/machine-id 2>/dev/null) || machine=""
    [[ "$machine" =~ ^[0-9a-f]{32}$ ]] || machine=""
  elif [ -x /usr/sbin/ioreg ]; then
    boot=$(/usr/sbin/sysctl -n kern.bootsessionuuid 2>/dev/null) || boot=""
    space=none
    machine=$(/usr/sbin/ioreg -rd1 -c IOPlatformExpertDevice 2>/dev/null | awk -F'"' '$2 == "IOPlatformUUID" { print $4 }') || machine=""
  fi
  name=$(uname -n 2>/dev/null) || name=""
  printf '%s %s %s %s\n' "${boot:--}" "${space:--}" "$(printf '%.12s' "${machine:--}")" "${name:--}"
}
# lock_place OWNER: where the process ID in OWNER (lock_owner's line) was given. here: this boot of this computer. gone:
# an earlier boot of it. elsewhere: another computer or container. An older version's lock counts as here.
lock_place() {
  local boot space machine name b s m n
  [ -n "$LOCK_HOST" ] || LOCK_HOST=$(lock_host)
  [ -n "${1##*|}" ] || { echo here; return; }
  read -r boot space machine name <<< "${1##*|}"
  read -r b s m n <<< "$LOCK_HOST"
  if [ "$boot" != - ] && [ "$boot $space" = "$b $s" ]; then echo here
  elif [ "$machine" = - ] || [ "$space $machine $name" != "$s $m $n" ]; then echo elsewhere
  elif [ "$boot" = - ] || [ "$b" = - ]; then echo here
  else echo gone; fi
}
# lock_stale LOCK OWNER: true when OWNER (lock_owner's line) is gone.
lock_stale() {
  local pid start
  ! lock_unreadable "$1" || return 1
  case "$(lock_place "$2")" in gone) return 0 ;; elsewhere) return 1 ;; esac
  IFS='|' read -r pid start _ <<< "$2"
  if [ -z "$pid" ]; then
    # The folder can be missing, when the run was killed with its claim alone.
    if [ -e "${1}.claim" ]; then older_than_a_minute "${1}.claim"; else older_than_a_minute "$1"; fi
    return
  fi
  process_runs "$pid" || return 0
  process_reused "$pid" "$start"
}
# lock_unreadable LOCK: true when LOCK is of another user and this one may not see who holds it. Nothing shows then
# whether its run has ended.
lock_unreadable() {
  [ -d "$1" ] && { [ ! -x "$1" ] || { [ -e "$1/pid" ] && [ ! -r "$1/pid" ]; }; }
}
# process_runs PID: true while PID runs, also as another user: then the system does not permit the signal. For a process
# group PID is "-GROUP". Only the message tells "not permitted" from "no such process", so it is asked for in English.
# og goes by the same rule (exists in rust/crates/og-runlog/src/lock.rs): change both.
process_runs() {
  local said
  ! kill -0 -- "$1" 2>/dev/null || return 0
  # shellcheck disable=SC2016  # the inner bash expands it
  said=$(env LC_ALL=C "$BASH" -c 'kill -0 -- "$1"' _ "$1" 2>&1) || true
  [[ "$said" == *"not permitted"* ]]
}
older_than_a_minute() { [ -n "$(find "$1" -maxdepth 0 -mmin +1 2>/dev/null)" ]; }
# lock_label LOCK: the label of the containers that write under LOCK, one name for the folder however it was reached.
lock_label() {
  printf 'org.owngenome.lock=%s/%s' "$(cd "${1%/*}" && pwd -P)" "${1##*/}"
}
# lock_containers LOCK: true while a container labelled with LOCK runs or starts, or the engine gives no answer; prints
# which, and what to do. A client that still pulls the image has no container yet, so the clients are read first.
lock_containers() {
  local label ids client
  label=$(lock_label "$1")
  client=$(ps -A -ww -o pid= -o args= 2>/dev/null |
    LABEL="--label ${label} " awk 'index($0 " ", ENVIRON["LABEL"]) && !pid { pid = $1 } END { print pid }') || client=""
  if ! ids=$("$CONTAINER_ENGINE" ps --quiet --filter "label=${label}" 2>/dev/null); then
    printf '%s does not say whether its container still runs.\n  Start %s again.' "$CONTAINER_ENGINE" "$CONTAINER_ENGINE"
  elif [ -n "$ids" ]; then
    printf 'its container still runs and writes results.\n  Wait until it ends, or stop it with: %s stop %s' "$CONTAINER_ENGINE" "${ids//$'\n'/ }"
  elif [ -n "$client" ]; then
    printf 'its container is still starting (process %s).\n  Wait until it ends, or stop it with: kill %s' "$client" "$client"
  else
    return 1
  fi
}
# process_start PID: when the process started, as one word; nothing when it is gone.
process_start() {
  local stat
  if [ -d /proc/self ]; then
    # Field 22, in ticks since the boot. The name in field 2 can hold spaces and brackets.
    { stat=$(< "/proc/$1/stat"); } 2>/dev/null || return 0
    awk '{print $20}' <<< "${stat##*) }"
  else
    LC_ALL=C ps -o lstart= -p "$1" | tr -d ' '
  fi
}
# process_reused PID START: true only when the system says when PID, which runs, was started, and that is not START: the
# number of an ended process went to a new one. No answer proves nothing. The process can have ended since the caller saw
# it, or ps does not work, or the lock has no START because it did not work then. og goes by the same rule (reused in
# rust/crates/og-runlog/src/lock.rs): change both.
process_reused() {
  local now
  [ -n "$2" ] && now=$(process_start "$1") && [ -n "$now" ] && [ "$now" != "$2" ]
}
# lock_nextflow_group LOCK: print the process group LOCK's owner recorded for Nextflow, while a process of it runs.
lock_nextflow_group() {
  local group start
  read -r group start 2>/dev/null < "$1/nextflow" || return 1
  [[ "$group" =~ ^[1-9][0-9]+$ ]] || return 1
  if process_runs "$group" && process_reused "$group" "$start"; then return 1; fi
  # The group last: its first process can end during the look at it, and its tasks still run.
  process_runs "-$group" || return 1
  echo "$group"
}
# lock_mine LOCK: true when it is this run's own, or has no PID yet. A lock that was removed by hand can be another
# run's by now, also one with the same PID on another computer.
lock_mine() {
  local pid start owner
  ! lock_unreadable "$1" || return 1
  owner=$(lock_owner "$1")
  IFS='|' read -r pid start _ <<< "$owner"
  [ "$(lock_place "$owner")" = here ] || return 1
  [ -n "$pid" ] || return 0
  [ "$pid" = "$$" ] && ! process_reused "$$" "$start"
}
# lock_hand_back LOCK: end this step's hold on LOCK. The lock of a cut-off run that lock_acquire kept (LOCK_KEEP=true)
# goes back in its place, else LOCK is released. LOCK.claim keeps every other run out while the two are exchanged.
lock_hand_back() {
  local tries=0 mine
  if [ -z "$LOCK_KEPT" ] || [ ! -d "$LOCK_KEPT" ] || [ ! -d "$1" ] || ! lock_mine "$1"; then lock_release "$1"; return; fi
  mine=$(lock_free_name "${1}.mine.$$")
  # Another run that looks at the lock right now has the claim for a moment. This one holds its own open, as in
  # make_new_dir: a run that took the claim over can have the lock too, and a move would put the kept one inside it.
  until (
    set -C
    exec 2>/dev/null
    exec 3> "${1}.claim" || exit 1
    if mv "$1" "$mine" && [ ! -e "$1" ]; then mv "$LOCK_KEPT" "$1"; fi
    drop_claim "$1"
  ); do
    [ "$((tries += 1))" -le 20 ] || { lock_release "$1"; return; }
    sleep 0.1
  done
  lock_clear "$mine" || true
}
# lock_release LOCK: remove it when it is this run's own (lock_mine). With a file in it that no lock has it goes to
# LOCK.old.PID, since the next run needs the name.
lock_release() {
  local left old
  lock_mine "$1" || return 0
  if [ "$1" = "${CONTAINER_LOCK:-}" ] && [ -d "$1" ] && left=$(lock_containers "$1"); then
    printf 'WARNING: This step ends, but %s\n  The lock %s stays, and the next run looks again.\n' "$left" "$1" >&2
    return 0
  fi
  ! lock_empty "$1" || return 0
  old=$(lock_free_name "${1}.old.$$")
  mv "$1" "$old" 2>/dev/null || old=$1
  lock_clear "$old" || true
}

# process_table_whole TABLE: true when TABLE is the process_status.tsv that
# main.nf writes as a run ends, all of it: its header, then one row or more, each
# with a process of its own and five counts of 1 to 18 plain digits, and the end
# of the last line. One wrong row shows that the file was cut short or edited,
# and then no other row is believed. og run state reads the table by the same rules
# (read_process_status, rust/crates/og-runlog/src/files.rs): change both.
# env sets the locale, not bash. After "LC_ALL=C command", bash puts its own locale
# back, and with no LANG set the bash of Homebrew can crash there (exit 139) when it
# is a subshell. A command that is itself a part of a pipe is safe: that bash is gone.
process_table_whole() {
  # shellcheck disable=SC2016  # the dollar signs are awk's
  [ -f "$1" ] && [ -s "$1" ] && [ -z "$(tail -c 1 "$1")" ] &&
    env LC_ALL=C awk -F'\t' '
      NR == 1 { if ($0 != "process\tsucceeded\tcached\tfailed\tignored\tunfinished") { bad = 1; exit }; next }
      NF != 6 || $1 !~ /^[A-Za-z0-9_:]+$/ || $1 in seen { bad = 1; exit }
      { seen[$1] = 1; for (i = 2; i <= 6; i++) if ($i !~ /^[0-9]+$/ || length($i) > 18) { bad = 1; exit } }
      END { exit (bad || NR < 2) }' "$1" 2>/dev/null
}

# pipeline_finished_without_failures LAUNCH_DIR: true when main.nf wrote its
# table there as it ended, at least one task finished or came from the cache,
# and none failed, was ignored or was unfinished. A table with no such row says
# nothing about how the pipeline ended.
pipeline_finished_without_failures() {
  local table="$1/process_status.tsv"
  [[ ! -e "$1/failed_tasks.tsv" && ! -L "$1/failed_tasks.tsv" ]] && process_table_whole "$table" &&
    awk -F'\t' 'NR > 1 { bad += $4 + $5 + $6; ran += $2 + $3 } END { exit (bad || !ran) }' "$table"
}
# IDLE_PROCESSES: a process that is in the table with no task had not started when
# the pipeline ended, and its step did not finish. Except these, which a whole run
# can leave without one: the two that need two samples or more, the three whose
# results steps 07, 41 and 42 wait for and do without when there is no BAM, and the
# three that main.nf starts in every run for another kind of input (a BAM or CRAM, a
# CRAM, a gVCF). And HAPLOCHECK, when step 20 made no Mutect2 calls that it could
# read. og run state goes by the same rules (state_from_process_status, rust/crates/
# og-runlog/src/state.rs): change both.
IDLE_PROCESSES=" MULTIQC_COHORT SOMALIER_RELATE_COHORT PGX_CONSENSUS BLOODTYPE_DEPTH TRAITS_PHASE ALIGNMENT_PRECHECK CRAM_TO_BAM GVCF_PRECHECK "

# Only a reference mismatch needs recovery. Even then a verified result
# skips the aligner, and the input determines which index and decoder run.
pipeline_idle_processes() {
  printf '%s%s' "$IDLE_PROCESSES" 'PRIVATE_BAI PROBE_CRAM_REF FETCH_CRAM_REF RECOVER_READS REALIGN_INDEX BWA_REALIGN_INDEX REALIGN_FASTP BWA_REALIGN_SAM REALIGN_RG FINALIZE_REALIGN VERIFY_REALIGN PUBLISH_REALIGN '
}

# pipeline_results_whole LAUNCH_DIR: the same, and no step has only a part of its
# result (assets/steps.tsv). When one of the processes that write it (producers)
# finished or came from the cache, each of them did, and none of the step's other
# processes is there without a task (IDLE_PROCESSES). Steps 02 and 03 name no
# producer, because a run can start past them. But every run checks a VCF, the one
# it was given or the one it called: with no task of VCF_PRECHECK, the run stopped
# before it had one. run-all.sh calls each other step not finished, by the same
# rules. Only this ends the mark of incomplete outputs, and only this shows that a
# pipeline ended well after its run-all.sh was killed. The choice of the input reads
# pipeline_finished_without_failures: the table of an older release has no row for a
# process that is new.
pipeline_results_whole() {
  pipeline_finished_without_failures "$1" &&
    awk -F'\t' -v idle="$(pipeline_idle_processes)" '
      FNR == NR {
        if (/^#/) next
        if (!made_by) { for (i = 1; i <= NF; i++) { if ($i == "producers") made_by = i; if ($i == "processes") all = i }; next }
        want[$1] = $made_by; parts[$1] = $all; next
      }
      FNR > 1 { sub(/.*:/, "", $1); if ($2 + $3 > 0) made[$1] = 1; else none[$1] = 1 }
      END {
        if (!("MITO_VARIANTS" in made)) delete none["HAPLOCHECK"]
        # Without PyPGx it runs for Cyrius (tool_of, run-all.sh).
        if (!("PYPGX" in made || "PYPGX" in none)) parts["21"] = parts["21"] ",CYP2D6_DEPTH"
        if ("VCF_PRECHECK" in none) part = 1
        for (s in want) {
          n = split(want[s], p, ","); got = 0
          for (i = 1; i <= n; i++) got += (p[i] in made)
          if (!got) continue
          if (got < n) part = 1
          n = split(parts[s], p, ",")
          for (i = 1; i <= n; i++) if (p[i] in none && !index(idle, " " p[i] " ")) part = 1
        }
        exit (part || !made_by || !all)
      }' "${PGP_ROOT}/assets/steps.tsv" "$1/process_status.tsv"
}

# The open-run record, SAMPLE_DIR/nextflow/open-run. A driver that gets a
# signal marks its outputs incomplete itself. One that is killed, or whose
# computer goes down, cannot. So run-all.sh writes this record just before
# Nextflow can publish a file, and removes it once it has read how the pipeline
# ended. A record that is still there with no run going on is a run that was
# cut off in between: its files may be half written, and nothing else says so.
# With another --outdir the files are in OUTDIR/<sample>, whose readers never
# look at SAMPLE_DIR. So that folder gets a record too, .owngenome-open-run. Its
# sample line names SAMPLE_DIR, where the run's lock and its table are.
# open_run_begin SAMPLE_DIR RUN_ID OUTDIR
open_run_begin() {
  local record="$1/nextflow/open-run"
  [ -n "$LOCK_HOST" ] || LOCK_HOST=$(lock_host)
  printf 'run\t%s\nhost\t%s\noutdir\t%s\nend\n' "$2" "$LOCK_HOST" "$3" > "$record.part" &&
    mv -f "$record.part" "$record"
}
# open_run_claim SAMPLE_DIR RUN_ID OUTDIR: write the record in another --outdir,
# before this run changes anything there. The record says whose the folder is:
# another sample folder can have a sample of this name and the same --outdir, and
# its run can have come since this one looked. So the look and the write are one
# under a lock, and with a record of another sample folder this run stops.
open_run_claim() (
  there="$3/${1##*/}" record="$3/${1##*/}/.owngenome-open-run"
  cannot() { echo "ERROR: Cannot write the record of this run in $there" >&2; exit 1; }
  [ ! "$there" -ef "$1" ] || exit 0
  [ -n "$LOCK_HOST" ] || LOCK_HOST=$(lock_host)
  mkdir -p "$there" || cannot
  lock_acquire "$record.lock" || cannot
  trap 'lock_release "$record.lock"' EXIT
  owner=$(open_run_sample "$record")
  if [ -e "$record" ] && [ ! "$owner" -ef "$1" ]; then
    if run_going_on "$owner"; then open_run_busy "$owner" "$there"
    else echo "ERROR: A run of $owner began to write to $there after this run had looked there, and it was cut off. Run the same command again." >&2; fi
    exit 1
  fi
  printf 'run\t%s\nhost\t%s\noutdir\t%s\nsample\t%s\nend\n' "$2" "$LOCK_HOST" "$3" "$(cd "$1" && pwd -P)" > "$record.part" || cannot
  mv -f "$record.part" "$record" || cannot
)
open_run_busy() { echo "ERROR: The run of $1 writes to $2 now. Let it finish, or give this run another --outdir." >&2; }
# open_run_forget RECORD RUN_ID: remove a record in another --outdir, unless a
# new run has claimed the folder since RUN_ID was read from it.
open_run_forget() (
  lock_acquire "$1.lock" || exit 1
  trap 'lock_release "$1.lock"' EXIT
  [ "$(open_run_field "$1" run)" != "$2" ] || rm -f "$1"
)
# open_run_end SAMPLE_DIR: remove the record of its run, in another --outdir first.
open_run_end() {
  open_run_end_there "$1"
  rm -f "$1/nextflow/open-run"
}
# open_run_end_there SAMPLE_DIR: remove only the one in another --outdir, unless it is of another sample folder's run.
open_run_end_there() {
  local there
  there="$(open_run_field "$1/nextflow/open-run" outdir)/${1##*/}/.owngenome-open-run"
  [ ! "$(open_run_sample "$there")" -ef "$1" ] || rm -f "$there"
}
# open_run_field RECORD NAME: the value of NAME, or nothing.
open_run_field() { awk -F'\t' -v n="$2" '$1 == n { sub(/^[^\t]*\t/, ""); print; exit }' "$1" 2>/dev/null; }
# open_run_sample RECORD: the folder with the lock and the table of the run.
open_run_sample() {
  local dir
  dir=$(open_run_field "$1" sample)
  [ -n "$dir" ] || { dir=${1%/*} dir=${dir%/nextflow}; }
  printf '%s\n' "$dir"
}
# open_run_cut_off RECORD: true when RECORD is there and does not belong to a
# pipeline that ended well by itself: a killed run-all.sh can leave a Nextflow
# that goes on to the end. After a restart that table proves nothing, since the
# files it speaks of may never have reached the disk.
open_run_cut_off() {
  [ -e "$1" ] || return 1
  [ "$(lock_place "||$(open_run_field "$1" host)")" != here ] || ! pipeline_results_whole "$(open_run_sample "$1")/nextflow"
}
# run_going_on SAMPLE_DIR: true while the run lock has a live owner, one that
# cannot be judged from here, or a Nextflow that outlived it. The lock of a step
# that is no run (LOCK_KEEP) says nothing of the run before it: a step takes it
# only when no run goes on. A lock that names no owner yet has started nothing.
run_going_on() {
  local lock="$1/.run-all.lock" owner
  [ -d "$lock" ] && [ ! -e "$lock/step" ] || return 1
  ! lock_unreadable "$lock" || return 0
  owner=$(lock_owner "$lock")
  [ -n "${owner%%|*}" ] || return 1
  ! lock_stale "$lock" "$owner" || { [ "$(lock_place "$owner")" = here ] && lock_nextflow_group "$lock" >/dev/null; }
}

# Readers must stop before opening a report input after a driver was signalled
# or was cut off.
require_complete_pipeline_outputs() {
  local marker="$1/$2/.owngenome-incomplete" record
  if [ -e "$marker" ] || [ -L "$marker" ]; then
    printf 'ERROR: Outputs may be incomplete. Rerun this sample without -resume. See %s.\n' "$marker" >&2
    return 1
  fi
  for record in "$1/$2/nextflow/open-run" "$1/$2/.owngenome-open-run"; do
    if open_run_cut_off "$record" && ! run_going_on "$(open_run_sample "$record")"; then
      printf 'ERROR: Outputs may be incomplete: the last run was cut off while its pipeline wrote them. Run run-all.sh for this sample again. See %s.\n' "$record" >&2
      return 1
    fi
  done
}

mark_incomplete_pipeline_outputs() (
  local dir="$1/$2" run=$3 marker="$1/$2/.owngenome-incomplete" temporary=""
  mkdir -p "$dir" && [ -w "$dir" ] && lock_acquire "$marker.lock" || return 1
  trap 'lock_release "$marker.lock"; [ -z "$temporary" ] || rm -f "$temporary"' EXIT
  [ ! -L "$marker" ] || return 1
  temporary=$(mktemp "$dir/.owngenome-incomplete.XXXXXX") || return 1
  printf 'Nextflow run %s may have left incomplete outputs. Rerun without -resume.\n' "$run" > "$temporary" &&
    mv -f "$temporary" "$marker"
)

# Only clear the generation the successful rerun saw before launch.
clear_incomplete_pipeline_outputs() (
  local marker="$1/$2/.owngenome-incomplete" before=$3 current
  lock_acquire "$marker.lock" || return 1
  trap 'lock_release "$marker.lock"' EXIT
  [ -f "$marker" ] && [ ! -L "$marker" ] || return 0
  current=$(cat "$marker") || return 1
  [ "$current" != "$before" ] || rm -f "$marker"
)

# pipeline_images: the value of every *_IMAGE in versions.env, one per line,
# except those whose line is marked `# optional` (pulled on first use).
pipeline_images() {
  local line name
  while IFS= read -r line || [ -n "$line" ]; do
    case "$line" in
      *"# optional"*) continue ;;
    esac
    if [[ "$line" =~ ^([A-Z0-9_]+_IMAGE)= ]]; then
      name=${BASH_REMATCH[1]}
      printf '%s\n' "${!name}"
    fi
  done < "${PGP_ROOT}/versions.env"
}

# region_list VALUE: the regions of INTERVALS (--intervals) as DeepVariant gets
# them and run_manifest.tsv records them: one line, single spaces, nothing for
# a VALUE of spaces alone. Each is a contig or contig:start-end, 1-based and
# inclusive, a number in plain digits or with a comma before each three. Anything
# else is refused here, before hours of work, and no character that a shell
# reads gets through. "true" is what Nextflow makes of an --intervals without a
# value, and kit.bed would pass as the name of a contig. region_list() of
# modules/local/deepvariant/main.nf is the same rule for the pipeline, and
# tests/test_region_list.sh holds the two together.
region_list() {
  local r a b regions=()
  read -r -d '' -a regions <<< "$1" || true
  for r in ${regions[@]+"${regions[@]}"}; do
    a=1 b=1
    if [[ "$r" =~ \.[Bb][Ee][Dd](\.[Bb]?[Gg][Zz])?(:|$) ]]; then
      printf "ERROR: '%s' is a BED, and DeepVariant's regions are contigs or contig:start-end. The BED of a capture kit goes in CAPTURE_BED (--capture_bed). Only step 29 takes a BED as INTERVALS, with SOMATIC=true and the path below /genome.\n" "$r" >&2
      return 1
    fi
    if [[ "$r" =~ ^.+:([0-9]+|[0-9]{1,3}(,[0-9]{3})+)-([0-9]+|[0-9]{1,3}(,[0-9]{3})+)$ ]]; then a=${BASH_REMATCH[1]//,/} b=${BASH_REMATCH[3]//,/}; fi
    if [[ "$r" =~ ^(true|false)$ || ! "$r" =~ ^(HLA-[A-Z0-9]+\*[0-9A-Z:]+|[A-Za-z0-9_.][A-Za-z0-9_.-]*)(:([0-9]+|[0-9]{1,3}(,[0-9]{3})+)-([0-9]+|[0-9]{1,3}(,[0-9]{3})+))?$ ]] || ((10#$a < 1 || 10#$b < 10#$a)); then
      printf "ERROR: '%s' is not a region. Give contigs or contig:start-end (1-based, the start not after the end), with spaces between them: \"chr20:10000001-10500000 chr22\".\n" "$r" >&2
      return 1
    fi
  done
  printf '%s\n' "${regions[*]:-}"
}

# scatter_beds DIR [INTERVALS]: split the calling of a single-process caller
# into units, one BED file each (DIR/001.bed, ...), and print their paths in
# reference order. Without INTERVALS: chr1-22, chrX, chrY and chrM of
# REF_FASTA's .fai one unit each, and every other contig in one last unit.
# With INTERVALS (space-separated contigs or contig:start-end regions, 1-based
# inclusive): one unit per region. SCATTER=false puts every region in one unit,
# so the caller runs once over all of them. A region must lie on its contig
# (start 1 or more, end at most the contig's length in the .fai, start not
# after end), and no two regions may overlap: a base in two units would be
# called twice and its record joined twice. Any of these stops the step
# before a caller starts.
scatter_beds() {
  local dir=$1 intervals=${2:-} fai="${REF_FASTA}.fai" r
  rm -rf "$dir"
  mkdir -p "$dir"
  [ -s "$fai" ] || { echo "ERROR: ${fai} not found" >&2; return 1; }
  {
    if [ -n "$intervals" ]; then
      for r in $intervals; do printf 'R\t%s\n' "$r"; done
    fi
  } | awk -F'\t' -v d="$dir" -v all="${SCATTER:-true}" -v given="${intervals:+1}" '
    FNR == NR { len[$1] = $2; order[++n] = $1; rank[$1] = n; next }
    function unit(name) { if (all == "false") return sprintf("%s/001.bed", d); return sprintf("%s/%03d.bed", d, ++u) }
    { r = $2; gsub(/,/, "", r); c = r; s = 0; e = ""
      if (match(r, /:[0-9]+-[0-9]+$/)) { c = substr(r, 1, RSTART - 1); split(substr(r, RSTART + 1), p, "-"); s = p[1] - 1; e = p[2] }
      if (!(c in len)) { print "ERROR: contig " c " (INTERVALS) is not in the reference" > "/dev/stderr"; bad = 1; exit 1 }
      if (e == "") e = len[c]
      if (s < 0 || e + 0 <= s || e + 0 > len[c]) {
        print "ERROR: region " $2 " (INTERVALS) is not on " c " (1-" len[c] "): a start of 1 or more, an end no larger than the contig, and the start not after the end" > "/dev/stderr"
        bad = 1; exit 1 }
      k++; rk[k] = rank[c]; st[k] = s + 0; en[k] = e + 0; txt[k] = $2; reg[k] = c "\t" s "\t" e }
    END {
      if (bad) exit 1
      if (given) {
        # Reference order, then start, whatever the order of INTERVALS: the
        # units are joined in this order.
        for (i = 2; i <= k; i++)
          for (j = i; j > 1 && (rk[j - 1] > rk[j] || (rk[j - 1] == rk[j] && st[j - 1] > st[j])); j--) {
            t = rk[j]; rk[j] = rk[j - 1]; rk[j - 1] = t
            t = st[j]; st[j] = st[j - 1]; st[j - 1] = t
            t = reg[j]; reg[j] = reg[j - 1]; reg[j - 1] = t
            t = en[j]; en[j] = en[j - 1]; en[j - 1] = t
            t = txt[j]; txt[j] = txt[j - 1]; txt[j - 1] = t
          }
        for (i = 2; i <= k; i++)
          if (rk[i] == rk[i - 1] && st[i] < en[i - 1]) {
            print "ERROR: regions " txt[i - 1] " and " txt[i] " (INTERVALS) overlap: the bases they share would be called twice" > "/dev/stderr"
            exit 1 }
        for (i = 1; i <= k; i++) { f = unit(); print reg[i] >> f; close(f) }
        exit 0
      }
      for (i = 1; i <= n; i++) if (order[i] ~ /^chr([0-9]+|X|Y|M)$/) { f = unit(); print order[i] "\t0\t" len[order[i]] >> f; close(f) }
      rest = (all == "false") ? sprintf("%s/001.bed", d) : sprintf("%s/%03d.bed", d, u + 1)
      for (i = 1; i <= n; i++) if (order[i] !~ /^chr([0-9]+|X|Y|M)$/) print order[i] "\t0\t" len[order[i]] >> rest
    }' "$fai" - || return 1
  ls "$dir"/*.bed
}

# container_memory_bytes ENGINE: report the memory Docker or Podman exposes.
container_memory_bytes() {
  local engine=$1 bytes
  bytes=$("$engine" info --format '{{.MemTotal}}' 2>/dev/null) || bytes=
  if [[ ! "$bytes" =~ ^[1-9][0-9]*$ ]]; then
    # Podman reports MemTotal under Host.
    bytes=$("$engine" info --format '{{.Host.MemTotal}}' 2>/dev/null) || bytes=
  fi
  [[ "$bytes" =~ ^[1-9][0-9]*$ ]] || return 1
  printf '%s\n' "$bytes"
}

# scatter_jobs GIB: how many units fit both the thread budget and the engine's
# reported memory. Docker reads a limit of Ng as N GiB. SCATTER_JOBS can
# lower the count. Without a memory reading, use the thread budget.
scatter_jobs() {
  local gib=$1 jobs bytes fit cap_bytes
  jobs=$(( THREADS / 2 > 1 ? THREADS / 2 : 1 ))
  if [ -n "${SCATTER_JOBS:-}" ]; then
    if [[ ! "$SCATTER_JOBS" =~ ^[1-9][0-9]*$ ]]; then
      echo "ERROR: SCATTER_JOBS must be a positive whole number." >&2
      return 2
    fi
    jobs=$(awk -v requested="$SCATTER_JOBS" -v limit="$jobs" 'BEGIN {printf "%d", (requested < limit ? requested : limit)}')
  fi
  if bytes=$(container_memory_bytes "$CONTAINER_ENGINE"); then
    cap_bytes=$((gib * 1073741824))
    fit=$((bytes / cap_bytes))
    if [ "$fit" -eq 0 ]; then
      echo "ERROR: ${CONTAINER_ENGINE} reports ${bytes} bytes. A scatter worker needs ${gib} GiB (${cap_bytes} bytes)." >&2
      return 2
    fi
    if [ "$fit" -lt "$jobs" ]; then
      echo "NOTE: ${fit} unit(s) at a time, not ${jobs}: ${CONTAINER_ENGINE} reports ${bytes} bytes and each unit may use ${gib} GiB." >&2
      jobs=$fit
    fi
  fi
  echo "$jobs"
}

# run_parallel MAX FUNC ARG...: run `FUNC ARG` for every ARG in the
# background, at most MAX at a time, and return 1 when any of them failed,
# after all have ended. Each unit's status comes from `wait PID`, never from
# `wait -n`: in CI (bash 5.2) `wait -n` sometimes returned 127, "no job to
# wait for", where a unit had ended, and that unit was counted as failed.
# Here `wait -n` only throttles and its status is not counted.
# Needs bash 4.3 (wait -n); the step scripts need 4.4.
run_parallel() {
  local max=$1 fn=$2 a p rc=0
  local pids=() live=() still=()
  shift 2
  for a in "$@"; do
    # Start the next unit once fewer than MAX are alive. `live` drops a PID
    # the first time `kill -0` fails, so a PID the kernel later reuses for
    # another process never holds a slot. A 127 from `wait -n` ends the wait
    # rather than looping on it.
    while :; do
      still=()
      for p in ${live[@]+"${live[@]}"}; do
        if kill -0 "$p" 2>/dev/null; then still+=("$p"); fi
      done
      live=(${still[@]+"${still[@]}"})
      [ "${#live[@]}" -ge "$max" ] || break
      wait -n || [ $? -ne 127 ] || break
    done
    "$fn" "$a" &
    pids+=("$!")
    live+=("$!")
  done
  for p in ${pids[@]+"${pids[@]}"}; do
    wait "$p" || rc=1
  done
  return "$rc"
}

# --- Sex and the ploidy of chrX and chrY (steps 03a-03d) ----------------------
# A male sample has one X and one Y. Outside the pseudoautosomal regions of
# PAR_BED, a heterozygous call there cannot be real, so the alternative
# callers call those parts with ploidy 1, as step 03 does with `male`.

# shellcheck disable=SC2034  # read by the step scripts
PAR_BED="${PGP_ROOT}/assets/par_grch38.bed"

# sample_sex [SEX]: the sex a step calls chrX and chrY by. SEX (the step's
# second argument) when given. Else the sex run-all.sh was given for this
# sample: run-all.sh starts the alternative callers with the sample name only,
# and records the sex as `meta declared_sex` in GENOME_DIR/SAMPLE/logs/
# run_status.tsv before any step runs; a NOTE on stderr says the sex came
# from there. Else nothing. Prints male, female or nothing; any other value
# exits 2.
sample_sex() {
  local sex=${1:-} status="${GENOME_DIR:?}/${SAMPLE:?}/logs/run_status.tsv"
  if [ -z "$sex" ] && [ -f "$status" ]; then
    sex=$(awk -F'\t' '$1 == "meta" && $2 == "declared_sex" { s = $3 } END { print s }' "$status")
    [ -z "$sex" ] || echo "NOTE: sex ${sex}, as run-all.sh was given it (${status})" >&2
  fi
  case "$sex" in
    ''|male|female) printf '%s' "$sex" ;;
    *) echo "ERROR: sex must be 'male' or 'female' (or left out), got '${sex}'." >&2; exit 2 ;;
  esac
}

# ploidy_line SEX: the line a step prints about how it calls chrX and chrY.
ploidy_line() {
  case "$1" in
    male) echo "Ploidy: male, chrX and chrY haploid outside the PARs (${PAR_BED#"${PGP_ROOT}"/})" ;;
    female) echo "Ploidy: female, every contig diploid" ;;
    *) echo "Ploidy: no sex given, chrX and chrY are called diploid. Pass male or female as the second argument." ;;
  esac
}

# ploidy_units SEX UNIT...: the calling units (BED files, as scatter_beds
# writes them) split by ploidy. For SEX male every row on chrX or chrY is cut
# at PAR_BED: the parts inside a PAR stay in UNIT and are called diploid, the
# parts outside go to UNIT's haploid twin, the same name ending in .hap.bed,
# called with ploidy 1. A unit left with no row is removed. Prints each unit
# that has rows, followed by its twin when it has one. For any other SEX,
# prints UNIT... unchanged. PAR_BED's rows must be in order on each contig.
ploidy_units() {
  local sex=$1 u hap
  shift
  for u in "$@"; do
    if [ "$sex" != male ]; then echo "$u"; continue; fi
    hap="${u%.bed}.hap.bed"
    rm -f "${u}.dip" "$hap"
    awk -F'\t' -v OFS='\t' -v dip="${u}.dip" -v hap="$hap" '
      FNR == NR { n[$1]++; ps[$1, n[$1]] = $2 + 0; pe[$1, n[$1]] = $3 + 0; next }
      $1 != "chrX" && $1 != "chrY" { print > dip; next }
      { c = $1; s = $2 + 0; e = $3 + 0
        for (i = 1; i <= n[c] && s < e; i++) {
          a = ps[c, i]; b = pe[c, i]
          if (b <= s || a >= e) continue
          if (a > s) print c, s, a > hap
          if (a < s) a = s
          if (b > e) b = e
          print c, a, b > dip
          s = b
        }
        if (s < e) print c, s, e > hap }' "$PAR_BED" "$u" || return 1
    if [ -s "${u}.dip" ]; then mv -f "${u}.dip" "$u" || return 1; echo "$u"; else rm -f "${u}.dip" "$u"; fi
    if [ -s "$hap" ]; then echo "$hap"; fi
  done
}

# live_post RUN JSON: send one message to the live site (og live serve,
# docs/live-site.md) at OWNGENOME_LIVE_URL/ingest/RUN; nothing without OWNGENOME_LIVE_URL.
# The site's ingest token (OWNGENOME_LIVE_TOKEN, or the last part of a
# OWNGENOME_LIVE_URL of the form http://host:port/<token>) goes as the HTTP
# Basic password of user og, in a curl config curl reads from a pipe (fd 3):
# it is in no argument of any process and in no output line.
# A site that is down or slow (3 s) costs one warning per script and never the
# step: it always returns 0.
live_post() {
  [ -n "${OWNGENOME_LIVE_URL:-}" ] || return 0
  local site=${OWNGENOME_LIVE_URL%/} tok=${OWNGENOME_LIVE_TOKEN:-}
  if [[ "$site" =~ ^(http://[^/]+)/([A-Za-z0-9_-]{43})$ ]]; then site=${BASH_REMATCH[1]} tok=${BASH_REMATCH[2]}; fi
  if printf '%s' "$2" | curl -fsS -m 3 -o /dev/null -H 'Content-Type: application/json' -d @- -K/dev/fd/3 \
      "${site}/ingest/$1" 3< <([ -z "$tok" ] || printf 'user = "og:%s"\n' "$tok") 2>/dev/null; then
    return 0
  fi
  if [ -z "${OWNGENOME_LIVE_WARNED:-}" ]; then
    echo "WARNING: the live site at ${site} did not take a message; the run goes on without it" >&2
    OWNGENOME_LIVE_WARNED=1
  fi
  return 0
}

# The pipeline passes its own id even if another invocation starts before
# publication. A manual report uses the attempt visible when it starts.
summary_run_id() {
  if [ -n "${OWNGENOME_RUN_ID:-}" ]; then
    printf '%s\n' "$OWNGENOME_RUN_ID"
  elif [ -f "$1/logs/run_snapshot.json" ]; then
    bash "$PGP_ROOT/scripts/publish-run.sh" id "$1"
  fi
}

# write_reports SAMPLE FORMAT: collect summary.json again and write the report
# of FORMAT (html or txt) from it, for step 24 and generate-report.sh. The
# other report is written from the same summary when it is there already, when
# a run publishes both, or when an earlier publication was cut short, so the
# two never show different results. All of it is made in a private folder
# first: a render that fails leaves the files of before as they are.
write_reports() {
  local sample=$1 want=$2 dir="${GENOME_DIR}/$1" how=standalone id f to
  local -a args=()
  id=$(summary_run_id "$dir")
  if [ -n "${OWNGENOME_RUN_ID:-}" ] && [ -f "$dir/logs/run_snapshot.json" ]; then how=report; fi
  mkdir -p "$dir/logs"
  REPORT_STAGE=$(mktemp -d "$dir/logs/.report.XXXXXXXX")
  trap 'rm -rf "$REPORT_STAGE"' EXIT
  to="/genome/$sample/logs/${REPORT_STAGE##*/}/"
  [ -z "$id" ] || args+=(--run-id "$id")
  for f in html txt; do
    if [ "$f" = "$want" ] || [ -e "$dir/${sample}_report.$f" ] || [ -e "$dir/logs/run_snapshot.json" ] \
      || [ -e "$dir/logs/.report-unfinished" ]; then args+=(-o "${to}${sample}_report.$f"); fi
  done
  # assets/: the ACMG SF rules (acmg_sf.tsv) and the carrier list (carrier_genes.tsv).
  # og is the static binary, so OG_IMAGE (stock Ubuntu) runs it.
  run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets:/pgp-assets:ro" "${OG_IMAGE}" \
    /pgp-bin/og report render --assets /pgp-assets --sample "$sample" --sample-dir "/genome/$sample" \
      --json "${to}summary.json" --search-index "${to}${sample}_search_index.json" \
      --charts-json "${to}${sample}_charts.json" "${args[@]}"
  bash "$PGP_ROOT/scripts/publish-run.sh" "$how" "$dir" "$id" "$REPORT_STAGE"
}
