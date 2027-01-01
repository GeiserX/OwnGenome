# shellcheck shell=bash
# cache.sh: sourced by common.sh. A step reuses earlier work only through
# these functions, which run `og cache` (rust/crates/og-cache;
# docs/design/cache-keys.md). og dev reuse check, in Guard, fails on any
# other reuse.
#
# A step names its run; assets/cache_inputs.tsv declares what the run reads
# and writes, each a role and a path made from one of the step's variables:
#
#   06  norm  res  clinvar  $CLINVAR
#   06  norm  out  norm     $CLINVAR_NORM
#
# Every variable the step's rows name is unset when common.sh is sourced (a
# value from the environment is kept for cache_default), and stays unset
# until cache_step: the step names each one's file with cache_at, then
# cache_step declares the rows, takes the token and only then sets the
# variables. Steps run under set -u, so a read before cache_step stops the
# step:
#
#   CACHE_RECIPE=1          # raise it when the command or the output's meaning changes
#   cache_at CLINVAR "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz"
#   cache_at CLINVAR_NORM "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.norm.vcf.gz"
#   cache_step 06 norm      # declares the rows, takes the token, sets the variables
#   cache_image "$BCFTOOLS_IMAGE"
#   if cache_hit; then echo "Up to date: ${CLINVAR_NORM}"; else ... run the tool ...; cache_seal; fi
#
# cache_step takes the token of the inputs (CACHE_TOKEN: each file, each
# index beside it, each declared absence, by content and receipt) at once,
# before the step's own code reads anything. It sets each input variable to
# its file when the token saw it there (any of its rows, for a prefix), and
# to empty when not; cache_has ROLE says what the token saw of each row. A
# step builds its arguments and its checks from these and never tests a
# declared path itself, so the arguments and the key come from one look at
# the disk. It sets each output variable to the same name in a fresh
# staging folder beside the output (.owngenome-stage-STEP-RUN-PID.RANDOM; the
# folder of that name and .run is signed as a lock is, with the PID, its start
# time and the computer or container that gave it), where
# the tool writes; cache_seal publishes what the tool wrote there to the
# paths readers use, withdraws an output it did not write, and sets the
# output variables back to those paths, as a hit does. cache_hit is true
# only when every output is the one these inputs make, by content. It
# writes nothing, so it works on a read-only GENOME_DIR. cache_hit,
# cache_seal and cache_unchanged stop the step with exit 2 when the inputs
# no longer have that token: a step never records or writes a result from
# inputs that changed while it ran (docs/design/cache-keys.md, "Operating
# assumptions", rule 2). og dev reuse check warns about a read of a known
# input that the run's rows do not declare.
#
# cache_step also makes a private folder for this run's notes (og cache
# --notes): the digests it took, so that cache_hit, a second cache_step and
# cache_unchanged noted do not read a 3 GB reference again on a disk or in a
# container where og keeps no memo. cache_seal and a plain cache_unchanged read
# every file again, so nothing is recorded or published on the notes alone.
#
# On such a disk a finished step would still read its 60 GB BAM to skip. A step
# whose skip may rest on the BAM's mark (og cache --mark: size, time, first and
# last MiB, as the seal recorded them) sets CACHE_MARK to the BAM's role
# before cache_step, and a skip that did not read it says so. A step that has to
# run reads the BAM whole before its tool starts. cache_verified never uses the
# mark.
#
# A step that skips its own finished outputs also declares its settings, and it
# has the check it made before receipts (GATE). It asks twice:
#
#   if cache_old BAM OUT old_run; then cache_kept NOTE...; exit 0; fi
#   cache_step 03a call
#   cache_need alignment "$(cache_path BAM)"
#   cache_param intervals "$INTERVALS"
#   if cache_current old_run; then cache_kept NOTE...; exit 0; fi
#
# cache_current also keeps outputs with no receipt that GATE would have kept,
# while og cache knows of no changed input. og decides whether they get a
# receipt (legacy) or stay without one (unknown); neither is verified, and
# cache_kept says so on every run. cache_old is for a disk or container where og
# keeps no memo: there such an output rests on GATE alone, or the step would
# read the whole BAM in each run only to say "unknown".
#
# Another step's output comes with the first step that uses one.

CACHE_ARGS=()
CACHE_MARK=
CACHE_TOKEN=
CACHE_KEPT=
_CACHE_MARKED=
_CACHE_SEEN=
_CACHE_KEY=
_CACHE_ASKED=
_CACHE_OUTS=
_CACHE_STAGE=
_CACHE_STAGED=()
_CACHE_NOTES=
_CACHE_V=
_CACHE_S=
_CACHE_TABLE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/assets/cache_inputs.tsv"

# _cache_stop MESSAGE: stop the step with exit 2.
_cache_stop() {
  echo "ERROR: $(basename "$0"): $1" >&2
  exit 2
}
# _cache_var PATH: split a row's path ($VAR or ${VAR}suffix) into _CACHE_V
# and _CACHE_S; false when it is neither.
_cache_var() {
  case "$1" in
    \$\{*\}*) _CACHE_V=${1#??}; _CACHE_S=${_CACHE_V#*\}}; _CACHE_V=${_CACHE_V%%\}*} ;;
    '$'*) _CACHE_V=${1#?}; _CACHE_S= ;;
    *) return 1 ;;
  esac
  case "$_CACHE_V" in
    '' | [0-9]* | *[!A-Za-z0-9_]*) return 1 ;;
  esac
  case "$_CACHE_S" in
    */*) return 1 ;;
  esac
}
# _cache_hold: unset every variable the rows of this step name, so the step
# cannot read one before cache_step sets it from the token. The step is the
# script's name up to its first dash (06-clinvar-screen.sh is step 06). A
# value from the environment waits for cache_default.
_cache_hold() {
  local id step run kind role path held=' '
  id=$(basename -- "$0")
  id=${id%%-*}
  [ -n "$id" ] && [ -r "$_CACHE_TABLE" ] || return 0
  while IFS=$'\t' read -r step run kind role path || [ -n "$step" ]; do
    [ "$step" = "$id" ] || continue
    _cache_var "$path" || continue
    case "$held" in *" ${_CACHE_V} "*) continue ;; esac
    held="${held}${_CACHE_V} "
    if [ -n "${!_CACHE_V+x}" ]; then printf -v "_CACHE_ENV_${_CACHE_V}" '%s' "${!_CACHE_V}"; fi
    unset "$_CACHE_V"
  done < "$_CACHE_TABLE"
}
# cache_at VAR FILE: the file a row's variable names. VAR stays unset until
# cache_step sets it from what the token saw.
cache_at() {
  [ "$#" -eq 2 ] || _cache_stop "cache_at wants VAR and FILE: cache_at $*"
  case "$1" in
    '' | [0-9]* | *[!A-Za-z0-9_]*) _cache_stop "cache_at: not a variable name: $1" ;;
  esac
  printf -v "_CACHE_AT_$1" '%s' "$2"
  unset "$1"
}
# cache_path VAR: the file cache_at named for VAR, for a message or a lock:
# between cache_step and cache_seal an output's VAR is its staging path.
cache_path() {
  local n="_CACHE_AT_$1"
  [ -n "${!n+x}" ] || _cache_stop "cache_path $1: the step never named it with cache_at"
  printf '%s' "${!n}"
}
# _cache_unstage: remove this run's staging folders.
_cache_unstage() {
  local d
  for d in ${_CACHE_STAGED[@]+"${_CACHE_STAGED[@]}"}; do
    rm -rf "$d"
    lock_empty "${d}.run" || true
  done
  _CACHE_STAGED=()
}
# _cache_publish: set each output variable back to the path readers use.
_cache_publish() {
  local v n
  for v in $_CACHE_OUTS; do
    n="_CACHE_AT_$v"
    printf -v "$v" '%s' "${!n}"
  done
}
# _cache_stage DIR: sign this run before the token creates its staging folder, so no
# other run ever finds one that names no owner.
_cache_stage() {
  local run="${1}/${_CACHE_STAGE}.run"
  mkdir -p "$1" && mkdir "$run" && lock_sign "$run" && return 0
  lock_empty "$run" || true
  return 1
}
# _cache_restage: set each output variable to its name in the staging folder.
_cache_restage() {
  local v n
  for v in $_CACHE_OUTS; do
    n="_CACHE_AT_$v"
    printf -v "$v" '%s' "$(dirname -- "${!n}")/${_CACHE_STAGE}/$(basename -- "${!n}")"
  done
}
# _cache_sweep DIR STEP RUN: remove staging folders of STEP's RUN in DIR left
# by this user's runs that are gone. Whether one is gone is the lock's answer
# (lock_stale): a run of another computer or container that shares DIR cannot be
# seen from here, so its folder stays, however old it is.
_cache_sweep() {
  # A read-only hit needs no writes. Leave abandoned runs for the next
  # writer, without relaxing the separate cleanup of this run's own path.
  [ -w "$1" ] || return 0
  local run
  for run in "$1/.owngenome-stage-$2-$3-"*.run; do
    # What another user's run left is for that user to remove.
    [ -d "$run" ] && [ -O "$run" ] || continue
    lock_stale "$run" "$(lock_owner "$run")" || continue
    rm -rf "${run%.run}"
    lock_empty "$run" || true
  done
}
# _cache_notes: make this process's notes folder, once, signed as a staging
# folder is, and remove those of this user's steps that were killed. mktemp gives
# it a new name and mode 700, so no run reads another's notes. The step's EXIT trap
# removes it: cleanup_input_validation, or cache_end in a trap of the step's own. A
# step with no EXIT trap gets one here. Without the folder, og reads every file each time.
_cache_notes() {
  [ -z "$_CACHE_NOTES" ] || return 0
  local d base="${TMPDIR:-/tmp}/owngenome-notes"
  for d in "$base".*; do
    [ -d "$d" ] && [ ! -L "$d" ] && [ -O "$d" ] || continue
    ! lock_stale "$d" "$(lock_owner "$d")" || rm -rf "$d"
  done
  _CACHE_NOTES=$(mktemp -d "${base}.$$.XXXXXX" 2> /dev/null) || _CACHE_NOTES=
  [ -n "$_CACHE_NOTES" ] || return 0
  input_validation_dirs+=("$_CACHE_NOTES")
  # The notes only save time: a folder that cannot be signed (a full disk) goes,
  # and the step runs without one.
  if ! lock_sign "$_CACHE_NOTES" 2> /dev/null; then
    rm -rf "$_CACHE_NOTES"
    _CACHE_NOTES=
  fi
  [ -n "$(trap -p EXIT)" ] || trap cache_end EXIT
}
# cache_end: remove this run's notes, for an EXIT trap.
cache_end() { [ -z "$_CACHE_NOTES" ] || rm -rf "$_CACHE_NOTES"; }
# cache_step STEP RUN: start RUN of STEP with its CACHE_RECIPE, declare its
# rows of assets/cache_inputs.tsv, take the token, then set the variables.
# A required input or output with no file named stops the step; an
# optional one is declared absent. A required input that is not there is
# empty: the step says so from cache_has, and a hit or seal refuses it.
cache_step() {
  [ -n "${CACHE_RECIPE:-}" ] || _cache_stop "sets no CACHE_RECIPE before cache_step"
  [ "$#" -eq 2 ] || _cache_stop "cache_step wants STEP and RUN: cache_step $*"
  case $- in *u*) ;; *) _cache_stop "runs without set -u, so a variable read before cache_step would not stop it" ;; esac
  CACHE_ARGS=(--step "$1" --recipe "$CACHE_RECIPE")
  CACHE_TOKEN=
  _CACHE_MARKED=
  _CACHE_ASKED=
  _CACHE_SEEN=
  _CACHE_OUTS=
  # The PID alone names no run: two containers that share a folder can have one.
  _CACHE_STAGE=".owngenome-stage-$1-$2-$$.$(od -An -N8 -tx1 /dev/urandom | tr -d ' \n')"
  _cache_unstage
  _cache_notes
  local step run kind role path var suffix value n qual rows=0 ins=' ' outs=' ' v cand dir there
  while IFS=$'\t' read -r step run kind role path || [ -n "$step" ]; do
    [ "$step" = "$1" ] && [ "$run" = "$2" ] || continue
    _cache_var "$path" || _cache_stop "assets/cache_inputs.tsv: step $1 run $2: a path wants \$VAR or \${VAR}.suffix: ${path}"
    var=$_CACHE_V
    suffix=$_CACHE_S
    n="_CACHE_AT_$var"
    [ -n "${!n+x}" ] || _cache_stop "step $1 run $2 names ${role} by \$${var}, which the step never named with cache_at"
    value=${!n}
    case "$kind" in
      in | res | out | out-opt) [ -n "$value" ] || _cache_stop "step $1 run $2 names ${role} by \$${var}, which is empty" ;;
      in-opt | res-opt) [ -n "$value" ] || suffix= ;;
      *) _cache_stop "assets/cache_inputs.tsv: step $1 run $2: unknown kind ${kind}" ;;
    esac
    [ -z "$value" ] || value="${value}${suffix}"
    CACHE_ARGS+=("--${kind}" "${role}=${value}")
    case "$kind" in
      out*) case "$ins" in *" ${var}:"*) _cache_stop "step $1 run $2 names \$${var} as an input and an output" ;; esac
        case "$outs" in *" ${var} "*) ;; *) outs="${outs}${var} " ;; esac ;;
      *) case "$outs" in *" ${var} "*) _cache_stop "step $1 run $2 names \$${var} as an input and an output" ;; esac
        case "$kind" in res*) qual="res/${role}" ;; *) qual=$role ;; esac
        ins="${ins}${var}:${qual} " ;;
    esac
    unset "$var"
    rows=$((rows + 1))
  done < "$_CACHE_TABLE"
  [ "$rows" -gt 0 ] || _cache_stop "cache_step $1 $2 names no run of assets/cache_inputs.tsv"
  # Each output: the same name in a fresh staging folder beside it.
  _CACHE_OUTS=$outs
  for var in $outs; do
    n="_CACHE_AT_$var"
    cand=${!n}
    dir=$(dirname -- "$cand")
    if [ -z "${_CACHE_NOSTAGE:-}" ]; then
      _cache_sweep "$dir" "$1" "$2"
      case " ${_CACHE_STAGED[*]-} " in *" ${dir}/${_CACHE_STAGE} "*) ;; *)
        # A read-only folder takes no staging: a hit needs none, and a tool
        # that must write there fails as it does today.
        _cache_stage "$dir" 2> /dev/null && _CACHE_STAGED+=("${dir}/${_CACHE_STAGE}") ;;
      esac
      printf -v "$var" '%s' "${dir}/${_CACHE_STAGE}/$(basename -- "$cand")"
    else
      printf -v "$var" '%s' "$cand"
    fi
  done
  _cache_look
  # Each input: its file when the token saw it (or any row it names, for a
  # prefix), empty when not.
  for v in $ins; do
    var=${v%%:*}
    n="_CACHE_AT_$var"
    there=
    case "$_CACHE_SEEN" in *$'\n'"present ${v#*:}"$'\n'*) there=${!n} ;; esac
    if [ -n "$there" ] || [ -z "${!var+x}" ]; then printf -v "$var" '%s' "$there"; fi
  done
}
# _cache_look [whole]: take the token of the declared run, and what it saw of
# each declared path (cache_has), in one look. _CACHE_MARKED is the input the
# look knew by its mark only, or empty; with whole every file is read.
_cache_look() {
  local seen mark=${CACHE_MARK:-}
  [ "${1:-}" != whole ] || mark=
  local stage=
  if [ -n "${_CACHE_STAGED[0]-}" ]; then stage=$_CACHE_STAGE; fi
  seen=$(_cache_noted token --presence ${mark:+--mark "$mark"} ${stage:+--stage "$stage"}) || exit 2
  _CACHE_SEAL_TOKEN=${seen%%$'\n'*}
  _CACHE_SEEN=$'\n'"${seen#"$_CACHE_SEAL_TOKEN"}"$'\n'
  # A resume compares inputs across runs. Only a fresh seal needs the proof.
  CACHE_TOKEN=${_CACHE_SEAL_TOKEN%%.*}
  _CACHE_MARKED=
  case "$_CACHE_SEEN" in *$'\n'"marked ${mark:-.}"$'\n'*) _CACHE_MARKED=$mark ;; esac
}
# Replace the unused stage when taking a new token under the same run lock.
_cache_refresh() {
  local d
  for d in ${_CACHE_STAGED[@]+"${_CACHE_STAGED[@]}"}; do
    rm -rf "$d"
  done
  _cache_look "$@"
}
# _cache_whole: the step has to run, and its token rests on a mark: take the one
# of the whole files, for the tool and the seal. The step may have read its
# other inputs since cache_step, so the first token must still hold after it.
_cache_whole() {
  local first=$CACHE_TOKEN mark=$_CACHE_MARKED now
  _cache_refresh whole
  now=$(_cache_noted token --mark "$mark") || exit 2
  _CACHE_KEY=$CACHE_TOKEN
  [ "${now%%$'\n'*}" = "$first" ] || _CACHE_KEY=
  _cache_same
}
# cache_has ROLE: true when the token saw the declared path of ROLE there
# (res/ROLE for a resource; ROLE#.bai and the like for an index beside it),
# false when it saw it absent. A role the run does not declare stops the step.
cache_has() {
  _cache_started cache_has
  case "$_CACHE_SEEN" in
    *$'\n'"present $1"$'\n'*) return 0 ;;
    *$'\n'"absent $1"$'\n'*) return 1 ;;
  esac
  _cache_stop "calls cache_has $1, which step ${CACHE_ARGS[1]} does not declare"
}
# cache_nonempty ROLE: cache_has, and the file was not empty.
cache_nonempty() {
  cache_has "$1" || return 1
  case "$_CACHE_SEEN" in *$'\n'"empty $1"$'\n'*) return 1 ;; esac
}
# cache_need ROLE FILE [ROLE FILE]...: stop the step with exit 1, naming FILE,
# unless the token saw ROLE there (cache_has).
cache_need() {
  while [ "$#" -ge 2 ]; do
    cache_has "$1" || { echo "ERROR: File not found: $2" >&2; exit 1; }
    shift 2
  done
}
# _cache_open VERB: stop with exit 2 when the run already asked cache_hit. A
# setting added after the answer would be in the receipt but not in the check.
_cache_open() {
  [ -z "$_CACHE_ASKED" ] || _cache_stop "calls $1 after cache_hit; name every image and setting before it"
}
# cache_image REF: a pinned image the step runs, named before cache_hit.
cache_image() {
  _cache_open cache_image
  CACHE_ARGS+=(--image "$1")
}
# cache_param KEY VALUE: a setting of the run, named before cache_hit. A setting
# that names a file is an input, in the table.
cache_param() {
  _cache_open cache_param
  CACHE_ARGS+=(--param "$1=$2")
}

# cache_og: og itself makes the output, so og's version counts.
cache_og() {
  _cache_open cache_og
  CACHE_ARGS+=(--og)
}

# _cache_noted VERB [ARGS]: _cache_og with this run's notes.
_cache_noted() {
  _cache_og "$@" ${_CACHE_NOTES:+--notes "$_CACHE_NOTES"}
}
# _cache_og VERB [ARGS]: og cache VERB with the declared run.
_cache_og() {
  GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache "$@" ${CACHE_ARGS[@]+"${CACHE_ARGS[@]}"}
}
# _cache_key: og cache hit with the declared run. It sets _CACHE_KEY, the
# first line og prints, and returns 0 or 1; a refusal stops the step with
# exit 2. It returns 4 for a hit that knew an input by its mark only, which og
# gives only when the token was taken that way. CACHE_KEPT is legacy when og
# says that of the outputs.
_cache_key() {
  local rc=0 out
  out=$(_cache_noted hit ${_CACHE_MARKED:+--mark "$_CACHE_MARKED"}) || rc=$?
  case "$rc" in
    0|1|4) ;;
    *) exit 2 ;;
  esac
  _CACHE_KEY=${out%%$'\n'*}
  CACHE_KEPT=
  case "${out}"$'\n' in *$'\n'"legacy"$'\n'*) CACHE_KEPT=legacy ;; esac
  return "$rc"
}
# _cache_same: stop with exit 2 unless the inputs still have the token
# cache_step took.
_cache_same() {
  [ "$_CACHE_KEY" != "$CACHE_TOKEN" ] || return 0
  echo "ERROR: an input of step ${CACHE_ARGS[1]} ($(basename "$0")) changed while it ran." >&2
  echo "  Nothing was recorded from it. Run the step again: it reads the files as they are then." >&2
  exit 2
}
# _cache_started VERB: stop with exit 2 when no cache_step came before VERB.
_cache_started() {
  [ -n "$CACHE_TOKEN" ] || _cache_stop "calls $1 with no cache_step before it"
}
# cache_hit: true when every output is the one these inputs make; stops the
# step when the inputs changed since cache_step, or on a refusal (exit 2).
cache_hit() {
  local rc=0
  _cache_started cache_hit
  _CACHE_ASKED=yes
  _cache_key || rc=$?
  _cache_same
  if [ "$rc" -eq 1 ] && [ -n "$_CACHE_MARKED" ]; then
    _cache_whole
    rc=0
    _cache_key || rc=$?
    _cache_same
  fi
  if [ "$rc" -eq 0 ] && [ -z "$CACHE_KEPT" ]; then CACHE_KEPT=verified; fi
  if [ "$rc" -eq 4 ]; then
    rc=0
    echo "BAM not read again: same size, time, first and last MiB as when this result was made."
  fi
  if [ "$rc" -eq 0 ]; then
    _cache_unstage
    _cache_publish
  fi
  return "$rc"
}
# cache_old IN OUT GATE [ARGS]: before cache_step, true when OUT has no receipt,
# og keeps no memo for IN (two variables named with cache_at), and GATE, the
# step's check from before receipts, would keep OUT. GATE sees every variable at
# the path cache_at named. Nothing is recorded: the output stays unknown.
cache_old() {
  local in out rc=0 n
  in=$(cache_path "$1") && out=$(cache_path "$2") || exit 2
  shift 2
  if [ ! -f "$in" ] || [ ! -e "$out" ] || [ -e "${out}.ogkey" ] || [ -L "${out}.ogkey" ]; then return 1; fi
  "$(og_bin)" cache memo "$in" || rc=$?
  case "$rc" in
    0) return 1 ;;
    1) ;;
    *) exit 2 ;;
  esac
  (
    for n in "${!_CACHE_AT_@}"; do printf -v "${n#_CACHE_AT_}" '%s' "${!n}"; done
    "$@" > /dev/null 2>&1  # cache_current asks again, and shows what GATE says
  ) || return 1
  CACHE_KEPT=unknown
}
# cache_current GATE [ARGS]: true when the step may skip: its outputs are the
# ones these inputs make (cache_hit), or none of them has a receipt, GATE would
# have kept them, and og knows of no input that changed since the upgrade. Then
# og records them once as adopted (legacy), or says that nothing tells what an
# input was (exit 3): they stay without a receipt (unknown). GATE sees the
# output variables at the paths readers use.
cache_current() {
  local rc=0
  if cache_hit; then return 0; fi
  _cache_publish
  if "$@"; then
    _cache_og seal --adopted --token "$CACHE_TOKEN" || rc=$?
    case "$rc" in
      0) CACHE_KEPT=legacy ;;
      3) CACHE_KEPT=unknown ;;
      1) ;;
      *) exit 2 ;;
    esac
    if [ "$rc" -ne 1 ]; then
      _cache_unstage
      return 0
    fi
  fi
  _cache_restage
  return 1
}
# cache_kept NOTE [ARGS]: after a skip, say what the outputs rest on (CACHE_KEPT:
# verified, legacy or unknown; empty when cache_hit said it did not read the BAM
# again). NOTE
# prints that nobody can say what they were made from, and the command that
# makes them again.
cache_kept() {
  case "$CACHE_KEPT" in
    verified) echo "Verified: made from these inputs and settings, by content." ;;
    legacy | unknown) "$@" ;;
  esac
}
# cache_unchanged [noted]: stop the step with exit 2 when the inputs changed
# since cache_step. A step calls it before it writes a result it does not seal:
# it reads every input again. With noted it trusts this run's notes, for a check
# in between.
cache_unchanged() {
  _cache_started cache_unchanged
  [ -z "$_CACHE_MARKED" ] || _cache_stop "calls cache_unchanged after a skip that did not read ${_CACHE_MARKED}"
  case "${1:-}" in
    '') _CACHE_KEY=$(_cache_og token) || exit 2 ;;
    noted) _CACHE_KEY=$(_cache_noted token) || exit 2 ;;
    *) _cache_stop "cache_unchanged takes only noted: $1" ;;
  esac
  _cache_same
}
# Strelka2 and Manta configure a run folder and then run the workflow in it, at
# fixed paths. The step has a run for each part. The first one's output is the
# launcher in that folder, the second one resumes it:
#
#   cache_step 04 configure; if ! cache_hit; then
#     cache_drop; ... remove the old folder ...; cache_step 04 configure
#     ... configure ...; cache_take WORKFLOW; cache_seal
#   fi
#   cache_step 04 call; cache_continue "$WORKFLOW"; ... run it ...; cache_take RAW .tbi; cache_seal
#
# cache_drop: remove this run's staging folders, before the step moves or removes
# the folder they are in. The step calls cache_step again before its tool.
cache_drop() {
  _cache_started cache_drop
  _cache_unstage
  CACHE_TOKEN=
}
# cache_take VAR [SUFFIX]...: move what the tool wrote where readers find it into
# the staging folder, from where cache_seal publishes it. A file the tool did not
# write is not there to move.
cache_take() {
  local from sfx
  _cache_started cache_take
  from=$(cache_path "$1") || exit 2
  mkdir -p "$(dirname -- "${!1}")"
  for sfx in '' "${@:2}"; do
    [ ! -e "${from}${sfx}" ] || mv -f "${from}${sfx}" "${!1}${sfx}"
  done
}
# cache_continue WORKSPACE: the run resumes WORKSPACE, which the step's first part
# configured and sealed. og stops the step with exit 2 unless WORKSPACE's receipt
# has this run's inputs, images and settings, and the seal refuses when WORKSPACE
# or an input changed since. og reads the whole BAM for it, never its mark.
cache_continue() {
  [ "$#" -eq 1 ] && [ -n "$1" ] || _cache_stop "calls cache_continue with no workspace"
  _cache_started cache_continue
  _cache_open cache_continue
  CACHE_ARGS+=(--continues "$1")
  _cache_refresh
}
# cache_seal: publish what the tool wrote into the staging folders to the
# paths readers use and record that they are the ones the inputs of
# cache_step make; og cache refuses when the inputs changed since, or when a
# required output was not written (then every output is withdrawn).
cache_seal() {
  local rc=0
  _cache_started cache_seal
  _cache_og seal --token "$_CACHE_SEAL_TOKEN" --stage "$_CACHE_STAGE" || rc=$?
  _cache_unstage
  [ "$rc" -eq 0 ] || exit 2
  _cache_publish
}
# cache_verified STEP RUN [SETTINGS]: true when RUN's outputs are the ones
# its inputs make now, checked apart from the run this step is in (whose
# token and variables stay as they are); false when they are not; exit 2 on
# a refusal. SETTINGS is the function that declares RUN's images and
# settings, as the step calls it after that run's cache_step.
cache_verified() {
  local rc=0
  (
    _CACHE_NOSTAGE=yes
    CACHE_MARK=
    cache_step "$1" "$2"
    [ -z "${3:-}" ] || "$3"
    cache_hit
  ) || rc=$?
  [ "$rc" -le 1 ] || exit 2
  return "$rc"
}

_cache_hold
