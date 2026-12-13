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
# staging folder beside the output (.owngenome-stage-STEP-RUN-PID), where
# the tool writes; cache_seal publishes what the tool wrote there to the
# paths readers use, withdraws an output it did not write, and sets the
# output variables back to those paths, as a hit does. cache_hit is true
# only when every output is the one these inputs make, by content. It
# writes nothing, so it works on a read-only GENOME_DIR. cache_hit,
# cache_seal and cache_unchanged stop the step with exit 2 when the inputs
# no longer have that token: a step never records or writes a result from
# inputs that changed while it ran (docs/design/cache-keys.md, "Operating
# assumptions", rule 2). og dev reuse check warns about a read of a known
# input that the run's rows do not declare. The other declarations of the
# design (another step's output) come with the first
# step that uses them.
#
# A step that skips its own finished outputs declares its settings too, and
# checks with cache_current:
#
#   cache_param intervals "$INTERVALS"
#   if cache_current old_run_matches; then echo "Up to date: ${OUT}"; cache_kept; exit 0; fi
#
# cache_kept says whether the outputs kept are verified (made from these
# inputs, by content) or kept from before the upgrade (adopted, or made from
# such a file), which nothing verified: CACHE_LEGACY is yes for those. og
# cache decides it from the receipts; no step sets it. A step configured in
# one run and run in another names the workspace with cache_continue.

CACHE_ARGS=()
CACHE_TOKEN=
CACHE_LEGACY=no
_CACHE_SEEN=
_CACHE_KEY=
_CACHE_OUTS=
_CACHE_STAGE=
_CACHE_STAGED=()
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
# cache_default VAR FILE: cache_at VAR with the value the environment gave
# VAR, or FILE when it gave none.
cache_default() {
  [ "$#" -eq 2 ] || _cache_stop "cache_default wants VAR and FILE: cache_default $*"
  local n="_CACHE_ENV_$1"
  if [ -n "${!n+x}" ]; then cache_at "$1" "${!n}"; else cache_at "$1" "$2"; fi
}
# cache_path VAR: the file cache_at named for VAR (empty for an optional
# input that names none), whatever the token saw there. For messages, and to
# tell an optional input not asked for from one asked for and missing.
cache_path() {
  local n="_CACHE_AT_$1"
  printf '%s' "${!n-}"
}
# cache_need ROLE FILE [ROLE FILE]...: stop the step with exit 1, naming
# FILE, unless the token saw ROLE there (cache_has).
cache_need() {
  while [ "$#" -ge 2 ]; do
    cache_has "$1" || { echo "ERROR: File not found: $2" >&2; exit 1; }
    shift 2
  done
}
# cache_clear VAR [SUFFIX]...: for a tool that writes an output only where
# readers find it (a workflow whose folder is fixed), remove the output VAR
# names there, and the same name with each SUFFIX, before the tool runs: what
# is there after it ran is then this run's. cache_take moves it into the
# staging folder for cache_seal.
cache_clear() {
  local n="_CACHE_AT_$1" sfx
  [ -n "${!n-}" ] || _cache_stop "calls cache_clear $1, which no cache_at named"
  shift
  for sfx in '' "$@"; do rm -f "${!n}${sfx}.ogkey" "${!n}${sfx}"; done
}
# cache_take VAR [SUFFIX]...: move what the tool wrote where readers find it
# (after cache_clear) into the staging folder, where cache_seal publishes it
# from; a file the tool did not write is not there to move.
cache_take() {
  local n="_CACHE_AT_$1" sfx
  [ -n "${!n-}" ] || _cache_stop "calls cache_take $1, which no cache_at named"
  # A workflow may have removed the whole configured workspace, including
  # the unused stage. Bind its replacement to the same inputs before moving.
  if [ ! -d "$(dirname -- "${!1}")" ]; then
    _CACHE_KEY=${CACHE_TOKEN%%.*}
    _cache_look
    _cache_same
  fi
  for sfx in '' "${@:2}"; do
    [ ! -e "${!n}${sfx}" ] || mv -f "${!n}${sfx}" "${!1}${sfx}"
  done
}
# _cache_unstage: remove this run's staging folders.
_cache_unstage() {
  local d
  for d in ${_CACHE_STAGED[@]+"${_CACHE_STAGED[@]}"}; do rm -rf "$d"; done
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
# _cache_restage: set each output variable to its name in the staging folder.
_cache_restage() {
  local v n
  for v in $_CACHE_OUTS; do
    n="_CACHE_AT_$v"
    printf -v "$v" '%s' "$(dirname -- "${!n}")/${_CACHE_STAGE}/$(basename -- "${!n}")"
  done
}
# _cache_sweep DIR STEP RUN: remove staging folders of STEP's RUN in DIR left
# by runs that are gone.
_cache_sweep() {
  # A read-only hit needs no writes. Leave abandoned runs for the next
  # writer, without relaxing the separate cleanup of this run's own path.
  [ -w "$1" ] || return 0
  local d pid
  for d in "$1/.owngenome-stage-$2-$3-"*; do
    [ -d "$d" ] || continue
    pid=${d##*-}
    case "$pid" in '' | *[!0-9]*) continue ;; esac
    ps -p "$pid" > /dev/null 2>&1 || rm -rf "$d"
  done
}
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
  CACHE_LEGACY=no
  _CACHE_SEEN=
  _CACHE_OUTS=
  _CACHE_STAGE=".owngenome-stage-$1-$2-$$"
  _cache_unstage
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
  _CACHE_OUTS=$outs
  if [ -z "${_CACHE_NOSTAGE:-}" ]; then
    for var in $outs; do
      n="_CACHE_AT_$var"
      _cache_sweep "$(dirname -- "${!n}")" "$1" "$2"
    done
  fi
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
  # Each output: the same name in a fresh staging folder beside it.
  for var in $outs; do
    n="_CACHE_AT_$var"
    cand=${!n}
    dir=$(dirname -- "$cand")
    if [ -z "${_CACHE_NOSTAGE:-}" ]; then
      printf -v "$var" '%s' "${dir}/${_CACHE_STAGE}/$(basename -- "$cand")"
    else
      printf -v "$var" '%s' "$cand"
    fi
  done
}
# _cache_look: take the token of the declared run, and what it saw of each
# declared path (cache_has), in one look.
_cache_look() {
  local seen var n dir
  local -a folders=()
  if [ -z "${_CACHE_NOSTAGE:-}" ]; then
    for var in $_CACHE_OUTS; do
      n="_CACHE_AT_$var"
      dir=$(dirname -- "${!n}")
      # Read-only hits need no staging and cannot issue a fresh seal.
      if [ -d "$dir" ] && [ ! -w "$dir" ]; then folders=(); break; fi
      folders+=("${dir}/${_CACHE_STAGE}")
    done
  fi
  if [ -n "${folders[0]-}" ]; then
    seen=$(_cache_og token --presence --stage "$_CACHE_STAGE") || exit 2
    _CACHE_STAGED=("${folders[@]}")
  else
    seen=$(_cache_og token --presence) || exit 2
  fi
  CACHE_TOKEN=${seen%%$'\n'*}
  _CACHE_SEEN=$'\n'"${seen#"$CACHE_TOKEN"}"$'\n'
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
# cache_nonempty ROLE: a present, nonempty file at token time.
cache_nonempty() {
  cache_has "$1" || return 1
  case "$_CACHE_SEEN" in
    *$'\n'"empty $1"$'\n'*) return 1 ;;
  esac
}
# cache_image REF: a pinned image the step runs.
cache_image() { CACHE_ARGS+=(--image "$1"); }
# cache_og: og itself computes the output, so og's version counts.
cache_og() { CACHE_ARGS+=(--og); }
# cache_param KEY VALUE: a setting. A setting that names a file is an input,
# in the table.
cache_param() { CACHE_ARGS+=(--param "$1=$2"); }

# _cache_og VERB [ARGS]: og cache VERB with the declared run.
_cache_og() {
  GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache "$@" ${CACHE_ARGS[@]+"${CACHE_ARGS[@]}"}
}
# _cache_key: og cache hit with the declared run. It sets _CACHE_KEY, the
# first line og prints, and CACHE_LEGACY (yes on a hit of outputs og marks
# legacy on its second line), and returns 0 or 1; a refusal stops the step
# with exit 2.
_cache_key() {
  local rc=0 out
  out=$(_cache_og hit) || rc=$?
  case "$rc" in
    0|1) ;;
    *) exit 2 ;;
  esac
  _CACHE_KEY=${out%%$'\n'*}
  CACHE_LEGACY=no
  if [ "$rc" -eq 0 ] && [ "${out#*$'\n'}" = legacy ]; then CACHE_LEGACY=yes; fi
  return "$rc"
}
# _cache_same: stop with exit 2 unless the inputs still have the token
# cache_step took.
_cache_same() {
  [ "$_CACHE_KEY" != "${CACHE_TOKEN%%.*}" ] || return 0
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
  _cache_key || rc=$?
  _cache_same
  if [ "$rc" -eq 0 ]; then
    _cache_unstage
    _cache_publish
  fi
  return "$rc"
}
# cache_unchanged: stop the step with exit 2 when the inputs changed since
# cache_step. A step calls it before it writes a result it does not seal.
cache_unchanged() {
  _cache_started cache_unchanged
  _CACHE_KEY=$(_cache_og token) || exit 2
  _cache_same
}
# cache_seal: publish what the tool wrote into the staging folders to the
# paths readers use and record that they are the ones the inputs of
# cache_step make; og cache refuses when the inputs changed since, or when a
# required output was not written (then every output is withdrawn). After
# cache_continue, og cache seals the outputs legacy when the workspace's
# receipt is.
cache_seal() {
  local rc=0
  _cache_started cache_seal
  _cache_og seal --token "$CACHE_TOKEN" --stage "$_CACHE_STAGE" || rc=$?
  _CACHE_STAGED=()
  [ "$rc" -eq 0 ] || exit 2
  _cache_publish
}
# cache_continue WORKSPACE: the run resumes WORKSPACE, which a first part of
# the step configured and sealed. It takes the token again with WORKSPACE
# among the inputs, after the run's images and settings: og cache stops the
# step with exit 2 unless WORKSPACE's receipt has this run's key and its
# lineage agrees with the inputs', and the seal refuses when WORKSPACE or an
# input changed since. og cache seals the outputs legacy when WORKSPACE's
# receipt is.
cache_continue() {
  [ "$#" -eq 1 ] && [ -n "$1" ] || _cache_stop "calls cache_continue with no workspace"
  _cache_started cache_continue
  CACHE_ARGS+=(--continues "$1")
  _cache_unstage
  _cache_look
}
# cache_current GATE [ARGS]: true when the step may skip. Either its outputs
# are the ones these inputs make (cache_hit), or none of them has a receipt
# yet (made before receipts existed) and GATE, the step's check from before
# receipts, would have skipped them: then they are sealed once as adopted,
# with the inputs as cache_step saw them. GATE sees the output variables at
# the paths readers use. og adopts only while CACHE_RECIPE is 1, while the
# declared sources and resources have upgrade evidence (including a
# pre-checkout record for shipped assets). A missing match on an existing
# receipt never allows adoption.
cache_current() {
  local rc=0
  cache_hit && return 0
  _cache_publish
  if ! "$@"; then _cache_restage; return 1; fi
  _cache_og seal --adopted --token "${CACHE_TOKEN%%.*}" || rc=$?
  case "$rc" in
    0) CACHE_LEGACY=yes; _cache_unstage ;;
    1) _cache_restage; return 1 ;;
    *) exit 2 ;;
  esac
}
# cache_kept: after a skip, say whether the outputs kept are verified or kept
# from before the upgrade, which no check verified.
cache_kept() {
  if [ "$CACHE_LEGACY" = yes ]; then
    echo "  Kept from before the upgrade, not verified against its inputs: delete it and run the step again to verify it."
  else
    echo "  Verified: made from these inputs and settings, by content."
  fi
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
    cache_step "$1" "$2"
    [ -z "${3:-}" ] || "$3"
    cache_hit
  ) || rc=$?
  [ "$rc" -le 1 ] || exit 2
  return "$rc"
}

_cache_hold
