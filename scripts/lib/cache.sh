# shellcheck shell=bash
# cache.sh: sourced by common.sh. A step reuses earlier work only through
# these functions, which run `og cache` (rust/crates/og-cache;
# docs/design/cache-keys.md). og dev reuse check, in Guard, fails on any
# other reuse.
#
# A step declares the run once, checks, runs its tool, then seals:
#
#   CACHE_RECIPE=1          # raise it when the command or the output's meaning changes
#   cache_step 06
#   cache_image "$BCFTOOLS_IMAGE"
#   cache_res clinvar "$CLINVAR"          # a resource shared by every person
#   cache_out norm "$CLINVAR_NORM"
#   if cache_hit; then echo "Up to date: ${CLINVAR_NORM}"; else ... run the tool ...; cache_seal; fi
#
# cache_hit is true only when every output is the one these inputs make, by
# content. It writes nothing, so it works on a read-only GENOME_DIR. The first
# cache_hit after cache_step keeps the key of the inputs in CACHE_TOKEN, so it
# comes before the step reads anything it derives from its inputs (contigs,
# targets). A later cache_hit, cache_seal and cache_unchanged stop the step
# with exit 2 when the inputs no longer have that key: a step never records
# or writes a result from inputs that changed while it ran
# (docs/design/cache-keys.md, "Operating assumptions", rule 2). The other
# declarations of the design (settings, a person's inputs, another step's
# output, adoption) come with the first step that uses them.

CACHE_ARGS=()
CACHE_TOKEN=
_CACHE_KEY=

# cache_step STEP: start the run of STEP, with its CACHE_RECIPE.
cache_step() {
  if [ -z "${CACHE_RECIPE:-}" ]; then
    echo "ERROR: $(basename "$0") sets no CACHE_RECIPE before cache_step" >&2
    exit 2
  fi
  CACHE_ARGS=(--step "$1" --recipe "$CACHE_RECIPE")
  CACHE_TOKEN=
}
# cache_image REF: a pinned image the step runs.
cache_image() { CACHE_ARGS+=(--image "$1"); }
# cache_res ROLE FILE: a resource every person shares (ClinVar, the
# reference), keyed by its content.
cache_res() { CACHE_ARGS+=(--res "$1=$2"); }
# cache_out ROLE FILE: a file the step writes.
cache_out() { CACHE_ARGS+=(--out "$1=$2"); }

# _cache VERB [ARGS]: og cache VERB with the declared run; exit 2 on a refusal.
_cache() {
  local rc=0
  GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache "$@" ${CACHE_ARGS[@]+"${CACHE_ARGS[@]}"} || rc=$?
  case "$rc" in
    0|1) return "$rc" ;;
    *) exit 2 ;;
  esac
}
# _cache_key: og cache hit with the declared run. It sets _CACHE_KEY, the
# first line og prints, and returns 0 or 1; a refusal stops the step with
# exit 2.
_cache_key() {
  local rc=0 out
  out=$(GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache hit ${CACHE_ARGS[@]+"${CACHE_ARGS[@]}"}) || rc=$?
  case "$rc" in
    0|1) ;;
    *) exit 2 ;;
  esac
  _CACHE_KEY=${out%%$'\n'*}
  return "$rc"
}
# _cache_same: stop with exit 2 unless the inputs still have the key of the
# first cache_hit.
_cache_same() {
  [ "$_CACHE_KEY" != "$CACHE_TOKEN" ] || return 0
  echo "ERROR: an input of step ${CACHE_ARGS[1]} ($(basename "$0")) changed while it ran." >&2
  echo "  Nothing was recorded from it. Run the step again: it reads the files as they are then." >&2
  exit 2
}
# cache_hit: true when every output is the one these inputs make. The first
# call after cache_step sets CACHE_TOKEN; a later one also stops the step
# when the inputs changed since. A refusal stops the step with exit 2.
cache_hit() {
  local rc=0
  _cache_key || rc=$?
  if [ -z "$CACHE_TOKEN" ]; then CACHE_TOKEN=$_CACHE_KEY; else _cache_same; fi
  return "$rc"
}
# cache_unchanged: stop the step with exit 2 when the inputs changed since
# the first cache_hit. A step calls it before it writes a result it does not
# seal.
cache_unchanged() {
  if [ -z "$CACHE_TOKEN" ]; then
    echo "ERROR: $(basename "$0") calls cache_unchanged with no cache_hit before it" >&2
    exit 2
  fi
  _cache_key || true
  _cache_same
}
# cache_seal: record that the outputs on disk are the ones the inputs of the
# first cache_hit make; og cache refuses when they changed since.
cache_seal() {
  if [ -z "$CACHE_TOKEN" ]; then
    echo "ERROR: $(basename "$0") calls cache_seal with no cache_hit before it" >&2
    exit 2
  fi
  _cache seal --token "$CACHE_TOKEN" || exit 2
}
