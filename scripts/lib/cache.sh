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
# content. It writes nothing, so it works on a read-only GENOME_DIR. It keeps
# the key of the inputs it checked in CACHE_TOKEN, and cache_seal records
# the outputs only while the inputs still have that key: an input replaced
# while the tool ran stops the step with exit 2. So the last cache_hit comes
# right before the tool. The
# other declarations of the design (settings, a person's inputs, another
# step's output, adoption) come with the first step that uses them.

CACHE_ARGS=()
CACHE_TOKEN=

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
# cache_hit: true when every output is the one these inputs make. It sets
# CACHE_TOKEN; a refusal stops the step with exit 2.
cache_hit() {
  local rc=0
  CACHE_TOKEN=$(GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache hit ${CACHE_ARGS[@]+"${CACHE_ARGS[@]}"}) || rc=$?
  case "$rc" in
    0|1) return "$rc" ;;
    *) exit 2 ;;
  esac
}
# cache_seal: record that the outputs on disk are the ones the inputs of the
# last cache_hit make.
cache_seal() {
  if [ -z "$CACHE_TOKEN" ]; then
    echo "ERROR: $(basename "$0") calls cache_seal with no cache_hit before it" >&2
    exit 2
  fi
  _cache seal --token "$CACHE_TOKEN" || exit 2
}
