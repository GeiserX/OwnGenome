# shellcheck shell=bash
# cache.sh: sourced by common.sh. A step reuses its outputs, or another
# step's, only through these functions, which run `og cache`
# (rust/crates/og-cache; docs/design/cache-keys.md). og dev reuse check, in
# Guard, fails on any other reuse.
#
# A step declares its run once, checks, runs its tool, then seals:
#
#   CACHE_RECIPE=1          # raise it when the command or the output's meaning changes
#   cache_step 29
#   cache_image "$GATK_IMAGE"
#   cache_param intervals "$INTERVALS"
#   cache_in alignment "$BAM"             # the person's data, or another step's output
#   cache_res reference "$REF_FASTA"      # a resource shared by every person
#   cache_res_opt pon "$PON_VCF"          # absent counts as none, not as empty
#   cache_require outside_calls "$OUTSIDE" "scripts/36-pgx-consensus.sh ${SAMPLE}"
#   cache_out vcf "$FINAL"
#   if cache_hit; then echo "Up to date: ${FINAL}"; exit 0; fi
#   ... run the tool ...
#   cache_seal
#
# cache_hit is true only when every output is the one these inputs make. It
# writes nothing, so it works on a read-only GENOME_DIR. When the inputs
# disagree (outside calls made from another BAM) or a required input has no
# receipt, the step stops with exit 2 and a message that names the step to
# run again. A step that reads several people's files puts each person's
# inputs after cache_group NAME; people are compared only with themselves,
# resources across all.
#
# cache_adopt: for outputs made before receipts existed. Call it only where
# the step's old check would have skipped; it seals the outputs once as
# adopted when none of them has a receipt yet, and is false otherwise.

CACHE_ARGS=()

# cache_step STEP: start the run of STEP, with its CACHE_RECIPE.
cache_step() {
  if [ -z "${CACHE_RECIPE:-}" ]; then
    echo "ERROR: $(basename "$0") sets no CACHE_RECIPE before cache_step" >&2
    exit 2
  fi
  CACHE_ARGS=(--step "$1" --recipe "$CACHE_RECIPE")
}
# cache_image REF: a pinned image the step runs.
cache_image() { CACHE_ARGS+=(--image "$1"); }
# cache_og: og itself computes the output, so og's version counts.
cache_og() { CACHE_ARGS+=(--og); }
# cache_param KEY VALUE: a setting. A setting that names a file is an input.
cache_param() { CACHE_ARGS+=(--param "$1=$2"); }
# cache_group NAME|-: the person the next inputs belong to (- for none).
cache_group() { CACHE_ARGS+=(--group "$1"); }
cache_in() { CACHE_ARGS+=(--in "$1=$2"); }
cache_in_opt() { CACHE_ARGS+=(--in-opt "$1=${2:-}"); }
cache_res() { CACHE_ARGS+=(--res "$1=$2"); }
cache_res_opt() { CACHE_ARGS+=(--res-opt "$1=${2:-}"); }
# cache_require ROLE FILE [COMMAND]: another step's output, which must carry
# a receipt; COMMAND is what makes it again, for the message.
cache_require() {
  CACHE_ARGS+=(--require "$1=$2")
  [ -z "${3:-}" ] || CACHE_ARGS+=(--hint "$1=$3")
}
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
cache_hit() { _cache hit; }
cache_seal() { _cache seal || exit 2; }
cache_adopt() { _cache seal --adopted; }
