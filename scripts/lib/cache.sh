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
# A step that skips its own finished outputs declares its person's inputs and
# settings too, and checks with cache_current:
#
#   cache_param intervals "$INTERVALS"
#   cache_in alignment "$BAM"             # the person's data, or another step's output
#   cache_res_opt pon "$PON_VCF"          # absent counts as none, not as empty
#   if cache_current old_run_matches; then echo "Up to date: ${OUT}"; cache_kept; exit 0; fi
#
# cache_kept says whether the outputs kept are verified (made from these
# inputs, by content) or kept from before the upgrade (adopted, or made from
# such a file), which nothing verified: CACHE_LEGACY is yes for those. og
# cache decides it from the receipts; no step sets it. A step configured in
# one run and run in another carries the first run's key and its workspace
# with cache_continue.
#
# cache_hit is true only when every output is the one these inputs make, by
# content. It writes nothing, so it works on a read-only GENOME_DIR. The first
# cache_hit after cache_step keeps the key of the inputs in CACHE_TOKEN, so it
# comes before the step reads anything it derives from its inputs (contigs,
# targets). A later cache_hit, cache_seal and cache_unchanged stop the step
# with exit 2 when the inputs no longer have that key: a step never records
# or writes a result from inputs that changed while it ran
# (docs/design/cache-keys.md, "Operating assumptions", rule 2). The other
# declarations of the design (another step's output) come with the first step
# that uses them.

CACHE_ARGS=()
CACHE_TOKEN=
CACHE_LEGACY=no
CACHE_CONTINUES=
_CACHE_KEY=

# cache_step STEP: start the run of STEP, with its CACHE_RECIPE.
cache_step() {
  if [ -z "${CACHE_RECIPE:-}" ]; then
    echo "ERROR: $(basename "$0") sets no CACHE_RECIPE before cache_step" >&2
    exit 2
  fi
  CACHE_ARGS=(--step "$1" --recipe "$CACHE_RECIPE")
  CACHE_TOKEN=
  CACHE_LEGACY=no
  CACHE_CONTINUES=
}
# cache_image REF: a pinned image the step runs.
cache_image() { CACHE_ARGS+=(--image "$1"); }
# cache_og: og itself computes the output, so og's version counts.
cache_og() { CACHE_ARGS+=(--og); }
# cache_param KEY VALUE: a setting. A setting that names a file is an input.
cache_param() { CACHE_ARGS+=(--param "$1=$2"); }
# cache_in ROLE FILE: the person's data, or another step's output.
cache_in() { CACHE_ARGS+=(--in "$1=$2"); }
# cache_in_opt ROLE [FILE]: an optional one; absent differs from empty.
cache_in_opt() { CACHE_ARGS+=(--in-opt "$1=${2:-}"); }
# cache_res ROLE FILE: a resource every person shares (ClinVar, the
# reference), keyed by its content.
cache_res() { CACHE_ARGS+=(--res "$1=$2"); }
# cache_res_opt ROLE [FILE]: an optional resource; absent differs from empty.
cache_res_opt() { CACHE_ARGS+=(--res-opt "$1=${2:-}"); }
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
# first line og prints, and CACHE_LEGACY (yes on a hit of outputs og marks
# legacy on its second line), and returns 0 or 1; a refusal stops the step
# with exit 2.
_cache_key() {
  local rc=0 out
  out=$(GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache hit ${CACHE_ARGS[@]+"${CACHE_ARGS[@]}"}) || rc=$?
  case "$rc" in
    0|1) ;;
    *) exit 2 ;;
  esac
  _CACHE_KEY=${out%%$'\n'*}
  CACHE_LEGACY=no
  if [ "$rc" -eq 0 ] && [ "${out#*$'\n'}" = legacy ]; then CACHE_LEGACY=yes; fi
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
# first cache_hit make; og cache refuses when they changed since. After
# cache_continue, og cache seals the outputs legacy when the workspace's
# receipt is.
cache_seal() {
  if [ -z "$CACHE_TOKEN" ]; then
    echo "ERROR: $(basename "$0") calls cache_seal with no cache_hit before it" >&2
    exit 2
  fi
  _cache seal --token "$CACHE_TOKEN" ${CACHE_CONTINUES:+--continues "$CACHE_CONTINUES"} || exit 2
}
# cache_start: for a run declared again after its check (an input the step
# downloads or makes itself), take the key of its inputs right before its
# tool runs, for cache_seal.
cache_start() { cache_hit || true; }
# cache_continue TOKEN WORKSPACE: for the second part of a run whose first
# part (a configured workspace, sealed in WORKSPACE) was checked with TOKEN:
# stop with exit 2 when the inputs changed since, and seal with TOKEN, never
# with a key taken later. og cache seals legacy when WORKSPACE's receipt is,
# and refuses a WORKSPACE with no receipt of TOKEN.
cache_continue() {
  CACHE_TOKEN=$1 CACHE_CONTINUES=${2:-}
  if [ -z "$CACHE_TOKEN" ] || [ -z "$CACHE_CONTINUES" ]; then
    echo "ERROR: $(basename "$0") calls cache_continue with no key or no workspace" >&2
    exit 2
  fi
  _cache_key || true
  _cache_same
}
# cache_current GATE [ARGS]: true when the step may skip. Either its outputs
# are the ones these inputs make (cache_hit), or none of them has a receipt
# yet (made before receipts existed) and GATE, the step's check from before
# receipts, would have skipped them: then they are sealed once as adopted,
# with the inputs as cache_hit saw them. og adopts only while CACHE_RECIPE is
# 1, while the person's sources and the resources are the ones the first
# upgraded run recorded, and never an output whose receipt exists but misses.
cache_current() {
  cache_hit && return 0
  "$@" || return 1
  _cache seal --adopted --token "$CACHE_TOKEN" || return 1
  CACHE_LEGACY=yes
}
# report_key SAMPLE_DIR SAMPLE: the content key of what og summary collect
# reads, for the reuse of SAMPLE_DIR/summary.json by generate-report.sh. It
# digests (og cache digest) every file of the sample folder except what is
# written from the summary or beside it: the summary, the reports, the search
# index, the charts, the delta, the logs other than run_status.tsv, facts/,
# nextflow/ (the Nextflow launch folder with work/) and OwnGenome's own
# .owngenome-* folders. It digests every file of bin/ (og, bin/.og with its
# builds, and the tables og reads there) and of assets/ too. Each path counts
# from its root, so a moved GENOME_DIR keeps its key, and a file added or
# removed changes it. Fails, and prints nothing, when a file cannot be read.
# shellcheck disable=SC2154  # PGP_ROOT: set by common.sh, which sources this file
report_key() {
  local dir=$1 sample=$2 list key rc=0
  list=$(mktemp "${TMPDIR:-/tmp}/og-report-key.XXXXXX") || return 1
  # Both lists must be whole: a find, an xargs or a digest that fails (an
  # unreadable file, a dangling link) gives no key, never one of the files
  # read before it.
  (
    set -o pipefail
    (cd "$dir" && find . \( -path ./nextflow -o -path ./facts -o -path ./summary.json -o -name '.owngenome-*' \) -prune \
      -o ! -type d ! \( -path './logs/*' ! -path ./logs/run_status.tsv \) \
      ! -name "${sample}_report.html" ! -name "${sample}_report.txt" ! -name "${sample}_search_index.json" \
      ! -name "${sample}_charts.json" ! -name "${sample}_delta.txt" ! -name "${sample}_delta.html" \
      ! -name "${sample}_delta.json" -print0 |
      xargs -0 env GENOME_DIR="${GENOME_DIR:-}" "$(og_bin)" cache digest) | sed 's/^/sample\t/' || exit 1
    (cd "$PGP_ROOT" && find bin -maxdepth 2 ! -type d -print0 && find assets ! -type d -print0) |
      (cd "$PGP_ROOT" && xargs -0 env GENOME_DIR="${GENOME_DIR:-}" "$(og_bin)" cache digest) | sed 's/^/code\t/'
  ) > "$list" || rc=1
  if [ "$rc" -eq 0 ]; then
    LC_ALL=C sort -o "$list" "$list" &&
      key=$(set -o pipefail; GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache digest "$list" | cut -f1) || rc=1
  fi
  rm -f "$list"
  [ "$rc" -eq 0 ] && [ -n "$key" ] || return 1
  printf '%s\n' "$key"
}
# report_key_record SAMPLE_DIR SAMPLE KEY: after a collect put summary.json in
# place, record that it was made from KEY, the key report_key gave before the
# collect read anything, in logs/summary.key with the summary's own digest.
# When the key is not KEY any more (a file changed while the collect read
# it), or KEY is empty, it records nothing, so the next report collects again
# (docs/design/cache-keys.md, "Operating assumptions", rule 2).
report_key_record() {
  local dir=$1 sample=$2 before=$3 now sum f="$1/logs/summary.key"
  rm -f "$f"
  [ -n "$before" ] || return 0
  now=$(report_key "$dir" "$sample") || return 0
  if [ "$now" != "$before" ]; then
    echo "NOTE: a file the summary reads changed while it was collected; the next report collects it again." >&2
    return 0
  fi
  sum=$(GENOME_DIR=${GENOME_DIR:-} "$(og_bin)" cache digest "$dir/summary.json" | cut -f1) || return 0
  [ -n "$sum" ] || return 0
  mkdir -p "$dir/logs" && printf '%s\t%s\n' "$now" "$sum" > "$f.tmp" && mv -f "$f.tmp" "$f"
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
