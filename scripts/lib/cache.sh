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
# The step sets those variables, names the run, checks, runs its tool, then
# seals:
#
#   CACHE_RECIPE=1          # raise it when the command or the output's meaning changes
#   cache_step 06 norm      # declares the rows, takes the token
#   cache_image "$BCFTOOLS_IMAGE"
#   if cache_hit; then echo "Up to date: ${CLINVAR_NORM}"; else ... run the tool ...; cache_seal; fi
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
# one run and run in another carries the first run's token and its
# workspace with cache_continue.
#
# cache_step takes the token of the inputs (CACHE_TOKEN: each file, each
# index beside it, each declared absence, by content and receipt) at once,
# before the step's own code reads anything. cache_hit is true only when
# every output is the one these inputs make, by content. It writes nothing,
# so it works on a read-only GENOME_DIR. cache_hit, cache_seal and
# cache_unchanged stop the step with exit 2 when the inputs no longer have
# that token: a step never records or writes a result from inputs that
# changed while it ran (docs/design/cache-keys.md, "Operating assumptions",
# rule 2). og dev reuse check fails a read of a known input that the step's
# rows do not declare. The other declarations of the design (another step's
# output) come with the first step that uses them.

CACHE_ARGS=()
CACHE_TOKEN=
CACHE_LEGACY=no
CACHE_CONTINUES=
_CACHE_KEY=
_CACHE_TABLE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/assets/cache_inputs.tsv"

# _cache_stop MESSAGE: stop the step with exit 2.
_cache_stop() {
  echo "ERROR: $(basename "$0"): $1" >&2
  exit 2
}
# cache_step STEP RUN: start RUN of STEP with its CACHE_RECIPE, declare its
# rows of assets/cache_inputs.tsv and take the token. A required input or
# output whose variable is empty stops the step; an optional one is left
# out.
cache_step() {
  [ -n "${CACHE_RECIPE:-}" ] || _cache_stop "sets no CACHE_RECIPE before cache_step"
  [ "$#" -eq 2 ] || _cache_stop "cache_step wants STEP and RUN: cache_step $*"
  CACHE_ARGS=(--step "$1" --recipe "$CACHE_RECIPE")
  CACHE_TOKEN=
  CACHE_LEGACY=no
  CACHE_CONTINUES=
  local step run kind role path var suffix value rows=0
  while IFS=$'\t' read -r step run kind role path || [ -n "$step" ]; do
    [ "$step" = "$1" ] && [ "$run" = "$2" ] || continue
    case "$path" in
      \$\{*\}*) var=${path#??}; suffix=${var#*\}}; var=${var%%\}*} ;;
      '$'*) var=${path#?}; suffix= ;;
      *) var= ;;
    esac
    case "$var" in
      '' | [0-9]* | *[!A-Za-z0-9_]*) _cache_stop "assets/cache_inputs.tsv: step $1 run $2: a path wants \$VAR or \${VAR}.suffix: ${path}" ;;
    esac
    value=${!var-}
    case "$kind" in
      in | res | out) [ -n "$value" ] || _cache_stop "step $1 run $2 names ${role} by \$${var}, which is empty" ;;
      in-opt | res-opt) [ -n "$value" ] || continue ;;
      *) _cache_stop "assets/cache_inputs.tsv: step $1 run $2: unknown kind ${kind}" ;;
    esac
    CACHE_ARGS+=("--${kind}" "${role}=${value}${suffix}")
    rows=$((rows + 1))
  done < "$_CACHE_TABLE"
  [ "$rows" -gt 0 ] || _cache_stop "cache_step $1 $2 names no run of assets/cache_inputs.tsv"
  CACHE_TOKEN=$(_cache_og token) || exit 2
}
# cache_image REF: a pinned image the step runs.
cache_image() { CACHE_ARGS+=(--image "$1"); }
# cache_og: og itself computes the output, so og's version counts.
cache_og() { CACHE_ARGS+=(--og); }
# cache_param KEY VALUE: a setting. A setting that names a file is an input,
# in the table.
cache_param() { CACHE_ARGS+=(--param "$1=$2"); }
# cache_out ROLE FILE: an output the step decides on after its token (it
# depends on what an input holds), never one beside an input: those are in
# the table.
cache_out() { CACHE_ARGS+=(--out "$1=$2"); }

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
  _cache_key || rc=$?
  _cache_same
  return "$rc"
}
# cache_unchanged: stop the step with exit 2 when the inputs changed since
# cache_step. A step calls it before it writes a result it does not seal.
cache_unchanged() {
  _cache_started cache_unchanged
  _cache_key || true
  _cache_same
}
# cache_seal: record that the outputs on disk are the ones the inputs of
# cache_step make; og cache refuses when they changed since. After
# cache_continue, og cache seals the outputs legacy when the workspace's
# receipt is.
cache_seal() {
  _cache_started cache_seal
  _cache_og seal --token "$CACHE_TOKEN" ${CACHE_CONTINUES:+--continues "$CACHE_CONTINUES"} || exit 2
}
# cache_continue TOKEN WORKSPACE: for the second part of a run whose first
# part (a configured workspace, sealed in WORKSPACE) took TOKEN at its
# cache_step: stop with exit 2 when the token cache_step took now is another,
# and seal with TOKEN. og cache seals legacy when WORKSPACE's receipt is,
# and refuses a WORKSPACE with no receipt of TOKEN.
cache_continue() {
  [ -n "${1:-}" ] && [ -n "${2:-}" ] || _cache_stop "calls cache_continue with no token or no workspace"
  _cache_started cache_continue
  _CACHE_KEY=$CACHE_TOKEN CACHE_TOKEN=$1 CACHE_CONTINUES=$2
  _cache_same
}
# cache_current GATE [ARGS]: true when the step may skip. Either its outputs
# are the ones these inputs make (cache_hit), or none of them has a receipt
# yet (made before receipts existed) and GATE, the step's check from before
# receipts, would have skipped them: then they are sealed once as adopted,
# with the inputs as cache_step saw them. og adopts only while CACHE_RECIPE
# is 1, while the person's sources and the resources are the ones the first
# upgraded run recorded, and never an output whose receipt exists but misses.
cache_current() {
  local rc=0
  cache_hit && return 0
  "$@" || return 1
  _cache_og seal --adopted --token "$CACHE_TOKEN" || rc=$?
  case "$rc" in
    0) CACHE_LEGACY=yes ;;
    1) return 1 ;;
    *) exit 2 ;;
  esac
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
