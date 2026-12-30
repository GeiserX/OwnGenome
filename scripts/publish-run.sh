#!/usr/bin/env bash
# The host publisher works for both launchers. The container fallback
# supports hosts with only the pipeline's Linux binary.
#
# A report can show a result that the relationship check of a family (step 38)
# holds back. Then the publisher saves nothing (exit 3), and the same summary
# is rendered again without that result and published. Exit 3 here: that did
# not work, and nothing was saved.
set -euo pipefail
command=$1
sample_dir=$2
shift 2
if [ "$command" = id ] && [ ! -e "$sample_dir/logs/run_snapshot.json" ]; then exit 0; fi
GENOME_DIR=$(dirname "$sample_dir")
# The publisher reads no reference. A REF_FASTA from the caller's
# environment may lie outside this GENOME_DIR, and common.sh would stop on it.
unset REF_FASTA
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
og="$PGP_ROOT/bin/og"
name=$(basename "$sample_dir")
host=false
if "$og" --version >/dev/null 2>&1; then host=true; fi

# publish STAGING_DIR [OPTION ...]: `report` and `standalone`, with the folder of all results.
publish() {
  local stage=$1
  shift
  if $host; then
    "$og" report publish "$command" "$sample_dir" "$id" "$stage" --results-root "$GENOME_DIR" "$@"
  else
    run_in -v "$PGP_ROOT/bin:/pgp-bin:ro" -v "$sample_dir:/publication/$name" -v "$stage:/staging:ro" "$OG_IMAGE" \
      /pgp-bin/og report publish "$command" "/publication/$name" "$id" /staging --results-root /genome "$@"
  fi
}

# render_again STAGING_DIR NEW_DIR: the same files, made from the summary without what is held.
render_again() {
  local stage=$1 new=$2 from to=$2 root=$GENOME_DIR in=$1 f
  # A pipeline task's folder has its own view of the sample.
  if [ -d "$stage/layout/$name" ]; then from="$stage/layout/$name"; else from=$sample_dir; fi
  if ! $host; then from="/genome/$name" to=/new root=/genome in=/staging; fi
  local -a args=(--summary "$in/summary.json" --sample-dir "$from" --results-root "$root" --json "$to/summary.json")
  for f in "$stage/${name}"_*; do
    case "$f" in
      *_report.html|*_report.txt) args+=(-o "$to/${f##*/}") ;;
      *_search_index.json) args+=(--search-index "$to/${f##*/}") ;;
      *_charts.json) args+=(--charts-json "$to/${f##*/}") ;;
    esac
  done
  if $host; then
    "$og" report render "${args[@]}"
  else
    run_in -v "$PGP_ROOT/bin:/pgp-bin:ro" -v "$stage:/staging:ro" -v "$new:/new" "$OG_IMAGE" \
      /pgp-bin/og report render "${args[@]}"
  fi
}

case "$command" in
  report|standalone)
    id=$1 stage=$2 rc=0
    shift 2
    publish "$stage" "$@" || rc=$?
    [ "$rc" -eq 3 ] || exit "$rc"
    mkdir -p "$sample_dir/logs"
    again=$(mktemp -d "$sample_dir/logs/.report.XXXXXXXX")
    trap 'rm -rf "$again"' EXIT
    rc=0
    if render_again "$stage" "$again"; then publish "$again" || rc=$?; else rc=3; fi
    [ "$rc" -ne 3 ] || echo "${name}: no new report was saved, because it shows a result that the family check (step 38) holds back. Make it with scripts/24-html-report.sh ${name}" >&2
    exit "$rc" ;;
esac

if $host; then exec "$og" report publish "$command" "$sample_dir" "$@"; fi

target="/publication/$name"
mounts=(-v "$PGP_ROOT/bin:/pgp-bin:ro" -v "$sample_dir:$target")
args=()
[ "$#" -eq 0 ] || args+=("$1")
if [ "$command" = finish ]; then
  args=("$@")
elif [ "$#" -eq 2 ]; then
  mounts+=(-v "$2:/staging:ro")
  args+=(/staging)
fi
run_in "${mounts[@]}" "$OG_IMAGE" /pgp-bin/og report publish "$command" "$target" "${args[@]}"
