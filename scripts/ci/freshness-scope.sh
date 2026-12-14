#!/usr/bin/env bash
# freshness-scope.sh — which Freshness pull-request work does a change need?
#
# Usage: scripts/ci/freshness-scope.sh BASE...
#
# Compares each BASE with HEAD (three dots: what HEAD changed since it left
# BASE) and prints, one per line, for the union of those changes:
#
#   sources=true|false   a file the self-tests check changed: the checker
#                        crates (og-dev, og-fresh, og-setup), rust/Cargo.lock,
#                        versions.env, the source, PGS and PGx tables,
#                        scripts/25-prs.sh, scripts/ci/check-pgs-labels.sh,
#                        freshness.yml or this script.
#   links=true|false     the link check could find a URL that is new: an
#                        added line holds "://", or a fence line (``` or ~~~)
#                        was added or removed in a Markdown file that holds a
#                        URL (it can move a URL into a code block), or
#                        versions.env, a listed table or a listed script
#                        changed. A line that only uses ${VAR} is no trigger:
#                        the URLs built from versions.env pins change only
#                        when versions.env changes.
#   prs=true|false       the PGS label check's inputs changed.
#   report=true|false    the report dry run's inputs changed (og-fresh,
#                        versions.env, the PGx tables).
#   pull_request=true|false  links, prs or report.
#   build=true|false     sources or pull_request: self-tests builds og.
#
# The reasons go to stderr. Any error exits 2 before a line is printed, so
# the workflow never reads a partial answer (and its != 'false' tests run
# every check when the answer is missing).
#
# Env: FRESHNESS_REPO  the checkout (default: the current directory)
#      FRESHNESS_HEAD  the commit to compare (default: HEAD)
set -euo pipefail
export LC_ALL=C

REPO=${FRESHNESS_REPO:-.}
HEAD_REF=${FRESHNESS_HEAD:-HEAD}

die() { echo "ERROR: $*" >&2; exit 2; }

[ "$#" -gt 0 ] || die "usage: freshness-scope.sh BASE..."

SELF='scripts/ci/freshness-scope\.sh'
WORKFLOW='\.github/workflows/freshness\.yml'
PGX='assets/pgx_(contraindications|inhibitors|genes)\.tsv'
PGS_INPUTS="scripts/25-prs\.sh|assets/pgs_scores\.tsv|scripts/ci/check-pgs-labels\.sh|${WORKFLOW}|${SELF}"
REPORT_INPUTS="rust/crates/og-fresh/.*|versions\.env|assets/data-sources\.tsv|${PGX}|${WORKFLOW}|${SELF}"
LINK_FILES="versions\.env|assets/(data-sources|pgs_scores)\.tsv|${PGX}|scripts/25-prs\.sh|scripts/ci/check-pgs-labels\.sh|scripts/ci/check-links-outages\.tsv|${WORKFLOW}|${SELF}"
SOURCES="rust/crates/og-(dev|fresh|setup)/.*|rust/Cargo\.lock|${LINK_FILES}"

WORK=$(mktemp -d) || die "could not create a scratch directory"
trap 'rm -rf "$WORK"' EXIT

# The diff of every base, as one file; the changed paths, as another.
: > "${WORK}/diff"
: > "${WORK}/names"
for base in "$@"; do
  [ -n "$base" ] || die "an empty base"
  git -C "$REPO" diff --no-renames --no-ext-diff --no-textconv --text --no-color -U0 \
    --src-prefix=a/ --dst-prefix=b/ "${base}...${HEAD_REF}" -- >> "${WORK}/diff" \
    || die "could not diff ${base}...${HEAD_REF}"
  git -C "$REPO" diff --no-renames --name-only "${base}...${HEAD_REF}" -- >> "${WORK}/names" \
    || die "could not list the files changed in ${base}...${HEAD_REF}"
done
sort -u -o "${WORK}/names" "${WORK}/names" || die "could not sort the changed files"

# match REGEX: true when a changed path matches REGEX as a whole.
match() {
  local rc=0
  grep -xEq -- "$1" "${WORK}/names" || rc=$?
  case $rc in
    0) echo true ;;
    1) echo false ;;
    *) die "could not match the changed files (grep exited ${rc})" ;;
  esac
}

# The added lines that hold "://", and the fence lines added or removed, each
# with its file. Header lines come before a file's first @@; after it every
# line starting with + or - is content (with -U0 there is no context). Git ends a
# +++ header with a TAB when the name holds a space: drop it first.
awk '
  /^diff --git / { hunk = 0; path = ""; next }
  !hunk && /^\+\+\+ / { path = substr($0, 5); sub(/\t$/, "", path); sub(/^"?b\//, "", path); sub(/"$/, "", path); next }
  /^@@/ { hunk = 1; next }
  hunk && /^\+/ && index($0, "://") { print "url\t" path }
  hunk && /^[-+][ \t]*(```|~~~)/ && path ~ /\.md$/ { print "fence\t" path }
' "${WORK}/diff" > "${WORK}/lines" || die "could not read the diff"

urls=$(awk -F '\t' '$1 == "url" { print $2 }' "${WORK}/lines" | sort -u) || die "could not read the added URLs"
awk -F '\t' '$1 == "fence" { print $2 }' "${WORK}/lines" | sort -u > "${WORK}/fences" || die "could not read the fence lines"
link_files=$(match "$LINK_FILES")

links=false
if [ -n "$urls" ]; then
  links=true
  echo "links: an added line holds a URL ($(printf '%s' "$urls" | paste -sd ' ' -))" >&2
fi
if [ "$links" = false ]; then
  while IFS= read -r path; do
    # A path git had to quote, or a file that cannot be read at HEAD,
    # counts as holding a URL.
    if ! text=$(git -C "$REPO" show "${HEAD_REF}:${path}" 2> /dev/null) || [[ $text == *://* ]]; then
      links=true
      echo "links: a code fence moved in ${path}, which holds a URL" >&2
      break
    fi
  done < "${WORK}/fences"
fi
if [ "$links" = false ] && [ "$link_files" = true ]; then
  links=true
  echo "links: versions.env, a listed table or a listed script changed" >&2
fi

sources=$(match "$SOURCES")
prs=$(match "$PGS_INPUTS")
report=$(match "$REPORT_INPUTS")
pull_request=false
if [ "$links" = true ] || [ "$prs" = true ] || [ "$report" = true ]; then pull_request=true; fi
build=false
if [ "$sources" = true ] || [ "$pull_request" = true ]; then build=true; fi
if [ "$build" = false ]; then
  echo "Nothing the Freshness checks read changed, and no URL was added: they are skipped." >&2
fi

printf 'sources=%s\nlinks=%s\nprs=%s\nreport=%s\npull_request=%s\nbuild=%s\n' \
  "$sources" "$links" "$prs" "$report" "$pull_request" "$build"
