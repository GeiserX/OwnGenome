#!/usr/bin/env bash
# check-outside-urls.sh — every download the E2E legs and the image smoke
# test can make from outside our own fixture release is accounted for in
# tests/fixtures/outside-urls.tsv: mirrored (a checked copy in the fixture
# release, tests/fixtures/mirrors.tsv), or named as live, a range read or
# plain text, with the reason. A new URL, or a new `og setup install
# --FLAG` / `setup.sh --FLAG` in those paths, fails this check until it has
# a row there, so an outside download cannot slip in unmirrored by accident.
#
# Usage: scripts/ci/check-outside-urls.sh
#
# The paths scanned: tests/e2e/*.sh, tests/smoke/* (but README.md),
# scripts/ci/e2e-run.sh, e2e-scope.sh, e2e-shards.sh, image-smoke.sh,
# .github/workflows/e2e.yml and container-test.yml (OUTSIDE_FILES replaces
# the list; tests/test_mirror.sh does).
#
# tests/fixtures/outside-urls.tsv (OUTSIDE_LIST replaces it), tab-separated,
# a header line, then one row per kind of download:
#
#   match   a URL prefix as the scanned files write it (variables and all),
#           or setup:--FLAG for an installer flag
#   class   mirrored  every file it fetches has a row in mirrors.tsv; for a
#                     URL, its prefix with versions.env's pins put in must
#                     begin a mirrors.tsv source; for setup:--FLAG, every
#                     row of assets/data-sources.tsv that FLAG installs and
#                     whose check is a sha256 pin of versions.env must have
#                     a mirrors.tsv row of that sha256 at fetch/sha256-PIN
#                     (og setup takes it from OG_FETCH_CACHE) or at genome/
#                     and the row's path (the file in place), so a moved
#                     pin with no new mirror row is red; the other rows count
#                     by their genome/ path or their source URL
#           data-cache  a copy in our e2e-data-1 release (E2E_DATA_MIRROR),
#                     which data_fetch of e2e-run.sh and setup_ancestry_panel
#                     of tests/e2e/lib.sh try first, kept in the Actions cache
#           live      must reach the real service (a reachability test, a
#                     measurement, a file that changes upstream every week)
#           range     reads a few regions of a remote file too big to copy
#                     whole (a 60x BAM, a 30 GB VCF), over HTTP ranges
#           text      not a download: expected output, a negative test's
#                     unreachable host, the fixture release itself
#           unmirrored  a fixed file not mirrored yet; why says what it
#                     would take. Every such row is printed as a warning
#   why     the reason, in plain words (never empty)
#
# Every URL found must start with some row's match (the longest wins), every
# flag found must have its setup: row, and every row must still match
# something: a stale row is red too.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
LIST=${OUTSIDE_LIST:-${REPO}/tests/fixtures/outside-urls.tsv}
MIRRORS=${MIRROR_LIST:-${REPO}/tests/fixtures/mirrors.tsv}
SOURCES=${OUTSIDE_SOURCES:-${REPO}/assets/data-sources.tsv}
VERSIONS=${OUTSIDE_VERSIONS:-${REPO}/versions.env}
HEADER=$'match\tclass\twhy'

if [ -n "${OUTSIDE_FILES:-}" ]; then
  read -r -a FILES <<< "$OUTSIDE_FILES"
else
  cd "$REPO"
  FILES=(tests/e2e/*.sh scripts/ci/e2e-run.sh scripts/ci/e2e-scope.sh scripts/ci/e2e-shards.sh
         scripts/ci/image-smoke.sh .github/workflows/e2e.yml .github/workflows/container-test.yml)
  for f in tests/smoke/*; do [ "$f" = tests/smoke/README.md ] || FILES+=("$f"); done
fi

bad=0
err() { echo "ERROR: check-outside-urls.sh: $*" >&2; bad=1; }

[ -s "$LIST" ] || { err "no list at ${LIST}"; exit 1; }
[ "$(head -n 1 "$LIST")" = "$HEADER" ] || { err "${LIST}: the first line must be the header: ${HEADER//$'\t'/<TAB>}"; exit 1; }

# pins TEXT: TEXT with each ${NAME} of versions.env put in.
declare -A PIN=()
while IFS='=' read -r k v; do
  v=${v%%#*}; v=${v%"${v##*[![:space:]]}"}; v=${v#\"}; v=${v%\"}
  PIN[$k]=$v
done < <(grep -E '^[A-Z][A-Z0-9_]*=' "$VERSIONS")
pins() {
  local s=$1 out="" name
  while [[ "$s" =~ ^([^$]*)\$\{([A-Z][A-Z0-9_]*)\}(.*)$ ]]; do
    name=${BASH_REMATCH[2]}
    out+="${BASH_REMATCH[1]}${PIN[$name]-"\${${name}}"}"
    s=${BASH_REMATCH[3]}
  done
  printf '%s' "${out}${s}"
}
SOURCES_OF_MIRROR=$(awk -F'\t' 'NR > 1 && !/^#/ && NF { print $4 }' "$MIRRORS")
PATHS_OF_MIRROR=$(awk -F'\t' 'NR > 1 && !/^#/ && NF { print $1 }' "$MIRRORS")
# PATH<TAB>SHA256 of each row: a pin counts only at a path og setup reads,
# fetch/sha256-PIN (through OG_FETCH_CACHE) or genome/ at the row's own path
# (the file in place, which setup checks and keeps).
FETCH_OF_MIRROR=$(awk -F'\t' 'NR > 1 && !/^#/ && NF { print $1 "\t" $2 }' "$MIRRORS")

# The rows.
declare -a M=() C=() W=()
n=0
while IFS=$'\t' read -r match class why rest; do
  n=$((n + 1))
  [ -n "$match" ] && [ -n "$why" ] && [ -z "${rest:-}" ] || { err "${LIST} row ${n}: needs exactly 3 tab-separated fields, none empty"; continue; }
  case "$class" in mirrored|data-cache|live|range|text|unmirrored) ;; *) err "${LIST} row ${n} (${match}): class must be mirrored, data-cache, live, range, text or unmirrored, not '${class}'" ;; esac
  [[ "$match" == setup:--* || "$match" == http://* || "$match" == https://* ]] \
    || err "${LIST} row ${n}: match must be a URL prefix or setup:--FLAG, not '${match}'"
  M+=("$match") C+=("$class") W+=("$why")
done < <(awk 'NR > 1 && !/^#/ && NF' "$LIST")
declare -A USED=()

# --- the URLs ---------------------------------------------------------------
urls=0
while IFS= read -r hit; do
  file=${hit%%:*}; rest=${hit#*:}; line=${rest%%:*}; url=${rest#*:}
  # What ends a URL in a shell line: a quote, a ) or ], a backquote or a
  # space (grep stops there), then trailing punctuation. A } stays: it
  # closes the ${NAME} of a pin in the URL.
  url=${url%%[\"\'\`\)\]]*}; url=${url%[.,;:]}
  urls=$((urls + 1))
  best=-1 blen=-1
  for i in "${!M[@]}"; do
    [[ "${M[$i]}" == setup:* ]] && continue
    if [[ "$url" == "${M[$i]}"* ]] && [ "${#M[$i]}" -gt "$blen" ]; then best=$i blen=${#M[$i]}; fi
  done
  if [ "$best" -lt 0 ]; then
    err "${file}:${line}: ${url} is a download from outside the fixture release with no row in ${LIST#"${REPO}"/}: mirror it (tests/fixtures/mirrors.tsv) and add a mirrored row, or add a live, range or text row that says why"
    continue
  fi
  USED[$best]=1
done < <(grep -nHoE 'https?://[^[:space:]"'"'"'`<>|]+' "${FILES[@]}" 2> /dev/null || true)

# --- the installer flags ------------------------------------------------------
declare -A FLAGS=()
while IFS= read -r hit; do
  flag=$(grep -oE -- '--[a-z0-9][a-z0-9-]*' <<< "${hit#*:*:}" | head -n 1)
  [ -n "$flag" ] || continue
  FLAGS[$flag]+="${hit%%:*:*}:$(cut -d: -f2 <<< "$hit") "
done < <(grep -nHoE -- '(og"? setup install|setup\.sh"?) +--[a-z0-9][a-z0-9-]*' "${FILES[@]}" 2> /dev/null || true)
for flag in "${!FLAGS[@]}"; do
  found=-1
  for i in "${!M[@]}"; do [ "${M[$i]}" = "setup:${flag}" ] && found=$i; done
  if [ "$found" -lt 0 ]; then
    err "${FLAGS[$flag]%% *}: og setup install ${flag} downloads what assets/data-sources.tsv lists for it, with no setup:${flag} row in ${LIST#"${REPO}"/}"
    continue
  fi
  USED[$found]=1
done

# --- the mirrored rows: tied to mirrors.tsv -----------------------------------
for i in "${!M[@]}"; do
  [ "${C[$i]}" = mirrored ] || continue
  if [[ "${M[$i]}" == setup:--* ]]; then
    flag=${M[$i]#setup:--} covered=0
    while IFS=$'\t' read -r id inst path parts url check value; do
      [[ ",${inst}," == *",${flag},"* ]] || continue
      # A sha256 pin of versions.env: some mirrors.tsv row must hold that
      # very file where og setup reads it (a fetch/sha256-PIN row, which it
      # takes through OG_FETCH_CACHE, or a genome/ row at this row's path),
      # so a moved pin with no new row is red even when an old row still
      # names the same URL, and a row of that sha256 at another path counts
      # for nothing.
      if [ "$check" = sha256 ] && [[ "$value" =~ ^\$\{([A-Z][A-Z0-9_]*)\}$ ]]; then
        sha=${PIN[${BASH_REMATCH[1]}]-}
        if [ -n "$sha" ] && grep -qxF -e "fetch/sha256-${sha}"$'\t'"${sha}" -e "genome/$(pins "$path")"$'\t'"${sha}" <<< "$FETCH_OF_MIRROR"; then covered=$((covered + 1))
        else err "setup:--${flag} is mirrored, but ${id} (sha256 ${BASH_REMATCH[1]}=${sha:-unset}) has no fetch/sha256-${sha} row in ${MIRRORS#"${REPO}"/}"; fi
        continue
      fi
      # Else mirrored as the file setup finds in place (a genome/ row at its
      # path) or by its source (a row whose source is its URL), each part of
      # a family.
      here=0 all=1
      for part in $parts; do
        f=$(pins "$path") u=$(pins "$url")
        [ "$part" = - ] || { f=${f//\{part\}/$part}; u=${u//\{part\}/$part}; }
        if grep -qxF "genome/${f}" <<< "$PATHS_OF_MIRROR" || { [ "$u" != - ] && grep -qxF "$u" <<< "$SOURCES_OF_MIRROR"; }; then here=1; else all=0; fi
      done
      [ "$here" -eq 1 ] && [ "$all" -eq 1 ] && covered=$((covered + 1))
    done < <(awk -F'\t' 'function d(x) { return x == "" ? "-" : x } !/^#/ && NF >= 8 { print $1 "\t" d($2) "\t" d($4) "\t" d($5) "\t" d($6) "\t" d($7) "\t" d($8) }' "$SOURCES")
    [ "$covered" -gt 0 ] || err "setup:--${flag} is mirrored, but no row of ${SOURCES#"${REPO}"/} it installs has a mirror row"
  else
    want=$(pins "${M[$i]}")
    # shellcheck disable=SC2016  # a literal ${, left by a pin versions.env lacks
    [[ "$want" == *'${'* ]] && { err "${M[$i]}: mirrored, but ${want} still has a variable versions.env does not set; write a longer literal prefix"; continue; }
    awk -v p="$want" 'index($0, p) == 1 { f = 1 } END { exit !f }' <<< "$SOURCES_OF_MIRROR" \
      || err "${M[$i]}: mirrored, but no source in ${MIRRORS#"${REPO}"/} starts with ${want}"
  fi
done

for i in "${!M[@]}"; do
  [ "${C[$i]}" != unmirrored ] || echo "::warning::check-outside-urls.sh: ${M[$i]} is a fixed download not mirrored yet: ${W[$i]}"
done
for i in "${!M[@]}"; do
  [ -n "${USED[$i]:-}" ] || err "${LIST#"${REPO}"/}: ${M[$i]} matches nothing in the scanned files any more; delete the row"
done

[ "$bad" -eq 0 ] || exit 1
echo "outside-urls.tsv: ${urls} URLs and ${#FLAGS[@]} installer flags in ${#FILES[@]} files, each mirrored or named live, range or text (${#M[@]} rows)"
