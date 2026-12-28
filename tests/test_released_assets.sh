#!/usr/bin/env bash
# assets/released_assets.tsv: the shipped files whose bytes did not change
# since the releases that wrote no receipts. og cache and
# scripts/lib/kept-result.sh keep an old result on its word, so each row is
# compared with the file in the tags it names, and with every such release:
# an old result can come from any of them. A wrong digest, a missing release
# and a file a release lacks are planted first.
#
# A checkout without the tags (CI's shallow ones, a downloaded archive) skips
# with a note; TAGS_REQUIRED=1 makes that a failure (Guard's reuse job).
set -euo pipefail
export LC_ALL=C

REPO=$(cd "$(dirname "$0")/.." && pwd)
TABLE="${REPO}/assets/released_assets.tsv"
RELEASES="v1.0.0 v1.0.1"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

for tag in $RELEASES; do
  git -C "$REPO" rev-parse -q --verify "refs/tags/${tag}^{commit}" > /dev/null 2>&1 && continue
  if [ -n "${TAGS_REQUIRED:-}" ]; then echo "FAIL: this checkout has no tag ${tag}"; exit 1; fi
  echo "skip: this checkout has no tag ${tag}"
  exit 0
done

sha256() { if command -v sha256sum > /dev/null 2>&1; then sha256sum; else shasum -a 256; fi | cut -d ' ' -f 1; }

# check TABLE: every row against the tags; prints what does not fit.
check() {
  local asset sum releases tag rest n=0 bad=0
  while IFS=$'\t' read -r asset sum releases rest; do
    case "$asset" in '#'*|asset|'') continue ;; esac
    n=$((n + 1))
    if [ "$releases" != "${RELEASES/ /,}" ] || [ -n "$rest" ]; then echo "${asset}: its releases are not ${RELEASES/ /,}"; bad=1; fi
    for tag in $RELEASES; do
      if ! git -C "$REPO" cat-file blob "${tag}:assets/${asset}" > "${WORK}/blob" 2> /dev/null; then
        echo "${asset}: not in ${tag}"; bad=1
      elif [ "$(sha256 < "${WORK}/blob")" != "$sum" ]; then
        echo "${asset}: not the file of ${tag}"; bad=1
      fi
    done
  done < "$1"
  [ "$n" -gt 0 ] || { echo "no rows"; bad=1; }
  return "$bad"
}

planted() {  # planted DESC WANT SED: the table through SED must fail, with WANT
  local out
  sed "$3" "$TABLE" > "${WORK}/table"
  if out=$(check "${WORK}/table"); then echo "FAIL: ${1} passed"; exit 1; fi
  grep -qF "$2" <<< "$out" || { echo "FAIL: ${1} gave: ${out}"; exit 1; }
  echo "ok:   ${1} is caught"
}
planted "a digest of other bytes" "not the file of v1.0.0" $'s/^\\(par_grch38.bed\t\\)..../\\10000/'
planted "a row without one of the releases" "its releases are not" 's/,v1.0.1$//'
planted "a file no release had" "not in v1.0.0" 's/^par_grch38.bed/no_such.bed/'
planted "a file that changed since 1.0" "not the file of v1.0.1" 's/^par_grch38.bed/callability_genes.tsv/'
planted "an empty table" "no rows" '/^[^#]/d'

out=$(check "$TABLE") || { echo "FAIL: ${out}"; exit 1; }
echo "ok:   each row is the file of ${RELEASES}"
