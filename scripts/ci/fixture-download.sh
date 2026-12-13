#!/usr/bin/env bash
# fixture-download.sh — the files of the fixture, without the mirror copies.
#
# Usage: scripts/ci/fixture-download.sh TAG DIR
#
# The fixture release TAG also holds the checked copies of the downloads
# tests/fixtures/mirrors.tsv lists (about 4.9 GB of mirror-* assets, which
# scripts/ci/mirror.sh fetches one case at a time). A plain
# `gh release download TAG` would take them all on every leg. This takes
# SHA256SUMS first, then only the files it lists, so the fixture is what
# build-fixture.sh wrote and nothing else. The caller checks them against
# SHA256SUMS. Env: GITHUB_REPOSITORY (default GeiserX/OwnGenome), GH_TOKEN.
set -euo pipefail

TAG=${1:?usage: fixture-download.sh TAG DIR}
DIR=${2:?usage: fixture-download.sh TAG DIR}
GH_REPO=${GITHUB_REPOSITORY:-GeiserX/OwnGenome}
# retry: 5 tries, 10 s apart, so one 503 from GitHub does not fail the leg.
# shellcheck source=tests/smoke/retry.sh
. "$(cd "$(dirname "$0")/../.." && pwd)/tests/smoke/retry.sh"

mkdir -p "$DIR"
retry gh release download "$TAG" -R "$GH_REPO" -D "$DIR" --clobber -p SHA256SUMS
pats=()
while read -r _ name; do
  name=${name#\*}
  # A plain file name: -p reads a glob, and a mirror copy is never fixture.
  if ! [[ "$name" =~ ^[A-Za-z0-9._-]+$ ]] || [[ "$name" == mirror-* ]]; then
    echo "ERROR: fixture-download.sh: SHA256SUMS of ${TAG} lists '${name}', not a fixture file name" >&2
    exit 1
  fi
  pats+=(-p "$name")
done < "${DIR}/SHA256SUMS"
[ "${#pats[@]}" -gt 0 ] || { echo "ERROR: fixture-download.sh: SHA256SUMS of ${TAG} lists no file" >&2; exit 1; }
retry gh release download "$TAG" -R "$GH_REPO" -D "$DIR" --clobber "${pats[@]}"
