#!/usr/bin/env bash
# e2e-recal-times.sh — measure the times of scripts/ci/e2e-case-times.tsv
# again from real E2E runs, so the shard split stays balanced.
#
# Usage: scripts/ci/e2e-recal-times.sh RUN_ID...
#
# Downloads the e2e-report-* artifacts of each run of .github/workflows/e2e.yml
# (they are kept 7 days) and rewrites the table in place: each case's seconds
# become the median of its passing rows over those runs (e2e-shards.sh
# medians). Stages, needs and the header stay as they are.
#
# A run counts for a case only when it ran the case file as it is in this
# checkout's HEAD: a row from a run whose tests/e2e/CASE.sh had another blob is
# dropped, so a case changed since an older run is timed on its current code
# only. A case with no row left keeps its seconds. Pick landed batch tips that
# ran every case (full runs).
#
# Env: GITHUB_REPOSITORY  the repository of the runs (default GeiserX/OwnGenome)
#      E2E_TIMES          the table to rewrite (default scripts/ci/e2e-case-times.tsv)
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
GH_REPO=${GITHUB_REPOSITORY:-GeiserX/OwnGenome}
TIMES=${E2E_TIMES:-${REPO}/scripts/ci/e2e-case-times.tsv}
export E2E_TIMES=$TIMES LC_ALL=C

die() { echo "ERROR: $*" >&2; exit 1; }
[ "$#" -gt 0 ] || { sed -n '2,19p' "$0" >&2; exit 2; }
command -v gh > /dev/null || die "gh is not installed"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

# The case files as HEAD has them: "NAME.sh<TAB>BLOB".
git -C "$REPO" ls-tree HEAD tests/e2e/ | awk -F'\t' '{ split($1, m, " "); sub(".*/", "", $2); print $2 "\t" m[3] }' > "${WORK}/head.tsv"

for run in "$@"; do
  [[ "$run" =~ ^[0-9]+$ ]] || die "not a run id: ${run}"
  sha=$(gh api "repos/${GH_REPO}/actions/runs/${run}" --jq .head_sha)
  gh run download "$run" -R "$GH_REPO" -p 'e2e-report-*' -D "${WORK}/${run}" > /dev/null \
    || die "run ${run}: no e2e-report artifacts (they are kept 7 days)"
  gh api "repos/${GH_REPO}/contents/tests/e2e?ref=${sha}" --jq '.[] | [.name, .sha] | @tsv' > "${WORK}/${run}.blobs"
  # Keep the rows of cases whose file is the same blob as at HEAD.
  awk -F'\t' -v run="$run" -v sha="${sha:0:9}" '
    FILENAME == ARGV[1] { head[$1] = $2; next }
    FILENAME == ARGV[2] { old[$1] = $2; next }
    NF >= 3 {
      f = $1 ".sh"
      if ((f in head) && (f in old) && head[f] == old[f]) print
      else if ($2 == "pass") drop[$1] = 1
    }
    END {
      n = 0; for (c in drop) list[++n] = c
      msg = "run " run " (" sha "): "
      if (n == 0) msg = msg "every case file as at HEAD"
      else { msg = msg n " case(s) dropped, their file differs from HEAD:"; for (i = 1; i <= n; i++) msg = msg " " list[i] }
      print msg > "/dev/stderr"
    }' "${WORK}/head.tsv" "${WORK}/${run}.blobs" "${WORK}/${run}"/e2e-report-*/results.tsv >> "${WORK}/results.tsv"
done

"${REPO}/scripts/ci/e2e-shards.sh" medians "${WORK}/results.tsv" > "${WORK}/new.tsv"
changed=$(diff "$TIMES" "${WORK}/new.tsv" | grep -c '^>' || true)
cat "${WORK}/new.tsv" > "$TIMES"
"${REPO}/scripts/ci/e2e-shards.sh" check
echo "Rewrote ${TIMES} from $# runs: ${changed} rows changed." >&2
