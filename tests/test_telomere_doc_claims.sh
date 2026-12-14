#!/usr/bin/env bash
# Step 10 reports relative telomere content (telomeric reads per million
# GC-matched reads), not a telomere length. Its docs must say that without
# claiming that short reads in general cannot estimate a mean telomere length:
# TelSeq and Computel do, from short-read WGS. The page title, the zensical.toml
# nav entry and the docs/pipeline-overview.md step table must name the step the
# same way.
#
# Checks:
#   1. the page has no blanket short-read claim, and its title, the nav entry
#      and the step table agree;
#   2. a planted blanket claim fails;
#   3. a planted stale nav title fails.
#
# Run: bash tests/test_telomere_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

BLANKET='short reads cannot (measure|estimate)|short-read (wgs|sequencing) cannot (measure|estimate)'

# check PAGE NAV OVERVIEW: prints each problem; returns 1 when there is one.
check() {
  local page=$1 nav=$2 overview=$3 title rc=0
  title=$(sed -n 's/^# Step 10: //p' "$page" | head -n 1)
  if [ -z "$title" ]; then
    echo "${page}: no '# Step 10: ' title"
    return 1
  fi
  if grep -niE "$BLANKET" "$page"; then rc=1; fi
  if ! grep -qF "\"Step 10: ${title}\" = \"10-telomere-analysis.md\"" "$nav"; then
    echo "zensical.toml: the step 10 nav entry does not read 'Step 10: ${title}'"
    rc=1
  fi
  if ! grep -qF "| 10 | [${title}](10-telomere-analysis.md) |" "$overview"; then
    echo "pipeline-overview.md: the step 10 row does not read '${title}'"
    rc=1
  fi
  return "$rc"
}

PAGE="${REPO}/docs/10-telomere-analysis.md"
NAV="${REPO}/zensical.toml"
OVERVIEW="${REPO}/docs/pipeline-overview.md"

if out=$(check "$PAGE" "$NAV" "$OVERVIEW"); then
  pass "step 10 page, nav and step table agree, and no blanket short-read claim"
else
  fail "$out"
fi

cp "$PAGE" "${WORK}/page.md"
printf '\n- Short reads cannot measure telomere length\n' >> "${WORK}/page.md"
if out=$(check "${WORK}/page.md" "$NAV" "$OVERVIEW"); then
  fail "control: a planted blanket short-read claim passed"
else
  pass "control: a planted blanket short-read claim fails: ${out}"
fi

sed 's/"Step 10: [^"]*"/"Step 10: Telomere Length Estimation"/' "$NAV" > "${WORK}/nav.toml"
if out=$(check "$PAGE" "${WORK}/nav.toml" "$OVERVIEW"); then
  fail "control: a stale nav title passed"
else
  pass "control: a stale nav title fails: ${out}"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All telomere doc checks passed."
