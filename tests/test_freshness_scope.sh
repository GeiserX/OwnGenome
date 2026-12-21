#!/usr/bin/env bash
# scripts/ci/freshness-scope.sh lets a pull request skip the Freshness
# self-tests and pull-request jobs, both required checks. A wrong answer
# would merge a dead URL or a wrong PGS label unchecked, so this test plants
# each case in a scratch repository:
#   - a docs page with no URL change, and a shell edit that adds only ${VAR}
#     lines, skip both jobs (build=false);
#   - a doc or script line that adds a URL, a code fence moved in a page
#     that holds a URL, a script moved out of scripts/ci/ with its URLs, and
#     versions.env or a listed table or script run the link check;
#   - a wrong PGS ID in scripts/25-prs.sh runs the PGS label check;
#   - the checker crates and rust/Cargo.lock run the self-tests only;
#   - several bases give the union; a bad base or a failing grep exits 2
#     and prints no answer;
# then that freshness.yml reads each answer where it should and has no
# paths: filter, and that the real checkout with no change says false.
# shellcheck disable=SC2016  # planted ${VAR} text, never expanded here
set -euo pipefail
export LC_ALL=C

REPO=$(cd "$(dirname "$0")/.." && pwd)
S="${REPO}/scripts/ci/freshness-scope.sh"
YML="${REPO}/.github/workflows/freshness.yml"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

T="${WORK}/repo"
g() { git -C "$T" -c core.hooksPath=/dev/null -c user.name=t -c user.email=t@example.invalid -c commit.gpgsign=false "$@"; }
mkdir -p "$T"/{docs,scripts/ci,assets,rust/crates/og-dev/src,rust/crates/og-fresh/src,rust/crates/og-live/src,.github/workflows}
printf 'TOOL_VERSION="1.0"\n' > "${T}/versions.env"
printf 'id\turl\n' > "${T}/assets/data-sources.tsv"
printf 'PGS000001\tx\n' > "${T}/assets/pgs_scores.tsv"
printf 'gene\n' > "${T}/assets/pgx_genes.tsv"
printf '#!/bin/bash\nscore PGS000001\n' > "${T}/scripts/25-prs.sh"
printf '#!/bin/bash\nfetch "${TOOL_URL}"\n' > "${T}/scripts/fetch.sh"
printf '#!/bin/bash\nwget https://example.org/tool.tgz\n' > "${T}/scripts/ci/tool.sh"
printf '# Page\n\nSee https://example.org/page.\n\nText.\n' > "${T}/docs/url.md"
printf '# Plain\n\nNo link here.\n' > "${T}/docs/plain.md"
printf 'fn main() {}\n' > "${T}/rust/crates/og-dev/src/lib.rs"
printf 'fn main() {}\n' > "${T}/rust/crates/og-fresh/src/lib.rs"
printf 'fn main() {}\n' > "${T}/rust/crates/og-live/src/lib.rs"
printf 'lock\n' > "${T}/rust/Cargo.lock"
printf 'name: Freshness\n' > "${T}/.github/workflows/freshness.yml"
g init -q && g add -A && g commit -qm base
BASE=$(g rev-parse HEAD)

# change WHAT CMD...: run CMD in the scratch repo on a branch off BASE and
# commit it; the answer is then read against BASE.
change() {
  g checkout -q -f "$BASE" && g clean -qfdx
  (cd "$T" && git config core.hooksPath /dev/null && eval "$1")
  g add -A && g commit -qm change --allow-empty
}
answer() { FRESHNESS_REPO=$T "$S" "$@" 2> /dev/null; }
# expect WHAT KEY=VALUE...: each key of the answer against BASE.
expect() {
  local what=$1 got pair key want have fine=1
  shift
  if ! got=$(answer "$BASE"); then bad "${what}: the scope script failed"; return; fi
  for pair in "$@"; do
    key=${pair%%=*} want=${pair#*=}
    have=$(printf '%s\n' "$got" | sed -n "s/^${key}=//p")
    if [ "$have" != "$want" ]; then bad "${what}: ${key}=${have:-<none>}, want ${want}"; fine=0; fi
  done
  [ "$fine" -eq 0 ] || ok "${what}: $*"
}
SKIP=(sources=false links=false prs=false report=false pull_request=false build=false)

# Control (a): a docs page with no URL change skips both jobs.
change "printf 'More text.\n' >> docs/plain.md; printf 'Other text.\n' >> docs/url.md"
expect 'a docs-only change with no URL' "${SKIP[@]}"

# Control (b): a shell edit that adds only ${VAR} lines skips both jobs.
change 'printf '\''curl -o out "${TOOL_URL}/${TOOL_VERSION}.tgz"\nwget "$MIRROR/x"\n'\'' >> scripts/fetch.sh'
expect 'a shell edit that adds only ${VAR} lines' "${SKIP[@]}"

# Control (c): a doc line that adds a (dead) URL runs the link check.
change "printf 'Get it at https://example.org/no-such-file.\n' >> docs/plain.md"
expect 'a doc line that adds a URL' sources=false links=true prs=false report=false pull_request=true build=true
change "printf 'wget https://example.org/new.tgz\n' >> scripts/fetch.sh"
expect 'a script line that adds a URL' links=true pull_request=true build=true sources=false

# A URL only removed adds nothing to check.
change "sed -i.bak '/example.org/d' docs/url.md && rm docs/url.md.bak"
expect 'a change that only removes a URL' "${SKIP[@]}"

# A fence moved in a page that holds a URL can put that URL in a code block.
change "printf '\x60\x60\x60\n' >> docs/url.md"
expect 'a fence added in a page with a URL' links=true pull_request=true build=true
change "printf '~~~\n' >> docs/plain.md"
expect 'a fence added in a page with no URL' "${SKIP[@]}"
# Git ends the +++ header with a TAB when the name holds a space. The page
# must still read as .md, or a fence added above its URL goes unchecked.
change "printf '# Page\n\nSee https://example.org/space.\n' > 'docs/with space.md'"
SPACE_BASE=$(g rev-parse HEAD)
printf '~~~\n' >> "${T}/docs/with space.md"
g add -A && g commit -qm fence
if got=$(answer "$SPACE_BASE") && printf '%s\n' "$got" | grep -x 'links=true' > /dev/null; then
  ok 'a fence added in a page whose name holds a space: links=true'
else
  bad "a fence added in a page whose name holds a space: $(printf '%s' "${got:-}" | grep '^links=' || echo 'no answer'), want links=true"
fi

# A script moved out of scripts/ci/ brings its URLs into the inventory.
change 'git mv scripts/ci/tool.sh scripts/tool.sh'
expect 'a script with a URL moved out of scripts/ci/' links=true pull_request=true

# versions.env, the tables and the listed scripts.
change "printf 'TOOL_VERSION=\"2.0\"\n' > versions.env"
expect 'versions.env' sources=true links=true report=true prs=false pull_request=true build=true
change "printf 'y\tz\n' >> assets/data-sources.tsv"
expect 'the sources table' sources=true links=true report=true prs=false pull_request=true
# og dev links reads the outage list on every run and refuses a bad line.
change "mkdir -p scripts/ci && printf 'example.org\\tuntil 2099\\n' >> scripts/ci/check-links-outages.tsv"
expect 'the link outage list' sources=true links=true prs=false report=false pull_request=true build=true
change "printf 'gene2\n' >> assets/pgx_genes.tsv"
expect 'a PGx table' sources=true links=true report=true pull_request=true

# Control (d): a wrong PGS ID in scripts/25-prs.sh runs the label check.
change "sed -i.bak 's/PGS000001/PGS999999/' scripts/25-prs.sh && rm scripts/25-prs.sh.bak"
expect 'a wrong PGS ID in scripts/25-prs.sh' prs=true links=true sources=true pull_request=true build=true
change "printf 'PGS000002\ty\n' >> assets/pgs_scores.tsv"
expect 'the PGS table' prs=true pull_request=true build=true

# The checker crates: self-tests only, or the report dry run too.
change "printf '// x\n' >> rust/crates/og-dev/src/lib.rs"
expect 'og-dev' sources=true links=false prs=false report=false pull_request=false build=true
change "printf '// x\n' >> rust/crates/og-fresh/src/lib.rs"
expect 'og-fresh' sources=true report=true pull_request=true build=true
change "printf 'lock2\n' >> rust/Cargo.lock"
expect 'rust/Cargo.lock' sources=true pull_request=false build=true
change "printf '// x\n' >> rust/crates/og-live/src/lib.rs"
expect 'another crate' "${SKIP[@]}"
change "printf '# x\n' >> .github/workflows/freshness.yml"
expect 'freshness.yml' sources=true links=true prs=true report=true pull_request=true build=true

# Several bases: the union of what each changed.
change "printf 'More.\n' >> docs/plain.md"
mid=$(g rev-parse HEAD)
printf 'See https://example.org/later.\n' >> "${T}/docs/plain.md"
g add -A && g commit -qm later
got=$(answer "$mid" "$BASE") || got="exit $?"
if printf '%s\n' "$got" | grep -x 'links=true' > /dev/null; then ok 'several bases give the union'; else bad "several bases: ${got}"; fi

# Errors print no answer and exit 2.
rc=0; out=$(FRESHNESS_REPO=$T "$S" 0000000000000000000000000000000000000000 2> /dev/null) || rc=$?
if [ "$rc" -eq 2 ] && [ -z "$out" ]; then ok 'a bad base exits 2 with no answer'; else bad "a bad base: exit ${rc}, out '${out}'"; fi
rc=0; out=$(FRESHNESS_REPO=$T "$S" 2> /dev/null) || rc=$?
if [ "$rc" -eq 2 ] && [ -z "$out" ]; then ok 'no base exits 2'; else bad "no base: exit ${rc}"; fi
mkdir -p "${WORK}/bin"
printf '#!/bin/sh\nexit 2\n' > "${WORK}/bin/grep" && chmod 755 "${WORK}/bin/grep"
change "printf 'x\n' >> docs/plain.md"
rc=0; out=$(PATH="${WORK}/bin:${PATH}" FRESHNESS_REPO=$T "$S" "$BASE" 2> /dev/null) || rc=$?
if [ "$rc" -eq 2 ] && [ -z "$out" ]; then ok 'a failing grep exits 2 with no answer'; else bad "a failing grep: exit ${rc}, out '${out}'"; fi

# The workflow reads each answer where it should.
has() { if grep -qF -- "$2" "$YML"; then ok "freshness.yml: $1"; else bad "freshness.yml: $1 (missing: $2)"; fi; }
has 'the scope job runs the script' 'scope=$(FRESHNESS_HEAD="$HEAD_SHA" scripts/ci/freshness-scope.sh "$BASE")'
# Inside the train-only gate (scripts/ci/check-ci-keys.sh): \${{ <gate> && (<condition>) }}.
has 'self-tests runs when og must be built' "&& (!cancelled() && needs.freshness-scope.outputs.build != 'false') }}"
has 'pull-request runs on its scope' "needs.freshness-scope.outputs.pull_request != 'false'"
has 'pull-request needs the scope job' 'needs: [freshness-scope, self-tests]'
has 'the link step reads links' "if: steps.changed.outputs.links == 'true'"
has 'the label step reads prs' "if: steps.changed.outputs.prs == 'true'"
has 'the dry run reads report' "if: steps.changed.outputs.report == 'true'"
n=$(grep -cF "if: needs.freshness-scope.outputs.sources != 'false'" "$YML") || n=0
if [ "$n" -eq 3 ]; then ok 'the 3 self-test steps read sources'; else bad "${n} self-test steps read sources, want 3"; fi
if awk '/^on:/ { on = 1; next } /^[a-z]/ { on = 0 } on && /paths(-ignore)?:/ { found = 1 } END { exit !found }' "$YML"; then
  bad 'freshness.yml has a paths: filter: its required checks would never report'
else
  ok 'freshness.yml has no paths: filter'
fi

# The real checkout against its own HEAD changes nothing.
got=$(FRESHNESS_REPO=$REPO "$S" HEAD 2> /dev/null) || got="exit $?"
if [ "$got" = "$(printf '%s\n' "${SKIP[@]}")" ]; then ok 'the real checkout with no change'; else bad "the real checkout: ${got}"; fi

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "All freshness-scope checks passed."
