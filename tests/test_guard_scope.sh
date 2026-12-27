#!/usr/bin/env bash
# scripts/ci/guard-scope.sh lets a pull request that changes only docs pages
# skip five Guard jobs, and ci-ok trusts it. So a wrong answer would let a
# change merge with checks that never ran. This test plants each way it
# could go wrong:
#   - only files under docs/, top-level Markdown and changelog fragments
#     can give code=false; an empty diff must still give code=true;
#   - a page a skipped job's test file names, and every page once such a
#     file names the docs directory itself, must run every job;
#   - jobs must list exactly the jobs whose if: reads the scope output, each
#     of which needs guard-scope, and ci-ok must need guard-scope;
#   - tip-jobs must list exactly the heavy jobs that skip off batch tips, and
#     no light job may read that output;
#   - every script or test file a skipped job's steps name must be one of
#     the files guard-scope reads (or the pipeline code checked below);
#   - no pipeline script builds a path into docs/ (it would read a page).
# Then the same checks on the real guard.yml and checkout.
set -euo pipefail
export LC_ALL=C

REPO=$(cd "$(dirname "$0")/.." && pwd)
S="${REPO}/scripts/ci/guard-scope.sh"
YML="${REPO}/.github/workflows/guard.yml"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

# code REPO PATHS...: the scope's answer for these changed paths.
code() { local r=$1; shift; printf '%s\n' "$@" | GUARD_REPO=$r "$S" code 2> /dev/null; }
expect_code() {  # expect_code WANT WHAT REPO PATHS...
  local want=$1 what=$2 got
  shift 2
  got=$(code "$@") || got="exit $?"
  if [ "$got" = "$want" ]; then ok "${what}: code=${got}"; else bad "${what}: code=${got}, want ${want}"; fi
}

# A small checkout: two pages, a top README, a skipped job's test file that
# names one page, and the files guard-scope expects to find.
T="${WORK}/repo"
mkdir -p "$T"/{.github/actions/rust-images,tests/rust,rust/crates/og-bam/tests,docs/results,tests/fake-docker,tests/schema,tests/parity/inputs,tests/demo,scripts/ci,rust/crates/og-browser/src,rust/crates/og-live/tests,rust/og/src}
for f in .github/actions/rust-images/action.yml tests/rust/og-in-images.sh rust/crates/og-bam/tests/samtools_fetch.sh \
  scripts/ci/run-fake-docker-suite.sh scripts/ci/check-container-helpers.sh scripts/ci/check-exec-bits.sh \
  scripts/ci/og-browser-shard.sh scripts/ci/og-live-test-targets.sh scripts/ci/oracle-diff.sh tests/test_fixitfelix.sh tests/parity/cases.tsv \
  tests/parity/inputs/a.tsv tests/schema/s.json tests/demo/gate-property.js rust/crates/og-browser/src/lib.rs rust/og/src/main.rs; do
  echo x > "${T}/${f}"
done
echo '# a page' > "${T}/docs/a.md"
echo '# read' > "${T}/docs/read.md"
echo '# nested' > "${T}/docs/results/b.md"
echo '# top' > "${T}/README.md"
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'grep -q x "${REPO_ROOT}/docs/read.md"' > "${T}/tests/fake-docker/case.sh"
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'cmp "$REPO/docs/pic.png" out.png' > "${T}/tests/fake-docker/pic.sh"
echo x > "${T}/docs/pic.png"
git -C "$T" init -q && git -C "$T" add -A

expect_code false 'a docs page' "$T" docs/a.md
expect_code false 'a nested docs page and the top README' "$T" docs/results/b.md README.md
expect_code false 'a deleted docs page (only its path is left)' "$T" docs/gone.md
expect_code false 'a docs page and its fragment' "$T" docs/a.md changelog.d/docs-update.md
expect_code false 'a fragment by itself' "$T" changelog.d/issue-1.2.md
expect_code true  'a fragment and a Rust change' "$T" changelog.d/update.md rust/og/src/main.rs
expect_code true  'a fragment and a page a case reads' "$T" changelog.d/update.md docs/read.md
expect_code true  'a nested fragment path' "$T" changelog.d/subdir/file.md
expect_code true  'fragment instructions' "$T" changelog.d/README.md
expect_code true  'a non-Markdown file in changelog.d' "$T" changelog.d/file.sh
expect_code true  'a quoted fragment name' "$T" '"changelog.d/quoted.md"'
expect_code true  'control: a Rust change' "$T" rust/og/src/main.rs
expect_code true  'control: a docs page with a Rust change' "$T" docs/a.md rust/og/src/main.rs
expect_code true  'a script' "$T" scripts/ci/oracle-diff.sh
expect_code true  'a workflow' "$T" .github/workflows/guard.yml
expect_code false 'a file under docs/ that is not Markdown' "$T" docs/requirements-docs.txt
expect_code true  'Markdown outside docs/ and the top' "$T" tests/parity/README.md
expect_code true  'no changed path' "$T"
expect_code true  'a page a skipped job reads' "$T" docs/a.md docs/read.md
expect_code true  'a non-Markdown docs file a skipped job reads' "$T" docs/pic.png

# Every page counts as read once a test file names the docs directory.
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'for f in "$REPO/docs"/*.md; do grep -q x "$f"; done' > "${T}/tests/fake-docker/walk.sh"
git -C "$T" add -A
expect_code true 'any page, when a skipped job walks docs/' "$T" docs/a.md
rm "${T}/tests/fake-docker/walk.sh"
git -C "$T" add -A
expect_code false 'the same page once the walker is gone' "$T" docs/a.md

# A reader in the fake commands used by the suite counts too, including
# when a fragment is deleted and only its name is left in the diff.
mkdir -p "$T/scripts/ci/fake-docker"
echo 'cat changelog.d/*.md' > "$T/scripts/ci/fake-docker/docker"
git -C "$T" add -A
expect_code true 'a deleted fragment a fake command reads' "$T" changelog.d/gone.md
rm -f "$T/scripts/ci/fake-docker/docker"
git -C "$T" add -A
expect_code false 'a fragment once the reader is gone' "$T" changelog.d/gone.md

# A page a skipped job reads still counts when the pull request deletes or
# renames it, so the checkout no longer lists it.
git -C "$T" rm -q -f docs/read.md
expect_code true  'a deleted page a skipped job reads' "$T" docs/read.md
expect_code true  'a renamed page a skipped job reads' "$T" docs/read.md docs/renamed.md
echo "# read" > "${T}/docs/read.md"; git -C "$T" add docs/read.md
# A path written with ../ in front still names the page.
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'grep -q x ../docs/up.md' > "${T}/tests/fake-docker/up.sh"
echo '# up' > "${T}/docs/up.md"
git -C "$T" add -A
expect_code true  'a page a skipped job reads as ../docs/' "$T" docs/up.md
# With a walker of docs/, a deleted page counts as read too.
# shellcheck disable=SC2016  # planted text, never expanded here
echo 'for f in "$REPO/docs"/*.md; do grep -q x "$f"; done' > "${T}/tests/fake-docker/walk.sh"
git -C "$T" add -A
expect_code true  'a deleted page, when a skipped job walks docs/' "$T" docs/gone.md
rm "${T}/tests/fake-docker/walk.sh" "${T}/tests/fake-docker/up.sh"
git -C "$T" add -A

# Keep the test files in place but make the Git index inaccessible, then
# restore Git and remove a required source. Neither can allow a skip.
if out=$(GIT_DIR="$WORK/missing" code "$T" changelog.d/docs.md); then bad "a failed file listing gave code=$out"; else ok "a failed file listing blocks a skip"; fi
git -C "$T" rm -q --cached scripts/ci/oracle-diff.sh && rm "${T}/scripts/ci/oracle-diff.sh"
if out=$(code "$T" docs/a.md); then bad "a missing test file of a skipped job gave code=${out}"; else ok "a missing test file of a skipped job fails"; fi

# jobs: a job whose if: reads the output is listed, one that does not is not.
cat > "${WORK}/guard.yml" <<'EOF'
on:
  push:
jobs:
  guard-scope:
    runs-on: ubuntu-latest
  light:
    runs-on: ubuntu-latest
  similar:
    needs: guard-scope-extra
  heavy:
    needs: guard-scope
    if: ${{ !cancelled() && needs.guard-scope.outputs.code != 'false' }}
    steps:
EOF
# A match at the start of a block larger than a pipe must still succeed.
awk 'BEGIN { for (i = 0; i < 8192; i++) print "      - run: echo padding for a long job" }' >> "${WORK}/guard.yml"
got=$(GUARD_YML="${WORK}/guard.yml" "$S" jobs)
if [ "$got" = heavy ]; then ok "jobs lists the job whose if: reads the scope"; else bad "jobs printed '${got}', want heavy"; fi

# block JOB: the lines of JOB in guard.yml, comments left out.
block() { awk -v j="  $1:" '$0 == j { p = 1; next } p && /^  [A-Za-z0-9_-]+:[[:space:]]*$/ { p = 0 } p && !/^[[:space:]]*#/' "$YML"; }
# Read the whole block. grep -q can give awk SIGPIPE under pipefail.
needs_scope() { block "$1" | grep -E '^    needs: (guard-scope([[:space:]]+#.*)?[[:space:]]*$|\[([a-z-]+, )*guard-scope[],])' > /dev/null; }
if YML="${WORK}/guard.yml" needs_scope heavy; then ok "a long job needs guard-scope"; else bad "missed guard-scope in a long job"; fi
for j in light similar; do
  rc=0
  YML="${WORK}/guard.yml" needs_scope "$j" || rc=$?
  if [ "$rc" -eq 1 ]; then ok "$j lacks guard-scope"; else bad "expected no guard-scope dependency for $j, got status $rc"; fi
done

# Under pipefail a quiet grep can turn an early match into a failed
# pipeline. Allow only these exact checks on a first line, a one-line
# stub, 64 short diagnostics and a small header written inline.
# Use ": " so a path followed by a shell keyword cannot look like an image tag.
# bounded: scripts/ci/changelog-fragments.sh:     if ! sed '/[^[:space:]]/,$!d' "${ROOT}/${f}" | head -n 1 | grep -q '^- '; then
# bounded: tests/fake-docker/bash-step-clinvar-refresh.sh:   gzip -cd "${C}/${f}" 2>/dev/null | grep -q '^##fileformat=VCF' || fail "${f} was not rebuilt"
# bounded: tests/test_glnexus_budget.sh: elif ! printf '%s\n' "$out" | grep -q 'differ'; then
# bounded: tests/test_vcf_pair_doc_claims.sh:     && ! bcftools view -h "${D}/sample1.g.vcf.gz" | grep -q provider123; then
sed -n 's/^# bounded: //p' "$0" > "$WORK/bounded"

quiet_pipes() {
  # Join split pipes and skip comments before matching grouped grep flags.
  awk '
    NR == FNR { bounded[$0] = 1; next }
    FNR == 1 { prefix = "" }
    (FILENAME ": " $0) in bounded { prefix = ""; next }
    /^[[:space:]]*(#|$)/ { next }
    {
      sub(/[|][[:space:]]*#.*/, "|")
      if (sub(/\\$/, "") || /[|][[:space:]]*$/) { prefix = prefix $0; next }
      print FILENAME ":" prefix $0
      prefix = ""
    }
  ' "$WORK/bounded" "$@" > "$WORK/unbounded" || return 1
  grep -E '(^|[^|])[|][[:space:]]*grep[[:space:]]+(-[[:alpha:]]+[[:space:]]+)*(-[[:alpha:]]*q|--quiet|--silent)' "$WORK/unbounded" || [ $? -eq 1 ]
}
found=$(cd "$REPO" && quiet_pipes \
  scripts/ci/{changed-images,changelog-fragments,image-smoke,mirror,release-notes}.sh scripts/ci/fake-docker/docker \
  tests/e2e/{sv-mito-telomere-steps-1-sv-merge,vcf-precheck-ref-spotcheck-1,vendor-vcf-intake-3-nf-stops}.sh \
  tests/fake-docker/{bash-step-clinvar-refresh,i411-consumer-strand-setup,i411-consumer-strand-step40,pgx-opt-in-steps,run-all-families}.sh \
  tests/test_{ancestry_fine_gvcf_gate,chip_pgx_doc_claims,e2e_scope,glnexus_budget,guard_scope,vcf_pair_doc_claims}.sh)
if [ -z "$found" ]; then ok "no new pipes into quiet grep"; else bad "drain these pipes with grep > /dev/null"; echo "$found"; fi

# The real guard.yml: the five jobs, each needing guard-scope, and ci-ok.
want='chrome fake-docker helper-binaries og-musl parity'
got=$("$S" jobs | paste -sd' ' -)
if [ "$got" = "$want" ]; then ok "the jobs that skip on a docs-only change: ${got}"; else bad "jobs: '${got}', want '${want}'"; fi
for j in $("$S" jobs) ci-ok; do
  if needs_scope "$j"; then ok "${j} needs guard-scope"; else bad "${j} does not need guard-scope"; fi
done

# Every script or test file a skipped job's steps name is a file guard-scope
# reads, or pipeline code (scripts/ outside scripts/ci, checked below).
sources=$("$S" sources)
for j in $("$S" jobs); do
  while IFS= read -r p; do
    p=${p#../}
    case $p in
      *'*'*) continue ;;   # the og-leg and fake-docker globs are in sources
      scripts/ci/*|tests/*) ;;
      scripts/*) continue ;;   # pipeline code
    esac
    git -C "$REPO" ls-files --error-unmatch -- "$p" > /dev/null 2>&1 || continue   # a planted probe
    if grep -qxF -- "$p" <<< "$sources"; then ok "${j}: ${p} is a file guard-scope reads"; else bad "${j} runs ${p}, which guard-scope.sh sources does not list"; fi
  done < <(block "$j" | grep -oE '(\.\./)?(scripts|tests)/[A-Za-z0-9._/*-]+' | sort -u)
done

# The chrome job runs og-browser's test targets. Those whose source sits
# outside the crate (tests/browser), and the files they include, must be
# files guard-scope reads too.
CRATE=rust/crates/og-browser
while IFS= read -r p; do
  if grep -qxF -- "$p" <<< "$sources"; then ok "chrome: ${p} is a file guard-scope reads"; else bad "chrome builds ${p}, which guard-scope.sh sources does not list"; fi
done < <(
  sed -n 's|^path = "\(\.\./\.\./\.\./[^"]*\)"$|\1|p' "${REPO}/${CRATE}/Cargo.toml" | while IFS= read -r t; do
    t=$(realpath -m --relative-to="$REPO" "${REPO}/${CRATE}/${t}")
    echo "$t"
    sed -nE 's#.*include_(str|bytes)!\("([^"]*)"\).*#\2#p' "${REPO}/${t}" | while IFS= read -r i; do
      realpath -m --relative-to="$REPO" "${REPO}/$(dirname "$t")/${i}"
    done
  done
)

# No pipeline script, helper or module builds a path into docs/: they only
# print doc paths in messages. A planted reader must be caught.
DOCS_PATH='changelog[.]d|[$}]/docs\b|[$][A-Za-z_]+/docs\b|["'"'"']docs/?["'"'"']|docs/\*|(find|ls-files|ls)[^|;]* docs/?( |$)'
readers() { grep -nIE "$DOCS_PATH" -- "$@" || [ $? -eq 1 ]; }
# shellcheck disable=SC2016  # planted text, never expanded here
printf '%s\n' 'grep -q x "${REPO}/docs/getting-started.md"' > "${WORK}/planted.sh"
if [ -n "$(readers "${WORK}/planted.sh")" ]; then ok "control: a planted pipeline reader is caught"; else bad "a planted pipeline reader was not caught"; fi
mapfile -t pipeline < <(cd "$REPO" && git ls-files scripts bin modules workflows conf main.nf nextflow.config | grep -v '^scripts/ci/')
found=$(cd "$REPO" && readers "${pipeline[@]}")
if [ -z "$found" ]; then ok "no pipeline file builds a path into docs/ (${#pipeline[@]} files)"; else bad "pipeline files that read docs pages, so a skipped job may read them:"; echo "$found"; fi

# The real checkout: a Rust change runs every job, a page no skipped job
# reads lets them skip, and a page one reads does not.
expect_code true  'real checkout, control: a Rust change' "$REPO" rust/og/src/main.rs
expect_code false 'real checkout: docs/index.md and CHANGELOG.md' "$REPO" docs/index.md CHANGELOG.md
expect_code false 'real checkout: docs/index.md and a fragment' "$REPO" docs/index.md changelog.d/docs-index.md
expect_code true  'real checkout: docs/getting-started.md (a fake-docker case reads it)' "$REPO" docs/getting-started.md

# Run the workflow's two-worker step against a tiny suite. Both failures
# must propagate, and every case must finish exactly once even on failure.
suite="$WORK/suite"
mkdir -p "$suite/scripts/ci" "$suite/tests/fake-docker"
cp -f "$REPO/scripts/ci/run-fake-docker-suite.sh" "$suite/scripts/ci/"
yq -er '.jobs."fake-docker".steps[] | select(.id == "fake-cases") | .run' "$YML" > "$WORK/run-cases.sh"
run_cases() { (cd "$suite" && RUNNER_TEMP="$WORK" bash "$WORK/run-cases.sh"); }
if run_cases > /dev/null 2>&1; then bad 'empty fake-docker suite passed'; else ok 'empty fake-docker suite failed'; fi
for fault in none a b; do
  for name in a b c; do
    echo "test $name != $fault" > "$suite/tests/fake-docker/$name.sh"
  done
  rc=0
  run_cases > "$WORK/cases.log" 2>&1 || rc=$?
  ran=$(awk '/^(PASS|FAIL) / {print $2}' "$WORK/cases.log" | sort | paste -sd' ' -)
  failed=$(awk '/^FAIL / {print $2}' "$WORK/cases.log")
  expected_rc=1
  if [ "$fault" = none ]; then expected_rc=0; fi
  if [ "$ran" = 'a b c' ] && [ "$rc" = "$expected_rc" ] && [ "${failed:-none}" = "$fault" ]; then
    ok "fake-docker ran all cases once, fault=$fault"
  else
    bad "fake-docker fault=$fault: exit $rc, ran '$ran'"
    cat "$WORK/cases.log"
  fi
done

# helpers: helper-binaries may skip only when none of its inputs changed.
# A wrong "false" would let a change to a container call merge unchecked, so
# each kind of input is planted, and an empty answer must run it.
expect_helpers() {  # expect_helpers WANT WHAT PATHS...
  local want=$1 what=$2 got
  shift 2
  got=$(if [ "$#" -gt 0 ]; then printf '%s\n' "$@"; fi | "$S" helpers 2> /dev/null)
  if [ "$got" = "$want" ]; then ok "helpers: ${what}"; else bad "helpers: ${what}: got '${got}', want '${want}'"; fi
}
expect_helpers false 'only og-summary changed' rust/crates/og-summary/src/lib.rs
expect_helpers false 'only docs and tests changed' docs/index.md tests/test_og_check.sh
expect_helpers true  'a step script' rust/crates/og-summary/src/lib.rs scripts/03-deepvariant.sh
expect_helpers true  'the shared library' scripts/lib/common.sh
expect_helpers true  'a module' modules/local/delly/main.nf
expect_helpers true  'the pipeline entry' main.nf
expect_helpers true  'a subworkflow' workflows/germline.nf
expect_helpers true  'a bin/ helper' bin/og
expect_helpers true  'the container selectors' conf/containers.config
expect_helpers true  'versions.env' versions.env
expect_helpers true  'og dev helpers' rust/crates/og-dev/src/helpers.rs
expect_helpers true  'the og binary' rust/og/src/main.rs
expect_helpers true  'the lockfile' rust/Cargo.lock
expect_helpers true  'the workflow' .github/workflows/guard.yml
expect_helpers true  'the check script' scripts/ci/check-container-helpers.sh
# A name outside printable ASCII, as Guard's own git diff --name-only
# prints it: quoted, so it starts with '"' and matches no glob.
q="${WORK}/quoted"
git init -q "$q" && git -C "$q" -c user.name=t -c user.email=t@t commit -q --allow-empty -m base
mkdir -p "$q/scripts" && printf 'x\n' > "$q/scripts/prob$(printf '\303\251').sh"
git -C "$q" add -A && git -C "$q" -c user.name=t -c user.email=t@t commit -q -m change
quoted=$(git -C "$q" diff --name-only --no-renames HEAD~1...HEAD)
if [[ $quoted == \"scripts/* ]]; then
  expect_helpers true 'a script whose name git quotes' "$quoted"
else
  bad "helpers: git did not quote the planted name: '${quoted}'"
fi
expect_helpers true  'no changed path'
# ci-ok accepts the helper-binaries skip only through the helpers output.
# shellcheck disable=SC2016  # a literal ${{ }} expression, never expanded here
if grep -qF "may_skip='[\"helper-binaries\"]'" "$YML" && grep -qF 'HELPERS: ${{ needs.guard-scope.outputs.helpers }}' "$YML" \
   && grep -qF "needs.guard-scope.outputs.helpers != 'false'" "$YML"; then
  ok "ci-ok and helper-binaries read the helpers output"
else
  bad "guard.yml no longer wires the helpers output into helper-binaries' if: and ci-ok's may_skip"
fi

# The heavy jobs skip on a pull request that is not a batch tip. tip-jobs
# lists them from their if:, each needs guard-scope, ci-ok accepts their skip
# only through the heavy output, and the light jobs never read it.
want='chrome fake-docker helper-binaries images og-musl parity reuse unit-tests'
got=$("$S" tip-jobs | paste -sd' ' -)
if [ "$got" = "$want" ]; then ok "the jobs that run only on batch tips and main: ${got}"; else bad "tip-jobs: '${got}', want '${want}'"; fi
for j in $("$S" tip-jobs); do
  if needs_scope "$j"; then ok "${j} needs guard-scope"; else bad "${j} does not need guard-scope"; fi
done
for j in guard-scope og rust rust-regressions ci-ok; do
  if block "$j" | grep -E '^    if:' | grep -F 'outputs.heavy' > /dev/null; then bad "light job ${j} skips on the heavy output"; else ok "light job ${j} never skips on the heavy output"; fi
done
# shellcheck disable=SC2016  # a literal ${{ }} expression, never expanded here
if grep -qF 'heavy: ${{ steps.scope.outputs.heavy }}' "$YML" && grep -qF 'HEAVY: ${{ needs.guard-scope.outputs.heavy }}' "$YML" \
   && grep -qF 'tip=$(scripts/ci/guard-scope.sh tip-jobs' "$YML"; then
  ok "guard-scope publishes heavy, and ci-ok reads it with tip-jobs"
else
  bad "guard.yml no longer wires the heavy output into guard-scope's outputs and ci-ok's may_skip"
fi

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "All guard-scope checks passed."
