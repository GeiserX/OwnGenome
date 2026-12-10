#!/usr/bin/env bash
# A batch tip pushed again only to fix documentation may report the legs of
# an earlier head instead of running them (scripts/ci/e2e-scope.sh reuse,
# the step reuse of e2e-scope, and the job e2e, which checks that run again).
# A wrong yes here lets a change merge untested, so every rule has a planted
# case that must say no:
#   1. reuse-paths: pages under docs/, changelog.d/, Markdown files and the
#      tests/*doc_claims*.sh checks may differ; a .nf, a .rs, a conf/ file
#      (Markdown too), a workflow, a script, any other test, a Markdown file
#      in the e2e scope, a page a case names (plain or escaped) and any page
#      at all when a case reads docs/ by a glob may not.
#   2. trusted: only a completed, green pull_request run of e2e.yml for this
#      pull request, from this repository, not this run, whose scope, plan,
#      og, base leg, every one of the E2E_SHARDS shard legs and job e2e each
#      ended success.
#   3. reuse, on a scratch repository with a fake gh: a docs-only head on a
#      green head reuses it; one .nf, one .rs, one conf/ and one workflow
#      change each run the legs, and so do a red earlier run, no earlier run,
#      a run whose legs were skipped, main moving past the earlier head, the
#      label e2e-full, a checkout that is not the merge of the head, an
#      earlier head that cannot be fetched and a failing gh.
#   4. e2e.yml: the step reuse runs after legs, only on a tip, and writes
#      run=false or nothing; the job e2e verifies a reused run, and a
#      verification that fails turns it red. Planted copies of e2e.yml that
#      break this must be refused.
# Needs Mike Farah's yq v4, as tests/test_e2e_tip_legs.sh does, and jq.
# shellcheck disable=SC2016  # ${{ }} is workflow text, never expanded here
set -uo pipefail
export LC_ALL=C

REPO=$(cd "$(dirname "$0")/.." && pwd)
S="${REPO}/scripts/ci/e2e-scope.sh"
WF="${REPO}/.github/workflows/e2e.yml"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; fails=$((fails + 1)); }

command -v yq > /dev/null || { echo "FAIL: yq (Mike Farah's v4) is needed"; exit 1; }
command -v jq > /dev/null || { echo "FAIL: jq is needed"; exit 1; }

# --- 1. reuse-paths --------------------------------------------------------
# paths WANT NAME PATH...: reuse-paths on the paths must exit 0 (WANT yes)
# or 1 (WANT no).
paths() {
  local want=$1 name=$2 rc=0; shift 2
  printf '%s\n' "$@" > "${T}/changed.txt"
  "$S" reuse-paths "${T}/changed.txt" > "${T}/out" 2>&1 || rc=$?
  case "${want}:${rc}" in
    yes:0|no:1) ok "reuse-paths ${name}: ${want}" ;;
    *) bad "reuse-paths ${name}: want ${want}, exit ${rc}: $(cat "${T}/out")" ;;
  esac
}
paths yes "a page under docs/" docs/glossary-of-terms.md
paths yes "an image under docs/" docs/img/new-figure.png
paths yes "a top-level Markdown file" README.md
paths yes "a changelog fragment" changelog.d/ci-e2e-reuse.md
paths yes "a doc-claims check" tests/test_mito_doc_claims.sh
paths yes "no change at all (the same tree)"
paths yes "several pages" docs/glossary-of-terms.md CHANGELOG.md changelog.d/x.md
paths no  "one .nf" modules/local/lpa/main.nf
paths no  "main.nf" main.nf
paths no  "one .rs" rust/crates/og-vcf/src/lib.rs
paths no  "one conf/ file" conf/base.config
paths no  "a Markdown file under conf/" conf/notes.md
paths no  "a Markdown file under rust/ (in og's tree hash)" rust/README.md
paths no  "a Markdown file under tests/e2e/" tests/e2e/README.md
paths no  "one workflow" .github/workflows/e2e.yml
paths no  "another workflow" .github/workflows/docs.yml
paths no  "a scripts/ file" scripts/ci/e2e-scope.sh
paths no  "another test" tests/test_e2e_scope.sh
paths no  "a doc-claims check below tests/" tests/e2e/x_doc_claims.sh
paths no  "a page a case reads (docs/35-paralogs.md)" docs/35-paralogs.md
paths no  "a page a case reads by \${REPO} (docs/vcf-first.md)" docs/vcf-first.md
paths no  "a page among docs, with one .nf" docs/glossary-of-terms.md modules/local/lpa/main.nf

# Planted case directories: a case that names a page with its dot escaped,
# and one that reads docs/ by a glob.
mkdir -p "${T}/cases-esc" "${T}/cases-glob"
printf '%s\n' "has 'see docs/plant-page\\.md for why' \"\$OUT\"" > "${T}/cases-esc/a-1.sh"
printf '%s\n' 'for f in "${REPO}"/docs/*.md; do grep -q x "$f"; done' > "${T}/cases-glob/a-1.sh"
E2E_CASE_DIR="${T}/cases-esc" paths no "a page a case names with an escaped dot" docs/plant-page.md
E2E_CASE_DIR="${T}/cases-esc" paths yes "another page beside that case" docs/glossary-of-terms.md
E2E_CASE_DIR="${T}/cases-glob" paths no "any page when a case reads docs/ by a glob" docs/glossary-of-terms.md

# --- 2. trusted ------------------------------------------------------------
FAKE="${T}/fake-bin"
mkdir -p "$FAKE"
# A gh that answers `gh api ENDPOINT` from ${FAKE_GH}/<endpoint with every
# character outside [A-Za-z0-9] as _>, and fails for any other endpoint.
cat > "${FAKE}/gh" << 'EOF'
#!/usr/bin/env bash
[ "$1" = api ] || exit 2
f="${FAKE_GH}/$(printf '%s' "$2" | tr -c 'A-Za-z0-9' '_')"
[ -f "$f" ] || { echo "fake gh: no answer for $2" >&2; exit 1; }
cat "$f"
EOF
chmod +x "${FAKE}/gh"
export PATH="${FAKE}:${PATH}"
export GITHUB_REPOSITORY=GeiserX/OwnGenome GITHUB_RUN_ID=900 PR=77 E2E_SHARDS=6
GH="${T}/gh"
mkdir -p "$GH"
export FAKE_GH="$GH"
key() { printf '%s' "$1" | tr -c 'A-Za-z0-9' '_'; }

# green_run ID SHA: a run of e2e.yml for pull request 77 that passed every leg.
green_run() {
  jq -n --argjson id "$1" --arg sha "$2" '{id: $id, path: ".github/workflows/e2e.yml",
    event: "pull_request", status: "completed", conclusion: "success", head_sha: $sha,
    repository: {full_name: "GeiserX/OwnGenome"}, head_repository: {full_name: "GeiserX/OwnGenome"},
    pull_requests: [{number: 12}, {number: 77}]}'
}
green_jobs() {
  jq -n '{jobs: ([["e2e-scope"], ["prs-memory", "skipped"], ["e2e-plan"], ["og"], ["build-fixture"],
                  ["e2e base (base)"], ["e2e shard 1"], ["e2e shard 2"], ["e2e shard 3"], ["e2e shard 4"],
                  ["e2e shard 5"], ["e2e shard 6"], ["e2e"], ["scheduled-issue", "skipped"]]
                 | map({name: .[0], status: "completed", conclusion: (.[1] // "success")}))}'
}
# put_run ID RUN_JSON JOBS_JSON: what the fake gh answers for run ID.
put_run() {
  printf '%s\n' "$2" > "${GH}/$(key "repos/GeiserX/OwnGenome/actions/runs/$1")"
  printf '%s\n' "$3" > "${GH}/$(key "repos/GeiserX/OwnGenome/actions/runs/$1/jobs?filter=latest&per_page=100")"
}
SHA_E=1111111111111111111111111111111111111111
# trust WANT NAME RUN_FILTER JOBS_FILTER: run 500 is the green run with the
# two jq filters applied; trusted 500 must exit 0 (yes) or 1 (no).
trust() {
  local want=$1 name=$2 rc=0
  put_run 500 "$(green_run 500 "$SHA_E" | jq "$3")" "$(green_jobs | jq "$4")"
  "$S" trusted 500 > "${T}/out" 2>&1 || rc=$?
  case "${want}:${rc}" in
    yes:0|no:1) ok "trusted ${name}: ${want}" ;;
    *) bad "trusted ${name}: want ${want}, exit ${rc}: $(cat "${T}/out")" ;;
  esac
}
J='.jobs |= map(if .name == '
trust yes "a green run of every leg" . .
trust no  "a shard leg failed" . "${J}\"e2e shard 3\" then .conclusion = \"failure\" else . end)"
trust no  "a shard leg skipped" . "${J}\"e2e shard 6\" then .conclusion = \"skipped\" else . end)"
trust no  "a shard leg cancelled" . "${J}\"e2e shard 1\" then .conclusion = \"cancelled\" else . end)"
trust no  "a shard leg still running" . "${J}\"e2e shard 2\" then .status = \"in_progress\" | .conclusion = null else . end)"
trust no  "five shard legs, not six" . '.jobs |= map(select(.name != "e2e shard 6"))'
trust no  "a shard leg listed twice" . '.jobs |= map(if .name == "e2e shard 6" then .name = "e2e shard 5" else . end)'
trust no  "the base leg skipped (a run that reused)" . "${J}\"e2e base (base)\" then .conclusion = \"skipped\" else . end)"
trust no  "every leg skipped (a run that reused)" . '.jobs |= map(if (.name | test("^e2e (base|shard)")) then .conclusion = "skipped" else . end)'
trust no  "no base leg" . '.jobs |= map(select(.name != "e2e base (base)"))'
trust no  "the job e2e failed" . "${J}\"e2e\" then .conclusion = \"failure\" else . end)"
trust no  "the job og failed" . "${J}\"og\" then .conclusion = \"failure\" else . end)"
trust no  "the plan skipped" . "${J}\"e2e-plan\" then .conclusion = \"skipped\" else . end)"
trust no  "no jobs at all" . '.jobs = []'
trust no  "a run still in progress" '.status = "in_progress" | .conclusion = null' .
trust no  "a run that failed" '.conclusion = "failure"' .
trust no  "a run that was cancelled" '.conclusion = "cancelled"' .
trust no  "a run from a fork" '.head_repository.full_name = "someone/OwnGenome"' .
trust no  "a run of another pull request" '.pull_requests = [{number: 78}]' .
trust no  "a run of no pull request" '.pull_requests = []' .
trust no  "this run itself" '.id = 900' .
trust no  "a scheduled run" '.event = "schedule"' .
trust no  "a run of another workflow" '.path = ".github/workflows/guard.yml"' .
rm -f "${GH}/$(key "repos/GeiserX/OwnGenome/actions/runs/501")"
rc=0; "$S" trusted 501 > "${T}/out" 2>&1 || rc=$?
if [ "$rc" -ne 0 ]; then ok "trusted a run gh cannot read: no"; else bad "trusted a run gh cannot read: exit 0"; fi

# --- 3. reuse on a scratch repository -------------------------------------
# origin is a bare repository; main is M; the tip's earlier head E is M plus
# one car (a module change); the new head H is E plus the change under test;
# the checkout is GitHub's merge of H into main (parents main, H).
G="${T}/git"
git init -q --bare "${G}/origin.git"
git clone -q "${G}/origin.git" "${G}/w" 2> /dev/null
W="${G}/w"
gitw() { git -C "$W" -c user.name=t -c user.email=t@t -c commit.gpgsign=false "$@"; }
mkdir -p "${W}/docs" "${W}/conf" "${W}/modules/local/x" "${W}/rust/src" "${W}/.github/workflows" "${W}/scripts/ci"
for f in docs/a.md conf/base.config modules/local/x/main.nf rust/src/lib.rs .github/workflows/e2e.yml main.nf README.md; do
  echo one > "${W}/${f}"
done
gitw add -A && gitw commit -qm main && gitw branch -M main && gitw push -q origin main 2> /dev/null
M=$(gitw rev-parse HEAD)
echo car >> "${W}/modules/local/x/main.nf"
gitw commit -qam car
E=$(gitw rev-parse HEAD)
gitw push -q origin "HEAD:refs/heads/lander/t" 2> /dev/null
# A case directory that names no page of this scratch repository.
mkdir -p "${T}/cases-none"
echo 'true' > "${T}/cases-none/a-1.sh"
jq -n '{number: 77, head: {ref: "lander/t", repo: {full_name: "GeiserX/OwnGenome"}}}' \
  > "${GH}/$(key repos/GeiserX/OwnGenome/pulls/77)"

LIST="repos/GeiserX/OwnGenome/actions/workflows/e2e.yml/runs?event=pull_request&branch=lander%2Ft&status=completed&per_page=50"
LABELS="repos/GeiserX/OwnGenome/issues/77/labels"
# runs ID...: the earlier runs the fake gh lists (each must have put_run).
runs() {
  local id
  for id in "$@"; do cat "${GH}/$(key "repos/GeiserX/OwnGenome/actions/runs/${id}")"; done \
    | jq -s '{workflow_runs: .}' > "${GH}/$(key "$LIST")"
}
labels() { jq -n '$ARGS.positional | map({name: .})' --args "$@" > "${GH}/$(key "$LABELS")"; }

# mkhead NAME BASE PATH...: from E, a commit that changes each PATH, merged
# into BASE as GitHub does; leaves the merge checked out and sets HEAD_SHA.
mkhead() {
  local name=$1 base=$2 f; shift 2
  gitw checkout -q --detach "$E"
  for f in "$@"; do mkdir -p "$(dirname "${W}/${f}")"; echo "$name" >> "${W}/${f}"; done
  gitw add -A && gitw commit -qm "$name"
  HEAD_SHA=$(gitw rev-parse HEAD); export HEAD_SHA
  gitw checkout -q --detach "$base"
  gitw merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
}
# reuse WANT NAME: reuse in the scratch repository must print "500 E" (yes,
# or the run id and head given as WANT) or exit 1 (no).
reuse() {
  local want=$1 name=$2 rc=0 out
  out=$(cd "$W" && E2E_CASE_DIR="${T}/cases-none" "$S" reuse 2> "${T}/err") || rc=$?
  case "$want" in
    yes) want="500 ${E}" ;;
  esac
  if [ "$want" = no ]; then
    if [ "$rc" -eq 1 ] && [ -z "$out" ]; then ok "reuse ${name}: no ($(tail -n 1 "${T}/err"))"
    else bad "reuse ${name}: want no, exit ${rc}, printed '${out}': $(cat "${T}/err")"; fi
  else
    if [ "$rc" -eq 0 ] && [ "$out" = "$want" ]; then ok "reuse ${name}: ${out}"
    else bad "reuse ${name}: want '${want}', exit ${rc}, printed '${out}': $(cat "${T}/err")"; fi
  fi
}

put_run 500 "$(green_run 500 "$E")" "$(green_jobs)"
runs 500
labels lander
mkhead docs "$M" docs/a.md
reuse yes "a docs-only change on a green head"
mkhead docs2 "$M" docs/a.md README.md changelog.d/fix.md
reuse yes "pages, a Markdown file and a changelog fragment"
mkhead nf "$M" docs/a.md modules/local/x/main.nf
reuse no "one .nf beside the page"
mkhead rs "$M" rust/src/lib.rs
reuse no "one .rs"
mkhead conf "$M" conf/base.config
reuse no "one conf/ file"
mkhead wf "$M" .github/workflows/e2e.yml
reuse no "one workflow"
mkhead docs "$M" docs/a.md
labels lander e2e-full
reuse no "the label e2e-full"
labels lander
rm -f "${GH}/$(key "$LABELS")"
reuse no "labels gh cannot read"
labels lander
# A red earlier run is never listed as success; listed anyway, its jobs say no.
put_run 500 "$(green_run 500 "$E" | jq '.conclusion = "failure"')" "$(green_jobs)"
runs 500
reuse no "a red earlier run"
put_run 500 "$(green_run 500 "$E")" "$(green_jobs | jq "${J}\"e2e shard 4\" then .conclusion = \"failure\" else . end)")"
runs 500
reuse no "an earlier run with a red leg"
put_run 500 "$(green_run 500 "$E")" "$(green_jobs | jq '.jobs |= map(if (.name | test("^e2e (base|shard)")) then .conclusion = "skipped" else . end)')"
runs 500
reuse no "an earlier run whose legs were skipped"
runs
reuse no "no earlier run"
rm -f "${GH}/$(key "$LIST")"
reuse no "a run list gh cannot read"
mv "${GH}/$(key repos/GeiserX/OwnGenome/pulls/77)" "${T}/pr77"
runs 500
reuse no "a pull request gh cannot read"
mv "${T}/pr77" "${GH}/$(key repos/GeiserX/OwnGenome/pulls/77)"
put_run 500 "$(green_run 500 "$E" | jq '.head_repository.full_name = "someone/OwnGenome"')" "$(green_jobs)"
runs 500
reuse no "an earlier run from a fork"
put_run 500 "$(green_run 500 "$E")" "$(green_jobs)"
# The newest run (510) reused, so its legs were skipped; the run before it
# (500) passed every leg, so 500 stands in, diffed from its own head E.
gitw checkout -q --detach "$E"; echo e2 >> "${W}/docs/a.md"; gitw commit -qam e2
E2=$(gitw rev-parse HEAD)
put_run 510 "$(green_run 510 "$E2")" "$(green_jobs | jq '.jobs |= map(if (.name | test("^e2e (base|shard)")) then .conclusion = "skipped" else . end)')"
runs 510 500
mkhead docs "$M" docs/a.md
reuse yes "a newer run that reused is passed over for the run whose legs ran"
runs 500
# main moved past E: the merge tests a tree E's run never saw.
gitw checkout -q --detach "$M"; echo moved >> "${W}/README.md"; gitw commit -qam moved
M2=$(gitw rev-parse HEAD)
mkhead docs "$M2" docs/a.md
reuse no "main moved after the earlier head"
# The checkout is the head itself, not GitHub's merge of it.
mkhead docs "$M" docs/a.md
gitw checkout -q --detach "$HEAD_SHA"
reuse no "a checkout that is not the merge of the head"
# An earlier head that is in no repository.
put_run 500 "$(green_run 500 2222222222222222222222222222222222222222)" "$(green_jobs)"
runs 500
mkhead docs "$M" docs/a.md
reuse no "an earlier head that cannot be fetched"
# A tip rebuilt from main: the new head is not a descendant of E, which is
# only on origin, so reuse fetches E by its SHA and diffs the trees.
put_run 500 "$(green_run 500 "$E")" "$(green_jobs)"
runs 500
W2="${G}/w2"
git clone -q --no-local --single-branch -b main "file://${G}/origin.git" "$W2" 2> /dev/null
git2() { git -C "$W2" -c user.name=t -c user.email=t@t -c commit.gpgsign=false "$@"; }
if git2 cat-file -e "${E}^{commit}" 2> /dev/null; then
  bad "the single-branch clone already holds E"
else
  echo car >> "${W2}/modules/local/x/main.nf"; echo rebuilt >> "${W2}/docs/a.md"
  git2 commit -qam rebuilt
  HEAD_SHA=$(git2 rev-parse HEAD); export HEAD_SHA
  git2 checkout -q --detach "$M"
  git2 merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
  rc=0; out=$(cd "$W2" && E2E_CASE_DIR="${T}/cases-none" "$S" reuse 2> "${T}/err") || rc=$?
  if [ "$rc" -eq 0 ] && [ "$out" = "500 ${E}" ]; then ok "reuse a rebuilt tip, fetching the earlier head: ${out}"
  else bad "reuse a rebuilt tip: exit ${rc}, '${out}': $(cat "${T}/err")"; fi
  # The same rebuilt tip with the car changed too runs the legs.
  git2 checkout -q --detach "$HEAD_SHA"; echo other >> "${W2}/modules/local/x/main.nf"; git2 commit -qam other
  HEAD_SHA=$(git2 rev-parse HEAD); export HEAD_SHA
  git2 checkout -q --detach "$M"
  git2 merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
  rc=0; out=$(cd "$W2" && E2E_CASE_DIR="${T}/cases-none" "$S" reuse 2> "${T}/err") || rc=$?
  if [ "$rc" -eq 1 ] && [ -z "$out" ]; then ok "reuse a rebuilt tip whose car changed: no"
  else bad "reuse a rebuilt tip whose car changed: exit ${rc}, '${out}'"; fi
fi

# --- 4. e2e.yml ------------------------------------------------------------
SAME="github.event_name == 'pull_request' && github.event.pull_request.head.repo.full_name == github.repository"
TIP_KEY="\${{ ${SAME} && (startsWith(github.head_ref, 'lander/') || startsWith(github.head_ref, 'review/')) }}"
RUN_OUT="\${{ steps.reuse.outputs.run || steps.legs.outputs.run || steps.scope.outputs.run }}"
STUB="${T}/stub"
mkdir -p "${STUB}/scripts/ci"
# stub ANSWER RC: a scripts/ci/e2e-scope.sh that prints ANSWER and exits RC.
stub() {
  printf '#!/usr/bin/env bash\nprintf "%%s\\n" %q\nexit %s\n' "$1" "$2" > "${STUB}/scripts/ci/e2e-scope.sh"
  chmod +x "${STUB}/scripts/ci/e2e-scope.sh"
}
# step FILE JOB SELECTOR ENV...: runs the run: of one step as GitHub does
# (bash -e, cwd the checkout, here the stub); prints its outputs.
step() {
  local f=$1 job=$2 sel=$3; shift 3
  yq -r ".jobs.\"${job}\".steps[] | select(${sel}) | .run" "$f" > "${T}/step.sh"
  : > "${T}/gout"
  (cd "$STUB" && env "$@" GITHUB_OUTPUT="${T}/gout" GITHUB_STEP_SUMMARY=/dev/null RUNNER_TEMP="$T" \
    GITHUB_SERVER_URL=https://github.com bash -e "${T}/step.sh") > "${T}/slog" 2>&1
}

check() {
  local f=$1 n=0 v il ir rc
  say() { echo "  $*"; n=$((n + 1)); }
  v=$(yq -r '.jobs."e2e-scope".outputs.run' "$f")
  [ "$v" = "$RUN_OUT" ] || say "e2e-scope's output run is '${v}', not '${RUN_OUT}'"
  v=$(yq -r '.jobs."e2e-scope".outputs.reused' "$f")
  [ "$v" = '${{ steps.reuse.outputs.reused }}' ] || say "e2e-scope's output reused is '${v}'"
  il=$(yq -r '.jobs."e2e-scope".steps | to_entries | .[] | select(.value.id == "legs") | .key' "$f")
  ir=$(yq -r '.jobs."e2e-scope".steps | to_entries | .[] | select(.value.id == "reuse") | .key' "$f")
  if [ -z "$ir" ] || [ -z "$il" ] || [ "$ir" -le "$il" ]; then
    say "e2e-scope has no step reuse after the step legs"; echo "  ${n} rule(s) broken"; return 1
  fi
  v=$(yq -r '.jobs."e2e-scope".steps[] | select(.id == "reuse") | .if' "$f")
  [ "$v" = "\${{ steps.legs.outputs.run == 'true' }}" ] || say "the step reuse runs on '${v}'"
  v=$(yq -r '.jobs."e2e-scope".steps[] | select(.id == "reuse") | .env.TIP' "$f")
  [ "$v" = "$TIP_KEY" ] || say "the step reuse reads TIP as '${v}', not the tip key"
  local SR='.id == "reuse"'
  # A tip whose reuse finds a run: run=false and the run id.
  stub "123 ${SHA_E}" 0
  if ! step "$f" e2e-scope "$SR" TIP=true; then say "the step reuse failed on a found run: $(cat "${T}/slog")"
  elif [ "$(sort "${T}/gout" | paste -sd' ' -)" != "reused=123 run=false" ]; then
    say "the step reuse wrote '$(paste -sd' ' "${T}/gout")' for a found run, not run=false reused=123"
  fi
  # Anything else writes nothing, so the legs run.
  local s
  for s in ":1" "123 ${SHA_E}:1" "garbage:0" "abc ${SHA_E}:0"; do
    stub "${s%:*}" "${s##*:}"
    if ! step "$f" e2e-scope "$SR" TIP=true; then say "the step reuse failed when reuse said '${s}'"
    elif [ -s "${T}/gout" ]; then say "the step reuse wrote '$(paste -sd' ' "${T}/gout")' when reuse said '${s}'"; fi
  done
  stub "123 ${SHA_E}" 0
  if ! step "$f" e2e-scope "$SR" TIP=false || [ -s "${T}/gout" ]; then
    say "the step reuse wrote '$(paste -sd' ' "${T}/gout")' for a dependency update, which is not a tip"
  fi
  yq -r '.jobs."e2e-scope".steps[] | select(.id == "reuse") | .run' "$f" | grep -q 'run=true' \
    && say "the step reuse can write run=true"

  # The job e2e: a reused run goes on to the verification, never to skip.
  local SG='.id == "scope"' SV='.name == "The reused run passed every leg"'
  if ! step "$f" e2e "$SG" SCOPE=success RUN=false DEFERRED= REUSED=123; then
    say "the job e2e failed on a reused run: $(cat "${T}/slog")"
  elif ! grep -qx 'reuse=true' "${T}/gout" || grep -q '^skip=' "${T}/gout"; then
    say "the job e2e wrote '$(paste -sd' ' "${T}/gout")' for a reused run, not reuse=true alone"
  fi
  v=$(yq -r ".jobs.e2e.steps[] | select(${SV}) | .if" "$f")
  [ "$v" = "steps.scope.outputs.reuse == 'true'" ] || say "the verification runs on '${v}'"
  v=$(yq -r ".jobs.e2e.steps[] | select(${SV}) | .env.REUSED" "$f")
  [ "$v" = '${{ needs.e2e-scope.outputs.reused }}' ] || say "the verification reads REUSED as '${v}'"
  v=$(yq -r '.jobs.e2e.steps[] | select(.uses == "*checkout*") | .if' "$f")
  [ "$v" = "steps.scope.outputs.skip != 'true'" ] || say "the job e2e checks out on '${v}', so a reuse may have no script"
  stub "" 1
  step "$f" e2e "$SV" REUSED=123 PR=77 && say "the verification passed when trusted failed"
  stub "Run 123 passed every leg." 0
  step "$f" e2e "$SV" REUSED=123 PR=77 || say "the verification failed when trusted passed: $(cat "${T}/slog")"
  [ "$n" -eq 0 ] || { echo "  ${n} rule(s) broken"; return 1; }
}

if out=$(check "$WF" 2>&1); then
  ok "e2e.yml: reuse only on a tip, never run=true, and e2e verifies the reused run"
else
  bad "e2e.yml breaks the rules:"$'\n'"${out}"
fi

yq '.' "$WF" > "${T}/base.yml"
i=0
plant() {
  local name=$1 cause=$2 expr=$3 copy out
  i=$((i + 1))
  copy="${T}/plant-${i}.yml"
  if ! yq "$expr" "$WF" > "$copy" 2> "${T}/err"; then bad "${name}: could not plant: $(cat "${T}/err")"; return; fi
  if cmp -s "${T}/base.yml" "$copy"; then bad "${name}: the plant changed nothing"; return; fi
  if out=$(check "$copy" 2>&1); then
    bad "${name}: a planted fault passed"
  elif ! grep -qF -- "$cause" <<< "$out"; then
    bad "${name}: refused, but not for '${cause}': ${out}"
  else
    ok "${name}: refused"
  fi
}
R='(.jobs."e2e-scope".steps[] | select(.id == "reuse")'
V='(.jobs.e2e.steps[] | select(.name == "The reused run passed every leg")'
G='(.jobs.e2e.steps[] | select(.id == "scope")'
plant "verification without pipefail (a failed trusted reads green)" "the verification passed when trusted failed" \
  "${V} | .run) |= sub(\"set -o pipefail\\n\"; \"\")"
plant "verification that never runs" "the verification runs on" \
  "${V} | .if) = \"false\""
plant "gate that skips the rest on a reuse" "not reuse=true alone" \
  "${G} | .run) |= sub(\"echo \\\"reuse=true\\\"\"; \"echo \\\"skip=true\\\"\")"
plant "reuse step that writes run=true" "can write run=true" \
  "${R} | .run) |= sub(\"echo \\\"run=false\\\"\"; \"echo \\\"run=true\\\"\")"
plant "reuse step on every branch" "for a dependency update" \
  "${R} | .run) |= sub(\"if \\\\[ \\\"\\\\\$TIP\\\" != true \\\\]\"; \"if false\")"
plant "reuse step that trusts any answer" "when reuse said" \
  "${R} | .run) |= sub(\" && \\\\[\\\\[ \\\\\$id =~ \\\\^\\\\[0-9\\\\]\\\\+\\\\\$ \\\\]\\\\]\"; \"\")"
plant "reuse step before the legs" "no step reuse after the step legs" \
  '.jobs."e2e-scope".steps |= ([.[] | select(.id == "reuse")] + [.[] | select(.id != "reuse")])'
plant "reuse step without its tip key" "reads TIP as" \
  "${R} | .env.TIP) = \"true\""

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All E2E reuse checks passed."
