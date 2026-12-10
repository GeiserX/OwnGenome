#!/usr/bin/env bash
# A batch tip pushed again only to fix a page may report the legs of an
# earlier run instead of running them (scripts/ci/e2e-scope.sh reuse, the
# step reuse of e2e-scope, and the job e2e, which judges the pinned run
# again). A wrong yes lets a change merge untested, so every rule has a
# planted case that must say no:
#   1. reuse-paths: only pages under docs/ and fragments under changelog.d/,
#      never a page the cases read (DOCS_READ) and never a .gitattributes.
#   2. reuse on a scratch repository with a fake gh, for each part of the
#      rule: the run (event, workflow, result, repository, tip branch,
#      started before this run, pull request), its attempt (every job
#      listed, each of that attempt, every leg green), the merge it recorded
#      (one annotation, its own head, this run's base, an ancestor of its
#      head), the run read again (still that attempt), the pin, the search
#      (newest that holds, nothing on a failed read), the label e2e-full on
#      any page of labels, a symlink or a submodule in the diff, and a
#      listed page, or a folder above one, that is not a regular file or a
#      folder in either tree. A .gitattributes in docs/ is shown to change
#      the checked-out bytes of a page whose blob it leaves alone.
#   3. e2e.yml: the merge is recorded, labels are read on every page and a
#      failed read means a full run, the scope diffs count submodules, the
#      step reuse runs only on a tip and writes reuse:PIN or nothing, and the
#      job e2e takes only that one output, refuses a malformed one, judges
#      the pin again, and cannot be made to pass by continue-on-error.
#      Planted copies of e2e.yml that break this must be refused.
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
paths yes "a changelog fragment" changelog.d/ci-e2e-reuse.md
paths yes "no change at all (the same tree)"
paths no  "a page the cases read" docs/35-paralogs.md
paths no  "another page the cases read" docs/vcf-first.md
paths no  "docs/.gitattributes" docs/.gitattributes
paths no  "a .gitattributes deeper in docs/" docs/img/.gitattributes
paths no  "a .gitattributes in changelog.d/" changelog.d/.gitattributes
paths no  "the top .gitattributes" .gitattributes
paths no  "a top-level Markdown file" README.md
paths no  "CHANGELOG.md" CHANGELOG.md
paths no  "a fixture's README" tests/fixtures/sv/README.md
paths no  "a parity golden" tests/parity/golden/report.md
paths no  "the pull request template" .github/PULL_REQUEST_TEMPLATE.md
paths no  "an agent skill" .agents/skills/x/SKILL.md
paths no  "a doc-claims test" tests/test_mito_doc_claims.sh
paths no  "one .nf" modules/local/lpa/main.nf
paths no  "one .rs" rust/crates/og-vcf/src/lib.rs
paths no  "one conf/ file" conf/base.config
paths no  "one workflow" .github/workflows/e2e.yml
paths no  "a scripts/ file" scripts/ci/e2e-scope.sh
paths no  "a page beside one .nf" docs/glossary-of-terms.md modules/local/lpa/main.nf

# --- 2. reuse on a scratch repository ---------------------------------------
FAKE="${T}/fake-bin"
mkdir -p "$FAKE"
# gh api [--paginate] ENDPOINT [--jq EXPR] answers from ${FAKE_GH}/<endpoint,
# [^A-Za-z0-9] as _>: that file is page 1, FILE.p2 page 2, which only
# --paginate reads. FILE.then answers every read after the first.
cat > "${FAKE}/gh" << 'EOF'
#!/usr/bin/env bash
[ "$1" = api ] || exit 2
shift
pag="" expr="" ep=""
while [ "$#" -gt 0 ]; do
  case $1 in
    --paginate) pag=1 ;;
    --jq) expr=$2; shift ;;
    -*) echo "fake gh: unknown flag $1" >&2; exit 2 ;;
    *) ep=$1 ;;
  esac
  shift
done
f="${FAKE_GH}/$(printf '%s' "$ep" | tr -c 'A-Za-z0-9' '_')"
[ -f "$f" ] || { echo "fake gh: no answer for ${ep}" >&2; exit 1; }
if [ -f "${f}.then" ]; then
  if [ -f "${f}.seen" ]; then f="${f}.then"; else : > "${f}.seen"; fi
fi
{ cat "$f"; if [ -n "$pag" ] && [ -f "${f}.p2" ]; then cat "${f}.p2"; fi; } \
  | if [ -n "$expr" ]; then jq -r "$expr"; else cat; fi
EOF
chmod +x "${FAKE}/gh"
export PATH="${FAKE}:${PATH}"
export GITHUB_REPOSITORY=GeiserX/OwnGenome GITHUB_RUN_ID=900 PR=77 E2E_SHARDS=6
GH="${T}/gh"
mkdir -p "$GH"
export FAKE_GH="$GH"
key() { printf '%s' "$1" | tr -c 'A-Za-z0-9' '_'; }
API=repos/GeiserX/OwnGenome
answer() { printf '%s\n' "$2" > "${GH}/$(key "$1")"; }

# origin is a bare repository; main is M; the tip's earlier head E is M plus
# one car; each new head is E plus the change under test, merged into main
# as GitHub does (parents main, head).
G="${T}/git"
git init -q --bare "${G}/origin.git"
git clone -q "${G}/origin.git" "${G}/w" 2> /dev/null
W="${G}/w"
gitw() { git -C "$W" -c user.name=t -c user.email=t@t -c commit.gpgsign=false "$@"; }
# Every page of DOCS_READ is there, as in the real tree: reuse checks each.
read -ra LISTED <<< "$(sed -n 's/^DOCS_READ=(\(.*\))$/\1/p' "$S")"
[ "${#LISTED[@]}" -gt 0 ] || { echo "FAIL: no DOCS_READ=(...) line in ${S}"; exit 1; }
for f in docs/a.md "${LISTED[@]}" conf/base.config modules/local/x/main.nf rust/src/lib.rs \
         .github/workflows/e2e.yml main.nf README.md tests/fixtures/sv/README.md; do
  mkdir -p "$(dirname "${W}/${f}")"; echo one > "${W}/${f}"
done
gitw add -A && gitw commit -qm main && gitw branch -M main && gitw push -q origin main 2> /dev/null
M=$(gitw rev-parse HEAD)
echo car >> "${W}/modules/local/x/main.nf"
gitw commit -qam car
E=$(gitw rev-parse HEAD)
gitw push -q origin "HEAD:refs/heads/lander/t" 2> /dev/null

# mkhead NAME BASE FROM PATH...: from FROM, a commit that changes each PATH,
# merged into BASE; leaves the merge checked out and sets HEAD_SHA.
mkhead() {
  local name=$1 base=$2 from=$3 f; shift 3
  gitw checkout -q --detach "$from"
  for f in "$@"; do mkdir -p "$(dirname "${W}/${f}")"; echo "$name" >> "${W}/${f}"; done
  gitw add -A && gitw commit -qm "$name"
  HEAD_SHA=$(gitw rev-parse HEAD); export HEAD_SHA
  gitw checkout -q --detach "$base"
  gitw merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
}

# green_run ID HEAD [ATTEMPT]: a run of e2e.yml for pull request 77 on
# lander/t that passed. green_jobs ID ATTEMPT: its attempt's jobs, every one
# green, e2e-scope with check run id ID1. ann BASE HEAD: what that e2e-scope
# job recorded, beside another annotation.
green_run() {
  jq -n --argjson id "$1" --arg sha "$2" --argjson a "${3:-1}" '{id: $id, path: ".github/workflows/e2e.yml",
    event: "pull_request", status: "completed", conclusion: "success", head_sha: $sha, run_attempt: $a,
    head_branch: "lander/t", repository: {full_name: "GeiserX/OwnGenome"},
    head_repository: {full_name: "GeiserX/OwnGenome"}, pull_requests: [{number: 12}, {number: 77}]}'
}
green_jobs() {
  jq -n --argjson id "$1" --argjson a "$2" '([["e2e-scope"], ["prs-memory", "skipped"], ["e2e-plan"], ["og"],
      ["build-fixture"], ["e2e base (base)"], ["e2e shard 1"], ["e2e shard 2"], ["e2e shard 3"], ["e2e shard 4"],
      ["e2e shard 5"], ["e2e shard 6"], ["e2e"], ["scheduled-issue", "skipped"]]
    | to_entries | map({id: ($id * 100 + .key + 1), name: .value[0], status: "completed",
                          conclusion: (.value[1] // "success"), run_attempt: $a})) as $jobs
    | {total_count: ($jobs | length), jobs: $jobs}'
}
ann() { jq -n --arg b "$1" --arg h "$2" '[{title: "Runner", message: "ubuntu"}, {title: "e2e-tested", message: "base=\($b) head=\($h)"}]'; }
# put_run ID RUN JOBS ANN: what the fake gh answers for run ID (attempt from RUN).
put_run() {
  local a
  a=$(jq -r .run_attempt <<< "$2")
  answer "${API}/actions/runs/$1" "$2"
  answer "${API}/actions/runs/$1/attempts/${a}/jobs?per_page=100" "$3"
  answer "${API}/check-runs/$(( $1 * 100 + 1 ))/annotations?per_page=100" "$4"
}
put_green() { put_run "$1" "$(green_run "$1" "$2" "${4:-1}")" "$(green_jobs "$1" "${4:-1}")" "$(ann "$3" "$2")"; }
LIST="${API}/actions/workflows/e2e.yml/runs?event=pull_request&branch=lander%2Ft&status=completed&per_page=50"
# runs ID...: the runs the fake gh lists (each must have put_run).
runs() {
  local id
  for id in "$@"; do cat "${GH}/$(key "${API}/actions/runs/${id}")"; done | jq -s '{workflow_runs: .}' > "${GH}/$(key "$LIST")"
}
answer "${API}/pulls/77" '{"number": 77, "head": {"ref": "lander/t"}}'
LABELS="${API}/issues/77/labels?per_page=100"
answer "$LABELS" '[{"name": "wip"}]'

# reuse WANT NAME [PIN [CAUSE]]: in the scratch repository, reuse (with PIN:
# reuse PIN) must print WANT ("yes" is 500/1/E) or exit 1 (no), and then say
# CAUSE when one is given.
reuse() {
  local want=$1 name=$2 pin=${3:-} cause=${4:-} rc=0 out
  [ "$want" = yes ] && want="500/1/${E}"
  out=$(cd "$W" && "$S" reuse ${pin:+"$pin"} 2> "${T}/err") || rc=$?
  if [ "$want" = no ]; then
    if [ "$rc" -ne 1 ] || [ -n "$out" ]; then bad "reuse ${name}: want no, exit ${rc}, printed '${out}': $(cat "${T}/err")"
    elif [ -n "$cause" ] && ! grep -qF -- "$cause" "${T}/err"; then bad "reuse ${name}: no, but not for '${cause}': $(cat "${T}/err")"
    else ok "reuse ${name}: no ($(grep -m1 -F -- "${cause:-ERROR}" "${T}/err" | sed 's/^Run 500 is passed over: //'))"; fi
  else
    if [ "$rc" -eq 0 ] && [ "$out" = "$want" ]; then ok "reuse ${name}: ${out}"
    else bad "reuse ${name}: want '${want}', exit ${rc}, printed '${out}': $(cat "${T}/err")"; fi
  fi
}
fresh() { put_green 500 "$E" "$M"; runs 500; }

# 2a. What changed since the earlier head.
fresh
mkhead docs "$M" "$E" docs/a.md
reuse yes "a docs-only change on a green head"
mkhead docs2 "$M" "$E" docs/a.md docs/img/b.png changelog.d/fix.md
reuse yes "pages, an image and a changelog fragment"
for p in modules/local/x/main.nf rust/src/lib.rs conf/base.config .github/workflows/e2e.yml README.md \
         tests/fixtures/sv/README.md docs/35-paralogs.md .gitattributes; do
  mkhead "c-${p//\//-}" "$M" "$E" docs/a.md "$p"
  case $p in
    .gitattributes) why="can change how other files are checked out" ;;
    docs/*) why="is a page the e2e cases read" ;;
    *) why="is not a docs page or a changelog fragment" ;;
  esac
  reuse no "a page beside ${p}" "" "${p} ${why}"
done
# A code file moved under docs/: with rename detection the diff would show
# only the new path, a docs page; --no-renames shows the old path too.
gitw checkout -q --detach "$E"
mkdir -p "${W}/docs/old"; gitw mv modules/local/x/main.nf docs/old/main.nf; gitw commit -qm move
HEAD_SHA=$(gitw rev-parse HEAD); export HEAD_SHA
gitw checkout -q --detach "$M"; gitw merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
if [ "$(gitw diff -M --name-only "$E" HEAD)" = docs/old/main.nf ]; then
  reuse no "a .nf moved under docs/" "" "modules/local/x/main.nf is not a docs page or a changelog fragment"
else
  bad "the move is not seen as a rename (the case is vacuous): $(gitw diff -M --name-status "$E" HEAD | paste -sd' ' -)"
fi
# docs/.gitattributes leaves the blob of a page alone and still changes what a
# case reads: the checked-out bytes. So it is refused.
gitw checkout -q --detach "$E"
printf '35-paralogs.md working-tree-encoding=UTF-16LE\n' > "${W}/docs/.gitattributes"
gitw add docs/.gitattributes && gitw commit -qm attrs
HEAD_SHA=$(gitw rev-parse HEAD); export HEAD_SHA
if [ "$(gitw diff --no-renames --name-only "$E" "$HEAD_SHA")" = docs/.gitattributes ]; then
  for c in "$E" "$HEAD_SHA"; do
    rm -rf "${T}/co"; git -C "$W" worktree add -q --detach "${T}/co" "$c" 2> /dev/null
    od -An -tx1 "${T}/co/docs/35-paralogs.md" | tr -d ' \n' > "${T}/bytes-${c:0:7}"
    git -C "$W" worktree remove --force "${T}/co"
  done
  if cmp -s "${T}/bytes-${E:0:7}" "${T}/bytes-${HEAD_SHA:0:7}"; then
    bad "docs/.gitattributes did not change the checked-out page (the regression case is vacuous)"
  else
    ok "docs/.gitattributes alone changes the checked-out bytes of docs/35-paralogs.md ($(cat "${T}/bytes-${E:0:7}") -> $(cut -c1-24 "${T}/bytes-${HEAD_SHA:0:7}")...)"
  fi
else
  bad "the .gitattributes head changed more than docs/.gitattributes"
fi
gitw checkout -q --detach "$M"; gitw merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
reuse no "docs/.gitattributes re-encoding a page the cases read" "" "docs/.gitattributes can change how other files are checked out"

# 2b. The run. judge NAME CAUSE RUN_FILTER [JOBS_FILTER [ANN]]: run 500,
# changed by the jq filters (or ANN for its annotations), must not hold, for
# CAUSE. It is judged by its pin, so the list's own filter cannot hide a
# rule that is gone; then it must not be found by the search either.
judge() {
  local name=$1 cause=$2 rf=$3 jf=${4:-.} an=${5:-} r
  r=$(green_run 500 "$E" | jq "$rf")
  put_run 500 "$r" "$(green_jobs 500 "$(jq -r .run_attempt <<< "$r")" | jq "$jf")" "${an:-$(ann "$M" "$E")}"
  runs 500
  reuse no "$name" "500/$(jq -r .run_attempt <<< "$r")/${E}" "$cause"
  reuse no "${name}, searched" "" "no earlier run of pull request #77 holds"
}
mkhead docs "$M" "$E" docs/a.md
J='.jobs |= map(if .name == '
judge "a run that failed" "it is completed failure" '.conclusion = "failure"'
judge "a run that was cancelled" "it is completed cancelled" '.conclusion = "cancelled"'
judge "a run still in progress" "it is in_progress null" '.status = "in_progress" | .conclusion = null'
judge "a run from a fork" "its head is in someone/OwnGenome" '.head_repository.full_name = "someone/OwnGenome"'
judge "a run of another pull request" "it is not a run of pull request #77" '.pull_requests = [{number: 78}]'
judge "a run of no pull request" "it is not a run of pull request #77" '.pull_requests = []'
judge "a run on a dependency branch" "its branch deps/bump-vep is not a batch tip" '.head_branch = "deps/bump-vep"'
judge "a run on a plain branch" "its branch feature/x is not a batch tip" '.head_branch = "feature/x"'
judge "a scheduled run" "it ran on schedule" '.event = "schedule"'
judge "a run of another workflow" "it is a run of .github/workflows/guard.yml" '.path = ".github/workflows/guard.yml"'
judge "this run itself" "it did not start before this run" '.id = 900'
judge "a run that started after this one" "it did not start before this run" '.id = 950'
judge "a shard leg failed" "its leg e2e shard 3 is completed failure" . "${J}\"e2e shard 3\" then .conclusion = \"failure\" else . end)"
judge "a shard leg skipped" "its leg e2e shard 6 is completed skipped" . "${J}\"e2e shard 6\" then .conclusion = \"skipped\" else . end)"
judge "a shard leg still running" "its leg e2e shard 2 is in_progress null" . "${J}\"e2e shard 2\" then .status = \"in_progress\" | .conclusion = null else . end)"
judge "five shard legs" "it has 5 shard legs (5 distinct), not 6" . '.jobs |= map(select(.name != "e2e shard 6")) | .total_count = (.jobs | length)'
judge "a shard leg listed twice" "it has 6 shard legs (5 distinct), not 6" . '.jobs |= map(if .name == "e2e shard 6" then .name = "e2e shard 5" else . end)'
judge "the base leg skipped" "its job matching ^e2e base" . "${J}\"e2e base (base)\" then .conclusion = \"skipped\" else . end)"
judge "every leg skipped (a run that reused)" "its job matching ^e2e base" . '.jobs |= map(if (.name | test("^e2e (base|shard)")) then .conclusion = "skipped" else . end)'
judge "the job e2e failed" "its job matching ^e2e$ is completed failure" . "${J}\"e2e\" then .conclusion = \"failure\" else . end)"
judge "the job og failed" "its job matching ^og$ is completed failure" . "${J}\"og\" then .conclusion = \"failure\" else . end)"
judge "the plan skipped" "its job matching ^e2e-plan$ is completed skipped" . "${J}\"e2e-plan\" then .conclusion = \"skipped\" else . end)"
judge "no jobs at all" "its job matching ^e2e-scope$ is missing" . '.jobs = [] | .total_count = 0'
judge "an attempt that lists 13 of 14 jobs" "its attempt lists 13 of 14 jobs" . '.jobs |= .[1:]'
judge "a job of an earlier attempt" "a job it lists is from another attempt" '.run_attempt = 2' "${J}\"e2e shard 4\" then .run_attempt = 1 else . end)"
judge "no e2e-tested annotation" "recorded no single e2e-tested base and head" . . '[{"title": "Runner", "message": "ubuntu"}]'
judge "two e2e-tested annotations" "recorded no single e2e-tested base and head" . . "$(ann "$M" "$E" | jq '. + [.[1]]')"
judge "an annotation with no base" "recorded no single e2e-tested base and head" . . '[{"title": "e2e-tested", "message": "head='"$E"'"}]'
judge "a recorded head that is not the run's" "not its own head" . . "$(ann "$M" "$M")"
judge "a recorded base that is not this run's" "not on this run's base" . . "$(ann "$E" "$E")"
fresh; rm -f "${GH}/$(key "${API}/check-runs/50001/annotations?per_page=100")"
reuse no "annotations gh cannot read" "500/1/${E}" "the annotations of run 500 could not be read"
fresh; rm -f "${GH}/$(key "${API}/actions/runs/500/attempts/1/jobs?per_page=100")"
reuse no "jobs gh cannot read" "500/1/${E}" "the jobs of run 500 could not be read"
fresh; rm -f "${GH}/$(key "${API}/actions/runs/500")"
reuse no "a run gh cannot read" "500/1/${E}" "run 500 could not be read"

# An attempt that is whole and green holds, at its own attempt.
put_green 500 "$E" "$M" 2; runs 500
mkhead docs "$M" "$E" docs/a.md
reuse "500/2/${E}" "a whole second attempt"

# 2c. The base. A tip built before main moved: merged into today's main its
# tree is not its head's, even with the recorded base equal to this run's.
gitw checkout -q --detach "$M"; echo moved >> "${W}/README.md"; gitw commit -qam moved
M2=$(gitw rev-parse HEAD)
put_green 500 "$E" "$M2"; runs 500
mkhead docs "$M2" "$E" docs/a.md
reuse no "this run's base is not an ancestor of the earlier head" "" "is not an ancestor of ${E}"
# A re-run must not borrow a later merge: run 400 failed on main M; main
# moved to M2 with a fix; run 600, for E plus a page merged into M2, passed.
# Re-running 400 (this run 400, still on M) finds 600 started later; and
# with 600's record moved below 400 it finds a different base.
gitw checkout -q --detach "$M2"; gitw merge -q --no-ff --no-edit "$E" > /dev/null
gitw checkout -q --detach "$E"; echo p >> "${W}/docs/a.md"; gitw commit -qam page
H2=$(gitw rev-parse HEAD)
put_green 600 "$H2" "$M2"; runs 600
HEAD_SHA=$E; export HEAD_SHA
gitw checkout -q --detach "$M"; gitw merge -q --no-ff --no-edit "$E" > /dev/null
GITHUB_RUN_ID=400 reuse no "a re-run of an earlier run, where a later run passed on a newer main" "" "no earlier run of pull request #77 holds"
GITHUB_RUN_ID=400 reuse no "the same, by its pin" "600/1/${H2}" "it did not start before this run"
put_green 300 "$H2" "$M2"; runs 300
GITHUB_RUN_ID=400 reuse no "a run on a newer main, listed before this run" "" "not on this run's base"

# 2d. The search.
fresh
put_run 510 "$(green_run 510 "$E")" "$(green_jobs 510 1 | jq '.jobs |= map(if (.name | test("^e2e (base|shard)")) then .conclusion = "skipped" else . end)')" "$(ann "$M" "$E")"
runs 510 500
mkhead docs "$M" "$E" docs/a.md
reuse yes "a newer run that reused is passed over for the run whose legs ran"
runs
reuse no "no earlier run" "" "no earlier run of pull request #77 holds"
rm -f "${GH}/$(key "$LIST")"
reuse no "a run list gh cannot read" "" "could not list the earlier runs"
fresh; mv "${GH}/$(key "${API}/pulls/77")" "${T}/pr77"
reuse no "a pull request gh cannot read" "" "could not read pull request #77"
mv "${T}/pr77" "${GH}/$(key "${API}/pulls/77")"
fresh; gitw checkout -q --detach "$HEAD_SHA"
reuse no "a checkout that is not the merge of the head" "" "is not GitHub's merge"
put_green 500 2222222222222222222222222222222222222222 "$M"; runs 500
mkhead docs "$M" "$E" docs/a.md
reuse no "an earlier head that cannot be fetched" "" "could not fetch 2222222222222222222222222222222222222222"

# 2e. The pin, as the job e2e passes it.
fresh
mkhead docs "$M" "$E" docs/a.md
reuse yes "the pin of a run that holds" "500/1/${E}"
reuse no "a pin with another attempt" "500/2/${E}" "not the pinned 2"
reuse no "a pin with another head" "500/1/${M}" "not the pinned ${M}"
reuse no "a malformed pin" "500/1" "is not RUN_ID/ATTEMPT/HEAD_SHA"
reuse no "a pin of a run the API does not know" "501/1/${E}" "run 501 could not be read"
put_run 500 "$(green_run 500 "$E")" "$(green_jobs 500 1 | jq "${J}\"e2e shard 1\" then .conclusion = \"failure\" else . end)")" "$(ann "$M" "$E")"
reuse no "a pin of a run turned red since" "500/1/${E}" "its leg e2e shard 1 is completed failure"

# 2f. A tip rebuilt from main: its head does not descend from E, which only
# origin has; reuse fetches E by its SHA.
fresh
W2="${G}/w2"
git clone -q --no-local --single-branch -b main "file://${G}/origin.git" "$W2" 2> /dev/null
git2() { git -C "$W2" -c user.name=t -c user.email=t@t -c commit.gpgsign=false "$@"; }
if git2 cat-file -e "${E}^{commit}" 2> /dev/null; then
  bad "the single-branch clone already holds E"
else
  echo car >> "${W2}/modules/local/x/main.nf"; echo rebuilt >> "${W2}/docs/a.md"
  git2 commit -qam rebuilt
  HEAD_SHA=$(git2 rev-parse HEAD); export HEAD_SHA
  git2 checkout -q --detach "$M"; git2 merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
  rc=0; out=$(cd "$W2" && "$S" reuse 2> "${T}/err") || rc=$?
  if [ "$rc" -eq 0 ] && [ "$out" = "500/1/${E}" ]; then ok "reuse a rebuilt tip, fetching the earlier head: ${out}"
  else bad "reuse a rebuilt tip: exit ${rc}, '${out}': $(cat "${T}/err")"; fi
fi

# 2g. Read again after its jobs: a re-run started meanwhile supersedes the
# attempt that was judged.
fresh
mkhead docs "$M" "$E" docs/a.md
green_run 500 "$E" 2 | jq '.status = "in_progress" | .conclusion = null' > "${GH}/$(key "${API}/actions/runs/500").then"
reuse no "a re-run started while the jobs were read" "500/1/${E}" "run 500 changed while it was judged"
rm -f "${GH}/$(key "${API}/actions/runs/500")".then "${GH}/$(key "${API}/actions/runs/500")".seen
reuse yes "the same run, not re-run" "500/1/${E}"

# 2h. The label e2e-full, read on every page, and a failed read. The job e2e
# runs reuse PIN, so a label added after the scope step still says no.
fresh
answer "$LABELS" '[{"name": "wip"}]'
printf '%s\n' '[{"name": "e2e-full"}]' > "${GH}/$(key "$LABELS").p2"
reuse no "the label e2e-full on the second page of labels" "500/1/${E}" "carries the label e2e-full"
reuse no "the same, searched" "" "carries the label e2e-full"
rm -f "${GH}/$(key "$LABELS").p2"
rm -f "${GH}/$(key "$LABELS")"
reuse no "labels gh cannot read" "500/1/${E}" "could not read the labels of pull request #77"
answer "$LABELS" '[{"name": "wip"}]'
reuse yes "labels without e2e-full" "500/1/${E}"

# 2i. Only regular files may differ. A symlink under docs/ (mode 120000) and
# a submodule (160000) are refused, the submodule even where the config hides
# submodule changes (diff.ignoreSubmodules=all).
fresh
gitw checkout -q --detach "$E"
ln -s a.md "${W}/docs/link.md"; gitw add docs/link.md; gitw commit -qm link
HEAD_SHA=$(gitw rev-parse HEAD); export HEAD_SHA
gitw checkout -q --detach "$M"; gitw merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
reuse no "a symlink added under docs/" "" "docs/link.md is a 120000 entry, not a regular file"
gitw checkout -q --detach "$E"
gitw update-index --add --cacheinfo "160000,${M},docs/sub"; gitw commit -qm sub
HEAD_SHA=$(gitw rev-parse HEAD); export HEAD_SHA
gitw checkout -q --detach "$M"; gitw merge -q --no-ff --no-edit "$HEAD_SHA" > /dev/null
gitw config diff.ignoreSubmodules all
if [ -z "$(gitw diff --name-only "$E" HEAD)" ]; then
  reuse no "a submodule under docs/, hidden by diff.ignoreSubmodules=all" "" "docs/sub is a 160000 entry, not a regular file"
else
  bad "diff.ignoreSubmodules=all did not hide the submodule (the case is vacuous): $(gitw diff --name-only "$E" HEAD | paste -sd' ' -)"
fi
gitw config --unset diff.ignoreSubmodules

# 2j. A listed page, and each folder above it, must be a regular file and a
# folder in both trees: else a listed page could be a symlink to a page the
# rule lets change. Here the earlier head already had the symlink, so the
# diff shows only an allowed page.
gitw checkout -q --detach "$E"
rm "${W}/docs/35-paralogs.md"; ln -s a.md "${W}/docs/35-paralogs.md"; gitw add -A; gitw commit -qm symlinked
E3=$(gitw rev-parse HEAD)
put_green 500 "$E3" "$M"; runs 500
mkhead docs "$M" "$E3" docs/a.md
reuse no "a listed page that is a symlink to an allowed page" "500/1/${E3}" "docs/35-paralogs.md is 120000, not a regular file"
# docs/ itself a symlink: the listed page sits under a link, not a folder.
gitw checkout -q --detach "$E"
gitw mv docs notes; rm -rf "${W}/docs"; ln -s notes "${W}/docs"; gitw add -A; gitw commit -qm linked-docs
E4=$(gitw rev-parse HEAD)
put_green 500 "$E4" "$M"; runs 500
mkhead frag "$M" "$E4" changelog.d/x.md
reuse no "docs/ a symlink above a listed page" "500/1/${E4}" "docs (above docs/11-roh-analysis.md) is 120000, not a folder"

# --- 3. e2e.yml ------------------------------------------------------------
SAME="github.event_name == 'pull_request' && github.event.pull_request.head.repo.full_name == github.repository"
TIP_KEY="\${{ ${SAME} && (startsWith(github.head_ref, 'lander/') || startsWith(github.head_ref, 'review/')) }}"
RUN_OUT="\${{ steps.reuse.outputs.run || steps.legs.outputs.run || steps.scope.outputs.run }}"
REUSE_IF="\${{ steps.legs.outputs.run == 'true' && steps.scope.outputs.full == 'false' }}"
PIN="123/1/1111111111111111111111111111111111111111"
STUB="${T}/stub"
mkdir -p "${STUB}/scripts/ci"
# stub ANSWER RC: a scripts/ci/e2e-scope.sh that records its arguments in
# ${T}/args, prints ANSWER and exits RC.
stub() {
  printf '#!/usr/bin/env bash\necho "$*" > %q\nprintf "%%s\\n" %q\nexit %s\n' "${T}/args" "$1" "$2" > "${STUB}/scripts/ci/e2e-scope.sh"
  chmod +x "${STUB}/scripts/ci/e2e-scope.sh"; : > "${T}/args"
}
# step FILE JOB SELECTOR DIR ENV...: the run: of one step, as GitHub runs
# it (bash -e) in DIR; its outputs land in ${T}/gout.
step() {
  local f=$1 job=$2 sel=$3 dir=$4; shift 4
  yq -r ".jobs.\"${job}\".steps[] | select(${sel}) | .run" "$f" > "${T}/step.sh"
  : > "${T}/gout"
  (cd "$dir" && env "$@" GITHUB_OUTPUT="${T}/gout" GITHUB_STEP_SUMMARY=/dev/null RUNNER_TEMP="$T" \
    GITHUB_SERVER_URL=https://github.com bash -e "${T}/step.sh") > "${T}/slog" 2>&1
}
# A gh for the label read: one name per page from LABEL_PAGES (one page per
# line), all pages only with --paginate as GitHub gives them; LABELS_FAIL=1
# fails the call.
LG="${T}/label-gh"
mkdir -p "$LG"
cat > "${LG}/gh" << 'EOF'
#!/usr/bin/env bash
[ "${LABELS_FAIL:-}" != 1 ] || { echo "HTTP 502" >&2; exit 1; }
case " $* " in *" --paginate "*) cat "$LABEL_PAGES" ;; *) head -n 1 "$LABEL_PAGES" ;; esac | tr ' ' '\n' | sed '/^$/d'
EOF
chmod +x "${LG}/gh"
# The label part of the step scope runs in LB, a repository whose
# e2e-scope.sh and e2e-shards.sh answer nothing: only the labels matter.
LB="${T}/labels"
mkdir -p "${LB}/scripts/ci"
printf '#!/usr/bin/env bash\nexit 0\n' > "${LB}/scripts/ci/e2e-scope.sh"
cp "${LB}/scripts/ci/e2e-scope.sh" "${LB}/scripts/ci/e2e-shards.sh"
chmod +x "${LB}/scripts/ci/"*.sh
git -C "$LB" init -q
git -C "$LB" add -A
git -C "$LB" -c user.name=t -c user.email=t@t -c commit.gpgsign=false commit -qm labels
H=$(git -C "$LB" rev-parse HEAD)

check() {
  local f=$1 n=0 v il ir s
  say() { echo "  $*"; n=$((n + 1)); }
  v=$(yq -r '.jobs."e2e-scope".outputs.run' "$f")
  [ "$v" = "$RUN_OUT" ] || say "e2e-scope's output run is '${v}', not '${RUN_OUT}'"
  v=$(yq -r '.jobs."e2e-scope".outputs | keys | join(" ")' "$f")
  [ "$v" = "run select base deferred" ] || say "e2e-scope's outputs are '${v}', not run select base deferred: the reuse must travel in run alone"
  for j in e2e-scope e2e; do
    [ "$(yq -r ".jobs.\"${j}\".permissions.checks" "$f")" = read ] || say "the job ${j} cannot read check runs (permissions checks: read)"
  done

  # The merge is recorded, from GitHub's merge commit.
  local SM='.name == "Record the merge this run tests"'
  v=$(yq -r ".jobs.\"e2e-scope\".steps[] | select(${SM}) | .if" "$f")
  [ "$v" = "github.event_name == 'pull_request'" ] || say "the merge is recorded on '${v}'"
  gitw checkout -q --detach "$M"; gitw merge -q --no-ff --no-edit "$E" > /dev/null
  if ! step "$f" e2e-scope "$SM" "$W"; then say "recording the merge failed: $(cat "${T}/slog")"
  elif ! grep -qx "::notice title=e2e-tested::base=${M} head=${E}" "${T}/slog"; then
    say "recording the merge printed '$(cat "${T}/slog")', not base=${M} head=${E}"
  fi
  gitw checkout -q --detach "$E"
  step "$f" e2e-scope "$SM" "$W" && grep -q e2e-tested "${T}/slog" && say "a checkout that is not a merge was recorded"

  # Labels: every page, and a failed read means a full run.
  local SS='.id == "scope"'
  for s in "none:wip:false:0" "page 2:wip e2e-full:true:0" "page 1:e2e-full:true:0" "a failed read:wip:true:1"; do
    IFS=: read -r name pages want fail <<< "$s"
    tr ' ' '\n' <<< "$pages" > "${T}/pages"
    step "$f" e2e-scope "$SS" "$LB" PATH="${LG}:${PATH}" LABEL_PAGES="${T}/pages" LABELS_FAIL="$fail" \
      EVENT=pull_request BASE="$H" HEAD_SHA="$H" PR=77 TIP=true GITHUB_REPOSITORY=o/r
    v=$(sed -n 's/^full=//p' "${T}/gout")
    [ "$v" = "$want" ] || say "labels (${name}): full='${v}', want ${want}: $(tail -n 3 "${T}/slog")"
  done

  # The step reuse: after legs, only on a tip and without e2e-full.
  il=$(yq -r '.jobs."e2e-scope".steps | to_entries | .[] | select(.value.id == "legs") | .key' "$f")
  ir=$(yq -r '.jobs."e2e-scope".steps | to_entries | .[] | select(.value.id == "reuse") | .key' "$f")
  if [ -z "$ir" ] || [ -z "$il" ] || [ "$ir" -le "$il" ]; then
    say "e2e-scope has no step reuse after the step legs"; echo "  ${n} rule(s) broken"; return 1
  fi
  v=$(yq -r '.jobs."e2e-scope".steps[] | select(.id == "reuse") | .if' "$f")
  [ "$v" = "$REUSE_IF" ] || say "the step reuse runs on '${v}', not '${REUSE_IF}'"
  v=$(yq -r '.jobs."e2e-scope".steps[] | select(.id == "reuse") | .env.TIP' "$f")
  [ "$v" = "$TIP_KEY" ] || say "the step reuse reads TIP as '${v}', not the tip key"
  local SR='.id == "reuse"'
  stub "$PIN" 0
  if ! step "$f" e2e-scope "$SR" "$STUB" TIP=true; then say "the step reuse failed on a pin: $(cat "${T}/slog")"
  elif [ "$(cat "${T}/gout")" != "run=reuse:${PIN}" ]; then say "the step reuse wrote '$(paste -sd' ' "${T}/gout")' for a pin, not run=reuse:${PIN}"
  fi
  [ "$(cat "${T}/args")" = reuse ] || say "the step reuse called e2e-scope.sh '$(cat "${T}/args")', not reuse"
  for s in "|1" "${PIN}|1" "garbage|0" "123/1|0" "${PIN} x|0"; do
    stub "${s%|*}" "${s##*|}"
    if ! step "$f" e2e-scope "$SR" "$STUB" TIP=true; then say "the step reuse failed when reuse said '${s}'"
    elif [ -s "${T}/gout" ]; then say "the step reuse wrote '$(paste -sd' ' "${T}/gout")' when reuse said '${s}'"; fi
  done
  stub "$PIN" 0
  if ! step "$f" e2e-scope "$SR" "$STUB" TIP=false || [ -s "${T}/gout" ]; then
    say "the step reuse wrote '$(paste -sd' ' "${T}/gout")' for a branch that is not a tip"
  fi
  yq -r '.jobs."e2e-scope".steps[] | select(.id == "reuse") | .run' "$f" | grep -qE 'run=(true|false)' \
    && say "the step reuse can write run=true or run=false"

  # The job e2e: only run carries the reuse; a malformed one is red.
  local SG='.id == "scope"' SV='.name == "The reused run still holds"' SE='.name == "Every case passed once"'
  if ! step "$f" e2e "$SG" "$STUB" SCOPE=success RUN="reuse:${PIN}" DEFERRED=; then
    say "the job e2e failed on reuse:${PIN}: $(cat "${T}/slog")"
  elif [ "$(cat "${T}/gout")" != "reuse=${PIN}" ]; then
    say "the job e2e wrote '$(paste -sd' ' "${T}/gout")' for reuse:${PIN}, not reuse=${PIN} alone"
  fi
  for s in "reuse:" "reuse:123" "reuse:abc/1/${PIN##*/}" "reuse:${PIN}x" "" "maybe"; do
    step "$f" e2e "$SG" "$STUB" SCOPE=success RUN="$s" DEFERRED= && say "the job e2e passed run='${s}'"
  done
  v=$(yq -r ".jobs.e2e.steps[] | select(${SV}) | .if" "$f")
  [ "$v" = "steps.scope.outputs.reuse != ''" ] || say "the reused run is judged on '${v}'"
  v=$(yq -r ".jobs.e2e.steps[] | select(${SV}) | .env.PIN" "$f")
  [ "$v" = '${{ steps.scope.outputs.reuse }}' ] || say "the judging step reads PIN as '${v}'"
  v=$(yq -r ".jobs.e2e.steps[] | select(${SE}) | .if" "$f")
  [ "$v" = "steps.scope.outputs.skip != 'true' && steps.scope.outputs.reuse == ''" ] || say "Every case passed once runs on '${v}'"
  v=$(yq -r '.jobs.e2e.steps[] | select(.uses == "*checkout*") | .if' "$f")
  [ "$v" = "steps.scope.outputs.skip != 'true'" ] || say "the job e2e checks out on '${v}'"
  v=$(yq -r '.jobs.e2e.steps[] | select(.uses == "*checkout*") | .with."fetch-depth"' "$f")
  [ "$v" = "\${{ steps.scope.outputs.reuse != '' && '0' || '1' }}" ] || say "the job e2e fetches depth '${v}', so a reuse has no history"
  stub "$PIN" 0
  step "$f" e2e "$SV" "$STUB" PIN="$PIN" || say "the judging step failed when reuse gave the pin back: $(cat "${T}/slog")"
  [ "$(cat "${T}/args")" = "reuse ${PIN}" ] || say "the judging step called e2e-scope.sh '$(cat "${T}/args")', not reuse ${PIN}"
  stub "" 1
  step "$f" e2e "$SV" "$STUB" PIN="$PIN" && say "the judging step passed when reuse failed"
  stub "124/1/${PIN##*/}" 0
  step "$f" e2e "$SV" "$STUB" PIN="$PIN" && say "the judging step passed when reuse named another run"
  # continue-on-error would turn a failed gate or judging step green.
  v=$(yq -r '.jobs.e2e."continue-on-error" // ""' "$f")
  [ -z "$v" ] || say "the job e2e has continue-on-error: ${v}"
  for sel in "$SG" "$SV"; do
    v=$(yq -r ".jobs.e2e.steps[] | select(${sel}) | .\"continue-on-error\" // \"\"" "$f")
    [ -z "$v" ] || say "a step of the job e2e ($sel) has continue-on-error: ${v}"
  done
  # Both scope diffs count submodules whatever the config.
  v=$(yq -r ".jobs.\"e2e-scope\".steps[] | select(${SS}) | .run" "$f" | grep -c 'git diff --no-renames --ignore-submodules=none ')
  [ "$v" = 2 ] || say "${v} of the 2 scope diffs pass --ignore-submodules=none"
  [ "$n" -eq 0 ] || { echo "  ${n} rule(s) broken"; return 1; }
}

if out=$(check "$WF" 2>&1); then
  ok "e2e.yml: the reuse is recorded, guarded, carried in run alone and judged again"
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
SC='(.jobs."e2e-scope".steps[] | select(.id == "scope")'
V='(.jobs.e2e.steps[] | select(.name == "The reused run still holds")'
GT='(.jobs.e2e.steps[] | select(.id == "scope")'
plant "a second output for the reuse" "the reuse must travel in run alone" \
  '.jobs."e2e-scope".outputs.reused = "${{ steps.reuse.outputs.reused }}"'
plant "no record of the merge" "printed" \
  '(.jobs."e2e-scope".steps[] | select(.name == "Record the merge this run tests") | .run) = "true"'
plant "labels read without --paginate" "labels (page 2)" \
  "${SC} | .run) |= sub(\"gh api --paginate \"; \"gh api \")"
plant "a failed label read that allows a reuse" "labels (a failed read)" \
  "${SC} | .run) |= sub(\"labels=e2e-full; \"; \"labels=none; \")"
plant "reuse without the full guard" "the step reuse runs on" \
  "${R} | .if) = \"\${{ steps.legs.outputs.run == 'true' }}\""
plant "reuse on every branch" "not a tip" \
  "${R} | .run) |= sub(\"if \\\\[ \\\"\\\\\$TIP\\\" != true \\\\]\"; \"if false\")"
plant "reuse without its tip key" "reads TIP as" "${R} | .env.TIP) = \"true\""
plant "reuse that trusts any answer" "when reuse said" \
  "${R} | .run) |= sub(\" &&\\n *\\\\[\\\\[ \\\\\$pin =~ [^\\n]*\\\\]\\\\]\"; \"\")"
plant "reuse that writes run=false" "can write run=true or run=false" \
  "${R} | .run) |= sub(\"echo \\\"run=reuse:\\\\\$\\\\{pin\\\\}\\\"\"; \"echo run=false\")"
plant "reuse before the legs" "no step reuse after the step legs" \
  '.jobs."e2e-scope".steps |= ([.[] | select(.id == "reuse")] + [.[] | select(.id != "reuse")])'
plant "a gate that takes any reuse answer" "the job e2e passed run='reuse:123'" \
  "${GT} | .run) |= sub(\"if ! \\\\[\\\\[ \\\\\$pin =~ [^\\n]*\\\\]\\\\]; then\"; \"if false; then\")"
plant "a gate that skips on a reuse" "not reuse=${PIN} alone" \
  "${GT} | .run) |= sub(\"echo \\\"reuse=\\\\\$\\\\{pin\\\\}\\\"\"; \"echo skip=true\")"
plant "a judging step that never runs" "the reused run is judged on" "${V} | .if) = \"false\""
plant "a judging step that compares nothing" "passed when reuse named another run" \
  "${V} | .run) |= sub(\"if \\\\[ \\\"\\\\\$got\\\" != \\\"\\\\\$PIN\\\" \\\\]\"; \"if false\")"
plant "a judging step that searches instead of judging the pin" "not reuse ${PIN}" \
  "${V} | .run) |= sub(\"reuse \\\"\\\\\$PIN\\\"\"; \"reuse\")"
plant "Every case passed once also on a reuse" "Every case passed once runs on" \
  "(.jobs.e2e.steps[] | select(.name == \"Every case passed once\") | .if) = \"steps.scope.outputs.skip != 'true'\""
plant "a shallow checkout on a reuse" "fetches depth" \
  "(.jobs.e2e.steps[] | select(.uses == \"*checkout*\") | .with.\"fetch-depth\") = 1"
plant "no checks permission" "cannot read check runs" 'del(.jobs.e2e.permissions.checks)'
plant "continue-on-error on the job e2e" "the job e2e has continue-on-error" '.jobs.e2e."continue-on-error" = true'
plant "continue-on-error on the judging step" "has continue-on-error" "${V} | .\"continue-on-error\") = true"
plant "continue-on-error on the gate step" "has continue-on-error" "${GT} | .\"continue-on-error\") = true"
plant "a scope diff that a config can blind to submodules" "of the 2 scope diffs" \
  "${SC} | .run) |= sub(\"--ignore-submodules=none --name-only\"; \"--name-only\")"

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All E2E reuse checks passed."
