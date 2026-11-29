#!/usr/bin/env bash
# scripts/ci/check-release.sh on planted trees, then on the real one.
#   tag:      a tag that differs from manifest.version fails (the state main
#             was in before the release check: 0.8.2 declared, v1.0.0 pushed);
#             a matching tag passes, lightweight or annotated, major, minor or
#             patch, with no notes page (the notes are the CHANGELOG.md entry,
#             tests/test_release_notes.sh); a missing tag fails.
#   checks:   a run still going, a failed or cancelled run, no ci-ok, or no
#             runs at all fail; the ignored release job itself does not count.
#   declared: a declared X.Y.0 needs no notes page; a manifest with no
#             version, or one not of the form MAJOR.MINOR.PATCH, fails.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
CHECK="${REPO}/scripts/ci/check-release.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }
# expect RC WHAT ARGS...: run the check, compare its exit code (0 or non-0).
expect() {
  local want=$1 what=$2 rc=0
  shift 2
  out=$(bash "$CHECK" "$@" 2>&1) || rc=$?
  if { [ "$want" = 0 ] && [ "$rc" = 0 ]; } || { [ "$want" != 0 ] && [ "$rc" != 0 ]; }; then
    ok "$what"
  else
    bad "$what (exit ${rc}): ${out}"
  fi
}

# cause TEXT: the last refusal names its cause, so an unrelated failure cannot pass.
cause() { grep -qF -- "$1" <<< "$out" || bad "the refusal names its cause ('$1'): ${out}"; }
g() { git -C "$T" -c user.name=t -c user.email=t@example.invalid -c tag.gpgSign=false -c commit.gpgSign=false -c core.hooksPath=/dev/null "$@"; }
config() {
  cat > "${T}/nextflow.config" <<NF
params {
    cyrius_install = null   // tools/cyrius-<version>
    version        = 'not this one'
}
manifest {
    name            = 'OwnGenome'
    nextflowVersion = '!>=25.10.4'
    version         = '$1'
}
NF
}
g init -q
config 0.8.2
g add -A && g commit -qm "feat: the last commit before the cut"
g tag v0.8.2
g commit -q --allow-empty -m "fix: a change after 0.8.2"
g tag v1.0.0

# --- tag ---
expect 1 "tag v1.0.0 on a commit that declares 0.8.2 is refused" --repo "$T" tag v1.0.0
grep -q "does not match the version" <<< "$out" || bad "the mismatch message names the cause: ${out}"
expect 1 "a tag that does not exist is refused" --repo "$T" tag v9.9.9
cause "does not exist"
expect 1 "a tag not of the form vX.Y.Z is refused" --repo "$T" tag 1.0.0
cause "not of the form"

config 1.0.0
g add -A && g commit -qm "chore: declare 1.0.0"
g tag -f v1.0.0 >/dev/null
expect 0 "v1.0.0 with matching manifest.version passes, with no notes page" --repo "$T" tag v1.0.0
g tag -f -a -m "OwnGenome 1.0.0" v1.0.0 >/dev/null
expect 0 "an annotated v1.0.0 tag with matching manifest.version passes" --repo "$T" tag v1.0.0
g tag -a -m "OwnGenome 1.1.0" v1.1.0
expect 1 "an annotated v1.1.0 tag on a commit that declares 1.0.0 is refused" --repo "$T" tag v1.1.0
cause "does not match the version"
g tag -d v1.1.0 >/dev/null
expect 1 "the removed --notes-out option is refused, not ignored" --repo "$T" tag v1.0.0 --notes-out "${T}/body.md"
cause "tag takes one argument"

config 1.0.1
g add -A && g commit -qm "fix: a patch after 1.0.0"
g tag v1.0.1
expect 0 "patch tag v1.0.1 with matching manifest.version passes" --repo "$T" tag v1.0.1

# A same-named branch and tag can select different revisions. Only the tag
# names the build, and the tag must still point there before publishing.
source=$(g rev-parse HEAD)
previous=$(g rev-parse HEAD^)
g branch v1.0.1 "$previous"
expect 0 "the release source resolves the tag in preference to a same-name branch" --repo "$T" tag-sha v1.0.1
[[ "$out" == "$source" ]] || bad "tag-sha gave $out instead of $source"
test "$source" != "$previous" || bad "the branch and tag must differ in this fixture"
expect 1 "newer main cannot attest binaries built from an older tag" \
  --repo "$T" release-source workflow_dispatch refs/heads/main "$source" v1.0.0
cause "GitHub event SHA does not match v1.0.0"
expect 0 "dispatch on the older annotated tag uses that tag's commit" \
  --repo "$T" release-source workflow_dispatch refs/tags/v1.0.0 "$previous" v1.0.0
[[ "$out" == "$previous" ]] || bad "release-source gave $out instead of $previous"
expect 0 "dispatch on main at the tagged commit can attest that commit" \
  --repo "$T" release-source workflow_dispatch refs/heads/main "$source" v1.0.1
expect 0 "a push of the older tag uses that tag's commit" \
  --repo "$T" release-source push refs/tags/v1.0.0 "$previous" v1.0.0
expect 1 "a tag dispatch naming another tag is refused" \
  --repo "$T" release-source workflow_dispatch refs/tags/v1.0.1 "$previous" v1.0.0
cause "dispatch the release workflow from refs/tags/v1.0.0"
bare="$T/remote.git"
git init -q --bare "$bare"
g remote add origin "$bare"
g push -q origin refs/tags/v1.0.1
expect 0 "the original remote release tag is accepted" --repo "$T" remote-tag v1.0.1 "$source"
g tag -a -m "Annotated tag fixture" v1.0.2 "$previous"
g push -q origin refs/tags/v1.0.2
expect 0 "an annotated remote tag is checked against its peeled commit" --repo "$T" remote-tag v1.0.2 "$previous"
expect 1 "a remote ref to a different commit is refused" --repo "$T" remote-tag v1.0.1 "$previous"
cause "no longer points to the built commit"
expect 1 "a missing remote tag is refused" --repo "$T" remote-tag v1.0.3 "$source"
cause "could not read refs/tags/v1.0.3 from origin"
printf '%s\n' "$source" > "$T/build-sha.txt"
expect 0 "a binary artifact from the selected commit passes" source "$source" "$T/build-sha.txt"
expect 1 "a binary artifact from another commit is refused" source "$previous" "$T/build-sha.txt"
cause "release artifact source revision does not match"
expect 1 "a binary artifact without a source revision is refused" source "$source" "$T/no-build-sha.txt"
cause "release artifact source revision does not match"

# --- checks ---
tab=$'\t'
runs() { printf '%s\n' "$@" > "${T}/runs.tsv"; }
runs "ci-ok${tab}completed${tab}success" "shellcheck${tab}completed${tab}success" "deploy${tab}completed${tab}skipped" \
     "create-release${tab}in_progress${tab}"
expect 0 "all checks green, the release job itself left out" checks "${T}/runs.tsv" --ignore create-release
expect 1 "the release job counts when it is not left out" checks "${T}/runs.tsv"
cause "NOT FINISHED: create-release"
runs "ci-ok${tab}completed${tab}success" "nextflow (pinned)${tab}in_progress${tab}"
expect 1 "a check still running is refused" checks "${T}/runs.tsv"
cause "NOT FINISHED"
runs "ci-ok${tab}completed${tab}success" "unit-tests${tab}completed${tab}failure"
expect 1 "a failed check is refused" checks "${T}/runs.tsv"
cause "NOT GREEN: unit-tests"
runs "ci-ok${tab}completed${tab}success" "e2e${tab}completed${tab}cancelled"
expect 1 "a cancelled check is refused" checks "${T}/runs.tsv"
cause "NOT GREEN: e2e"
runs "shellcheck${tab}completed${tab}success"
expect 1 "no ci-ok among the checks is refused" checks "${T}/runs.tsv"
cause "ci-ok did not succeed"
runs "ci-ok${tab}completed${tab}failure"
expect 1 "a failed ci-ok is refused" checks "${T}/runs.tsv"
cause "ci-ok did not succeed"
: > "${T}/runs.tsv"
expect 1 "a commit with no check runs is refused" checks "${T}/runs.tsv"
cause "no check runs"

# The deploy and ci-ok rows were recorded from 6924c625 on GeiserX/OwnGenome.
# The workflow list includes a stand-in for the currently running publisher.
(
  fixture="$REPO/tests/fixtures/release-check-runs.json"
  export CHECK_REPLAY="$T/check-replay.json"
  cp "$fixture" "$CHECK_REPLAY"
  mkdir -p "$T/check-api"
  cat > "$T/check-api/gh" <<'GH'
#!/usr/bin/env bash
set -euo pipefail
case "$*" in
  *'/check-runs?filter=all&per_page=100'*) jq '.checks' "$CHECK_REPLAY" ;;
  *'/actions/runs?head_sha='*'&per_page=100') jq '.workflows' "$CHECK_REPLAY" ;;
  *) exit 23 ;;
esac
GH
  chmod +x "$T/check-api/gh"
  replay_checks() { PATH="$T/check-api:$PATH" expect "$@"; }
  sha=$(jq -r '.checks[0].check_runs[0].head_sha' "$fixture")
  current=42280000020
  # Replay the old publisher's TSV filter before asserting the new behavior.
  jq -r '.checks[0].check_runs[] | [.name,.status,.conclusion]|@tsv' "$fixture" > "$T/stale.tsv"
  expect 1 "the old check selection rejects the recorded stale deploy failure" checks "$T/stale.tsv"
  cause "NOT GREEN: deploy (failure)"
  replay_checks 0 "a newer successful deploy supersedes the recorded failure in its workflow" checks-fetch "$sha" test/repo "$current"
  jq '(.checks[0].check_runs[]|select(.id==128070793727)|.conclusion)="failure"' \
     "$fixture" > "$CHECK_REPLAY"
  replay_checks 1 "the newest deploy failure is still refused" checks-fetch "$sha" test/repo "$current"
  cause "NOT GREEN: deploy (failure)"
  jq '(.workflows[0].workflow_runs[]|select(.id==42268006641)|.workflow_id)=123456' \
     "$fixture" > "$CHECK_REPLAY"
  replay_checks 1 "a same-named check in another workflow still counts" checks-fetch "$sha" test/repo "$current"
  cause "NOT GREEN: deploy (failure)"
  jq '(.checks[0].check_runs[]|select(.id==128070793727)) |=
    (.status="in_progress"|.conclusion=null)' "$fixture" > "$CHECK_REPLAY"
  replay_checks 1 "a newly running check takes precedence over older results" checks-fetch "$sha" test/repo "$current"
  cause "NOT FINISHED: deploy"
  jq '(.workflows[0].workflow_runs[]|select(.id==42268006641)) |=
    (.workflow_id=777|.path=".github/workflows/publish-release.yml")
    | (.checks[0].check_runs[]|select(.id==128065506213)|.name)="validate"' \
    "$fixture" > "$CHECK_REPLAY"
  replay_checks 0 "an earlier failed publication cannot block the current publisher before its own validation" checks-fetch "$sha" test/repo "$current"
  jq '(.workflows[0].workflow_runs[]|select(.id==42268006641)) |=
    (.id=42280000021|.workflow_id=777|.path=".github/workflows/publish-release.yml")
    | (.checks[0].check_runs[]|select(.id==128065506213)|.name)="validate"' \
    "$fixture" > "$CHECK_REPLAY"
  replay_checks 1 "a newer publication failure is still refused" checks-fetch "$sha" test/repo "$current"
  cause "NOT GREEN: validate (failure)"
  jq '.checks[0].total_count+=1' "$fixture" > "$CHECK_REPLAY"
  replay_checks 1 "incomplete check pagination is refused" checks-fetch "$sha" test/repo "$current"
  cause "incomplete or repeated API entries"
  [ "$fails" -eq 0 ]
) || bad "latest release checks"

# --- exact-commit HG002 accuracy ---
sha=$(g rev-parse HEAD)
old_sha=$(g rev-parse HEAD^)
accuracy_run() {
  jq -nc --arg sha "$1" --arg state "$2" --arg branch "${3:-main}" --argjson number "${4:-1}" '
    {id: $number, run_number: $number, head_sha: $sha, head_branch: $branch,
     event: "workflow_dispatch", path: ".github/workflows/hg002-accuracy.yml",
       status: "completed", conclusion: $state}'
}
accuracy_runs() {
  jq -s '{workflow_runs: .}' > "$T/accuracy.json"
}
accuracy_runs </dev/null
expect 1 "a release with green ci-ok and no HG002 result is refused" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
accuracy_run "$old_sha" success | accuracy_runs
expect 1 "a green HG002 result for the previous commit is refused" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
accuracy_run "$sha" success topic | accuracy_runs
expect 1 "a green HG002 result run off main is refused" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
accuracy_run "$sha" success | jq '.event = "push"' | accuracy_runs
expect 1 "a green HG002 result from an event other than dispatch is refused" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
{ accuracy_run "$sha" success
  accuracy_run "$sha" success main 2 | jq '.status = "queued" | .conclusion = null'
} | accuracy_runs
expect 1 "a queued retry for the same commit takes precedence over a passing result" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "HG002 Accuracy run 2 did not succeed"
accuracy_run "$sha" success | jq '.path = ".github/workflows/another.yml"' | accuracy_runs
expect 1 "a successful result from another workflow is refused" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
jq -nc --arg sha "$sha" '{source_revision: $sha, result: "pass", workflow_runs: []}' > "$T/accuracy.json"
expect 1 "a relabelled result without an Actions run is refused" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
for result in failure cancelled skipped neutral; do
  { accuracy_run "$sha" success; accuracy_run "$sha" "$result" main 2; } | accuracy_runs
  expect 1 "the latest HG002 result of $result blocks release" accuracy "$sha" "$T/accuracy.json" v1.0.0
  cause "HG002 Accuracy run 2 did not succeed"
done
accuracy_run "$sha" success | accuracy_runs
expect 0 "a passing HG002 result for the tagged commit is accepted" accuracy "$sha" "$T/accuracy.json" v1.0.0

accuracy_run "$sha" success v1.0.0 | jq '.path += "@refs/tags/v1.0.0"' | accuracy_runs
expect 0 "a fresh dispatch on the exact older release tag is eligible" accuracy "$sha" "$T/accuracy.json" v1.0.0
accuracy_run "$sha" success v1.0.0 | jq '.path += "@refs/tags/v1.0.0" | .head_branch = null' | accuracy_runs
expect 0 "an explicitly qualified tag path can identify a tag run" accuracy "$sha" "$T/accuracy.json" v1.0.0
accuracy_run "$old_sha" success v1.0.0 | accuracy_runs
expect 1 "the release tag name cannot make a different commit eligible" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
accuracy_run "$sha" success v1.0.1 | accuracy_runs
expect 1 "a dispatch from another release tag is ineligible" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"
accuracy_run "$sha" success v1.0.0 | jq '.path += "@refs/heads/v1.0.0"' | accuracy_runs
expect 1 "an explicitly named branch is ineligible for a tag retry" accuracy "$sha" "$T/accuracy.json" v1.0.0
cause "no HG002 Accuracy run for the tagged commit"

g update-ref refs/remotes/origin/main "$sha"
expect 0 "an accuracy dispatch from main is accepted" --repo "$T" accuracy-source refs/heads/main "$sha" false
g checkout -q --detach "$old_sha"
expect 0 "an older protected annotated tag on main can run accuracy" \
  --repo "$T" accuracy-source refs/tags/v1.0.0 "$old_sha" true
expect 1 "an unprotected tag cannot run accuracy" \
  --repo "$T" accuracy-source refs/tags/v1.0.0 "$old_sha" false
cause "accuracy dispatch requires a protected release tag"
expect 1 "a tag dispatch whose checkout differs from its event SHA is refused" \
  --repo "$T" accuracy-source refs/tags/v1.0.0 "$sha" true
cause "accuracy checkout does not match the event SHA"
expect 1 "a tag dispatch whose peeled commit differs from its event SHA is refused" \
  --repo "$T" accuracy-source refs/tags/v1.0.1 "$old_sha" true
cause "accuracy dispatch must match the peeled tag commit"
g commit -q --allow-empty -m "test: off-main tag fixture"
off_main=$(g rev-parse HEAD)
g tag v1.0.3 "$off_main"
expect 1 "an off-main protected tag is refused" \
  --repo "$T" accuracy-source refs/tags/v1.0.3 "$off_main" true
cause "accuracy dispatch commit is not on main"
expect 1 "an arbitrary branch cannot run the release benchmark" \
  --repo "$T" accuracy-source refs/heads/topic "$off_main" true
cause "dispatch HG002 Accuracy from main or the release tag"

# The stub models gh returning page data and then failing after an earlier
# page succeeded. It also lets us test complete and truncated pagination.
mkdir "$T/mock-bin"
cat > "$T/mock-bin/gh" <<'MOCK'
#!/usr/bin/env bash
cat "$HG002_PAGES"
exit "$GH_PAGE_EXIT"
MOCK
chmod +x "$T/mock-bin/gh"
accuracy_run "$sha" success | jq '
  . as $run | [range(1; 102) as $i | $run | .id = $i | .run_number = $i] as $runs
  | [{total_count: 101, workflow_runs: $runs[:100]}, {total_count: 101, workflow_runs: $runs[100:]}]
' > "$T/complete-pages.json"
(
  export PATH="$T/mock-bin:$PATH" GH_PAGE_EXIT=0 HG002_PAGES="$T/complete-pages.json"
  expect 0 "the complete workflow run pages select the newest result" accuracy-fetch "$sha" test/repo v1.0.0
  [[ "$out" == 101 ]] || bad "accuracy-fetch selected run $out instead of 101"

  export HG002_PAGES="$T/partial-pages.json"
  jq '.[0:1]' "$T/complete-pages.json" > "$HG002_PAGES"
  export GH_PAGE_EXIT=1
  expect 1 "an API error after a successful page blocks release" accuracy-fetch "$sha" test/repo v1.0.0
  cause "could not fetch all HG002 Accuracy workflow run pages"
  export GH_PAGE_EXIT=0
  expect 1 "a truncated list of pages blocks release even with exit zero" accuracy-fetch "$sha" test/repo v1.0.0
  cause "workflow run pages are incomplete or malformed"

  jq '.[1].workflow_runs = null' "$T/complete-pages.json" > "$HG002_PAGES"
  expect 1 "a malformed later API page blocks release" accuracy-fetch "$sha" test/repo v1.0.0
  cause "workflow run pages are incomplete or malformed"

  jq '.[1].workflow_runs[0].id = .[0].workflow_runs[0].id' "$T/complete-pages.json" > "$HG002_PAGES"
  expect 1 "a repeated run in the API pages cannot fill a missing entry" accuracy-fetch "$sha" test/repo v1.0.0
  cause "workflow run pages are incomplete or malformed"
  [ "$fails" -eq 0 ]
) || bad "paginated workflow runs"

# hap.py summary.csv has QUERY.TOTAL, QUERY.FP and QUERY.UNK, but no QUERY.TP.
cat > "$T/chr20-summary.csv" <<'CSV'
Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK
INDEL,ALL,1,0,1,0,0
INDEL,PASS,137,3,215,5,66
SNP,PASS,798,0,862,0,64
CSV
# A planted floor table keeps these parser tests independent of the measured
# release floors. Missing calibration is refused even for a valid summary.
mkdir -p "$T/score-tree/scripts/ci"
score_check="$T/score-tree/scripts/ci/hg002-release-evidence.sh"
cp "$REPO/scripts/ci/hg002-release-evidence.sh" "$score_check"
if scores=$(bash "$score_check" scores "$T/chr20-summary.csv" 2>&1); then
  bad "a full-chr20 release score passed before calibration"
elif grep -qF 'full-chr20 comparison floors have not been calibrated' <<< "$scores"; then
  ok "a full-chr20 release score requires committed calibration floors"
else
  bad "missing calibration failed for an unexpected reason: $scores"
fi
printf 'class\tprecision\trecall\tf1\nSNP\t0.993773\t0.993734\t0.997496\nINDEL\t0.935064\t0.942857\t0.958934\n' \
  > "$T/score-tree/scripts/ci/hg002-accuracy-chr20.tsv"
if scores=$(bash "$score_check" scores "$T/chr20-summary.csv") \
    && grep -qxF $'chr20\tINDEL\t137\t144\t3\t5\t0.966442953\t0.978571429\t0.972469376' <<< "$scores" \
    && grep -qxF $'chr20\tSNP\t798\t798\t0\t0\t1.000000000\t1.000000000\t1.000000000' <<< "$scores"; then
  ok "hap.py summary counts distinguish matches from unknown query calls"
else
  bad "hap.py summary counts: $scores"
fi

cat > "$T/chr20-low.csv" <<'CSV'
Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK
SNP,PASS,798,20,862,0,64
INDEL,PASS,137,3,215,5,66
CSV
if scores=$(bash "$score_check" scores "$T/chr20-low.csv" 2>&1); then
  bad "below-floor SNP scores passed with positive true positives: $scores"
elif grep -qF 'SNP recall 0.975550122 is below the chr20 floor 0.993734' <<< "$scores"; then
  ok "one variant class below its chr20 floor blocks the result despite positive true positives"
else
  bad "below-floor scores failed for an unexpected reason: $scores"
fi

# Candidate code runs before the workflow can request publishing permissions.
workflow="$REPO/.github/workflows/publish-release.yml"
validation=$(sed -n '/^  validate:/,/^  create-release:/p' "$workflow")
publisher=$(sed -n '/^  create-release:/,$p' "$workflow")
if grep -qF 'contents: read' <<< "$validation" \
    && ! grep -qF ': write' <<< "$validation" \
    && grep -qF 'needs: [resolve, validate]' <<< "$publisher" \
    && grep -qF "needs.validate.result == 'success'" <<< "$publisher" \
    && ! grep -Eq 'actions/checkout|scripts/ci/|full-accuracy' <<< "$publisher"; then
  ok "read-only validation gates a publisher that does not run candidate code"
else
  bad "release workflow must validate read-only before the publisher"
fi

# --- declared ---
D="${T}/declared"
mkdir -p "$D"
cat > "${D}/nextflow.config" <<'NF'
manifest {
    version = '1.0.0'
}
NF
expect 0 "declared 1.0.0 with no notes page passes" --repo "$D" declared
sed -i.bak "s/'1.0.0'/'1.0'/" "${D}/nextflow.config"
expect 1 "a declared version not of the form MAJOR.MINOR.PATCH is refused" --repo "$D" declared
cause "which is not MAJOR.MINOR.PATCH"
printf 'manifest {\n    name = "x"\n}\n' > "${D}/nextflow.config"
expect 1 "a manifest with no version is refused" --repo "$D" declared
cause "declares no version"

# --- the real tree ---
expect 0 "the real tree: the declared version" declared
echo "$out"

[ "$fails" -eq 0 ] || { echo "${fails} release check case(s) failed"; exit 1; }
echo "All release check cases passed"
