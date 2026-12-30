#!/usr/bin/env bash
# scripts/ci/check-release.sh on planted trees, then on the real one.
#   tag:      a tag that differs from manifest.version fails (the state main
#             was in before the release check: 0.8.2 declared, v1.0.0 pushed);
#             a matching tag passes, lightweight or annotated, major, minor or
#             patch, with no notes page (the notes are the CHANGELOG.md entry,
#             tests/test_release_notes.sh); a missing tag fails; a tag whose
#             tree still holds a changelog.d/ fragment fails.
#   checks:   only the latest main push and attempt for each required
#             workflow can satisfy the release's required jobs; for E2E,
#             which runs on no main push, only the newest full dispatch at
#             the tagged commit on main or on the tag.
#   declared: a declared X.Y.0 needs no notes page; a manifest with no
#             version, or one not of the form MAJOR.MINOR.PATCH, fails.
#   bin/og:   under tag and declared, its "# og release:" line must name the
#             same version; an old line, no line or two lines fail.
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
    nextflowVersion = '!>=26.10.0'
    version         = '$1'
}
NF
  mkdir -p "${T}/bin"
  printf '#!/bin/sh\n# og release: %s\n' "${2:-$1}" > "${T}/bin/og"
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
cp "${T}/bin/og" "${T}/og.keep"
old_line() { printf '#!/bin/sh\n# og release: 0.8.2\n'; }
no_line() { printf '#!/bin/sh\n'; }
two_lines() { cat "${T}/og.keep"; echo '# og release: 1.0.0'; }
empty_line() { printf '#!/bin/sh\n# og release: \n'; }
second_empty() { cat "${T}/og.keep"; echo '# og release: '; }
for c in "old_line|says '# og release: 0.8.2', and manifest.version is 1.0.0" "no_line|has no '# og release:' line" "two_lines|more than one '# og release:' line" \
  "empty_line|says '# og release: ', and manifest.version is 1.0.0" "second_empty|more than one '# og release:' line"; do
  "${c%%|*}" > "${T}/bin/og"
  expect 1 "declared refuses bin/og with ${c%%|*}" --repo "$T" declared
  cause "${c#*|}"
  g commit -qm "chore: bin/og with ${c%%|*}" bin/og && g tag -f v1.0.0 >/dev/null
  expect 1 "tag refuses bin/og with ${c%%|*}" --repo "$T" tag v1.0.0
  cause "${c#*|}"
done
g rm -q bin/og && g commit -qm "chore: no bin/og" && g tag -f v1.0.0 >/dev/null
expect 1 "tag refuses a tree without bin/og" --repo "$T" tag v1.0.0
cause "v1.0.0 has no bin/og"
mkdir -p "${T}/bin" && cp "${T}/og.keep" "${T}/bin/og" && rm "${T}/og.keep"
expect 0 "declared passes when bin/og names manifest.version" --repo "$T" declared
g add bin/og && g commit -qm "chore: bin/og names 1.0.0" && g tag -f v1.0.0 >/dev/null
expect 0 "tag passes when bin/og names manifest.version" --repo "$T" tag v1.0.0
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

# --- required release jobs ---
# The GitHub Actions run and attempt-job pages were recorded from a main push
# to GeiserX/OwnGenome at 106cd6c65325639d2fdfd6c656e32247a4c00ea0. Its E2E
# run is relabelled a workflow_dispatch on main (run_number added): E2E runs
# on no main push, and a release takes it from a dispatch at the commit.
fixture="$REPO/tests/fixtures/release-check-runs.json"
check_replay="$T/check-replay.json"
cp "$fixture" "$check_replay"
mkdir -p "$T/check-api"
cat > "$T/check-api/gh" <<'GH'
#!/usr/bin/env bash
set -euo pipefail
[ "$#" -eq 4 ] && [ "$1 $2 $3" = "api --paginate --slurp" ] || exit 23
workflow='^repos/test/repo/actions/workflows/([^/]+)/runs\?(branch=main&event=push|event=workflow_dispatch)&head_sha=([0-9a-f]{40})&per_page=100$'
jobs='^repos/test/repo/actions/runs/([0-9]+)/attempts/([0-9]+)/jobs\?per_page=100$'
if [[ "$4" =~ /hg002-accuracy[.]yml/runs[?] ]]; then
  cat "$HG002_PAGES"
elif [[ "$4" =~ $workflow ]]; then
  jq -e --arg wf "${BASH_REMATCH[1]}" '.runs[$wf]' "$CHECK_REPLAY"
elif [[ "$4" =~ $jobs ]]; then
  jq --arg id "${BASH_REMATCH[1]}" --arg attempt "${BASH_REMATCH[2]}" \
    '.jobs[$id][$attempt] // [{total_count:0,jobs:[]}]' "$CHECK_REPLAY"
else
  exit 23
fi
GH
chmod +x "$T/check-api/gh"
check_api_path="$T/check-api:$PATH"
measure_path="$T/measure-bin:$PATH" # the stubbed HG002 evidence run, further down
release_sha=$(jq -r '.runs["guard.yml"][0].workflow_runs[0].head_sha' "$fixture")
guard_id=$(jq -r '.runs["guard.yml"][0].workflow_runs[0].id' "$fixture")
lint_id=$(jq -r '.runs["lint.yml"][0].workflow_runs[0].id' "$fixture")
e2e_id=$(jq -r '.runs["e2e.yml"][0].workflow_runs[0].id' "$fixture")
replay_checks() { CHECK_REPLAY="$check_replay" PATH="$check_api_path" expect "$@" checks-fetch "$release_sha" test/repo v1.0.0; }
replay_checks 0 "recorded successful main pushes satisfy every required release job"

for state in queued failure; do
  jq --arg state "$state" '.runs["guard.yml"][0] |= (
    .workflow_runs += [(.workflow_runs[0] | .id+=1 |
      if $state=="queued" then .status="queued" | .conclusion=null else .conclusion="failure" end)]
    | .total_count+=1
  )' "$fixture" > "$check_replay"
  replay_checks 1 "a newer Guard push with no jobs and state $state supersedes the old success"
  cause "guard.yml main push run $((guard_id + 1)) attempt 1 did not succeed"
done

for event in workflow_dispatch pull_request; do
  # The extra green run has its own successful job on the exact SHA.
  jq --arg event "$event" --arg id "$guard_id" '
    . as $baseline | ($id|tonumber|.+1) as $new
    | .runs["guard.yml"][0] |= (.workflow_runs += [(.workflow_runs[0] | .id=$new | .event=$event)]
        | .total_count+=1)
    | .jobs[$new|tostring] = ($baseline.jobs[$id] | (.[].[].jobs[]) |= (.run_id=$new | .id+=1000))
  ' "$fixture" > "$check_replay"
  replay_checks 0 "a newer successful $event leaves the green main push eligible"
  jq '.runs["guard.yml"][0].workflow_runs[0].conclusion="failure"' "$check_replay" > "$T/failed-push.json"
  mv "$T/failed-push.json" "$check_replay"
  replay_checks 1 "a newer successful $event cannot substitute for a failed push"
  cause "guard.yml main push run $guard_id attempt 1 did not succeed"
done

jq '.runs["guard.yml"][0] |= (.workflow_runs +=
  [(.workflow_runs[0] | .id+=1 | .head_sha=("a"*40) | .conclusion="failure")] | .total_count+=1
)' "$fixture" > "$check_replay"
replay_checks 0 "a newer failed push on another commit does not affect the tagged SHA"

jq '.runs["guard.yml"][0].workflow_runs[0].run_attempt=2' "$fixture" > "$check_replay"
replay_checks 1 "job success from a first attempt cannot fill an empty second attempt"
cause "guard.yml run $guard_id attempt 2 requires exactly one successful job 'ci-ok'"
jq --arg id "$guard_id" '
  .jobs[$id]["2"] = (.jobs[$id]["1"] | (.[].jobs[]) |= (.id+=1000 | .run_attempt=2))
' "$check_replay" > "$T/second-attempt.json"
cp "$T/second-attempt.json" "$check_replay"
replay_checks 0 "a successful latest attempt with its required job passes"
[[ "$out" == *"guard.yml main push run $guard_id attempt 2 passed"* ]] \
  || bad "the selected Guard run did not report attempt 2: $out"
jq '.runs["guard.yml"][0].workflow_runs[0].conclusion="failure"' \
  "$T/second-attempt.json" > "$check_replay"
replay_checks 1 "a failed latest attempt supersedes an earlier successful attempt"
cause "guard.yml main push run $guard_id attempt 2 did not succeed"
jq --arg id "$guard_id" '.jobs[$id]["2"] = .jobs[$id]["1"]' "$T/second-attempt.json" > "$check_replay"
replay_checks 1 "the jobs response must belong to the requested attempt"
cause "guard.yml run $guard_id returned jobs from outside attempt 2"

jq --arg id "$lint_id" '.jobs[$id]["1"][0] |=
  (.jobs |= map(select(.name!="actionlint")) | .total_count=(.jobs|length))
' "$fixture" > "$check_replay"
replay_checks 1 "a successful Lint run with a required job missing is refused"
cause "lint.yml run $lint_id attempt 1 requires exactly one successful job 'actionlint'"
jq --arg id "$lint_id" '(.jobs[$id]["1"][0].jobs[] | select(.name=="actionlint")).conclusion="skipped"' \
  "$fixture" > "$check_replay"
replay_checks 1 "a required job that skipped is refused"
cause "lint.yml run $lint_id attempt 1 requires exactly one successful job 'actionlint'"
jq '.runs["personal-data.yml"][0] = {total_count:0,workflow_runs:[]}' "$fixture" > "$check_replay"
replay_checks 1 "every required workflow must have a main push run"
cause "personal-data.yml has no main push run"
jq --arg id "$guard_id" '.jobs[$id]["1"][0].total_count+=1' "$fixture" > "$check_replay"
replay_checks 1 "an incomplete jobs response cannot establish a pass"
cause "incomplete or malformed API pages"

# With no eligible push or aggregate, an applicable integration check cannot
# be inferred from other successful jobs or a manual dispatch.
# (E2E runs on no main push: its evidence is checked further down.)
aggregates=('docs.yml|build (strict)')
for entry in "${aggregates[@]}"; do
  IFS='|' read -r wf name <<< "$entry"
  id=$(jq -r --arg wf "$wf" '.runs[$wf][0].workflow_runs[0].id' "$fixture")
  for state in queued failure absent; do
    jq --arg wf "$wf" --arg state "$state" '
      .runs[$wf][0] |= if $state == "absent" then {total_count:0,workflow_runs:[]}
        else .workflow_runs[0] |= (.status=(if $state=="queued" then "queued" else "completed" end)
          | .conclusion=(if $state=="queued" then null else "failure" end)) end
    ' "$fixture" > "$check_replay"
    replay_checks 1 "$wf with $state push evidence blocks publication"
    if [ "$state" = absent ]; then cause "$wf has no main push run"; else cause "$wf main push run $id attempt 1 did not succeed"; fi
  done
  jq --arg id "$id" --arg name "$name" '
    .jobs[$id]["1"][0] |= (.jobs |= map(select(.name != $name)) | .total_count = (.jobs|length))
  ' "$fixture" > "$check_replay"
  replay_checks 1 "$wf without its aggregate job is refused despite workflow success"
  cause "requires exactly one successful job '$name'"
done
cp "$fixture" "$check_replay"

# --- E2E: a full dispatch at the tagged commit ---
# A push to main starts no E2E run. The evidence is the newest e2e.yml
# dispatch at the commit, on main (while main pointed there) or on the
# release tag (after main moved on), with e2e, e2e base and every shard of a
# full run successful.
# e2e_runs FILTER: the fixture with FILTER applied to the E2E run page.
e2e_runs() { jq --arg id "$e2e_id" ".runs[\"e2e.yml\"][0] |= ($1)" "$fixture" > "$check_replay"; }
# e2e_jobs FILTER: the fixture with FILTER applied to the E2E run's jobs.
e2e_jobs() { jq --arg id "$e2e_id" ".jobs[\$id][\"1\"][0] |= ($1)" "$fixture" > "$check_replay"; }
replay_checks 0 "a full E2E run dispatched on main at the tagged commit is accepted"
[[ "$out" == *"e2e.yml dispatch run $e2e_id attempt 1 passed"* ]] || bad "E2E evidence did not come from the dispatch: $out"
e2e_runs '.workflow_runs[0] |= (.head_branch = "v1.0.0" | .path += "@refs/tags/v1.0.0")'
replay_checks 0 "a full E2E run dispatched on the tag after main moved on is accepted"
e2e_runs '.workflow_runs[0] |= (.head_branch = "v1.0.0")'
replay_checks 0 "a tag dispatch reported with the bare workflow path is accepted"
e2e_runs '.workflow_runs[0] |= (.head_branch = null | .path += "@refs/tags/v1.0.0")'
replay_checks 0 "a tag dispatch named only by its qualified path is accepted"
# A commit inside a rebased batch gets no push of its own: no main push run
# of any workflow, and no E2E dispatch either.
jq '.runs |= map_values(.[0] = {total_count: 0, workflow_runs: []})' "$fixture" > "$check_replay"
replay_checks 1 "a commit no push reached is refused"
cause "has no main push run"
e2e_runs '{total_count: 0, workflow_runs: []}'
replay_checks 1 "a commit with no E2E dispatch is refused"
cause "no e2e.yml dispatch run for the tagged commit"
e2e_runs '.workflow_runs[0].event = "push"'
replay_checks 1 "an old main push E2E run is no release evidence"
cause "no e2e.yml dispatch run for the tagged commit"
e2e_runs '.workflow_runs[0].event = "schedule"'
replay_checks 1 "a scheduled E2E run is no release evidence"
cause "no e2e.yml dispatch run for the tagged commit"
e2e_runs '.workflow_runs[0] |= (.head_branch = "topic" | .path += "@refs/heads/topic")'
replay_checks 1 "an E2E run dispatched on another branch is refused"
cause "no e2e.yml dispatch run for the tagged commit"
e2e_runs '.workflow_runs[0] |= (.head_branch = "v1.0.1" | .path += "@refs/tags/v1.0.1")'
replay_checks 1 "an E2E run dispatched on another release tag is refused"
cause "no e2e.yml dispatch run for the tagged commit"
e2e_runs '.workflow_runs[0].head_sha = ("b" * 40)'
replay_checks 1 "an E2E dispatch at another commit is refused"
e2e_runs '.workflow_runs[0].path = ".github/workflows/hg002-accuracy.yml"'
replay_checks 1 "a dispatch of another workflow is no E2E evidence"
cause "no e2e.yml dispatch run for the tagged commit"
e2e_runs '.workflow_runs[0].conclusion = "failure"'
replay_checks 1 "a failed E2E dispatch is refused"
cause "e2e.yml dispatch run $e2e_id did not succeed"
for state in queued failure; do
  e2e_runs '.workflow_runs += [(.workflow_runs[0] | .id += 7 | .run_number += 1
    | if "'"$state"'" == "queued" then .status = "queued" | .conclusion = null else .conclusion = "failure" end)]
    | .total_count += 1'
  replay_checks 1 "a newer $state E2E dispatch at the commit supersedes the green one"
  cause "e2e.yml dispatch run $((e2e_id + 7)) did not succeed"
done
e2e_runs '.workflow_runs += [(.workflow_runs[0] | .id += 7 | .run_number += 1 | .event = "pull_request"
    | .conclusion = "failure")] | .total_count += 1'
replay_checks 0 "a newer red run of another event leaves the green dispatch eligible"
# A scoped run: a traced dispatch is one serial shard, so shards 2 to 6
# never ran; GitHub still calls the run a success.
e2e_jobs '.jobs |= map(select(.name | test("^e2e shard [2-6]$") | not)) | .total_count = (.jobs | length)'
replay_checks 1 "an E2E run without every shard leg is refused"
cause "requires exactly one successful job 'e2e shard 2'"
e2e_jobs '(.jobs[] | select(.name == "e2e shard 4")).conclusion = "failure"'
replay_checks 1 "an E2E run with a failed shard is refused"
cause "requires exactly one successful job 'e2e shard 4'"
e2e_jobs '(.jobs[] | select(.name == "e2e base")).conclusion = "skipped"'
replay_checks 1 "an E2E run whose base leg skipped is refused"
cause "requires exactly one successful job 'e2e base'"
e2e_jobs '(.jobs[] | select(.name == "e2e")).conclusion = "skipped"'
replay_checks 1 "an E2E run whose gate skipped is refused"
cause "requires exactly one successful job 'e2e'"
e2e_jobs '.jobs += [(.jobs[] | select(.name == "e2e shard 3") | .id += 99)] | .total_count += 1'
replay_checks 1 "an E2E run with a shard listed twice is refused"
cause "requires exactly one successful job 'e2e shard 3'"
e2e_jobs '.jobs[0].run_id += 1'
replay_checks 1 "E2E jobs from another run are refused"
cause "e2e.yml run $e2e_id returned jobs from outside attempt 1"
# Only a full untraced E2E dispatch is evidence: a later dispatch of another
# job of e2e.yml, or a traced one, at the same commit does not hide it. Its
# run name (e2e.yml run-name) tells them apart.
for title in "E2E dispatch job=prs-memory trace=false" "E2E dispatch job=build-fixture trace=false" \
    "E2E dispatch job=settle-doubts trace=false" "E2E dispatch job=e2e trace=true"; do
  e2e_runs '.workflow_runs += [(.workflow_runs[0] | .id += 7 | .run_number += 1
    | .display_title = "'"$title"'" | .conclusion = "failure")] | .total_count += 1'
  replay_checks 0 "a newer dispatch '$title' leaves the full E2E dispatch eligible"
  [[ "$out" == *"e2e.yml dispatch run $e2e_id attempt 1 passed"* ]] || bad "'$title' replaced the full dispatch: $out"
done
e2e_runs '.workflow_runs[0].display_title = "E2E dispatch job=e2e trace=true"'
replay_checks 1 "a traced E2E dispatch alone is no release evidence"
cause "no e2e.yml dispatch run for the tagged commit"
e2e_runs '.workflow_runs[0] |= del(.display_title)'
replay_checks 1 "an E2E dispatch without the full-run name is no release evidence"
cause "no e2e.yml dispatch run for the tagged commit"
# A re-run of every job is a new attempt, and the evidence is that attempt.
# A "Re-run failed jobs" attempt lists the jobs it did not re-run under the
# older attempt, so it is refused.
jq --arg id "$e2e_id" '.runs["e2e.yml"][0].workflow_runs[0].run_attempt = 2
  | .jobs[$id]["2"] = (.jobs[$id]["1"] | map(.jobs |= map(.run_attempt = 2)))' "$fixture" > "$check_replay"
replay_checks 0 "a full re-run of the E2E dispatch is accepted as its new attempt"
[[ "$out" == *"e2e.yml dispatch run $e2e_id attempt 2 passed"* ]] || bad "the E2E re-run was not read at attempt 2: $out"
jq --arg id "$e2e_id" '.runs["e2e.yml"][0].workflow_runs[0].run_attempt = 2
  | .jobs[$id]["2"] = (.jobs[$id]["1"] | map(.jobs |= map(if .name == "e2e shard 2" or .name == "e2e" then .run_attempt = 2 else . end)))' \
  "$fixture" > "$check_replay"
replay_checks 1 "a re-run of failed E2E jobs only is refused"
cause "e2e.yml run $e2e_id returned jobs from outside attempt 2"
# Two runs with one run number make "newest" ambiguous.
e2e_runs '.workflow_runs += [(.workflow_runs[0] | .id += 7)] | .total_count += 1'
replay_checks 1 "E2E runs sharing a run number are refused"
cause "e2e.yml returned malformed workflow runs"
# The run name the release looks for is the run-name e2e.yml gives a
# dispatch of job e2e without trace, and the publisher looks for the same.
run_name=$(yq -er '."run-name"' "$REPO/.github/workflows/e2e.yml")
title=$(sed -n "s/^E2E_DISPATCH_TITLE='\(.*\)'\$/\1/p" "$REPO/scripts/ci/check-release.sh")
fmt=$(sed -n "s/.*format('\([^']*\)', inputs\.job, inputs\.trace).*/\1/p" <<< "$run_name")
want=${fmt/\{0\}/e2e}; want=${want/\{1\}/false}
if [ -n "$title" ] && [ "$want" = "$title" ] \
    && [[ "$run_name" == "\${{ github.event_name == 'workflow_dispatch' && format("* ]] \
    && grep -qF "title='$title'" "$REPO/.github/workflows/publish-release.yml"; then
  ok "e2e.yml's dispatch run name, check-release.sh and the publisher agree on the full E2E run name"
else
  bad "the full E2E run name differs: run-name '$run_name', check-release.sh '$title', publisher $(grep -F "title=" "$REPO/.github/workflows/publish-release.yml")"
fi
cp "$fixture" "$check_replay"
expect 1 "checks-fetch without the release tag is refused" checks-fetch "$release_sha" test/repo
cause "expected a commit SHA, repository and release tag"

# --- release workflow contract ---
expect 0 "the actual workflows define each required release job" workflow-contract
contract="$T/contract/.github/workflows"
mkdir -p "$contract"
cp "$REPO"/.github/workflows/*.yml "$contract/"
sed -i.bak "s/'26\.10'/'27.04'/" "$contract/nextflow.yml"
expect 1 "a workflow-only matrix rename breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one main-push job named nextflow (26.10)"
cp "$REPO/.github/workflows/nextflow.yml" "$contract/nextflow.yml"
yq -i '."on".push.paths = ["docs/**"]' "$contract/docs.yml"
expect 1 "a workflow-level path filter breaks the release contract" --repo "$T/contract" workflow-contract
cause "the workflow must run on every main push"
yq -i '."on".push = {"tags": ["v*"]}' "$contract/docs.yml"
expect 1 "a tag-only push trigger breaks the release contract" --repo "$T/contract" workflow-contract
cause "the workflow must run on every main push"
cp "$REPO/.github/workflows/docs.yml" "$contract/docs.yml"
CONDITION="github.event_name == 'pull_request'" yq -i '.jobs.ci-ok.if = strenv(CONDITION)' "$contract/guard.yml"
expect 1 "a job condition that excludes main pushes breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one main-push job named ci-ok"
cp "$REPO/.github/workflows/guard.yml" "$contract/guard.yml"
# A job with no needs runs unconditionally only with no if at all: a YAML
# boolean false or an empty expression would skip it, or never parse.
yq -i '.jobs.actionlint.if = false' "$contract/lint.yml"
expect 1 "if: false on a job with no needs breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one main-push job named actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# With needs, a missing if means success(): a failed or skipped need skips
# the job, so a required job with needs must say always() or !cancelled().
yq -i 'del(.jobs.actionlint.if) | .jobs.actionlint.needs = ["shellcheck"]' "$contract/lint.yml"
expect 1 "a required job with needs and no if breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one main-push job named actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# shellcheck disable=SC2016 # a literal GitHub ${{ }} expression
CONDITION='${{ }}' yq -i '.jobs.actionlint.if = strenv(CONDITION)' "$contract/lint.yml"
expect 1 "an empty if expression breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one main-push job named actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# Docs build (strict) skips on a pull request that is not a batch tip. The
# contract takes a condition that is true on every other event: always() or
# !cancelled(), then one group led by github.event_name != 'pull_request'.
# shellcheck disable=SC2016 # a literal GitHub ${{ }} expression
for condition in '!cancelled()' '${{ always() }}' \
    "always() && (github.event_name != 'pull_request' || startsWith(github.head_ref, 'lander/'))"; do
  CONDITION="$condition" yq -i '.jobs.build.if = strenv(CONDITION)' "$contract/docs.yml"
  expect 0 "the job condition $condition keeps the release contract" --repo "$T/contract" workflow-contract
done
sed "s/github.event_name != 'pull_request' ||/github.event_name == 'pull_request' ||/" \
  "$REPO/.github/workflows/docs.yml" > "$contract/docs.yml"
if cmp -s "$REPO/.github/workflows/docs.yml" "$contract/docs.yml"; then
  bad "the docs.yml mutant changed nothing: build (strict) has no batch tip condition"
else
  expect 1 "a batch tip condition that excludes main pushes breaks the release contract" --repo "$T/contract" workflow-contract
  cause "expected one main-push job named build (strict)"
fi
for condition in \
    "!cancelled() && (github.event_name != 'push' || startsWith(github.head_ref, 'lander/'))" \
    "(github.event_name != 'pull_request' || startsWith(github.head_ref, 'lander/'))" \
    "!cancelled() && (github.event_name != 'pull_request' || true) && (github.event_name == 'pull_request')" \
    "!cancelled() && (github.event_name != 'pull_request' || contains(github.head_ref, '(')) && (contains(github.head_ref, ')') && false)"; do
  CONDITION="$condition" yq -i '.jobs.build.if = strenv(CONDITION)' "$contract/docs.yml"
  expect 1 "the job condition $condition breaks the release contract" --repo "$T/contract" workflow-contract
  cause "expected one main-push job named build (strict)"
done
cp "$REPO/.github/workflows/docs.yml" "$contract/docs.yml"
# An explicit Boolean false is not a missing condition: GitHub skips the job.
yq -i '.jobs.actionlint.if = false' "$contract/lint.yml"
expect 1 "a required job with if: false breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one main-push job named actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# A second, conditional job with a required name can also report on a main
# push, and the release then finds two jobs of that name.
CONDITION="github.ref == 'refs/heads/main'" yq -i \
  '.jobs.actionlint-again = .jobs.actionlint | .jobs.actionlint-again.name = "actionlint" | .jobs.actionlint-again.if = strenv(CONDITION)' \
  "$contract/lint.yml"
expect 1 "a conditional duplicate of a required job name breaks the release contract" --repo "$T/contract" workflow-contract
cause "another job in lint.yml can also report as actionlint"
# A skipped job still reports its name (conclusion "skipped"), so even a
# duplicate that never runs makes two jobs of that name.
yq -i '.jobs.actionlint-again.if = false' "$contract/lint.yml"
expect 1 "a duplicate name on a job that never runs still breaks the contract" --repo "$T/contract" workflow-contract
cause "another job in lint.yml can also report as actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# A job name the contract cannot resolve may equal a required name at run
# time, so it fails closed; one whose literal text rules the name out stays.
# shellcheck disable=SC2016  # a literal GitHub expression
NAME='${{ inputs.tool }}' yq -i '.jobs.dynamic = .jobs.actionlint | .jobs.dynamic.name = strenv(NAME) | .jobs.dynamic.if = false' "$contract/lint.yml"
expect 1 "a job named by an unresolvable expression breaks the release contract" --repo "$T/contract" workflow-contract
cause "a job name in lint.yml that cannot be resolved may also report as actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# shellcheck disable=SC2016  # a literal GitHub expression
NAME='${{ matrix.tool }}' yq -i '.jobs.dynamic = .jobs.actionlint | .jobs.dynamic.name = strenv(NAME) | .jobs.dynamic.strategy.matrix = {"tool": ["actionlint"], "os": ["a", "b"]}' "$contract/lint.yml"
expect 1 "a two-axis matrix job name breaks the release contract" --repo "$T/contract" workflow-contract
cause "a job name in lint.yml that cannot be resolved may also report as actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# shellcheck disable=SC2016  # a literal GitHub expression
NAME='other ${{ inputs.tool }}' yq -i '.jobs.dynamic = .jobs.actionlint | .jobs.dynamic.name = strenv(NAME)' "$contract/lint.yml"
expect 0 "an unresolvable name that cannot equal a required name keeps the contract" --repo "$T/contract" workflow-contract
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# The bracket form and a matrix inside a function call, on any line of the
# expression, also use the matrix: GitHub appends nothing, so the name may be
# exactly actionlint.
for NAME in "\${{ matrix['tool'] }}" "\${{matrix['tool']}}" "\${{ format('{0}', matrix.tool) }}" "\${{ toJSON(matrix) }}" \
  "\${{ format('{0}',"$'\n'"  matrix.tool) }}"; do
  NAME="$NAME" yq -i '.jobs.dynamic = .jobs.actionlint | .jobs.dynamic.name = strenv(NAME) | .jobs.dynamic.strategy.matrix = {"tool": ["actionlint"]}' "$contract/lint.yml"
  expect 1 "a job named $NAME breaks the release contract" --repo "$T/contract" workflow-contract
  cause "a job name in lint.yml that cannot be resolved may also report as actionlint"
  cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
done
# Without spaces the plain form still resolves, here to a second actionlint.
# shellcheck disable=SC2016  # a literal GitHub expression
NAME='${{matrix.tool}}' yq -i '.jobs.dynamic = .jobs.actionlint | .jobs.dynamic.name = strenv(NAME) | .jobs.dynamic.strategy.matrix = {"tool": ["actionlint"]} | .jobs.dynamic.if = false' "$contract/lint.yml"
expect 1 "a job named \${{matrix.tool}} breaks the release contract" --repo "$T/contract" workflow-contract
cause "another job in lint.yml can also report as actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# GitHub appends the matrix value to a name that does not use the matrix.
yq -i '.jobs.actionlint.strategy.matrix = {"shard": ["one"]}' "$contract/lint.yml"
expect 1 "a matrix on a required job without a matrix name breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one main-push job named actionlint"
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# An empty or blank if is a condition, not a missing one.
for CONDITION in "" "   "; do
  CONDITION="$CONDITION" yq -i '.jobs.actionlint.if = strenv(CONDITION)' "$contract/lint.yml"
  expect 1 "a required job with if: '$CONDITION' breaks the release contract" --repo "$T/contract" workflow-contract
  cause "expected one main-push job named actionlint"
done
cp "$REPO/.github/workflows/lint.yml" "$contract/lint.yml"
# E2E runs on no main push: it must run on a schedule (the nightly and
# weekly runs on main) and on dispatch (a release's evidence), and its gate
# e2e must run whatever its needs did.
CONDITION="github.event_name == 'pull_request'" yq -i '.jobs.e2e.if = strenv(CONDITION)' "$contract/e2e.yml"
expect 1 "an E2E gate that runs only on pull requests breaks the release contract" --repo "$T/contract" workflow-contract
cause "expected one unconditional job named e2e"
cp "$REPO/.github/workflows/e2e.yml" "$contract/e2e.yml"
yq -i 'del(."on".schedule)' "$contract/e2e.yml"
expect 1 "E2E without a schedule breaks the release contract" --repo "$T/contract" workflow-contract
cause "the workflow must run on a schedule and on workflow_dispatch"
cp "$REPO/.github/workflows/e2e.yml" "$contract/e2e.yml"
yq -i '."on".schedule = []' "$contract/e2e.yml"
expect 1 "E2E with an empty schedule breaks the release contract" --repo "$T/contract" workflow-contract
cause "the workflow must run on a schedule and on workflow_dispatch"
cp "$REPO/.github/workflows/e2e.yml" "$contract/e2e.yml"
yq -i 'del(."on".workflow_dispatch)' "$contract/e2e.yml"
expect 1 "E2E without workflow_dispatch breaks the release contract" --repo "$T/contract" workflow-contract
cause "the workflow must run on a schedule and on workflow_dispatch"
cp "$REPO/.github/workflows/e2e.yml" "$contract/e2e.yml"
yq -i '."on" = {"push": {"branches": ["main"]}, "pull_request": {"branches": ["main"]}}' "$contract/e2e.yml"
expect 1 "E2E back on main pushes alone breaks the release contract" --repo "$T/contract" workflow-contract
cause "the workflow must run on a schedule and on workflow_dispatch"
cp "$REPO/.github/workflows/e2e.yml" "$contract/e2e.yml"
yq -i '."on".push = {"branches": ["main"]}' "$contract/e2e.yml"
expect 0 "a push trigger beside the schedule and dispatch keeps the contract" --repo "$T/contract" workflow-contract
cp "$REPO/.github/workflows/e2e.yml" "$contract/e2e.yml"

# The nightly cron is told apart by github.event.schedule: the NIGHTLY_CRON
# of e2e-scope must be one of the crons on.schedule holds, or every night
# would take the weekly branch and run every case.
nightly=$(yq -er '.jobs.e2e-scope.steps[] | select(.name == "Pick the cases") | .env.NIGHTLY_CRON' "$REPO/.github/workflows/e2e.yml")
if [ -n "$nightly" ] && CRON="$nightly" yq -e '."on".schedule[] | select(.cron == strenv(CRON))' "$REPO/.github/workflows/e2e.yml" >/dev/null 2>&1 \
    && [ "$(yq '."on".schedule | length' "$REPO/.github/workflows/e2e.yml")" -ge 3 ]; then
  ok "the nightly cron of e2e-scope is a cron of e2e.yml's schedule, beside the weekly and monthly ones"
else
  bad "e2e-scope's NIGHTLY_CRON '${nightly}' is not among e2e.yml's schedule crons"
fi
# A run dispatched on a release tag is the release's evidence: it must not
# weigh the PRS panel measurement that a branch run makes.
seconds=$(yq -er '.env.E2E_SECONDS' "$REPO/.github/workflows/e2e.yml")
if [[ "$seconds" == *"github.ref != 'refs/heads/main' && !startsWith(github.ref, 'refs/tags/')"* ]]; then
  ok "E2E_SECONDS leaves runs on main and on tags alone"
else
  bad "E2E_SECONDS applies to runs dispatched on a tag: ${seconds}"
fi
# The cases themselves measure by the same rule (panel_measure_on in
# tests/e2e/lib.sh): only a dispatch on a branch that is not main or a tag,
# and not traced. Both prs cases ask that one function.
measure_fn=$(grep -E '^panel_measure_on\(\) ' "$REPO/tests/e2e/lib.sh") || bad "tests/e2e/lib.sh defines no panel_measure_on"
measure_case() { # WANT EVENT REF TRACE
  local got=no
  if (eval "$measure_fn"; unset PGSC_MEASURE; GITHUB_EVENT_NAME=$2 GITHUB_REF=$3 E2E_TRACE=$4 panel_measure_on); then got=yes; fi
  if [ "$got" = "$1" ]; then
    ok "the panel measurement is $1 on a $2 run on $3 (trace $4)"
  else
    bad "the panel measurement is $got on a $2 run on $3 (trace $4), want $1"
  fi
}
measure_case yes workflow_dispatch refs/heads/topic false
measure_case no workflow_dispatch refs/heads/topic true
measure_case no workflow_dispatch refs/heads/main false
measure_case no workflow_dispatch refs/tags/v1.0.0 false
measure_case no schedule refs/heads/main false
measure_case no pull_request refs/pull/1/merge false
if grep -qx 'if panel_measure_on; then' "$REPO/tests/e2e/prs-1-agreement.sh" \
    && grep -qx 'measure_on() { panel_measure_on; }' "$REPO/tests/e2e/prs-3-panel-measure.sh" \
    && ! grep -l 'GITHUB_REF' "$REPO/tests/e2e/prs-1-agreement.sh" "$REPO/tests/e2e/prs-3-panel-measure.sh" >/dev/null; then
  ok "cases prs-1 and prs-3 take the measurement rule from lib.sh only"
else
  bad "case prs-1 or prs-3 has its own measurement rule"
fi

# --- exact-commit HG002 accuracy ---
sha=$(g rev-parse HEAD)
old_sha=$(g rev-parse HEAD^)
accuracy_run() {
  jq -nc --arg sha "$1" --arg state "$2" --arg branch "${3:-main}" --argjson number "${4:-1}" '
    {id: $number, run_number: $number, head_sha: $sha, head_branch: $branch,
     event: "workflow_dispatch", path: ".github/workflows/hg002-accuracy.yml", run_attempt: 1,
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
  expect 0 "release can select an attempt-specific accuracy artifact" accuracy-fetch "$sha" test/repo v1.0.0 --with-attempt
  [[ "$out" == $'101\t1' ]] || bad "accuracy-fetch selected the wrong run and attempt: $out"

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

# Each floor is a decimal in (0, 1], and each class has exactly one row: a
# zero floor disables the bound, and a second row would replace the first.
floor_table() { printf 'class\tprecision\trecall\tf1\n%s' "$1" > "$T/score-tree/scripts/ci/hg002-accuracy-chr20.tsv"; }
floor_case() { # WANT WHAT ROWS
  local want=$1 what=$2 rc=0
  floor_table "$3"
  scores=$(bash "$score_check" scores "$T/chr20-summary.csv" 2>&1) || rc=$?
  if [ "$want" = 0 ] && [ "$rc" = 0 ]; then
    ok "$what"
  elif [ "$want" != 0 ] && [ "$rc" != 0 ] && grep -qF 'invalid chr20 floor table' <<< "$scores"; then
    ok "$what"
  else
    bad "$what (exit $rc): $scores"
  fi
}
floor_case 1 "a zero chr20 floor is refused" \
  $'SNP\t0.000000\t0.993734\t0.997496\nINDEL\t0.935064\t0.942857\t0.958934\n'
floor_case 1 "a chr20 floor above 1 is refused" \
  $'SNP\t1.5\t0.993734\t0.997496\nINDEL\t0.935064\t0.942857\t0.958934\n'
floor_case 0 "a chr20 floor of exactly 1 is accepted" \
  $'SNP\t1.0\t1\t1.000\nINDEL\t0.935064\t0.942857\t0.958934\n'
floor_case 1 "a second SNP floor row is refused, not merged" \
  $'SNP\t0.993773\t0.993734\t0.997496\nINDEL\t0.935064\t0.942857\t0.958934\nSNP\t0.5\t0.5\t0.5\n'
floor_case 1 "a floor row of an unknown class is refused" \
  $'SNP\t0.993773\t0.993734\t0.997496\nINDEL\t0.935064\t0.942857\t0.958934\nsnp\t0.5\t0.5\t0.5\n'
floor_case 1 "a floor class with trailing space is refused" \
  $'SNP\t0.993773\t0.993734\t0.997496\nINDEL\t0.935064\t0.942857\t0.958934\nSNP \t0.5\t0.5\t0.5\n'
floor_case 1 "a floor row with an extra column is refused" \
  $'SNP\t0.993773\t0.993734\t0.997496\textra\nINDEL\t0.935064\t0.942857\t0.958934\n'
floor_table $'SNP\t0.993773\t0.993734\t0.997496\nINDEL\t0.935064\t0.942857\t0.958934\n'

# The image table records the digest each benchmark image resolved to. A
# failed or empty docker image inspect must stop the run, not write a row
# with no digest. The measure path runs here on stubs.
mt="$T/measure-tree"
mkdir -p "$mt/scripts/ci" "$T/measure-bin"
cp "$REPO/scripts/ci/hg002-release-evidence.sh" "$mt/scripts/ci/"
want_sha=$(printf x | sha256sum | cut -d' ' -f1)
digest=@sha256:$(printf '0%.0s' {1..64})
{
  for v in DEEPVARIANT:deepvariant SAMTOOLS:samtools BCFTOOLS:bcftools HG002_HAPPY:happy; do
    printf '%s_IMAGE=example/%s:1%s\n' "${v%%:*}" "${v#*:}" "$digest"
  done
  for v in HG002_CHR20_BAM HG002_CHR20_BAI HG002_V421_VCF HG002_V421_TBI HG002_V421_BED HG002_REFERENCE; do
    printf '%s_SHA256=%s\n' "$v" "$want_sha"
  done
  printf 'HG002_V421_URL=https://example.invalid\n'
} > "$mt/versions.env"
# shellcheck disable=SC2016 # expands when the stub runs
printf 'hg002_fetch() { printf x > "$2"; }\n' > "$mt/scripts/ci/hg002-download.sh"
printf '#!/usr/bin/env bash\n' > "$mt/scripts/ci/gen-containers-config.sh"
# shellcheck disable=SC2016 # expands when the stub runs
printf '#!/usr/bin/env bash\nmkdir -p "$2/reference"; printf x > "$2/reference/GRCh38_no_alt_analysis_set.fasta"\n' \
  > "$mt/scripts/ci/hg002-accuracy.sh"
cat > "$T/measure-bin/nextflow" <<'NF'
#!/usr/bin/env bash
while [ $# -gt 0 ]; do
  case $1 in --outdir) out=$2 ;; -with-trace) : > "$2" ;; esac
  shift
done
mkdir -p "$out/HG002/vcf"
printf x > "$out/HG002/vcf/HG002.vcf.gz"
printf x > "$out/HG002/vcf/HG002.vcf.gz.tbi"
NF
cat > "$T/measure-bin/docker" <<'DOCKER'
#!/usr/bin/env bash
if [ "$1 $2" = "image inspect" ]; then
  case ${FAKE_INSPECT:-} in
    fail) [[ $5 == example/samtools* ]] && exit 1 ;;
    empty) [[ $5 == example/samtools* ]] && { echo; exit 0; } ;;
  esac
  echo "[\"${5%%:*}@sha256:$(printf '0%.0s' {1..64})\"]"
  exit 0
fi
for a in "$@"; do
  case $a in *:/out) out=${a%:/out} ;; hap.py) happy=1 ;; esac
done
[ -z "${happy:-}" ] || cp "$FAKE_SUMMARY" "$out/chr20.summary.csv"
DOCKER
chmod +x "$mt/scripts/ci/"*.sh "$T/measure-bin/"*
git -C "$mt" init -q && git -C "$mt" add -A \
  && git -C "$mt" -c user.name=t -c user.email=t@example.invalid -c commit.gpgSign=false commit -qm tree
evidence_case() { # WANT WHAT FAKE_INSPECT
  local want=$1 what=$2 rc=0 run
  run="$T/measure-$3"
  scores=$(FAKE_INSPECT=$3 FAKE_SUMMARY="$T/chr20-summary.csv" PATH="$measure_path" \
    bash "$mt/scripts/ci/hg002-release-evidence.sh" measure "$run/work" "$run/evidence" 2>&1) || rc=$?
  if [ "$want" = 0 ] && [ "$rc" = 0 ] && [ "$(grep -c "$digest" "$run/evidence/images.tsv")" = 4 ]; then
    ok "$what"
  elif [ "$want" != 0 ] && [ "$rc" != 0 ] && grep -qF 'no resolved digest for example/samtools' <<< "$scores"; then
    ok "$what"
  else
    bad "$what (exit $rc): $scores"
  fi
}
evidence_case 0 "the image table records every resolved digest" ok
evidence_case 1 "a failed docker image inspect stops the evidence run" fail
evidence_case 1 "an empty docker image inspect stops the evidence run" empty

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

# Run the publisher's actual shell steps with retained job outputs and a
# replay of the live API. No publisher action runs in this test.
step() {
  JOB="$2" STEP="$3" yq -er '.jobs[strenv(JOB)].steps[] | select(.name == strenv(STEP)) | .run' "$1"
}
attempt_gate="$T/attempt-gate.sh"
freshness_gate="$T/freshness-gate.sh"
step "$workflow" create-release 'Require validation in this release attempt' > "$attempt_gate"
step "$workflow" create-release 'Confirm the approved CI and HG002 attempts are still current' > "$freshness_gate"
if out=$(GITHUB_RUN_ATTEMPT=2 APPROVED_ATTEMPT=1 bash -euo pipefail "$attempt_gate" 2>&1); then
  bad "a publisher-only rerun reused validation from an earlier attempt"
else
  cause "Release approval is from a different attempt"
  ok "a publisher-only rerun cannot reuse validation from an earlier attempt"
fi
if GITHUB_RUN_ATTEMPT=2 APPROVED_ATTEMPT=2 bash -euo pipefail "$attempt_gate"; then
  ok "a release can publish on a rerun after validation in the same attempt"
else
  bad "the same-attempt approval was refused"
fi

hg_live="$T/hg-live.json"
hg_green="$T/hg-green.json"
accuracy_run "$release_sha" success | jq '[{total_count:1, workflow_runs:[.]}]' > "$hg_green"
cp "$hg_green" "$hg_live"
approval=$(CHECK_REPLAY="$fixture" PATH="$check_api_path" \
  bash "$CHECK" checks-fetch "$release_sha" test/repo v1.0.0 2>"$T/approval.log" | jq -cs .) || bad "capture approval"
jq -e 'map(select(.workflow == "e2e.yml")) | length == 1' <<< "$approval" >/dev/null \
  || bad "the approval holds no E2E record: $approval"
hg_id=$(jq -r '.[0].workflow_runs[0].id' "$hg_green")
publisher_check() {
  SHA="$release_sha" TAG=v1.0.0 GITHUB_REPOSITORY=test/repo \
    ACCURACY_RUN="$hg_id" ACCURACY_ATTEMPT=1 APPROVED_CHECKS="${PUB_APPROVAL:-$approval}" \
    CHECK_REPLAY="$check_replay" HG002_PAGES="$hg_live" PATH="$check_api_path" \
    bash -euo pipefail "$freshness_gate"
}
if out=$(publisher_check 2>&1); then
  ok "the publisher accepts the same successful main push and accuracy attempts"
else
  bad "current publisher approval was refused: $out"
fi
for state in queued failure; do
  jq --arg state "$state" '.[0] |= (.total_count = 2 | .workflow_runs +=
    [(.workflow_runs[0] | .id += 1 | .run_number += 1 |
      if $state == "queued" then .status="queued" | .conclusion=null else .conclusion="failure" end)])' \
    "$hg_green" > "$hg_live"
  if out=$(publisher_check 2>&1); then
    bad "approval remained valid with a newer $state accuracy dispatch"
  else
    cause "hg002-accuracy.yml run $hg_id attempt 1 is no longer current successful evidence"
    ok "a newer $state accuracy dispatch invalidates any retained approval"
  fi
done
jq '.[0].workflow_runs[0].run_attempt = 2' "$hg_green" > "$hg_live"
if out=$(publisher_check 2>&1); then
  bad "approval for an older HG002 artifact survived a successful new attempt of that run"
else
  cause "hg002-accuracy.yml run $hg_id attempt 1 is no longer current successful evidence"
  ok "each HG002 attempt needs its own approved artifact"
fi
cp "$hg_green" "$hg_live"
jq '.runs["guard.yml"][0].workflow_runs[0] |= (.run_attempt=2 | .conclusion="failure")' \
  "$fixture" > "$check_replay"
if out=$(publisher_check 2>&1); then
  bad "approval remained valid with a newer failed main-push attempt"
else
  cause "guard.yml run $guard_id attempt 1 is no longer current successful evidence"
  ok "a failed main-push retry invalidates approval before publication"
fi
cp "$fixture" "$check_replay"
if out=$(publisher_check 2>&1); then
  ok "the publisher accepts the approved E2E dispatch while it is the newest"
else
  bad "the publisher refused the current E2E dispatch: $out"
fi
for state in queued failure; do
  jq --arg state "$state" '.runs["e2e.yml"][0] |= (.total_count += 1 | .workflow_runs +=
    [(.workflow_runs[0] | .id += 7 | .run_number += 1 |
      if $state == "queued" then .status="queued" | .conclusion=null else .conclusion="failure" end)])' \
    "$fixture" > "$check_replay"
  if out=$(publisher_check 2>&1); then
    bad "approval remained valid with a newer $state E2E dispatch"
  else
    cause "e2e.yml run $e2e_id attempt 1 is no longer current successful evidence"
    ok "a newer $state E2E dispatch invalidates the approval before publication"
  fi
done
jq '.runs["e2e.yml"][0].workflow_runs[0].event = "push"' "$fixture" > "$check_replay"
if out=$(publisher_check 2>&1); then
  bad "the publisher took a main push E2E run for the approved dispatch"
else
  cause "e2e.yml run $e2e_id attempt 1 is no longer current successful evidence"
  ok "the publisher takes E2E evidence from a dispatch only"
fi
# A later dispatch of another E2E job, or a traced one, does not make the
# approved full dispatch stale.
jq '.runs["e2e.yml"][0] |= (.total_count += 1 | .workflow_runs +=
  [(.workflow_runs[0] | .id += 7 | .run_number += 1 | .status = "queued" | .conclusion = null
    | .display_title = "E2E dispatch job=prs-memory trace=false")])' "$fixture" > "$check_replay"
if out=$(publisher_check 2>&1); then
  ok "the publisher ignores a newer dispatch of another E2E job"
else
  bad "a newer prs-memory dispatch invalidated the approved E2E dispatch: $out"
fi
# A new attempt of the approved E2E run needs a new approval.
jq '.runs["e2e.yml"][0].workflow_runs[0].run_attempt = 2' "$fixture" > "$check_replay"
if out=$(publisher_check 2>&1); then
  bad "approval for E2E attempt 1 survived a new attempt of that run"
else
  cause "e2e.yml run $e2e_id attempt 1 is no longer current successful evidence"
  ok "a new attempt of the E2E dispatch needs its own approval"
fi
# A dispatch on the release tag (after main moved on) is confirmed too, under
# either form GitHub reports it in.
for tag_branch in '"v1.0.0"' null; do
  jq --argjson b "$tag_branch" '.runs["e2e.yml"][0].workflow_runs[0] |= (.head_branch = $b | .path += "@refs/tags/v1.0.0")' \
    "$fixture" > "$check_replay"
  tag_approval=$(CHECK_REPLAY="$check_replay" PATH="$check_api_path" \
    bash "$CHECK" checks-fetch "$release_sha" test/repo v1.0.0 2>"$T/approval.log" | jq -cs .) || bad "capture tag approval"
  if out=$(PUB_APPROVAL="$tag_approval" publisher_check 2>&1); then
    ok "the publisher confirms an E2E dispatch on the tag (head_branch $tag_branch)"
  else
    bad "the publisher refused an E2E dispatch on the tag (head_branch $tag_branch): $out"
  fi
done
cp "$fixture" "$check_replay"
approval=$(jq -c 'map(select(.workflow != "e2e.yml"))' <<< "$approval")
if out=$(publisher_check 2>&1); then
  bad "the publisher accepted an approval without E2E"
else
  cause "The approved checks hold no E2E run"
  ok "an approval without E2E cannot publish"
fi

# --- scoped nightly (E2E) and main-push (Docs) workflow paths ---
scope_dir="$T/scope-tree"
mkdir -p "$scope_dir/scripts/ci" "$scope_dir/modules" "$scope_dir/docs"
cp "$REPO/scripts/ci/"{e2e-scope,push-paths}.sh "$scope_dir/scripts/ci/"
step "$REPO/.github/workflows/e2e.yml" e2e-scope 'Pick the cases' > "$T/e2e-scope.sh"
step "$REPO/.github/workflows/docs.yml" scope 'Check the docs paths on pushes' > "$T/docs-scope.sh"
# The E2E step, on the nightly cron, reads the newest earlier passing
# scheduled run from the GitHub API.
# A fake gh on PATH answers from a listing file through the step's own --jq
# filter, so the cases never depend on the live API. FAKE_GH_LIST=fail makes
# the listing fail, which must fall back to running every case.
mkdir -p "$T/fake-gh"
cat > "$T/fake-gh/gh" <<'FAKE'
#!/usr/bin/env bash
set -euo pipefail
[ "${FAKE_GH_LIST:-}" != fail ] || { echo 'HTTP 502: listing failed' >&2; exit 1; }
[ "${1:-}" = api ] || { echo "fake gh: unexpected call: $*" >&2; exit 2; }
case "$2" in
  repos/*/actions/workflows/e2e.yml/runs\?*branch=main*event=schedule*) ;;
  *) echo "fake gh: unexpected path: $2" >&2; exit 2 ;;
esac
[ "${3:-}" = --jq ] || { echo 'fake gh: no --jq' >&2; exit 2; }
jq -r "$4" "$FAKE_GH_LIST"
FAKE
chmod +x "$T/fake-gh/gh"
# The step itself, with the fake gh first on its PATH.
# shellcheck disable=SC2016 # $PATH expands when the step runs, not here.
{ printf 'export PATH=%q:"$PATH"\n' "$T/fake-gh"; cat "$T/e2e-scope.sh"; } > "$T/e2e-scope-fake-gh.sh"
# runs_listing GREEN_SHA [EXTRA]: the API page for run 1000, with a passing
# earlier run 990 on GREEN_SHA (empty: no passing earlier run), an older
# failed run and newer runs, which must all be ignored. EXTRA is a JSON array
# of more runs; a run without a status has finished (status "completed").
runs_listing() {
  jq -n --arg green "$1" --argjson extra "${2:-[]}" '{workflow_runs: (([
    {id: 900, conclusion: "success", head_sha: "1111111111111111111111111111111111111111"},
    {id: 950, conclusion: "failure", head_sha: "2222222222222222222222222222222222222222"},
    {id: 1200, conclusion: "success", head_sha: "3333333333333333333333333333333333333333"},
    {id: 1300, conclusion: "failure", head_sha: "3333333333333333333333333333333333333333"}]
    + (if $green == "" then [] else [{id: 990, conclusion: "success", head_sha: $green}] end)
    + $extra) | map(.status //= "completed"))}' \
    > "$T/runs.json"
}
scopecase() {
  local before=$1 want_e2e=$2 want_docs=$3 listing=${5:-$T/runs.json} cron=${6:-$nightly}
  : > "$T/e2e-scope.out"
  : > "$T/docs-scope.out"
  : > "$T/e2e-scope.log"
  if (cd "$scope_dir" &&
      FAKE_GH_LIST="$listing" EVENT=schedule SCHEDULE="$cron" NIGHTLY_CRON="$nightly" GITHUB_REPOSITORY=o/r GITHUB_RUN_ID=1000 \
        GITHUB_STEP_SUMMARY=/dev/null GITHUB_OUTPUT="$T/e2e-scope.out" bash -e "$T/e2e-scope-fake-gh.sh" > "$T/e2e-scope.log" 2>&1 &&
      GITHUB_EVENT_NAME=push BEFORE="$before" GITHUB_OUTPUT="$T/docs-scope.out" bash -e "$T/docs-scope.sh") &&
      grep -qx "run=$want_e2e" "$T/e2e-scope.out" &&
      grep -qx "run=$want_docs" "$T/docs-scope.out"; then
    ok "nightly and main-push scope classify $4"
  else
    bad "wrong nightly or main-push scope for $4: $(cat "$T/"{e2e,docs}-scope.out "$T/e2e-scope.log")"
  fi
}
scope_git() { g -C "$scope_dir" "$@"; }
scope_git init -q
printf 'input\n' > "$scope_dir/modules/input.nf"
scope_git add modules && scope_git commit -qm 'Add a pipeline input'
before=$(scope_git rev-parse HEAD)
printf 'docs\n' > "$scope_dir/docs/testing.md"
scope_git add docs && scope_git commit -qm 'Change docs only'
runs_listing "$before"
scopecase "$before" false true "a documentation-only change since the last passing run"
if grep -qx "base=$before" "$T/e2e-scope.out" && grep -qx nightly=true "$T/e2e-scope.out" \
    && grep -qF 'a quiet night, no leg runs' "$T/e2e-scope.log"; then
  ok "the nightly scope diffs from the newest earlier passing scheduled run and says the night is quiet"
else
  bad "nightly scope picked the wrong base: $(cat "$T/e2e-scope.out" "$T/e2e-scope.log")"
fi
# A red scheduled run (a weekly or monthly one, say) newer than the last
# green one, at the same commit: the next nightly run must run every case,
# not diff from the older green run and close the issue on a quiet night.
for red in failure timed_out startup_failure; do
  runs_listing "$before" '[{"id": 995, "conclusion": "'"$red"'", "head_sha": "'"$before"'"}]'
  scopecase "$before" true true "a documentation-only change after a scheduled run that ended $red"
  if grep -qF "The newest earlier scheduled run 995 ended $red: every case runs." "$T/e2e-scope.log" \
      && grep -qx select=all "$T/e2e-scope.out"; then
    ok "a nightly run after a $red scheduled run runs every case"
  else
    bad "a nightly run after a $red scheduled run did not run every case: $(cat "$T/e2e-scope.out" "$T/e2e-scope.log")"
  fi
done
# A run cancelled while it waited is no verdict: the green run before it
# still allows a quiet night.
runs_listing "$before" '[{"id": 995, "conclusion": "cancelled", "head_sha": "'"$before"'"}, {"id": 996, "conclusion": "skipped", "head_sha": "'"$before"'"}]'
scopecase "$before" false true "a documentation-only change after a cancelled scheduled run"
# A red run that is being re-run is queued or in progress, with no
# conclusion: it is no verdict, so the nightly run must not fall back to the
# older green run (same commit: a quiet night that would close the issue).
for st in queued in_progress; do
  runs_listing "$before" '[{"id": 995, "status": "'"$st"'", "conclusion": null, "head_sha": "'"$before"'"}]'
  scopecase "$before" true true "a documentation-only change while a scheduled run is re-run ($st)"
  if grep -qF "The newest earlier scheduled run 995 is $st (a re-run with no verdict yet): every case runs." "$T/e2e-scope.log" \
      && grep -qx select=all "$T/e2e-scope.out" && grep -qx base= "$T/e2e-scope.out"; then
    ok "a nightly run during a $st re-run of a scheduled run runs every case, with no base"
  else
    bad "a nightly run during a $st re-run did not run every case: $(cat "$T/e2e-scope.out" "$T/e2e-scope.log")"
  fi
done
# Only the newest earlier run counts: a re-run of a run older than the last
# green one leaves the quiet night alone.
runs_listing "$before" '[{"id": 980, "status": "in_progress", "conclusion": null, "head_sha": "'"$before"'"}]'
scopecase "$before" false true "a documentation-only change while a run older than the last green one is re-run"
runs_listing "$before"
# The weekly and monthly crons run every case, changed or not; so does a
# cron the step does not know.
for cron in "17 2 * * 0" "0 5 2 * *" "1 1 1 1 1"; do
  scopecase "$before" true true "a documentation-only change on the cron '$cron'" "$T/runs.json" "$cron"
  if grep -qx select=all "$T/e2e-scope.out" && ! grep -q nightly=true "$T/e2e-scope.out" \
      && grep -qx "base=$before" "$T/e2e-scope.out"; then
    ok "the cron '$cron' selects every case and names the last green run's commit for settle-doubts"
  else
    bad "the cron '$cron' did not select every case: $(cat "$T/e2e-scope.out")"
  fi
done
before=$(scope_git rev-parse HEAD)
scope_git mv modules/input.nf README.md
scope_git commit -qm 'Move a pipeline input out of scope'
runs_listing "$before"
scopecase "$before" true false "a pipeline file moved to an out-of-scope path"
jq -n '{workflow_runs: [
  {id: 950, status: "completed", conclusion: "failure", head_sha: "2222222222222222222222222222222222222222"},
  {id: 1200, status: "completed", conclusion: "success", head_sha: "3333333333333333333333333333333333333333"}
]}' > "$T/runs-empty.json"
scopecase 0000000000000000000000000000000000000000 true true "a push with no earlier passing run" "$T/runs-empty.json"
if grep -qx 'base=' "$T/e2e-scope.out"; then
  ok "no earlier passing run leaves base empty"
else
  bad "no earlier passing run did not leave base empty: $(cat "$T/e2e-scope.out")"
fi
# Fail-safe on purpose: a listing that fails runs every case and says so,
# even for a documentation-only change.
before=$(scope_git rev-parse HEAD)
printf 'more docs\n' >> "$scope_dir/docs/testing.md"
scope_git add docs && scope_git commit -qm 'Change docs only again'
scopecase "$before" true true "a documentation-only change when the run listing fails" fail
if grep -qF '::warning::Could not list earlier scheduled runs: every case runs.' "$T/e2e-scope.log"; then
  ok "a failed run listing warns that every case runs"
else
  bad "a failed run listing gave no warning: $(cat "$T/e2e-scope.log")"
fi

step "$REPO/.github/workflows/docs.yml" build 'Verify the scoped build result' > "$T/docs-aggregate.sh"
if SCOPE=success RUN=false BUILD=skipped bash -e "$T/docs-aggregate.sh" &&
   SCOPE=success RUN=true BUILD=success bash -e "$T/docs-aggregate.sh"; then
  ok "the strict docs check accepts a successful build or a verified out-of-scope push"
else
  bad "the strict docs check rejected a valid scope and build result"
fi
for result in skipped failure; do
  if out=$(SCOPE=success RUN=true BUILD="$result" bash -e "$T/docs-aggregate.sh" 2>&1); then
    bad "the strict docs check passed with an applicable $result build"
  else
    cause "Expected a successful docs build or proof it was out of scope"
    ok "the strict docs check rejects an applicable $result build"
  fi
done

step "$REPO/.github/workflows/e2e.yml" e2e 'Does anything need to run' > "$T/e2e-aggregate.sh"
if out=$(SCOPE=success RUN='' bash -e "$T/e2e-aggregate.sh" 2>&1); then
  bad "the e2e gate passed with a missing scope answer"
else
  cause "e2e-scope did not report whether to run the cases"
  ok "the e2e gate rejects a missing scope answer"
fi

# --- scheduled runs: build-fixture, settle-doubts and the e2e-main issue ---
# build-fixture and settle-doubts run on a scheduled run only when e2e-scope
# succeeded and picked cases; a quiet night skips both. settle-doubts must
# not start once the run is cancelled.
e2e_wf="$REPO/.github/workflows/e2e.yml"
sched_clause="github.event_name == 'schedule' && needs.e2e-scope.result == 'success' && needs.e2e-scope.outputs.run == 'true'"
for job in build-fixture settle-doubts; do
  cond=$(JOB="$job" yq -er '.jobs[strenv(JOB)].if' "$e2e_wf" | tr -s ' \n' '  ')
  # The train-only gate (scripts/ci/check-ci-keys.sh) wraps a pull request
  # job's condition as ${{ <gate> && (<condition>) }}: check the condition.
  # shellcheck disable=SC2016 # a literal ${{, not an expansion
  if [[ "$cond" == '${{ (github.event_name != '\''pull_request'\'' ||'* ]]; then
    cond=${cond#*') && ('}; cond=${cond%' }}'*}; cond=${cond%')'}
  fi
  if [[ "$cond" == '!cancelled() &&'* && "$cond" == *"($sched_clause)"* && "$cond" != *always\(\)* ]]; then
    ok "$job runs on a scheduled run only when e2e-scope picked cases, and never on a cancelled run"
  else
    bad "$job has the wrong scheduled-run condition: $cond"
  fi
done
# settle-doubts on a scheduled run diffs its own script from e2e-scope's
# base, and runs when there is no base (a red or missing earlier run).
step "$e2e_wf" settle-doubts 'Decide whether to run' > "$T/settle-need.sh"
sd_dir="$T/settle-tree"
mkdir -p "$sd_dir/scripts/ci"
g -C "$sd_dir" init -q
printf 'one\n' > "$sd_dir/scripts/ci/settle-doubts.sh"
printf 'one\n' > "$sd_dir/README.md"
g -C "$sd_dir" add -A && g -C "$sd_dir" commit -qm 'base'
sd_base=$(g -C "$sd_dir" rev-parse HEAD)
printf 'two\n' > "$sd_dir/README.md"
g -C "$sd_dir" commit -qam 'docs only'
settle_need() { # WANT BEFORE
  : > "$T/settle-need.out"
  if (cd "$sd_dir" && EVENT=schedule BEFORE="$2" GITHUB_OUTPUT="$T/settle-need.out" bash -e "$T/settle-need.sh" >/dev/null 2>&1) \
      && grep -qx "run=$1" "$T/settle-need.out"; then
    ok "settle-doubts on a scheduled run with base '${2:-none}' decides run=$1"
  else
    bad "settle-doubts on a scheduled run with base '${2:-none}' did not decide run=$1: $(cat "$T/settle-need.out")"
  fi
}
settle_need false "$sd_base"
settle_need true ""
printf 'two\n' > "$sd_dir/scripts/ci/settle-doubts.sh"
g -C "$sd_dir" commit -qam 'change the doubts'
settle_need true "$sd_base"

# The issue step, against a fake gh that records every call. FAKE_ISSUES is
# the open-issue listing, FAKE_JOBS the run's jobs (fail: the listing fails),
# FAKE_ISSUE_VIEW the open issue's body and comments; FAKE_ISSUE_LIST=fail
# makes the listing fail.
step "$e2e_wf" scheduled-issue 'Open, update or close the scheduled E2E issue' > "$T/sched-issue-step.sh"
mkdir -p "$T/fake-gh-issue"
cat > "$T/fake-gh-issue/gh" <<'FAKE'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "$FAKE_GH_CALLS"
jq_arg() { while [ $# -gt 0 ]; do [ "$1" = --jq ] && { printf '%s' "$2"; return; }; shift; done; }
case "$1 ${2:-}" in
  "issue list")
    [ "${FAKE_ISSUE_LIST:-}" != fail ] || { echo 'HTTP 502' >&2; exit 1; }
    jq -r "$(jq_arg "$@")" "$FAKE_ISSUES" ;;
  "issue view") jq -r "$(jq_arg "$@")" "$FAKE_ISSUE_VIEW" ;;
  "api --paginate")
    [[ "$*" == *'runs?branch=main&event=schedule&status=success&per_page=100'* ]] || exit 2
    [ "${FAKE_HISTORY:-}" != fail ] || exit 1
    printf '%s\n' "$FAKE_HISTORY" ;;
  "api "*)
    [ "$FAKE_JOBS" != fail ] || { echo 'HTTP 502: jobs' >&2; exit 1; }
    jq -r "$(jq_arg "$@")" "$FAKE_JOBS" ;;
  "issue comment"|"issue close"|"issue create"|"label create") ;;
  *) echo "fake gh: unexpected call: $*" >&2; exit 2 ;;
esac
FAKE
chmod +x "$T/fake-gh-issue/gh"
# shellcheck disable=SC2016 # $PATH expands when the step runs, not here.
{ printf 'export PATH=%q:"$PATH"\n' "$T/fake-gh-issue"; cat "$T/sched-issue-step.sh"; } > "$T/sched-issue.sh"
jq -n '{jobs: [{name: "e2e base", conclusion: "success"}, {name: "e2e shard 3", conclusion: "cancelled"},
  {name: "e2e shard 4", conclusion: "failure"}, {name: "e2e", conclusion: "failure"}]}' > "$T/sched-jobs.json"
# sched_issue E2E FIXTURE RUN OPEN-ISSUES-JSON [list]: runs the step; the
# calls land in $T/sched-calls.txt, the exit code in $sched_rc.
# SCHED_JOBS replaces the jobs file (fail: the listing fails), SCHED_VIEW
# the issue's text (default: it names this run, 5, and an older one).
sched_issue() {
  printf '%s' "$4" > "$T/sched-issues.json"
  jq -n --arg text "${SCHED_VIEW:-Run: https://github.com/o/r/actions/runs/4 then https://github.com/o/r/actions/runs/5}" \
    '{body: $text, comments: [{body: "Run: https://github.com/o/r/actions/runs/2"}]}' > "$T/sched-view.json"
  : > "$T/sched-calls.txt"
  sched_rc=0
  FAKE_GH_CALLS="$T/sched-calls.txt" FAKE_ISSUES="$T/sched-issues.json" FAKE_JOBS="${SCHED_JOBS:-$T/sched-jobs.json}" \
    FAKE_ISSUE_VIEW="$T/sched-view.json" GITHUB_SERVER_URL=https://example.invalid \
    LAST_GREEN="${SCHED_GREEN-$(printf 'b%.0s' {1..40})}" FAKE_HISTORY="${SCHED_HISTORY:-fail}" \
    FAKE_ISSUE_LIST="${5:-}" GH_TOKEN=x GITHUB_REPOSITORY=o/r GITHUB_SHA="$(printf 'a%.0s' {1..40})" \
    RUN_URL=https://example.invalid/run/5 RUN_ID=5 SCHEDULE='17 2 * * 1-6' \
    E2E="$1" FIXTURE="$2" RUN="$3" bash -e "$T/sched-issue.sh" > "$T/sched-issue.log" 2>&1 || sched_rc=$?
}
no_issue='[]'
open_issue='[{"number": 7, "title": "Scheduled E2E run failed on main"}, {"number": 3, "title": "Something else"}]'
sched_issue failure success true "$no_issue"
if [ "$sched_rc" = 0 ] && grep -q '^issue create -R o/r --label e2e-main --title Scheduled E2E run failed on main' "$T/sched-calls.txt" \
    && ! grep -q '^issue comment' "$T/sched-calls.txt" \
    && grep -qF -- '- e2e shard 3 (cancelled)' "$T/sched-calls.txt" && grep -qF -- '- e2e shard 4 (failure)' "$T/sched-calls.txt" \
    && grep -qF '::error::The scheduled E2E run is red' "$T/sched-issue.log"; then
  ok "a red scheduled run with no open issue opens one that lists failed and timed-out jobs"
else
  bad "a red scheduled run did not open the issue right: $(cat "$T/sched-calls.txt" "$T/sched-issue.log")"
fi
red_sha=$(printf 'a%.0s' {1..40})
green_sha=$(printf 'b%.0s' {1..40})
grep -qF "https://example.invalid/o/r/compare/$green_sha...$red_sha" "$T/sched-calls.txt" || bad "first red omitted the scope base"
SCHED_GREEN="$red_sha" sched_issue failure success true "$no_issue"
grep -qF 'No new commits' "$T/sched-calls.txt" || bad "same-commit red blamed a change"
SCHED_GREEN='' SCHED_HISTORY=fail sched_issue failure success true "$no_issue"
grep -qF 'No earlier green scheduled commit' "$T/sched-calls.txt" || bad "history failure prevented the issue"
# A later green must not become the base of an older red rerun.
history=$(jq -nc --arg sha "$green_sha" '[{workflow_runs:[{id:6,head_sha:"later"}]}, {workflow_runs:[{id:4,head_sha:$sha},{id:2,head_sha:"older"}]}]')
SCHED_GREEN='' SCHED_HISTORY="$history" sched_issue failure success true "$open_issue"
grep -qF "https://example.invalid/o/r/compare/$green_sha...$red_sha" "$T/sched-calls.txt" || bad "repeated red missed the preceding green"
if [ "$sched_rc" = 0 ] && grep -q '^issue comment 7 -R o/r --body ' "$T/sched-calls.txt" \
    && ! grep -q '^issue create' "$T/sched-calls.txt" && ! grep -q '^issue close' "$T/sched-calls.txt"; then
  ok "a red scheduled run comments on the open issue instead of opening a second one"
else
  bad "a red scheduled run with an open issue: $(cat "$T/sched-calls.txt")"
fi
sched_issue success failure true "$no_issue"
if grep -q '^issue create' "$T/sched-calls.txt"; then
  ok "a failed build-fixture makes a scheduled run red"
else
  bad "a failed build-fixture did not open the issue: $(cat "$T/sched-calls.txt")"
fi
for run in true false; do
  sched_issue success skipped "$run" "$open_issue"
  if [ "$sched_rc" = 0 ] && grep -q '^issue comment 7 ' "$T/sched-calls.txt" && grep -qx 'issue close 7 -R o/r' "$T/sched-calls.txt" \
      && ! grep -q '^issue create' "$T/sched-calls.txt"; then
    ok "a green scheduled run (run=$run) closes the open issue"
  else
    bad "a green scheduled run (run=$run) did not close the issue: $(cat "$T/sched-calls.txt")"
  fi
done
grep -qF 'nothing in the e2e scope changed' "$T/sched-calls.txt" || bad "a quiet green night did not say why it closed the issue"
# An older run that passes (a re-run of an earlier night) must leave the
# issue of a newer failure open; the newest run the issue names counts, in
# its body or a comment.
SCHED_VIEW='Run: https://github.com/o/r/actions/runs/7' sched_issue success success true "$open_issue"
if [ "$sched_rc" = 0 ] && ! grep -Eq '^issue (comment|close|create)' "$T/sched-calls.txt" \
    && grep -qF 'Issue #7 names the newer run 7: it stays open.' "$T/sched-issue.log"; then
  ok "a green run older than the run that last reported leaves the issue open"
else
  bad "an older green run touched the issue of a newer failure: $(cat "$T/sched-calls.txt" "$T/sched-issue.log")"
fi
SCHED_VIEW='Run: https://github.com/o/r/actions/runs/5' sched_issue success success true "$open_issue"
if [ "$sched_rc" = 0 ] && grep -qx 'issue close 7 -R o/r' "$T/sched-calls.txt"; then
  ok "a passing re-run of the run that opened the issue closes it"
else
  bad "a passing re-run of the reporting run did not close the issue: $(cat "$T/sched-calls.txt" "$T/sched-issue.log")"
fi
# A failed job listing still opens the issue, and says the list is missing.
SCHED_JOBS=fail sched_issue failure success true "$no_issue"
if [ "$sched_rc" = 0 ] && grep -q '^issue create -R o/r --label e2e-main' "$T/sched-calls.txt" \
    && grep -qF '(the job list could not be read: see the run)' "$T/sched-calls.txt" \
    && grep -qF "::warning::Could not list the run's jobs" "$T/sched-issue.log"; then
  ok "a red run whose job listing fails still opens the issue"
else
  bad "a failed job listing kept the red run from reporting: rc $sched_rc, $(cat "$T/sched-calls.txt" "$T/sched-issue.log")"
fi
# The reporters of all runs take turns in one queue that never cancels, so
# two red runs cannot each find no issue and open two.
sched_cc=$(yq -o=json '.jobs.scheduled-issue.concurrency // {}' "$e2e_wf")
sched_group=$(jq -r '.group // ""' <<< "$sched_cc")
if [ -n "$sched_group" ] && [ "$(jq -r '."cancel-in-progress"' <<< "$sched_cc")" = false ] \
    && [[ "$sched_group" != *run_id* && "$sched_group" != *run_attempt* && "$sched_group" != *github.ref* && "$sched_group" != *event_name* ]]; then
  ok "scheduled-issue runs in one queue for every run, never cancelled"
else
  bad "scheduled-issue has no shared, non-cancelling queue: ${sched_cc}"
fi
sched_issue success success true "$no_issue"
if [ "$sched_rc" = 0 ] && ! grep -Eq '^(issue (comment|close|create)|label create)' "$T/sched-calls.txt"; then
  ok "a green scheduled run with no open issue writes nothing"
else
  bad "a green scheduled run with no open issue wrote: $(cat "$T/sched-calls.txt")"
fi
for e2e in failure success; do
  sched_issue "$e2e" success true "$no_issue" fail
  if [ "$sched_rc" != 0 ] && ! grep -Eq '^issue (comment|close|create)' "$T/sched-calls.txt"; then
    ok "a failed issue listing stops the step (e2e $e2e) before it writes"
  else
    bad "a failed issue listing did not stop the step (e2e $e2e): rc $sched_rc, $(cat "$T/sched-calls.txt")"
  fi
done

g checkout -q master 2>/dev/null || g checkout -q main
# The tag's tree must hold no changelog fragment: join puts them in the entry first.
mkdir -p "${T}/changelog.d"
printf '# Changelog fragments\n' > "${T}/changelog.d/README.md"
g add -A && g commit -qm "docs: the fragments README alone"
g tag -f v1.0.1 >/dev/null
expect 0 "a tag whose changelog.d/ holds only README.md passes" --repo "$T" tag v1.0.1
printf -- '- A change nobody joined.\n' > "${T}/changelog.d/left-over.md"
g add -A && g commit -qm "fix: a fragment not joined yet"
g tag -f v1.0.1 >/dev/null
expect 1 "a tag whose tree still holds a fragment is refused" --repo "$T" tag v1.0.1
cause "still holds changelog fragments"
cause "changelog.d/left-over.md"
g rm -q changelog.d/left-over.md && g commit -qm "chore: join the fragments"
g tag -f v1.0.1 >/dev/null
expect 0 "the same tag passes once the fragment is joined" --repo "$T" tag v1.0.1

# --- declared ---

D="${T}/declared"
mkdir -p "$D"
cat > "${D}/nextflow.config" <<'NF'
manifest {
    version = '1.0.0'
}
NF
expect 1 "declared refuses a checkout without bin/og" --repo "$D" declared
cause "there is no bin/og"
mkdir "${D}/bin" && echo '# og release: 1.0.0' > "${D}/bin/og"
expect 0 "declared 1.0.0 with no notes page passes" --repo "$D" declared
sed -i.bak "s/'1.0.0'/'1.0'/" "${D}/nextflow.config"
expect 1 "a declared version not of the form MAJOR.MINOR.PATCH is refused" --repo "$D" declared
cause "which is not MAJOR.MINOR.PATCH"
printf 'manifest {\n    name = "x"\n}\n' > "${D}/nextflow.config"
expect 1 "a manifest with no version is refused" --repo "$D" declared
cause "declares no version"

# --- failed-run diagnostics ---
# The benchmark and regression steps send all output to two logs; a failed
# run must archive both, or it leaves nothing to explain the failure.
wf="${REPO}/.github/workflows/hg002-accuracy.yml"
archive=$(awk '/- name: Archive failed benchmark diagnostics/{f=1; next} f && /^      - name:/{f=0} f' "$wf")
for log in hg002-benchmark.log hg002-regression.log; do
  if grep -qF "runner.temp }}/${log}" <<< "$archive"; then
    ok "a failed accuracy run archives ${log}"
  else
    bad "a failed accuracy run does not archive ${log}"
  fi
done

# --- the real tree ---
expect 0 "the real tree: the declared version" declared
echo "$out"

[ "$fails" -eq 0 ] || { echo "${fails} release check case(s) failed"; exit 1; }
echo "All release check cases passed"
