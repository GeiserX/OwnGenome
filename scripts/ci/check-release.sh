#!/usr/bin/env bash
# check-release.sh: the checks a release must pass before it is published.
#
#   check-release.sh tag TAG
#       TAG (vMAJOR.MINOR.PATCH) must equal "v" + the manifest version that
#       nextflow.config declares at TAG, so `nextflow run -r TAG` reports the
#       version the release is named after. The "# og release:" line of
#       bin/og at TAG must name it too: that line is what makes -resume run
#       the og steps again after an upgrade. The release notes are the tag's
#       CHANGELOG.md entry; scripts/ci/release-notes.sh checks and writes them.
#       The tagged tree must hold no changelog fragment (changelog.d/*.md
#       other than README.md): scripts/ci/changelog-fragments.sh join puts them
#       in the entry before the tag, so none is left out of the notes.
#
#   check-release.sh tag-sha TAG
#       Resolve the fully qualified local tag to its commit.
#
#   check-release.sh remote-tag TAG SHA
#       Check that origin still advertises that tag and its peeled commit.
#
#   check-release.sh source SHA FILE
#       Check the build artifact's recorded source SHA.
#
#   check-release.sh checks-fetch SHA REPO TAG
#       Require the fixed release jobs in each workflow's newest main push
#       on the tagged commit, using that run's latest attempt. E2E runs on no
#       main push: its jobs (e2e, e2e base and every shard) come from the
#       newest E2E dispatch at the tagged commit, on main or on TAG, the
#       rule HG002 Accuracy follows. Print the approved workflow, run ID and
#       attempt as JSON records.
#
#   check-release.sh workflow-contract
#       Check the required job names and their triggers in the checkout:
#       main push for most workflows, schedule and dispatch for E2E.
#       Requires Mike Farah's yq v4.
#
#   check-release.sh accuracy SHA RUNS.JSON TAG
#       RUNS.JSON lists runs of hg002-accuracy.yml from the repository's
#       Actions API. The latest dispatch on main or TAG at SHA must have succeeded.
#
#   check-release.sh accuracy-fetch SHA REPO TAG [--with-attempt]
#       Fetch every HG002 workflow run page before selecting a run. With
#       --with-attempt, print its run ID and attempt as a tab-separated row.
#
#   check-release.sh accuracy-source REF EVENT_SHA REF_PROTECTED
#       Verify a dispatch from main or an immutable release tag on main.
#
#   check-release.sh release-source EVENT REF EVENT_SHA TAG
#       Resolve a publishing event's tag and require that GitHub's attestation
#       will use the resolved commit as its source.
#
#   check-release.sh declared
#       The working tree: nextflow.config declares exactly one manifest
#       version, of the form MAJOR.MINOR.PATCH, and the "# og release:" line
#       of bin/og names the same one. Guard runs this through
#       tests/test_release.sh.
#
#   check-release.sh dist DIR
#       DIR is what a release uploads: the four og binaries,
#       THIRD-PARTY-LICENSES.txt (rust/og.sh build) and SHA256SUMS. Each file
#       must be there, not empty, listed once in SHA256SUMS and match its
#       line. The licence file must list its crates and carry the notices of
#       the Rust standard library, musl, htslib and htscodecs (hts-sys's
#       htslib/LICENSE and htslib/htscodecs/LICENSE.md). Prints each file
#       with its checksum.
#
# --repo DIR runs against another git work tree (the tests plant one); the
# default is the checkout this script is in.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
if [ "${1:-}" = --repo ]; then ROOT=${2:?--repo needs a directory}; shift 2; fi
MODE=${1:-}
shift || true

die() { echo "ERROR: $*" >&2; exit 1; }
semver='^v([0-9]+)\.([0-9]+)\.([0-9]+)$'

# manifest_version: the version = '...' line inside the manifest { } block of
# nextflow.config on stdin. Exactly one, or an error.
manifest_version() {
  local v
  v=$(awk '
    /^[[:space:]]*manifest[[:space:]]*\{/ {inside = 1; next}
    inside && /^[[:space:]]*\}/ {inside = 0}
    inside && /^[[:space:]]*version[[:space:]]*=/ {
      s = $0; sub(/^[^=]*=[[:space:]]*/, "", s); sub(/[[:space:]]*(\/\/.*)?$/, "", s)
      gsub(/^["\047]|["\047]$/, "", s); print s
    }')
  [ -n "$v" ] || die "nextflow.config declares no version in its manifest block"
  [ "$(printf '%s\n' "$v" | wc -l)" -eq 1 ] || die "nextflow.config declares more than one manifest version"
  printf '%s\n' "$v"
}

# og_release WANT WHERE: bin/og on stdin has exactly one "# og release:" line,
# and it names WANT. A Nextflow task is keyed on bin/og, not on the binary it
# starts, so with an old line -resume would keep the results of the old og.
og_release() {
  local text v n
  text=$(cat)
  n=$(grep -c '^# og release:' <<< "$text" || true)
  [ "$n" -ne 0 ] || die "bin/og $2 has no '# og release:' line: write '# og release: $1'"
  [ "$n" -eq 1 ] || die "bin/og $2 has more than one '# og release:' line"
  v=$(sed -n 's/^# og release: //p' <<< "$text")
  [ "$v" = "$1" ] || die "bin/og $2 says '# og release: ${v}', and manifest.version is $1: change both in the release pull request, or -resume keeps the results of the old og"
}

tag_sha() {
  [[ "$1" =~ $semver ]] || die "the tag is not of the form vMAJOR.MINOR.PATCH"
  git -C "$ROOT" rev-parse -q --verify "refs/tags/$1^{commit}" \
    || die "tag $1 does not exist or does not point to a commit"
}

# The run name of a full, untraced E2E dispatch: e2e.yml's run-name with
# job=e2e and trace=false. Only these count as E2E release evidence; a newer
# one, failed or queued, still supersedes an older green one. The publisher
# (publish-release.yml newest_dispatch) repeats it; tests/test_release.sh
# checks the three agree.
E2E_DISPATCH_TITLE='E2E dispatch job=e2e trace=false'

# select_dispatch_run FILE LABEL SHA TAG [--with-attempt] [RUNS.JSON...]
# The newest dispatch of .github/workflows/FILE at SHA, dispatched on main
# or on the release tag TAG, must have completed with success. A dispatch on
# main runs main's head, so after main moves only the tag reaches SHA. For
# e2e.yml only full untraced dispatches count (E2E_DISPATCH_TITLE).
select_dispatch_run() {
  local file=$1 label=$2 sha=$3 tag=$4 with_attempt=$5 run id attempt title=""
  shift 5
  [ "$file" != e2e.yml ] || title=$E2E_DISPATCH_TITLE
  run=$(jq -c --arg sha "$sha" --arg tag "$tag" --arg path ".github/workflows/$file" --arg title "$title" '
    .workflow_runs
    | map(select(.head_sha == $sha and .event == "workflow_dispatch"
        and ($title == "" or .display_title == $title) and (
          (.head_branch == "main" and (.path == $path or .path == ($path + "@main")
            or .path == ($path + "@refs/heads/main")))
          or (.head_branch == $tag and (.path == $path or .path == ($path + "@" + $tag)))
          or ((.head_branch == $tag or .head_branch == ("refs/tags/" + $tag) or .head_branch == null)
            and .path == ($path + "@refs/tags/" + $tag))
        )))
    | max_by(.run_number)
  ' "$@") || die "could not read $label workflow runs"
  [ "$run" != null ] || die "no $label run for the tagged commit $sha: dispatch $file${title:+ (job e2e, trace off)} on main while it points at $sha, or on $tag"
  id=$(jq -er '.id | select(type == "number" and . > 0)' <<< "$run") || die "invalid $label run ID"
  jq -e '.status == "completed" and .conclusion == "success"' <<< "$run" >/dev/null \
    || die "$label run $id did not succeed for the tagged commit $sha"
  if [ "$with_attempt" = --with-attempt ]; then
    attempt=$(jq -er '.run_attempt | select(type == "number" and . > 0 and floor == .)' <<< "$run") \
      || die "$label run $id has an invalid latest attempt"
    printf '%s\t%s\n' "$id" "$attempt"
  else
    echo "$id"
  fi
}

select_accuracy_run() { select_dispatch_run hg002-accuracy.yml "HG002 Accuracy" "$@"; }

release_api_entries() {
  local endpoint=$1 key=$2 pages
  pages=$(gh api --paginate --slurp "$endpoint") || die "could not fetch all pages for $endpoint"
  jq -ces --arg key "$key" '
    def natural: type == "number" and . >= 0 and floor == .;
    select(length == 1) | .[0]
    | select(type == "array" and length > 0)
    | .[0].total_count as $total
    | select(($total | natural) and all(.[]; .total_count == $total
        and (.[$key] | type == "array" and length <= 100)))
    | select(all(.[:-1][]; (.[$key] | length == 100)))
    | [.[].[$key][]]
    | select(length == $total and all(.[]; .id | natural and . > 0)
        and (unique_by(.id) | length) == $total)
  ' <<< "$pages" || die "incomplete or malformed API pages for $endpoint"
}

required_push_jobs() {
  cat <<'REQUIRED'
docs.yml|build (strict)
guard.yml|ci-ok
lint.yml|actionlint|data-sources|gitleaks|markdown-links|promtool|shellcheck
nextflow.yml|nextflow (pinned)|nextflow (26.10)
personal-data.yml|personal-data
REQUIRED
}

# E2E runs on no main push. It runs nightly and weekly on main, and a
# release dispatches it at the tagged commit (check_dispatch_jobs).
required_dispatch_jobs() {
  cat <<'REQUIRED'
e2e.yml|e2e
REQUIRED
}

check_workflow_contract() {
  local workflow required definition trigger
  while IFS='|' read -r trigger workflow required; do
    definition=$(yq -o=json '.' "$ROOT/.github/workflows/$workflow") \
      || die "could not read the definition of $workflow"
    # The required jobs use literal names or one literal matrix axis. A job
    # that depends on other jobs needs an explicit aggregate condition, since
    # GitHub otherwise skips it if a dependency fails or is skipped. A job may
    # also skip on some pull requests (Docs build (strict) runs only on batch
    # tips), but only in the one form non_pr_safe accepts, which is true on
    # every event that is not a pull request.
    jq -er --arg required "$required" --arg trigger "$trigger" --arg workflow "$workflow" '
      def scheduled_dispatch:
        .on | type == "object" and (.schedule | type == "array" and length > 0)
          and has("workflow_dispatch");
      def main_push:
        .on | if type == "string" then . == "push"
        elif type == "array" then index("push") != null
        elif type == "object" and has("push") then
          .push | . == null or (type == "object" and
            (keys - ["branches", "tags", "tags-ignore"] | length == 0) and
            ((.branches == null and (has("tags") or has("tags-ignore") | not)) or
             (.branches | type == "array" and index("main") != null and all(.[]; startswith("!") | not))))
        else false end;
      # A condition that is true on every event other than a pull request:
      #   !cancelled() && (github.event_name != "pull_request" || REST)
      # or the same with always() first (\u0027 below is the quote of a
      # GitHub string). REST is free, but its parentheses must stay inside
      # the group, so no "&& ..." can follow the group. Parentheses inside
      # string literals are not counted.
      def non_pr_safe:
        (capture("^(always[(][)]|!cancelled[(][)])&&[(]github[.]event_name!=\u0027pull_request\u0027[|][|](?<rest>.+)[)]$") // null) as $m
        | if $m == null then false
          else $m.rest | gsub("\u0027[^\u0027]*\u0027"; "")
            | (contains("\u0027") | not) and (explode | reduce .[] as $c ({depth: 0, ok: true};
                if $c == 40 then .depth += 1
                elif $c == 41 then (.depth -= 1 | .ok = (.ok and .depth >= 0))
                else . end) | .ok and .depth == 0)
          end;
      # Only a missing or null if means "no condition". A YAML boolean
      # (if: false), an empty expression (${{ }}), or an empty or blank string
      # is a condition GitHub can skip on.
      def condition:
        .if | tostring | gsub("[[:space:]]"; "")
          | sub("^[$][{][{]"; "") | sub("[}][}]$"; "");
      def eligible:
        .["runs-on"] != null and (
          (.if == null and (.needs == null or .needs == []))
          or ((.if | type == "string") and (condition | . == "always()" or . == "!cancelled()" or non_pr_safe)));
      # names: the name each run of a job reports. A name the contract can
      # resolve (a literal, or one literal matrix axis) is a string. Any other
      # name is {pattern}, a regex that stands for every value its
      # expressions could take, so it can still collide with a required name.
      # GitHub appends the matrix values in parentheses unless the name
      # already uses a matrix expression.
      def expr: "[$][{][{](?s:.*?)[}][}]";
      def literal: gsub("(?<c>[.^$|?*+()\\[\\]{}\\\\])"; "\\\(.c)");
      def pattern: {pattern: ("^" + ([splits(expr)] | map(literal) | join(".*")) + "$")};
      def resolved: if test(expr) then pattern else . end;
      def names:
        (.value.name // .key) as $name
        | (.value.strategy.matrix // null) as $matrix
        # Any reference to the matrix context inside an expression counts:
        # matrix.x, the bracket form, or matrix in a function call, inside
        # an expression, with or without spaces and on any line of it. Only
        # the plain ${{ matrix.<axis> }} form resolves below; the rest stays
        # a pattern and fails closed.
        | any($name | match(expr; "g").string;
            test("^[$][{][{](?s:.*?[^[:alnum:]_.])?matrix[^[:alnum:]_]")) as $uses_matrix
        | if $matrix == null then $name | resolved
          elif ($matrix | type == "object" and length == 1)
            and ($matrix | to_entries[0] | .key != "include" and .key != "exclude"
              and (.value | type == "array" and length > 0
                and all(.[]; type == "string" or type == "number" or type == "boolean"))) then
            ($matrix | to_entries[0]) as $axis
            | $axis.value[] as $v
            | if $uses_matrix then
                $name | gsub("[$][{][{][[:space:]]*matrix[.]" + ($axis.key | literal) + "[[:space:]]*[}][}]"; ($v | tostring))
              else $name + " (" + ($v | tostring) + ")" end
            | resolved
          elif $uses_matrix then $name | pattern
          else $name + " (${{ matrix }})" | pattern end;
      def reports($name): if type == "string" then . == $name else . as $p | $name | test($p.pattern) end;
      if $trigger == "push" and (main_push | not) then error("the workflow must run on every main push")
      elif $trigger == "dispatch" and (scheduled_dispatch | not) then
        error("the workflow must run on a schedule and on workflow_dispatch")
      else . end
      | [.jobs | to_entries[] | select(.value | eligible) | names] as $names
      # Every job reports its name in the run, a skipped one too
      # (conclusion "skipped"), so the name must be unique across all jobs.
      | [.jobs | to_entries[] | names] as $possible
      | ($required | split("|"))[] as $name
      | if ($names | map(select(. == $name)) | length) != 1 then
          if $trigger == "push" then error("expected one main-push job named \($name)")
          else error("expected one unconditional job named \($name)") end
        elif ($possible | map(select(type != "string" and reports($name))) | length) != 0 then
          error("a job name in \($workflow) that cannot be resolved may also report as \($name)")
        elif ($possible | map(select(reports($name))) | length) != 1 then
          error("another job in \($workflow) can also report as \($name)")
        else "OK: \($name)" end
    ' <<< "$definition" || die "$workflow does not match the release workflow contract"
  done < <(required_push_jobs | sed 's/^/push|/'; required_dispatch_jobs | sed 's/^/dispatch|/')
}

# require_jobs WORKFLOW ID ATTEMPT SHA REPO NAME...: each NAME is exactly one
# successful job of that run attempt.
require_jobs() {
  local workflow=$1 id=$2 attempt=$3 sha=$4 repo=$5 jobs name
  shift 5
  jobs=$(release_api_entries "repos/$repo/actions/runs/$id/attempts/$attempt/jobs?per_page=100" jobs) \
    || exit 1
  jq -e --argjson id "$id" --argjson attempt "$attempt" --arg sha "$sha" '
    all(.[]; .run_id == $id and .run_attempt == $attempt and .head_sha == $sha)
  ' <<< "$jobs" >/dev/null || die "$workflow run $id returned jobs from outside attempt $attempt or $sha"
  for name in "$@"; do
    jq -e --arg name "$name" '
      map(select(.name == $name)) | length == 1 and .[0].status == "completed" and .[0].conclusion == "success"
    ' <<< "$jobs" >/dev/null || die "$workflow run $id attempt $attempt requires exactly one successful job '$name'"
  done
}

# check_dispatch_jobs SHA REPO TAG: E2E at the tagged commit. A push to main
# starts no E2E run, so the evidence is the newest dispatch of e2e.yml at SHA
# on main or on TAG (select_dispatch_run), and its latest attempt must hold a
# successful e2e, e2e base and every shard leg of a full run: a run with a
# shard missing (a traced run) or failed is refused. The shard count is the
# E2E_SHARDS of the tagged tree's e2e.yml.
check_dispatch_jobs() {
  local sha=$1 repo=$2 tag=$3 workflow required runs row id attempt shards names i
  while IFS='|' read -r workflow required; do
    runs=$(release_api_entries \
      "repos/$repo/actions/workflows/$workflow/runs?event=workflow_dispatch&head_sha=$sha&per_page=100" workflow_runs) \
      || exit 1
    jq -e 'all(.[]; (.event | type == "string") and (.head_sha | type == "string" and test("^[0-9a-f]{40}$"))
      and (has("head_branch") and (.head_branch | type == "string" or type == "null"))
      and (.path | type == "string") and (.run_number | type == "number" and . > 0 and floor == .))
      and (unique_by(.run_number) | length) == length' <<< "$runs" >/dev/null \
      || die "$workflow returned malformed workflow runs"
    row=$(select_dispatch_run "$workflow" "$workflow dispatch" "$sha" "$tag" --with-attempt <<< "{\"workflow_runs\": $runs}") \
      || exit 1
    IFS=$'\t' read -r id attempt <<< "$row"
    names=()
    IFS='|' read -r -a names <<< "$required"
    if [ "$workflow" = e2e.yml ]; then
      shards=$(awk '/^  E2E_SHARDS:/ {print $2}' "$ROOT/.github/workflows/e2e.yml")
      [[ "$shards" =~ ^[1-9][0-9]*$ ]] || die "e2e.yml declares no E2E_SHARDS count"
      names+=("e2e base")
      for ((i = 1; i <= shards; i++)); do names+=("e2e shard $i"); done
    fi
    require_jobs "$workflow" "$id" "$attempt" "$sha" "$repo" "${names[@]}"
    echo "OK: $workflow dispatch run $id attempt $attempt passed its required jobs" >&2
    jq -nc --arg workflow "$workflow" --argjson id "$id" --argjson attempt "$attempt" \
      '{workflow: $workflow, id: $id, attempt: $attempt}'
  done < <(required_dispatch_jobs)
}

check_push_jobs() {
  local sha=$1 repo=$2 workflow required runs run id attempt names
  # These workflows run on every main push. Docs jobs aggregate their
  # path-scoped results inside the workflow.
  while IFS='|' read -r workflow required; do
    runs=$(release_api_entries \
      "repos/$repo/actions/workflows/$workflow/runs?branch=main&event=push&head_sha=$sha&per_page=100" workflow_runs) \
      || exit 1
    jq -e 'all(.[]; (.event | type == "string") and (.head_sha | type == "string" and test("^[0-9a-f]{40}$"))
      and (has("head_branch") and (.head_branch | type == "string" or type == "null")))' <<< "$runs" >/dev/null \
      || die "$workflow returned malformed workflow runs"
    run=$(jq -ce --arg sha "$sha" '
      map(select(.head_sha == $sha and .head_branch == "main" and .event == "push")) | max_by(.id)
    ' <<< "$runs") || die "$workflow has no main push run for the tagged commit $sha"
    id=$(jq -r '.id' <<< "$run")
    jq -e --arg path ".github/workflows/$workflow" '
      .path == $path or .path == ($path + "@main") or .path == ($path + "@refs/heads/main")
    ' <<< "$run" >/dev/null || die "$workflow run $id has an unexpected workflow path"
    attempt=$(jq -er '.run_attempt | select(type == "number" and . > 0 and floor == .)' <<< "$run") \
      || die "$workflow run $id has an invalid latest attempt"
    jq -e '.status == "completed" and .conclusion == "success"' <<< "$run" >/dev/null \
      || die "$workflow main push run $id attempt $attempt did not succeed for the tagged commit $sha"
    names=()
    IFS='|' read -r -a names <<< "$required"
    require_jobs "$workflow" "$id" "$attempt" "$sha" "$repo" "${names[@]}"
    echo "OK: $workflow main push run $id attempt $attempt passed its required jobs" >&2
    jq -nc --arg workflow "$workflow" --argjson id "$id" --argjson attempt "$attempt" \
  '{workflow: $workflow, id: $id, attempt: $attempt}'
  done < <(required_push_jobs)
}

case "$MODE" in
  tag)
    TAG=${1:?Usage: $0 tag TAG}
    [ $# -eq 1 ] || die "tag takes one argument, TAG; the release notes come from scripts/ci/release-notes.sh"
    src=$(tag_sha "$TAG")
    declared=$(git -C "$ROOT" show "${src}:nextflow.config" | manifest_version)
    [ "v${declared}" = "$TAG" ] \
      || die "tag ${TAG} does not match the version nextflow.config declares at that commit (${declared}): bump manifest.version in a pull request, then tag the merged commit"
    echo "OK: ${TAG} matches manifest.version"
    launcher=$(git -C "$ROOT" show "${src}:bin/og") || die "${TAG} has no bin/og"
    og_release "$declared" "at ${TAG}" <<< "$launcher"
    echo "OK: the release line of bin/og matches ${TAG}"
    left=$(git -C "$ROOT" ls-tree --name-only "${TAG}" changelog.d/ | grep -vxF changelog.d/README.md || true)
    [ -z "$left" ] \
      || die "${TAG} still holds changelog fragments, so its notes would leave them out: run scripts/ci/changelog-fragments.sh join in the release pull request, then tag the merged commit (${left//$'\n'/ })"
    echo "OK: no changelog fragment is left out of the ${TAG} entry"
    ;;
  tag-sha)
    [ $# -eq 1 ] || die "tag-sha takes one argument, TAG"
    tag_sha "$1"
    ;;
  remote-tag)
    [ $# -eq 2 ] && [[ "$1" =~ $semver && "$2" =~ ^[0-9a-f]{40}$ ]] \
      || die "remote-tag needs a release tag and commit SHA"
    tag_ref="refs/tags/$1"
    refs=$(git -C "$ROOT" ls-remote --exit-code origin "$tag_ref" "$tag_ref^{}") \
      || die "could not read $tag_ref from origin"
    remote_sha=$(awk -v ref="$tag_ref" '$2 == ref {tag=$1} $2 == ref "^{}" {peeled=$1}
      END {print (peeled ? peeled : tag)}' <<< "$refs")
    [ "$remote_sha" = "$2" ] || die "$tag_ref no longer points to the built commit $2"
    ;;
  source)
    [ $# -eq 2 ] && [[ "$1" =~ ^[0-9a-f]{40}$ ]] || die "source needs a commit SHA and source file"
    if [ ! -f "$2" ] || ! cmp -s "$2" <(printf '%s\n' "$1"); then
      die "release artifact source revision does not match $1"
    fi
    ;;
  checks-fetch)
    [ "$#" -eq 3 ] && [[ "$1" =~ ^[0-9a-f]{40}$ && "$2" =~ ^[a-zA-Z0-9_.-]+/[a-zA-Z0-9_.-]+$ && "$3" =~ $semver ]] \
      || die "expected a commit SHA, repository and release tag for the required release jobs"
    check_push_jobs "$1" "$2"
    check_dispatch_jobs "$1" "$2" "$3"
    ;;
  workflow-contract)
    [ $# -eq 0 ] || die "workflow-contract takes no arguments"
    check_workflow_contract
    ;;
  accuracy)
    SHA=${1:?Usage: $0 accuracy SHA RUNS.JSON TAG}
    RUNS=${2:?Usage: $0 accuracy SHA RUNS.JSON TAG}
    [ $# -eq 3 ] && [[ "$SHA" =~ ^[0-9a-f]{40}$ && "$3" =~ $semver ]] \
      || die "expected a commit SHA, HG002 workflow runs and release tag"
    select_accuracy_run "$SHA" "$3" "" "$RUNS"
    ;;
  accuracy-fetch)
    if ! [[ "$#" -eq 3 || ("$#" -eq 4 && "$4" == --with-attempt) ]] ||
        ! [[ "$1" =~ ^[0-9a-f]{40}$ && "$2" =~ ^[a-zA-Z0-9_.-]+/[a-zA-Z0-9_.-]+$ && "$3" =~ $semver ]]; then
      die "expected a commit SHA, repository and release tag for HG002 workflow runs"
    fi
    SHA=$1
    if ! pages=$(gh api --paginate --slurp \
      "repos/$2/actions/workflows/hg002-accuracy.yml/runs?head_sha=$SHA&event=workflow_dispatch&per_page=100"); then
      die "could not fetch all HG002 Accuracy workflow run pages"
    fi
    runs=$(jq -ces '
      def natural: type == "number" and . >= 0 and floor == .;
      def positive: natural and . > 0;
      def valid_run:
        type == "object" and (.id | positive) and (.run_number | positive)
        and (.head_sha | type == "string" and test("^[0-9a-f]{40}$"))
        and (has("head_branch") and (.head_branch | type == "string" or type == "null"))
        and (.event | type == "string")
        and (.path | type == "string") and (.status | type == "string")
        and (has("conclusion") and (.conclusion | type == "string" or type == "null"));
      select(length == 1) | .[0]
      | select(type == "array" and length > 0)
      | .[0].total_count as $total
      | select(all(.[]; type == "object" and (.total_count | natural and . == $total)
                   and (.workflow_runs | type == "array" and length <= 100 and all(.[]; valid_run))))
      | select(all(.[:-1][]; (.workflow_runs | length == 100)))
      | select(length == 1 or (.[-1].workflow_runs | length > 0))
      | [.[].workflow_runs[]]
      | select(length == $total and (unique_by(.id) | length) == $total
               and (unique_by(.run_number) | length) == $total)
      | {workflow_runs: .}
    ' <<< "$pages") || die "HG002 Accuracy workflow run pages are incomplete or malformed"
    select_accuracy_run "$SHA" "$3" "${4:-}" <<< "$runs"
    ;;
  accuracy-source)
    [ $# -eq 3 ] && [[ "$2" =~ ^[0-9a-f]{40}$ ]] || die "expected an accuracy dispatch ref, commit SHA and protection status"
    [ "$(git -C "$ROOT" rev-parse HEAD)" = "$2" ] || die "accuracy checkout does not match the event SHA"
    case "$1" in
      refs/heads/main) ;;
      refs/tags/*)
        [ "$3" = true ] || die "accuracy dispatch requires a protected release tag"
      src=$(tag_sha "${1#refs/tags/}")
        [ "$src" = "$2" ] || die "accuracy dispatch must match the peeled tag commit"
        ;;
      *) die "dispatch HG002 Accuracy from main or the release tag" ;;
    esac
    git -C "$ROOT" merge-base --is-ancestor "$2" origin/main \
      || die "accuracy dispatch commit is not on main"
    ;;
  release-source)
    [ $# -eq 4 ] || die "expected an event, ref, GitHub event SHA and release tag"
    src=$(tag_sha "$4")
    case "$1:$2" in
      "push:refs/tags/$4"|"workflow_dispatch:refs/tags/$4"|workflow_dispatch:refs/heads/main) ;;
      *) die "dispatch the release workflow from refs/tags/$4" ;;
    esac
    [ "$src" = "$3" ] || die "GitHub event SHA does not match $4; dispatch the release workflow from refs/tags/$4"
    echo "$src"
    ;;
  declared)
    declared=$(manifest_version < "${ROOT}/nextflow.config")
    [[ "v${declared}" =~ $semver ]] || die "nextflow.config declares version '${declared}', which is not MAJOR.MINOR.PATCH"
    [ -f "${ROOT}/bin/og" ] || die "there is no bin/og"
    og_release "$declared" "in this checkout" < "${ROOT}/bin/og"
    echo "OK: declared version ${declared}"
    ;;
  dist)
    DIST=${1:?Usage: $0 dist DIR}
    sums="${DIST}/SHA256SUMS"
    [ -s "$sums" ] || die "${DIST} has no SHA256SUMS"
    for f in og-linux-x86_64 og-linux-aarch64 og-darwin-arm64 og-darwin-x86_64 THIRD-PARTY-LICENSES.txt; do
      [ -s "${DIST}/${f}" ] || die "${DIST} has no ${f}, or it is empty"
      want=$(awk -v f="$f" '$2 == f || $2 == "*" f {print $1}' "$sums")
      [ "$(printf '%s\n' "$want" | grep -c .)" -eq 1 ] || die "SHA256SUMS must list ${f} once"
      if command -v sha256sum > /dev/null 2>&1; then got=$(sha256sum "${DIST}/${f}"); else got=$(shasum -a 256 "${DIST}/${f}"); fi
      [ "${got%% *}" = "$want" ] || die "${f} does not match its SHA256SUMS line"
      echo "${want}  ${f}"
    done
    lic="${DIST}/THIRD-PARTY-LICENSES.txt"
    grep -qE '^Crates \([1-9][0-9]*\)$' "$lic" || die "THIRD-PARTY-LICENSES.txt lists no crates"
    grep -qE '^For Rust standard library: ' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry the Rust standard library's notices"
    grep -qE '^For musl libc: COPYRIGHT$' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry musl's licence"
    grep -qE '^For hts-sys [^:]+: htslib/LICENSE$' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry htslib's licence (hts-sys htslib/LICENSE)"
    grep -qE '^For hts-sys [^:]+: htslib/htscodecs/LICENSE\.md$' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry htscodecs' licence (hts-sys htslib/htscodecs/LICENSE.md)"
    echo "OK: the og binaries and THIRD-PARTY-LICENSES.txt match SHA256SUMS, and the notices of the Rust standard library, musl, htslib and htscodecs are in it"
    ;;
  *)
    die "usage: $0 [--repo DIR] {tag TAG | tag-sha TAG | remote-tag TAG SHA | source SHA FILE | checks-fetch SHA REPO TAG | workflow-contract | accuracy SHA RUNS.JSON TAG | accuracy-fetch SHA REPO TAG [--with-attempt] | accuracy-source REF EVENT_SHA REF_PROTECTED | release-source EVENT REF EVENT_SHA TAG | declared | dist DIR}"
    ;;
esac
