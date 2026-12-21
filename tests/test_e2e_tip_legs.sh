#!/usr/bin/env bash
# On a PR only a same-repository tip starts e2e-scope and the e2e
# aggregator. Below that outer guard, exercise the existing leg selector
# and its fallback for each kind of input, including unreachable car inputs.
#   The step legs of e2e-scope reads the tip key and the dependency key,
#   written exactly as every workflow writes them, runs only on a pull
#   request in scope, and the job output run takes its answer first; the
#   output deferred reaches the job e2e, which runs unless the run was
#   cancelled, so a skipped leg can never skip the required check.
#   Its run: script and the first step of the job e2e are then run for each
#   kind of run: a plain branch, lander/ and review/ tips, renovate/,
#   dependabot/ and deps/ updates, a fork that names its branch lander/,
#   a branch out of scope, a push, a schedule and a dispatch. Every leg job
#   must wait on e2e-plan, which waits on that output.
#   Then the same checks run on planted copies of e2e.yml, each of which must
#   fail: a non-tip pull request that still runs the legs (the output read
#   in the wrong order, or from the scope step alone, or the step writing
#   true), a tip or a dependency update that skips them, a key without
#   review/, a step that also runs on a push, a leg that does not wait on
#   the plan, a job e2e that is skipped with the legs, an output deferred
#   that is not wired, and a gate that fails a deferred pull request or
#   skips the results of a tip.
# Needs Mike Farah's yq v4, as tests/test_release.sh does.
# shellcheck disable=SC2016  # ${{ }} is workflow text for yq, never expanded here
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
WF="${REPO}/.github/workflows/e2e.yml"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

command -v yq > /dev/null || { echo "FAIL yq (Mike Farah's v4) is needed"; exit 1; }

SAME="github.event_name == 'pull_request' && github.event.pull_request.head.repo.full_name == github.repository"
TIP_KEY="${SAME} && (startsWith(github.head_ref, 'lander/') || startsWith(github.head_ref, 'review/'))"
DEP_KEY="${SAME} && (startsWith(github.head_ref, 'renovate/') || startsWith(github.head_ref, 'dependabot/') || startsWith(github.head_ref, 'deps/'))"
GATE="(github.event_name != 'pull_request' || (${TIP_KEY}))"
LEGS_IF="\${{ github.event_name == 'pull_request' && steps.scope.outputs.run == 'true' }}"
RUN_OUT="\${{ steps.legs.outputs.run || steps.scope.outputs.run }}"

# The kinds of run: EVENT SAME_REPO HEAD_REF SCOPE_RUN WANT_LEGS WANT_DEFERRED.
# SCOPE_RUN is what the step scope answered; WANT_LEGS whether the legs run.
SCENARIOS=(
  "pull_request true  feature/x         true  false true"
  "pull_request true  t3/fix-something  true  false true"
  "pull_request true  lander/tidy-b3    true  true  -"
  "pull_request true  review/batch-7    true  true  -"
  "pull_request true  renovate/samtools true  true  -"
  "pull_request true  dependabot/cargo  true  true  -"
  "pull_request true  deps/bump-vep     true  true  -"
  "pull_request false lander/tidy-b3    true  false true"
  "pull_request false renovate/x        true  false true"
  "pull_request true  xlander/foo       true  false true"
  "pull_request true  feature/x         false false -"
  "pull_request true  lander/tidy-b3    false false -"
  "push         true  -                 true  true  -"
  "schedule     true  -                 true  true  -"
  "workflow_dispatch true -             true  true  -"
)

# key PREFIXES... : the value GitHub gives the key for this scenario.
key() {
  local p
  [ "$EVENT" = pull_request ] && [ "$SAMEREPO" = true ] || { echo false; return; }
  for p in "$@"; do [[ "$REF" == "$p"* ]] && { echo true; return; }; done
  echo false
}

# output_run EXPR LEGS SCOPE: the value of e2e-scope's output run, given the
# outputs of the steps legs and scope ("" when a step did not run or wrote
# nothing). Only a || chain of steps.<id>.outputs.run terms is understood.
output_run() {
  local expr=$1 legs=$2 scope=$3 term v
  [[ "$expr" =~ ^\$\{\{\ (.*)\ \}\}$ ]] || return 1
  expr=${BASH_REMATCH[1]}
  while :; do
    term=${expr%% || *}
    case "$term" in
      steps.legs.outputs.run) v=$legs ;;
      steps.scope.outputs.run) v=$scope ;;
      *) return 1 ;;
    esac
    [ -n "$v" ] && { echo "$v"; return 0; }
    [ "$term" = "$expr" ] && { echo ""; return 0; }
    expr=${expr#* || }
  done
}

# check FILE: every rule above on one copy of e2e.yml; prints each failure
# and returns non-zero when there was one.
check() {
  local f=$1 n=0 out
  local legs_if tip dep script runout gate idx_scope idx_legs job
  say() { echo "  $*"; n=$((n + 1)); }

  runout=$(yq -r '.jobs."e2e-scope".outputs.run' "$f")
  [ "$runout" = "$RUN_OUT" ] || say "e2e-scope's output run is '${runout}', not '${RUN_OUT}'"
  idx_scope=$(yq -r '.jobs."e2e-scope".steps | to_entries | .[] | select(.value.id == "scope") | .key' "$f")
  idx_legs=$(yq -r '.jobs."e2e-scope".steps | to_entries | .[] | select(.value.id == "legs") | .key' "$f")
  if [ -z "$idx_legs" ] || [ -z "$idx_scope" ] || [ "$idx_legs" -le "$idx_scope" ]; then
    say "e2e-scope has no step legs after the step scope (scope ${idx_scope:-none}, legs ${idx_legs:-none})"
    echo "  ${n} rule(s) broken"; return 1
  fi
  legs_if=$(yq -r '.jobs."e2e-scope".steps[] | select(.id == "legs") | .if' "$f")
  [ "$legs_if" = "$LEGS_IF" ] || say "the step legs runs on '${legs_if}', not '${LEGS_IF}'"
  tip=$(yq -r '.jobs."e2e-scope".steps[] | select(.id == "legs") | .env.TIP' "$f")
  [ "$tip" = "\${{ ${TIP_KEY} }}" ] || say "the step legs reads TIP as '${tip}', not the tip key"
  dep=$(yq -r '.jobs."e2e-scope".steps[] | select(.id == "legs") | .env.DEP' "$f")
  [ "$dep" = "\${{ ${DEP_KEY} }}" ] || say "the step legs reads DEP as '${dep}', not the dependency key"
  script="${T}/legs.sh"
  yq -r '.jobs."e2e-scope".steps[] | select(.id == "legs") | .run' "$f" > "$script"
  gate="${T}/gate.sh"
  yq -r '.jobs.e2e.steps[] | select(.id == "scope") | .run' "$f" > "$gate"

  local v
  v=$(yq -r '.jobs."e2e-scope".outputs.deferred' "$f")
  [ "$v" = "\${{ steps.legs.outputs.deferred }}" ] || say "e2e-scope's output deferred is '${v}', not steps.legs.outputs.deferred"
  v=$(yq -r '.jobs.e2e.steps[] | select(.id == "scope") | .env.DEFERRED' "$f")
  [ "$v" = "\${{ needs.e2e-scope.outputs.deferred }}" ] || say "the job e2e reads DEFERRED as '${v}', not needs.e2e-scope.outputs.deferred"
  v=$(yq -r '.jobs.e2e.steps[] | select(.id == "scope") | .env.RUN' "$f")
  [ "$v" = "\${{ needs.e2e-scope.outputs.run }}" ] || say "the job e2e reads RUN as '${v}', not needs.e2e-scope.outputs.run"
  # A tip must still aggregate skipped legs. A car must start neither job.
  v=$(yq -r '.jobs."e2e-scope".if' "$f")
  [ "$v" = "\${{ ${GATE} }}" ] || say "the job e2e-scope runs on '${v}' without the train gate"
  v=$(yq -r '.jobs.e2e.if' "$f")
  [ "$v" = "\${{ !cancelled() && ${GATE} }}" ] || say "the job e2e runs on '${v}' without the train gate"

  # Every leg (a job on OG_HEAVY_RUNNER) and og wait on e2e-plan or on the
  # scope's run output, so no leg can start when run is false.
  for job in e2e-plan og; do
    yq -r ".jobs.\"${job}\".if" "$f" | grep -F "needs.e2e-scope.outputs.run == 'true'" > /dev/null \
      || say "the job ${job} does not wait on needs.e2e-scope.outputs.run == 'true'"
  done
  while read -r job; do
    [ -n "$job" ] || continue
    yq -r ".jobs.\"${job}\".if" "$f" | grep -F "needs.e2e-plan.result == 'success'" > /dev/null \
      || say "the leg ${job} does not wait on needs.e2e-plan.result == 'success'"
  done < <(yq -r '.jobs | to_entries | .[] | select(.value."runs-on" | test("OG_HEAVY_RUNNER")) | .key' "$f")
  [ -n "$(yq -r '.jobs | to_entries | .[] | select(.value."runs-on" | test("OG_HEAVY_RUNNER")) | .key' "$f")" ] \
    || say "no leg job (runs-on OG_HEAVY_RUNNER) found"

  local s EVENT SAMEREPO REF scope_run want want_def legs_run legs_def run legs gout grc
  for s in "${SCENARIOS[@]}"; do
    read -r EVENT SAMEREPO REF scope_run want want_def <<< "$s"
    legs_run="" legs_def=""
    # The step's if:, as LEGS_IF above says it.
    if [ "$EVENT" = pull_request ] && [ "$scope_run" = true ]; then
      : > "${T}/out"
      if ! out=$(TIP=$(key lander/ review/) DEP=$(key renovate/ dependabot/ deps/) \
                 GITHUB_OUTPUT="${T}/out" GITHUB_STEP_SUMMARY=/dev/null bash -e "$script" 2>&1); then
        say "${s}: the step legs failed: ${out}"; continue
      fi
      legs_run=$(sed -n 's/^run=//p' "${T}/out" | tail -n 1)
      legs_def=$(sed -n 's/^deferred=//p' "${T}/out" | tail -n 1)
    fi
    # The job output, evaluated from the file: each term of a || chain is
    # steps.<id>.outputs.run, and the first that is not empty wins.
    if ! run=$(output_run "$runout" "$legs_run" "$scope_run"); then
      say "${s}: cannot read the output run '${runout}'"; continue
    fi
    legs=false; [ "$run" = true ] && legs=true
    [ "$legs" = "$want" ] || say "${s}: the legs run=${legs}, want ${want}"
    if [ "$want_def" = true ] && [ "$legs_def" != true ]; then
      say "${s}: not marked deferred"
    fi
    if [ "$want_def" != true ] && [ -n "$legs_def" ]; then
      say "${s}: marked deferred=${legs_def}"
    fi
    # The required check: when no leg runs, it must pass and skip the rest.
    if [ "$legs" = false ]; then
      : > "${T}/gout"
      grc=0
      gout=$(SCOPE=success RUN="$run" DEFERRED="$legs_def" GITHUB_OUTPUT="${T}/gout" \
             GITHUB_STEP_SUMMARY=/dev/null bash -e "$gate" 2>&1) || grc=$?
      if [ "$grc" -ne 0 ] || ! grep -qx 'skip=true' "${T}/gout"; then
        say "${s}: the job e2e did not pass with its cases skipped (exit ${grc}): ${gout}"
      fi
      if [ "$want_def" = true ] && ! grep -qF 'batch tip' <<< "$gout"; then
        say "${s}: the job e2e does not say the batch tip runs the cases: ${gout}"
      fi
      if [ "$want_def" != true ] && ! grep -qF 'No e2e cases are in scope' <<< "$gout"; then
        say "${s}: the job e2e does not say no case is in scope: ${gout}"
      fi
    else
      # With legs, the gate must go on to read their results.
      : > "${T}/gout"
      grc=0
      gout=$(SCOPE=success RUN="$run" DEFERRED="$legs_def" GITHUB_OUTPUT="${T}/gout" \
             GITHUB_STEP_SUMMARY=/dev/null bash -e "$gate" 2>&1) || grc=$?
      if [ "$grc" -ne 0 ] || grep -q 'skip=' "${T}/gout"; then
        say "${s}: the job e2e skipped or failed its result check (exit ${grc}): ${gout}"
      fi
    fi
  done
  # Fail closed: a key that is neither true nor false stops the step.
  if TIP=maybe DEP=false GITHUB_OUTPUT="${T}/out" GITHUB_STEP_SUMMARY=/dev/null bash -e "$script" > /dev/null 2>&1; then
    say "the step legs accepted TIP=maybe"
  fi
  if TIP=true DEP=true GITHUB_OUTPUT="${T}/out" GITHUB_STEP_SUMMARY=/dev/null bash -e "$script" > /dev/null 2>&1; then
    say "the step legs accepted both keys true"
  fi
  [ "$n" -eq 0 ] || { echo "  ${n} rule(s) broken"; return 1; }
}

if out=$(check "$WF" 2>&1); then
  ok "e2e.yml: only tips start PR jobs and the leg selector passes its controls"
else
  bad "e2e.yml breaks the rules:"$'\n'"${out}"
fi

# plant NAME CAUSE YQ-EXPR: a copy of e2e.yml with one fault. check must
# refuse it and name CAUSE, so a plant that broke something else cannot pass.
# The copy is compared with a yq rewrite of the real file, so a plant that
# matched nothing is caught too.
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
L='(.jobs."e2e-scope".steps[] | select(.id == "legs")'
G='(.jobs.e2e.steps[] | select(.id == "scope")'
plant "output from the scope step only (non-tip runs legs)" "feature/x         true  false true: the legs run=true" \
  '.jobs."e2e-scope".outputs.run = "${{ steps.scope.outputs.run }}"'
plant "output read scope first (non-tip runs legs)" "feature/x         true  false true: the legs run=true" \
  '.jobs."e2e-scope".outputs.run = "${{ steps.scope.outputs.run || steps.legs.outputs.run }}"'
plant "step writes run=true for a plain branch (non-tip runs legs)" "feature/x         true  false true: the legs run=true" \
  "${L} | .run) |= sub(\"echo \\\"run=false\\\"\"; \"echo \\\"run=true\\\"\")"
plant "step defers a tip (tip skips legs)" "lander/tidy-b3    true  true  -: the legs run=false" \
  "${L} | .run) |= (sub(\"true:false\\\\)\"; \"true:xx)\") | sub(\"false:false\\\\)\"; \"false:false|true:false)\"))"
plant "step defers a dependency update (update skips legs)" "deps/bump-vep     true  true  -: the legs run=false" \
  "${L} | .run) |= (sub(\"false:true\\\\)\"; \"false:xx)\") | sub(\"false:false\\\\)\"; \"false:false|false:true)\"))"
plant "tip key without review/" "reads TIP as" \
  "${L} | .env.TIP) |= sub(\" \\\\|\\\\| startsWith\\\\(github.head_ref, 'review/'\\\\)\"; \"\")"
plant "dependency key that lets forks in" "reads DEP as" \
  "${L} | .env.DEP) |= sub(\" && github.event.pull_request.head.repo.full_name == github.repository\"; \"\")"
plant "step also runs on a push" "the step legs runs on" \
  "${L} | .if) = \"\${{ steps.scope.outputs.run == 'true' }}\""
plant "step before the scope step" "no step legs after the step scope" \
  '.jobs."e2e-scope".steps |= ([.[] | select(.id == "legs")] + [.[] | select(.id != "legs")])'
plant "og does not wait on the scope's answer" "the job og does not wait" \
  '.jobs.og.if = "${{ !cancelled() }}"'
plant "a shard leg does not wait on the plan" "the leg e2e-shards does not wait" \
  '.jobs."e2e-shards".if = "${{ !cancelled() && needs.e2e-base.result == '"'success'"' }}"'
plant "scope runs on cars" "the job e2e-scope runs on" 'del(.jobs."e2e-scope".if)'
plant "the required check skipped when the legs are" "the job e2e runs on" \
  'del(.jobs.e2e.if)'
plant "output deferred not wired" "output deferred is" \
  'del(.jobs."e2e-scope".outputs.deferred)'
plant "gate skips the result check of a tip" "skipped or failed its result check" \
  "${G} | .run) |= sub(\"true\\) ;;\"; \"true) echo skip=true >> \\\"\\\$GITHUB_OUTPUT\\\" ;;\")"
plant "gate fails a deferred pull request" "the job e2e did not pass" \
  "${G} | .run) |= sub(\"if \\\\[ \\\"\\\\\$DEFERRED\\\" = true \\\\]; then\"; \"if [ \\\"\\\$DEFERRED\\\" = true ]; then exit 1;\")"

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All E2E tip-legs checks passed."
