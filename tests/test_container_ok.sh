#!/usr/bin/env bash
# container-ok of .github/workflows/container-test.yml, run as the workflow
# writes it, on the job results that can reach it.
#   pinned-images may be skipped only when plan said pinned=false: a skip with
#   pinned=true or no answer, a failure or a cancel turns container-ok red. A
#   failed plan, and a picked image whose smoke or manifest did not pass, turn
#   it red too. The pinned-images job is gated on that same plan output.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
WF="${REPO}/.github/workflows/container-test.yml"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0

# The run: block of container-ok's step, its indentation removed.
awk '
  /^  container-ok:$/ { job = 1; next }
  job && /^  [a-z]/ { job = 0 }
  job && /^        run: \|$/ { run = 1; next }
  run && /^          / { sub(/^          /, ""); print; next }
  run && /^$/ { print; next }
  run { run = 0 }
' "$WF" > "${T}/gate.sh"
if ! grep -q 'PINNED_SCOPE' "${T}/gate.sh"; then
  echo "FAIL the container-ok script was not found in ${WF#"$REPO"/} (or no longer reads PINNED_SCOPE)"
  exit 1
fi

# gate WANT DESCRIPTION PLAN MANIFEST SMOKE PINNED PINNED_SCOPE IMAGES
gate() {
  local want=$1 desc=$2 rc=0 out
  out=$(env -i PATH="$PATH" PLAN="$3" MANIFEST="$4" SMOKE="$5" PINNED="$6" PINNED_SCOPE="$7" IMAGES="$8" \
        bash -e "${T}/gate.sh" 2>&1) || rc=$?
  if { [ "$want" = green ] && [ "$rc" -eq 0 ]; } || { [ "$want" = red ] && [ "$rc" -ne 0 ]; }; then
    echo "PASS ${desc} (${want})"
  else
    echo "FAIL ${desc}: want ${want}, exit ${rc}: ${out}"; fails=$((fails + 1))
  fi
}

ONE='[{"var":"A_IMAGE","rows":""}]'
gate green "nothing picked, pinned-images out of scope and skipped" success skipped skipped skipped false '[]'
gate green "nothing picked, pinned-images in scope and passed"      success skipped skipped success true '[]'
gate green "an image picked and passed, pinned-images out of scope" success success success skipped false "$ONE"
gate red   "pinned-images skipped while plan said in scope"         success skipped skipped skipped true '[]'
gate red   "pinned-images skipped with no answer from plan"         success skipped skipped skipped '' '[]'
gate red   "pinned-images skipped with a malformed answer"          success skipped skipped skipped no '[]'
gate red   "pinned-images failed while out of scope"                success skipped skipped failure false '[]'
gate red   "pinned-images cancelled while out of scope"             success skipped skipped cancelled false '[]'
gate red   "pinned-images failed in scope"                          success skipped skipped failure true '[]'
gate red   "plan failed"                                            failure skipped skipped skipped false '[]'
gate red   "an image picked, smoke failed"                          success success failure skipped false "$ONE"
gate red   "an image picked, smoke skipped"                         success success skipped skipped false "$ONE"
gate red   "an image picked, manifest failed"                       success failure success skipped false "$ONE"

# The job itself is gated on plan's answer, so the skip container-ok accepts
# is the one plan asked for.
# No pipe into grep -q: under pipefail, awk killed by SIGPIPE when grep
# exits at the match would read as a missing gate (it did on a batch tip).
job=$(awk '/^  pinned-images:$/ { j = 1; next } j && /^  [a-z]/ { j = 0 } j' "$WF")
# The train-only gate (scripts/ci/check-ci-keys.sh) wraps a pull request job's
# condition as ${{ <gate> && (<condition>) }}; the condition inside must be the
# same.
pinned_if=$(grep -m1 '^    if: ' <<< "$job" || true)
# shellcheck disable=SC2016 # a literal ${{, not an expansion
case "$pinned_if" in
  "    if: needs.plan.outputs.pinned != 'false'" | \
  '    if: ${{ (github.event_name != '\''pull_request'\'' || '*") && (needs.plan.outputs.pinned != 'false') }}") pinned_ok=1 ;;
  *) pinned_ok=0 ;;
esac
if [ "$pinned_ok" -eq 1 ]; then
  echo "PASS pinned-images runs unless plan said pinned=false"
else
  echo "FAIL pinned-images is not gated on needs.plan.outputs.pinned != 'false'"; fails=$((fails + 1))
fi
if grep -qxF "      pinned: \${{ steps.pinned.outputs.run }}" "$WF"; then
  echo "PASS plan exports its pinned-images answer"
else
  echo "FAIL plan does not export pinned: \${{ steps.pinned.outputs.run }}"; fails=$((fails + 1))
fi

if [ "$fails" -gt 0 ]; then echo "${fails} case(s) failed"; exit 1; fi
echo "all cases passed"
