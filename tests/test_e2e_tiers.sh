#!/usr/bin/env bash
# Exercise the tier selector and the actual workflow steps without a dispatch.
# shellcheck disable=SC2016  # GitHub expressions are literal workflow text
set -euo pipefail
cd "$(dirname "$0")/.."
wf=.github/workflows/e2e.yml
tiers=scripts/ci/e2e-tiers.sh
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# The real table has to cover today's case files, including newly added ones.
"$tiers" check
export E2E_TIERS="$tmp/tiers" E2E_CASE_DIR="$tmp/cases" E2E_TIMES="$tmp/times" E2E_PATHS="$tmp/paths"
mkdir "$E2E_CASE_DIR"
a=nextflow-from-fastq-1-bash
b=nextflow-from-fastq-2-nextflow
printf 'base1\tbase\t1\t-\n%s\tshard\t1\t-\n%s\tshard\t1\t%s\n' first "$a" first > "$E2E_TIMES"
printf '%s\tshard\t2\t%s\nother\tshard\t4\t-\nunrelated\tshard\t1\t-\n' "$b" "$a" >> "$E2E_TIMES"
while read -r c _; do
  : > "$E2E_CASE_DIR/$c.sh"
  path=-
  if [ "$c" = other ]; then path=bin/og; fi
  printf '%s\t%s\n' "$c" "$path" >> "$E2E_PATHS"
done < "$E2E_TIMES"
{
  echo '# case, tier, reason'
  printf 'base1\tcore\tshared outputs\n%s\tcore\tparity\n' "$b"
  printf '%s\tscheduled\textra coverage\n' "$a" first other unrelated
} > "$E2E_TIERS"
core="first $a $b"
[ "$("$tiers" select | paste -sd' ' -)" = "$core" ] || fail "transitive needs or base exclusion"

reject() {
  if E2E_TIERS="$tmp/bad" "$tiers" select > "$tmp/out" 2> "$tmp/err"; then fail "accepted $1"; fi
  grep -qF "$1" "$tmp/err" || fail "unexpected error for $1: $(cat "$tmp/err")"
  [ ! -s "$tmp/out" ] || fail "printed a partial selection"
}
sed '/^other/d' "$E2E_TIERS" > "$tmp/bad"; reject 'missing tier for other'
sed 's/^other/ghost/' "$E2E_TIERS" > "$tmp/bad"; reject 'unknown case ghost'
cat "$E2E_TIERS" "$E2E_TIERS" > "$tmp/bad"; reject 'duplicate tier'
sed '/^other/s/scheduled/later/' "$E2E_TIERS" > "$tmp/bad"; reject 'unknown tier'
sed '/^other/s/extra coverage/ /' "$E2E_TIERS" > "$tmp/bad"; reject 'expected case, tier and reason'
sed '/^base1[[:space:]]/s/core/scheduled/' "$E2E_TIERS" > "$tmp/bad"; reject 'must be core'
sed "/^$b/s/core/scheduled/" "$E2E_TIERS" > "$tmp/bad"; reject 'no core shard cases'
cp -f "$E2E_TIERS" "$tmp/bad"
sed "/^$b/s/$a/ghost/" "$E2E_TIMES" > "$tmp/bad-times"
E2E_TIMES="$tmp/bad-times" reject 'needs ghost'
echo "PASS tier coverage, closure and invalid tables"

# Replay the actual scope step. Supply only the changed path and label reply.
mkdir "$tmp/bin"
cat > "$tmp/bin/git" <<'GIT'
#!/usr/bin/env bash
if [[ $1 == diff ]]; then
  if [[ $3 == --name-only ]]; then echo "$CHANGED"; fi
else
  exec "$REAL_GIT" "$@"
fi
GIT
printf '#!/usr/bin/env bash\n[ "$LABEL" != error ] || exit 1\nprintf "%%s" "$LABEL"\n' > "$tmp/bin/gh"
chmod +x "$tmp/bin/"*
REAL_GIT=$(command -v git)
export REAL_GIT PATH="$tmp/bin:$PATH" RUNNER_TEMP="$tmp" GITHUB_OUTPUT="$tmp/output" GITHUB_STEP_SUMMARY=/dev/null
export GITHUB_REPOSITORY=test/repo PR=1 BASE=before HEAD_SHA=after
yq -er '.jobs.e2e-scope.steps[] | select(.id == "scope") | .run' "$wf" > "$tmp/scope"
scope() {
  local want=$1
  : > "$GITHUB_OUTPUT"
  if bash -e "$tmp/scope" > "$tmp/log" 2>&1; then
    [ "$want" != error ] || fail "accepted invalid scope"
    [ "$(paste -sd' ' "$GITHUB_OUTPUT")" = "$want" ] || fail "wanted $want, got $(cat "$GITHUB_OUTPUT")"
  else
    [ "$want" = error ] || fail "scope failed: $(cat "$tmp/log")"
    [ ! -s "$GITHUB_OUTPUT" ] || fail "invalid scope wrote an answer"
  fi
}
export EVENT=pull_request LABEL='' TIP=true CHANGED=main.nf
scope "core=true run=true select=$core"
CHANGED=tests/e2e/other.sh scope "core=true run=true select=$core"
CHANGED=docs/testing.md scope run=false
LABEL=e2e-full scope 'run=true select=all'
LABEL=error scope 'run=true select=all'
TIP=false scope 'run=true select=all'
TIP=false CHANGED=bin/og scope "run=true select=$core other"
TIP=unknown scope error
E2E_TIERS="$tmp/missing" scope error
export EVENT=workflow_dispatch DISPATCH_JOB=e2e-core GITHUB_REF=refs/heads/topic TRACE=false
scope "run=true select=$core core=true"
TRACE=true scope error
for ref in refs/heads/main refs/tags/v1.0.0 refs/pull/2/merge ''; do
  GITHUB_REF="$ref" scope error
  GITHUB_REF="$ref" DISPATCH_JOB=e2e scope 'run=true select=all'
done
DISPATCH_JOB=e2e TRACE=true scope 'run=true select=all'
DISPATCH_JOB=prs-memory scope run=false
echo "PASS tip, full override, dependency and dispatch selections"

# The release contract matches the exact job=e2e run name. Both jobs
# preceding the legs must admit the distinct e2e-core choice.
[ "$(yq -r '.on.workflow_dispatch.inputs.job.default' "$wf")" = e2e ] || fail "default dispatch"
yq -e '.on.workflow_dispatch.inputs.job.options[] | select(. == "e2e-core")' "$wf" > /dev/null || fail "core choice"
[[ $(yq -r '."run-name"' "$wf") == *"format('E2E dispatch job={0} trace={1}', inputs.job, inputs.trace)"* ]] || fail "release evidence name"
for job in e2e-plan og; do
  [[ $(yq -r ".jobs.$job.if" "$wf") == *"inputs.job == 'e2e-core'"* ]] || fail "$job excludes core dispatch"
done

# Feed the real plan and required check a complete report, then take away
# one prerequisite. The fake gh lists no further artifacts.
yq -er '.jobs.e2e-plan.steps[] | select(.id == "plan") | .run' "$wf" > "$tmp/plan"
yq -er '.jobs.e2e.steps[] | select(.name == "Every case passed once") | .run' "$wf" > "$tmp/results"
export SELECT="$core" E2E_SHARDS=6 PLAN=success OG=success BASE=success LEGS=success RUN_ID=1
: > "$GITHUB_OUTPUT"
bash -e "$tmp/plan" > "$tmp/log"
SHARDS=$(sed -n 's/^shards=//p' "$GITHUB_OUTPUT")
export SHARDS
[ "$SHARDS" = 1 ] || fail "unexpected synthetic split"
mkdir -p "$tmp/reports/leg"
printf 'fastq\tpass\n' > "$tmp/reports/leg/parity.tsv"
report="$tmp/reports/leg/results.tsv"
printf '%s\tpass\t1\n' base1 first "$a" "$b" > "$report"
bash -e "$tmp/results"
if LEGS=skipped bash -e "$tmp/results" > "$tmp/log"; then fail "accepted skipped shards"; fi
printf '%s\tpass\t1\n' base1 "$a" "$b" > "$report"
if bash -e "$tmp/results" > "$tmp/log"; then fail "accepted a missing prerequisite"; fi
grep -q 'first | FAIL (did not run)' "$tmp/table.md" || fail "wrong missing case"
echo "PASS required check enforces the core plan"

# Run the cases step with only the real panel predicate in place of the runner.
[[ $(yq -r '.env.E2E_SECONDS' "$wf") == *"&& inputs.job == 'e2e' &&"* ]] || fail "core dispatch adds panel time"
cases='.jobs.e2e-base.steps[] | select(.id == "cases")'
[[ $(yq -r "$cases | .env.CORE_DISPATCH" "$wf") == *"inputs.job == 'e2e-core'"* ]] || fail "missing core flag"
yq -er "$cases | .run" "$wf" > "$tmp/run"
mkdir -p "$tmp/scripts/ci"
{
  echo '#!/usr/bin/env bash'
  grep '^panel_measure_on()' tests/e2e/lib.sh
  echo 'if panel_measure_on; then echo measure; else echo skip; fi'
} > "$tmp/scripts/ci/e2e-run.sh"
chmod +x "$tmp/scripts/ci/e2e-run.sh"
export GITHUB_EVENT_NAME=workflow_dispatch DATA_ANY=false E2E_TRACE=false
[ "$(cd "$tmp" && CORE_DISPATCH=true bash -e run)" = skip ] || fail "core measures the panel"
[ "$(cd "$tmp" && CORE_DISPATCH=false bash -e run)" = measure ] || fail "full branch dispatch misses the panel"
echo "PASS workflow wiring and panel timings"
