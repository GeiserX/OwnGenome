#!/usr/bin/env bash
# The release and the Renovate dry-run workflows keep every run that is not
# a pull request. A concurrency group keeps one waiting run, and a third run
# cancels the waiting second even with cancel-in-progress false. So only a
# pull request may share a group (by its ref, which also lets a new push
# cancel its older run); every other run must have a group of its own (its
# run id), or a release dispatch or a main push could be dropped unrun.
# Also: the Renovate lookup builds og for the arch of its runner.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }
want_group="\${{ github.workflow }}-\${{ github.event_name == 'pull_request' && github.ref || github.run_id }}"
want_cancel="\${{ github.event_name == 'pull_request' }}"
for wf in publish-release renovate-dry-run; do
  f="${REPO}/.github/workflows/${wf}.yml"
  group=$(yq -r '.concurrency.group // ""' "$f") || { bad "${wf}: yq could not read ${f}"; continue; }
  cancel=$(yq -r '.concurrency."cancel-in-progress" // ""' "$f")
  if [ "$group" = "$want_group" ]; then
    ok "${wf}: a pull request shares a group by its ref, every other run has its own"
  else
    bad "${wf}: concurrency group is '${group}', want '${want_group}'"
  fi
  if [ "$cancel" = "$want_cancel" ]; then
    ok "${wf}: only a pull request cancels its older run"
  else
    bad "${wf}: cancel-in-progress is '${cancel}', want '${want_cancel}'"
  fi
done
# The Renovate lookup job runs where OG_LINUX_RUNNER says, which may be an
# aarch64 runner: it must build og for the arch it runs on, or the licence
# step and the check exec a binary that was never built.
want_arch="\${{ runner.arch == 'ARM64' && 'aarch64' || 'x86_64' }}"
arch=$(yq -r '.jobs.lookup.steps[] | select(.name == "Build og as scripts/setup.sh --og does") | .env.OG_ARCHES // ""' "${REPO}/.github/workflows/renovate-dry-run.yml")
if [ "$arch" = "$want_arch" ]; then ok "renovate-dry-run: og is built for the arch of the runner the lookup lands on"
else bad "renovate-dry-run: the lookup builds OG_ARCHES '${arch}', want '${want_arch}'"; fi
[ "$fails" -eq 0 ] && echo "All CI queue checks passed." || exit 1
