#!/usr/bin/env bash
# A VM's MemTotal is a little below its configured size. Both the step
# preflight and scatter_jobs use the same whole-GiB estimate.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/lib/common.sh
. "${SCRIPTS}/lib/common.sh"
# shellcheck source=../../scripts/lib/resource-preflight.sh
. "${SCRIPTS}/lib/resource-preflight.sh"

bad=0
memory_fits() {
  local label=$1 gib=$2 bytes=$3
  FAKE_DOCKER_MEM_BYTES=$bytes run_rc "$label" check_step_memory "$CONTAINER_ENGINE" TIDDIT TIDDIT_MEM "$gib"
  if [ "$RC" -ne 0 ]; then
    echo "FAIL: $label refused its configured $gib GiB"
    bad=1
  fi
}
memory_fits colima-15.58 16 16734240768
memory_fits colima-7.79 8 8364448809
memory_fits colima-5.84 6 6270652252
FAKE_DOCKER_MEM_BYTES=16632260854 run_expect 2 below-half-gib check_step_memory "$CONTAINER_ENGINE" TIDDIT TIDDIT_MEM 16
FAKE_DOCKER_MEM_BYTES=16734240768 run_expect 2 larger-than-engine check_step_memory "$CONTAINER_ENGINE" TIDDIT TIDDIT_MEM 32
jobs=$(THREADS=4 FAKE_DOCKER_MEM_BYTES=16734240768 scatter_jobs 8)
[ "$jobs" -eq 2 ] || fail "scatter_jobs did not use the same 16 GiB estimate"
[ "$bad" -eq 0 ] || fail "a nominal limit within half a GiB was refused"
