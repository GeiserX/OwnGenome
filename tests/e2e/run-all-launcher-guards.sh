#!/usr/bin/env bash
# The launcher's watchdog and entry guards, each on stub checkouts and sample
# folders of its own (tests/e2e/bin/run-all-*.sh): a stalled task is stopped
# and no report is written after a driver stop, the real launcher reaches the
# ROH stub through the pipeline schema and refuses a bad --max_time, an
# ignored recovery and a missing gVCF or its index, the watchdog handles
# signals around wait, and it cleans only the Docker workers it labelled.
# They read no other case's outputs, so they need no case: run apart from
# case run-all-launcher, they run in parallel with the chain of needs that
# case ends (nextflow-from-fastq-1-bash, nextflow-from-fastq-2-nextflow).
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }
check "launcher stops stalled tasks and refuses reports after a driver stop" bash "${REPO}/tests/e2e/bin/run-all-watchdog.sh"
check "real launcher reaches the ROH stub through the pipeline schema" bash "${REPO}/tests/e2e/bin/run-all-real-entry.sh"
for mode in max-time-unset max-time-empty max-time-invalid ignored-recovery missing-gvcf missing-gvcf-index; do
  check "real launcher guard for $mode" bash "${REPO}/tests/e2e/bin/run-all-real-entry.sh" "$mode"
done
check "watchdog handles signals around wait and stops its workers" bash "${REPO}/tests/e2e/bin/run-all-watchdog-signals.sh"
check "watchdog cleans only labelled Docker workers" bash "${REPO}/tests/e2e/bin/run-all-watchdog-containers.sh"

finish
