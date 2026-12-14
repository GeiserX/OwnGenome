#!/usr/bin/env bash
# Measure one hosted benchmark pass, including the benchmark's pull and score.
set -euo pipefail

report=${1:?Usage: hg002-runner-resources.sh REPORT_DIR COMMAND [ARG ...]}
shift
work_path=${RUNNER_TEMP:?RUNNER_TEMP must name the benchmark filesystem}
summary=${GITHUB_STEP_SUMMARY:?GITHUB_STEP_SUMMARY must name the step summary}
mkdir -p "$report"
sample="$report/resource-samples.tsv"
docker_root=$(docker info --format '{{.DockerRootDir}}')

# Each read is checked here: set -e does not apply to a function run as
# part of an || list, as the sampler runs it.
sample_resources() {
    local mem work_free docker_free
    mem=$(awk '/^MemTotal:/ {total=$2} /^MemAvailable:/ {available=$2}
        END {printf "%d\t%d\n", total, total-available}' /proc/meminfo) || return 1
    work_free=$(df -Pk "$work_path" | awk 'NR==2 {print $4}') || return 1
    docker_free=$(sudo df -Pk "$docker_root" | awk 'NR==2 {print $4}') || return 1
    printf '%s\t%s\t%s\n' "$mem" "$work_free" "$docker_free"
}

sample_resources > "$sample"
started=$SECONDS
(while sleep 2; do sample_resources >> "$sample" || exit 1; done) &
sampler=$!

finish_resources() {
    # The sampler runs until it is killed here. If it is gone already, or
    # exited non-zero as an unreaped zombie (which still accepts kill), it
    # stopped early and the extrema miss the rest of the run.
    local sampling=complete wait_rc=0
    if ! kill "$sampler" 2>/dev/null; then
        sampling=incomplete
    fi
    wait "$sampler" 2>/dev/null || wait_rc=$?
    if (( wait_rc != 0 && wait_rc != 143 )); then
        sampling=incomplete
    fi
    sample_resources >> "$sample" || sampling=incomplete
    awk -v elapsed="$((SECONDS-started))" -v sampling="$sampling" '
        NR == 1 {work_first=work_min=$3; docker_first=docker_min=$4}
        $2 > peak {peak=$2}
        $3 < work_min {work_min=$3}
        $4 < docker_min {docker_min=$4}
        END {
            print "metric\tvalue"
            print "benchmark_elapsed_seconds\t" elapsed
            print "resource_sampling\t" sampling
            print "runner_memory_total_kib\t" $1
            print "peak_sampled_runner_memory_used_kib\t" peak
            print "work_disk_initial_free_kib\t" work_first
            print "work_disk_minimum_free_kib\t" work_min
            print "work_disk_peak_additional_use_kib\t" work_first-work_min
            print "docker_disk_initial_free_kib\t" docker_first
            print "docker_disk_minimum_free_kib\t" docker_min
            print "docker_disk_peak_additional_use_kib\t" docker_first-docker_min
        }
    ' "$sample" > "$report/resources.tsv"
    cat "$report/resources.tsv" >> "$summary"
    if [[ "$sampling" != complete ]]; then
        echo "::warning::The resource sampler stopped before the benchmark ended: the memory and disk extrema in $report/resources.tsv are incomplete."
    fi
}
trap finish_resources EXIT

/usr/bin/time -v -o "$report/time.txt" "$@"
