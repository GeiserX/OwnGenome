#!/usr/bin/env bash
# Run the real Nextflow engine through run-all.sh with a small local workflow.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
checkout="$work/checkout"
mkdir -p "$checkout/scripts/lib" "$checkout/bin"
cp "$REPO"/scripts/run-all.sh "$REPO"/scripts/cyrius-constraints.txt "$checkout/scripts/"
cp "$REPO"/scripts/lib/*.sh "$checkout/scripts/lib/"
cp "$REPO/versions.env" "$checkout/"
ln -s "$REPO/assets" "$checkout/assets"

# The controls exercise the launcher and Nextflow. Reports and Docker data
# are unnecessary for these local tasks, so the other entry points are shims.
printf 'echo "report called"\n' > "$checkout/scripts/24-html-report.sh"
touch "$checkout/bin/write_manifest.sh" "$checkout/scripts/generate-report.sh" "$checkout/scripts/ownhealth-facts.sh"
cat > "$checkout/nextflow.config" <<'CONFIG'
profiles {
    docker {
        docker.enabled = false
    }
}
process.errorStrategy = 'finish'
executor.dumpInterval = '2 sec'
CONFIG
cat > "$checkout/main.nf" <<'PIPELINE'
params.mode = 'healthy'
params.outdir = "."
params.publish_dir_mode = 'copy'

process HOLD_TASK {
    script:
    '''
    echo "$$" > "${HELD_PID}"
    touch "${HELD_STARTED}"
    sleep 32
    touch "${HELD_FINISHED}"
    '''
}

process FAIL_FAST {
    script:
    '''
    until [ -f "${HELD_STARTED}" ]; do sleep 0.1; done
    exit 1
    '''
}

process QUEUED {
    input:
    val started

    script:
    '''
    sleep 1
    '''
}

process PUBLISH {
    publishDir params.outdir + "/published", mode: params.publish_dir_mode, overwrite: false

    output:
    path "result.txt"

    script:
    '''
    printf "%s\\n" first second > result.txt
    '''
}

process ADVANCE {
    maxForks 1
    tag "$n"

    input:
    val n

    script:
    '''
    sleep 5
    '''
}

workflow {
    if (params.mode == 'held') {
        HOLD_TASK()
        FAIL_FAST()
    }
    else if (params.mode == 'queued') {
        HOLD_TASK()
        QUEUED(channel.of(true).map { Thread.sleep(3000); true })
    }
    else if (params.mode == 'publish') {
        PUBLISH()
    }
    else {
        ADVANCE(channel.of(1, 2, 3))
    }
}
PIPELINE

export GENOME_DIR="$work/genome" INPUT=vcf SKIP_VALIDATION=true TOOLS=roh
export EH_CATALOG="$work/no-catalog" OWNGENOME_STALL_SECONDS=12
export NXF_ANSI_LOG=false
export HELD_STARTED="$work/held-started" HELD_FINISHED="$work/held-finished" HELD_PID="$work/held-pid"
unset NXF_LOG_FILE NXF_WORK OWNGENOME_LIVE_URL
test "$#" -gt 0 || set -- held healthy queued publish same-size existing tab
for mode in "$@"; do
    sample="$mode"
    GENOME_DIR="$work/genome"
    if [ "$mode" = tab ]; then GENOME_DIR="$work/genome"$'\t'"with space"; fi
    pipeline_mode="$mode"
    case "$mode" in same-size|existing|tab) pipeline_mode=publish ;; esac
    stall_seconds=12
    if [ "$pipeline_mode" = publish ]; then stall_seconds=90; fi
    export OWNGENOME_STALL_SECONDS=$stall_seconds
    rm -f "$HELD_STARTED" "$HELD_FINISHED" "$HELD_PID"
    launch="${GENOME_DIR}/${sample}/nextflow"
    mkdir -p "${GENOME_DIR}/${sample}/vcf" "$launch"
    touch "${GENOME_DIR}/${sample}/vcf/${sample}.vcf.gz"{,.tbi}
    printf 'Jan-01 00:00:00.000 [Task submitter] INFO nextflow.Session - [12/345678] Submitted process > OLD_TASK\n' > "$launch/.nextflow.log"
    args=()
    if [ "$mode" = queued ]; then
        printf "executor.cpus = 1\n" > "$work/queued.config"
        args=(-c "$work/queued.config")
    fi
    if [ "$pipeline_mode" = publish ]; then args+=(--publish_dir_mode copy -w "$work/work-$mode"); fi
    destination="$GENOME_DIR/published/result.txt"
    if [ "$mode" = existing ]; then
        mkdir -p "${destination%/*}"
        printf 'keep this independently supplied result\n' > "$destination"
    fi
    rc=0
    "$checkout/scripts/run-all.sh" "$sample" female --mode "$pipeline_mode" "${args[@]}" > "$work/$mode.log" 2>&1 || rc=$?
    cat "$work/$mode.log"
    if [ "$mode" = existing ]; then
        grep -Fxq 'keep this independently supplied result' "$destination" || {
            echo 'copy verification overwrote the existing result' >&2
            exit 1
        }
        if [ "$rc" -eq 0 ] || ! grep -Fq "Existing output differs from the task output" "$work/$mode.log"; then
            echo "existing output was not refused as unverified" >&2
            exit 1
        fi
        echo "Existing output control passed."
        continue
    fi
    if [ "$mode" = tab ]; then
        test "$rc" -eq 0 || { echo 'a tab in the output path failed the launcher' >&2; exit 1; }
        test "$(cat "$destination")" = $'first\nsecond'
        echo "Tab-path control passed."
        continue
    fi
    status="${GENOME_DIR}/${sample}/logs/run_status.tsv"
    grep -q $'^meta\tfinished_utc\t' "$status" || { echo "missing end time" >&2; exit 1; }
    grep -q "OWNGENOME_STALL_SECONDS=$stall_seconds" "$status"
    grep -q '^report called$' "${GENOME_DIR}/${sample}/logs/24-html-report.log"
    if [ "$mode" = held ]; then
        test -f "$HELD_STARTED"
        grep -F 'Task completed > TaskHandler' "$launch/.nextflow.log" | grep 'name: FAIL_FAST;'
        test "$(grep -cF "tasks to be completed: 1" "$launch/.nextflow.log")" -ge 2
        worker_state=$(ps -o stat= -p "$(cat "$HELD_PID")") || worker_state=""
        if [[ -n "$worker_state" && "$worker_state" != *Z* ]]; then
            echo "held task remained alive after shutdown" >&2
            exit 1
        fi
        if [ "$rc" -ne 124 ] || [ -e "$HELD_FINISHED" ] || ! grep -E 'ERROR: Nextflow made no task progress .*HOLD_TASK' "$work/$mode.log"; then
            echo "held control failed: expected exit 124 naming HOLD_TASK before it finished (got $rc)" >&2
            exit 1
        fi
        if grep -E 'ERROR: Nextflow made no task progress .* (FAIL_FAST|OLD_TASK)' "$work/$mode.log"; then
            echo "held control named a completed or previous-run task" >&2
            exit 1
        fi
        echo "Held control passed: exit 124, HOLD_TASK named, reports still ran."
    elif [ "$mode" = queued ]; then
        grep -Fq "tasks in the submission queue: 1" "$launch/.nextflow.log"
        test "$rc" -eq 124
        grep -E "Unfinished tasks: (HOLD_TASK, QUEUED|QUEUED, HOLD_TASK)" "$work/$mode.log"
        echo "Queued control passed: both running and queued tasks were named."
    elif [ "$pipeline_mode" = publish ]; then
        test "$rc" -eq 0
        destination="$GENOME_DIR/published/result.txt"
        test "$(cat "$destination")" = $'first\nsecond'
        if [ "$mode" = same-size ]; then
            printf "other\nsecond\n" > "$destination"
        else
            printf "first\n" > "$destination"
        fi
        "$checkout/scripts/run-all.sh" "$sample" female --mode publish "${args[@]}" > "$work/resume.log" 2>&1
        grep -F "Cached process > PUBLISH" "$work/resume.log"
        test "$(cat "$destination")" = $'first\nsecond' || { echo "cached resume retained the altered result" >&2; exit 1; }
        # The receipt must describe the finished file, including after repair.
        checksum=$(sha256sum < "$destination" | awk '{print $1}')
        grep -Fxq "$checksum" "$launch"/.published/*
        echo "Publication control passed: a cached resume restored the complete output and its checksum."
    else
        if [ "$rc" -ne 0 ] || grep -qF 'ERROR: Nextflow made no task progress' "$work/$mode.log"; then
            echo "healthy control failed (exit $rc)" >&2
            exit 1
        fi
        test "$(grep -F 'Task completed > TaskHandler' "$launch/.nextflow.log" | grep -c 'name: ADVANCE')" -eq 3
        grep -q $'^step\t11\tok$' "$status"
        echo "Healthy control passed: three tasks finished over more than the stall limit."
    fi
done
