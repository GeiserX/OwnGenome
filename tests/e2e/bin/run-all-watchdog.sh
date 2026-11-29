#!/usr/bin/env bash
# Real Nextflow with small Docker tasks and a disposable output directory.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
trap 'rc=$?; if [ "$rc" -ne 0 ] && [ -f "${launch:-}/.nextflow.log" ]; then
    grep -E "TaskHandler|Session aborted|ERROR|Caused by:" "$launch/.nextflow.log" | tail -20 || true
fi; rm -rf "$work"' EXIT
checkout="$work/checkout"
mkdir -p "$checkout/scripts/lib" "$checkout/bin"
cp "$REPO"/scripts/run-all.sh "$REPO"/scripts/cyrius-constraints.txt "$checkout/scripts/"
cp "$REPO"/scripts/lib/* "$checkout/scripts/lib/"
cp "$REPO"/versions.env "$checkout/"
ln -s "$REPO/assets" "$checkout/assets"
printf 'echo "report called"\n' > "$checkout/scripts/24-html-report.sh"
touch "$checkout/bin/write_manifest.sh" "$checkout/scripts/generate-report.sh" "$checkout/scripts/ownhealth-facts.sh"

cat > "$checkout/nextflow.config" <<'CONFIG'
profiles {
    docker {
        docker.enabled = true
        process.container = 'ubuntu:24.04'
    }
}
executor.dumpInterval = '1 sec'
process.errorStrategy = 'finish'
workflow.failOnIgnore = true
CONFIG
cat > "$checkout/main.nf" <<'PIPELINE'
params.mode = 'healthy'
params.outdir = '.'
params.publish_dir_mode = 'copy'
params.copy_bytes = 0

process HOLD_TASK {
    errorStrategy {
        if (params.mode == 'queued') return 'ignore'
        task.exitStatus in [143,137,104,134,139,247] ? 'retry' : 'finish'
    }
    maxRetries 1

    script:
    '''
    touch held-started
    sleep 60
    touch held-finished
    '''
}
process QUEUED {
    input:
    val started

    script:
    '''
    touch queued-finished
    '''
}
process COPY_FILE {
    publishDir params.outdir + '/published', mode: params.publish_dir_mode

    output:
    path 'result.txt'

    script:
    def bytes = params.copy_bytes.toString().toLong()
    if (bytes) {
        """
        fallocate -l ${bytes} result.txt
        printf 'synthetic tail\\n' | dd status=none of=result.txt bs=1 seek=${bytes - 64} conv=notrunc
        """
    }
    else {
        '''
        printf '%s\\n' first second > result.txt
        '''
    }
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
        COPY_FILE()
    }
    else if (params.mode == 'queued') {
        HOLD_TASK()
        QUEUED(channel.of(true).map { Thread.sleep(3000); true })
    }
    else if (params.mode == 'stalled-driver') {
        Thread.sleep(120000)
    }
    else if (params.mode == 'publish') {
        COPY_FILE()
    }
    else {
        ADVANCE(channel.of(1, 2, 3))
    }
}
PIPELINE

export INPUT=vcf SKIP_VALIDATION=true TOOLS=roh
export EH_CATALOG="$work/no-catalog" OWNGENOME_STALL_SECONDS=12 NXF_ANSI_LOG=false
unset NXF_LOG_FILE NXF_WORK OWNGENOME_LIVE_URL
test "$#" -gt 0 || set -- held healthy queued stalled-driver
for mode in "$@"; do
    export GENOME_DIR="$work/genome-$mode"
    sample="$mode"
    launch="$GENOME_DIR/$sample/nextflow"
    taskwork="$work/work-$mode"
    mkdir -p "$GENOME_DIR/$sample/vcf" "$launch"
    touch "$GENOME_DIR/$sample/vcf/$sample.vcf.gz"{,.tbi}
    printf 'Jan-01 00:00:00.000 [Task submitter] INFO nextflow.Session - [12/345678] Submitted process > OLD_TASK\n' > "$launch/.nextflow.log"
    args=(--publish_dir_mode copy -w "$taskwork")
    pipeline_mode="$mode"
    if [ "$mode" = queued ]; then
        printf 'executor.cpus = 1\n' > "$work/queue.config"
        args+=(-c "$work/queue.config")
    elif [ "$mode" = large ]; then
        pipeline_mode=held
        args+=(--copy_bytes 3221225472)
    fi
    if [ "$mode" = stalled-driver ]; then
        export OWNGENOME_STALL_SECONDS=3 OWNGENOME_STALL_GRACE_SECONDS=20
        mkdir -p "$GENOME_DIR/published"
        printf 'first\n' > "$GENOME_DIR/published/result.txt"
    elif [ "$mode" = large ]; then
        export OWNGENOME_STALL_SECONDS=180
    else
        export OWNGENOME_STALL_SECONDS=12
    fi
    rc=0
    if [ "$mode" = large ]; then
        # Trigger the same task cancellation as the timer at the precise
        # moment a native copy is in flight. The other cases exercise the timer.
        "$checkout/scripts/run-all.sh" "$sample" female --mode "$pipeline_mode" "${args[@]}" > "$work/$mode.log" 2>&1 &
        launcher=$!
        deadline=$((SECONDS + 45))
        partial=0
        while kill -0 "$launcher" 2>/dev/null && (( SECONDS < deadline )); do
            partial=$(stat -c %s "$GENOME_DIR/published/result.txt" 2>/dev/null || printf 0)
            (( partial > 0 && partial < 3221225472 )) && break
            sleep 0.01
        done
        if (( partial > 0 && partial < 3221225472 )); then
            printf 'Observed %s of 3221225472 bytes before task cancellation.\n' "$partial"
            runtime=$(find "$launch" -maxdepth 1 -type d -name '.watchdog.*' -print -quit)
            hash=$(awk '/Submitted process > HOLD_TASK$/ {sub(/^.*\[/, ""); sub(/\].*$/, ""); hash=$0} END {print hash}' "$launch/.nextflow.log")
            # shellcheck source=scripts/lib/nextflow-watchdog.sh
            . "$checkout/scripts/lib/nextflow-watchdog.sh"
            if [ -z "$runtime" ] || [ -z "$hash" ] || ! nextflow_task_container "${runtime##*.}-$launcher" "$runtime" "$hash" >> "$work/$mode.log" 2>&1; then
                wait "$launcher" || true
                echo 'The task cancellation did not reach the held container.' >&2
                exit 1
            fi
        else
            wait "$launcher" || true
            echo 'No partial native copy was observed.' >&2
            exit 1
        fi
        wait "$launcher" || rc=$?
    else
        "$checkout/scripts/run-all.sh" "$sample" female --mode "$pipeline_mode" "${args[@]}" > "$work/$mode.log" 2>&1 || rc=$?
    fi
    tail -24 "$work/$mode.log"
    case "$mode" in
        held|queued|large)
            if [ "$mode" != large ]; then grep -Eq 'ERROR: Nextflow made no task progress .*HOLD_TASK' "$work/$mode.log"; fi
            if grep -q 'Session aborted -- Cause: SIGTERM' "$launch/.nextflow.log" ||
                ! grep -Eq 'HOLD_TASK.*(terminated with an error|failed)' "$work/$mode.log"; then
                echo "$mode regression: the task did not fail through the engine with the driver alive" >&2
                exit 1
            fi
            test "$rc" -eq 124
            if grep -q 'Execution is retried' "$work/$mode.log" ||
                ! grep -Fq 'Nextflow exited with status 1 after task cancellation.' "$work/$mode.log"; then
                grep -F "Execution is retried" "$work/$mode.log" || true
                echo "$mode regression: Nextflow did not apply its normal policy for a task timeout" >&2
                exit 1
            fi
            test -n "$(find "$taskwork" -name held-started -print -quit)"
            test -z "$(find "$taskwork" -name held-finished -print -quit)"
            test ! -e "$GENOME_DIR/.owngenome-incomplete"
            grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
            if [ "$mode" = queued ]; then
                grep -Fq 'tasks in the submission queue: 1' "$launch/.nextflow.log"
                diagnostic=$(grep -m1 'Unfinished tasks:' "$work/$mode.log")
                [[ "$diagnostic" == *HOLD_TASK* && "$diagnostic" == *QUEUED* ]]
                test -n "$(find "$taskwork" -name queued-finished -print -quit)"
            else
                original=$(find "$taskwork" -type f -name result.txt -print -quit)
                if [ "$mode" = large ]; then
                    test "$(wc -c < "$original")" -eq 3221225472
                    test "$(wc -c < "$GENOME_DIR/published/result.txt")" -eq 3221225472
                fi
                expected=$(sha256sum < "$original" | cut -d ' ' -f 1)
                actual=$(sha256sum < "$GENOME_DIR/published/result.txt" | cut -d ' ' -f 1)
                test "$expected" = "$actual"
                printf '%s output bytes %s SHA-256 %s\n' "$mode" "$(wc -c < "$original")" "$actual"
            fi
            echo "$mode control passed (launcher exit $rc)." ;;
        stalled-driver)
            test "$rc" -ne 0
            marker="$GENOME_DIR/.owngenome-incomplete"
            if [ ! -s "$marker" ]; then
                echo 'stalled-driver regression: the stopped driver left no incomplete-output sentinel' >&2
                exit 1
            fi
            grep -Fq 'without -resume' "$marker"
            test ! -f "$GENOME_DIR/$sample/logs/24-html-report.log"
            for report in 24-html-report.sh generate-report.sh ownhealth-facts.sh; do
                if "$REPO/scripts/$report" "$sample" > "$work/$report.log" 2>&1; then
                    echo "$report opened an incomplete output directory" >&2
                    exit 1
                fi
                grep -Fq 'without -resume' "$work/$report.log"
            done
            OWNGENOME_STALL_SECONDS=12 "$checkout/scripts/run-all.sh" "$sample" female --mode publish "${args[@]}" > "$work/recovery.log" 2>&1
            test "$(cat "$GENOME_DIR/published/result.txt")" = $'first\nsecond'
            test ! -e "$marker"
            ! grep -E 'nextflow run .* -resume([[:space:]]|$)' "$launch/.nextflow.log"
            grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
            echo 'Driver fallback and fresh recovery control passed.' ;;
        publish)
            test "$rc" -eq 0
            sha256sum < "$GENOME_DIR/published/result.txt"
            grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log" ;;
        healthy)
            test "$rc" -eq 0
            ! grep -Fq 'ERROR: Nextflow made no task progress' "$work/$mode.log"
            test "$(grep -F 'Task completed > TaskHandler' "$launch/.nextflow.log" | grep -c 'name: ADVANCE')" -eq 3
            echo 'Healthy control passed at the 12-second limit.' ;;
    esac
done
