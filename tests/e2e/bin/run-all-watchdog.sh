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

process HOLD_TASK {
    script:
    '''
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
    else {
        ADVANCE(channel.of(1, 2, 3))
    }
}
PIPELINE

export GENOME_DIR="$work/genome" INPUT=vcf SKIP_VALIDATION=true TOOLS=roh
export EH_CATALOG="$work/no-catalog" OWNGENOME_STALL_SECONDS=12
export NXF_ANSI_LOG=false
export HELD_STARTED="$work/held-started" HELD_FINISHED="$work/held-finished"
unset NXF_LOG_FILE NXF_WORK OWNGENOME_LIVE_URL
for mode in held healthy; do
    sample="$mode"
    launch="${GENOME_DIR}/${sample}/nextflow"
    mkdir -p "${GENOME_DIR}/${sample}/vcf" "$launch"
    touch "${GENOME_DIR}/${sample}/vcf/${sample}.vcf.gz"{,.tbi}
    printf 'Jan-01 00:00:00.000 [Task submitter] INFO nextflow.Session - [12/345678] Submitted process > OLD_TASK\n' > "$launch/.nextflow.log"
    rc=0
    "$checkout/scripts/run-all.sh" "$sample" female --mode "$mode" > "$work/$mode.log" 2>&1 || rc=$?
    cat "$work/$mode.log"
    status="${GENOME_DIR}/${sample}/logs/run_status.tsv"
    grep -q $'^meta\tfinished_utc\t' "$status" || { echo "missing end time" >&2; exit 1; }
    grep -q "OWNGENOME_STALL_SECONDS=12" "$status"
    grep -q '^report called$' "${GENOME_DIR}/${sample}/logs/24-html-report.log"
    if [ "$mode" = held ]; then
        test -f "$HELD_STARTED"
        grep -F 'Task completed > TaskHandler' "$launch/.nextflow.log" | grep 'name: FAIL_FAST;'
        test "$(grep -cF "tasks to be completed: 1" "$launch/.nextflow.log")" -ge 2
        grep -Fq "Killing running tasks (1)" "$launch/.nextflow.log"
        if [ "$rc" -ne 124 ] || [ -e "$HELD_FINISHED" ] || ! grep -E 'ERROR: Nextflow made no task progress .*HOLD_TASK' "$work/$mode.log"; then
            echo "held control failed: expected exit 124 naming HOLD_TASK before it finished (got $rc)" >&2
            exit 1
        fi
        if grep -E 'ERROR: Nextflow made no task progress .* (FAIL_FAST|OLD_TASK)' "$work/$mode.log"; then
            echo "held control named a completed or previous-run task" >&2
            exit 1
        fi
        echo "Held control passed: exit 124, HOLD_TASK named, reports still ran."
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
