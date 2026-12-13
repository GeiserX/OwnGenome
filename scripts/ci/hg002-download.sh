#!/usr/bin/env bash
# The caller verifies the unpublished file before publishing it.
hg002_fetch() {
    local url=$1 partial=$2 tries=${FETCH_TRIES:-3} wait=${FETCH_WAIT:-} stall=${FETCH_STALL:-120} attempt
    if ! [[ "$tries" =~ ^[0-9]+$ ]] || (( 10#$tries < 1 )); then
        echo "ERROR: FETCH_TRIES must be a whole number above 0" >&2
        return 1
    fi
    if [[ -n "$wait" && ! "$wait" =~ ^[0-9]+$ ]]; then
        echo "ERROR: FETCH_WAIT must be a whole number of seconds" >&2
        return 1
    fi
    if ! [[ "$stall" =~ ^[0-9]+$ ]] || (( 10#$stall < 1 )); then
        echo "ERROR: FETCH_STALL must be a whole number of seconds above 0" >&2
        return 1
    fi
    for ((attempt=1; attempt<=10#$tries; attempt++)); do
        # download-retry: this loop tries FETCH_TRIES times and resumes.
        # A transfer under 1 KB/s for FETCH_STALL seconds fails and is tried
        # again, as og's fetch does, so a stalled connection cannot hang the run.
        if curl --fail --location --connect-timeout 30 --speed-limit 1024 \
            --speed-time "$((10#$stall))" --continue-at - --output "$partial" "$url"; then
            return 0
        fi
        if (( attempt < 10#$tries )); then
            sleep "${wait:-$((attempt * 5))}"
        fi
    done
    echo "ERROR: Download failed after $tries attempts: $url" >&2
    return 1
}
