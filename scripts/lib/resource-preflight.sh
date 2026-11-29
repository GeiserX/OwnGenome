#!/usr/bin/env bash
# Sourced by steps with a configurable container limit.
check_step_memory() {
  local engine=$1 step=$2 setting=$3 required=$4 available
  if [[ ! "$required" =~ ^[1-9][0-9]*$ ]]; then
    printf 'ERROR: %s: %s must be a positive number of whole GiB.\n' "$step" "$setting" >&2
    return 2
  fi
  if ! available=$(container_memory_gib "$engine"); then
    printf 'ERROR: %s needs %s GiB (%s). Could not read available memory from %s.\n' "$step" "$required" "$setting" "$engine" >&2
    return 2
  fi
  if ! awk -v required="$required" -v available="$available" 'BEGIN {exit !(available >= required)}'; then
    printf 'ERROR: %s needs %s GiB, but %s has %s GiB available (rounded). Increase the container engine memory or set %s to a limit that fits your input.\n' \
      "$step" "$required" "$engine" "$available" "$setting" >&2
    return 2
  fi
}
