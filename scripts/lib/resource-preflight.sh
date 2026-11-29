#!/usr/bin/env bash
# Sourced by steps with a configurable container limit.
check_step_memory() {
  local engine=$1 step=$2 setting=$3 required=$4 bytes available
  if [[ ! "$required" =~ ^[1-9][0-9]*$ ]]; then
    printf 'ERROR: %s: %s must be a positive number of whole GiB.\n' "$step" "$setting" >&2
    return 2
  fi
  # Docker and Podman expose the same value at different locations.
  bytes=$("$engine" info --format '{{.MemTotal}}' 2>/dev/null) || bytes=
  if [[ ! "$bytes" =~ ^[1-9][0-9]*$ ]]; then
    bytes=$("$engine" info --format '{{.Host.MemTotal}}' 2>/dev/null) || bytes=
  fi
  if [[ ! "$bytes" =~ ^[1-9][0-9]*$ ]]; then
    printf 'ERROR: %s needs %s GiB (%s). Could not read available memory from %s.\n' "$step" "$required" "$setting" "$engine" >&2
    return 2
  fi
  if ! awk -v required="$required" -v bytes="$bytes" 'BEGIN {exit !(bytes >= required * 1073741824)}'; then
    available=$(awk -v bytes="$bytes" 'BEGIN {printf "%.2f", bytes / 1073741824}')
    printf 'ERROR: %s needs %s GiB, but %s has %s GiB available. Increase the container engine memory or set %s to a limit that fits your input.\n' \
      "$step" "$required" "$engine" "$available" "$setting" >&2
    return 2
  fi
}
