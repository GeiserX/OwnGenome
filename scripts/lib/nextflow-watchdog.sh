# shellcheck shell=bash

watch_nextflow() {
  local pid=$1 owner=$2 log=$3 started=$4 limit=$5
  local poll=$(( (limit + 3) / 4 )) last_progress=$SECONDS seen=0 sleep_pid=""
  local snapshot=$'0\nnone recorded' current events
  (( poll <= 10 )) || poll=10
  # A healthy exit cancels the watcher and its current sleep.
  trap 'if [ -n "$sleep_pid" ]; then
    kill "$sleep_pid" 2>/dev/null || true
    wait "$sleep_pid" 2>/dev/null || true
  fi; exit 0' TERM
  while kill -0 "$pid" 2>/dev/null; do
    command -p sleep "$poll" &
    sleep_pid=$!
    wait "$sleep_pid"
    sleep_pid=""
    # Nextflow rotates its log at launch. Ignore an earlier run's log
    # until Nextflow writes a new one. Count events, not log writes:
    # executor status dumps also appear while a task is stuck.
    if [ -f "$log" ] && [ "$log" -nt "$started" ] &&
      current=$(awk '
        / - \[[^]]+\] (Submitted|Re-submitted) process > / {
          name = $0
          sub(/^.*\] (Submitted|Re-submitted) process > /, "", name)
          active[name]++
          progress++
        }
        / - \[[^]]+\] Cached process > / { progress++ }
        / - Task (completed|timed-out) > TaskHandler\[id: [^;]+; name: .*; status: / {
          name = $0
          sub(/^.* - Task (completed|timed-out) > TaskHandler\[id: [^;]+; name: /, "", name)
          sub(/; status: .*$/, "", name)
          active[name]--
          progress++
        }
        END {
          print progress+0
          sep = ""
          for (name in active) if (active[name] > 0) {
            printf "%s%s", sep, name
            sep = ", "
          }
          if (sep == "") print "none recorded"
          else print ""
        }' "$log" 2>/dev/null); then
      snapshot=$current
    fi
    events=${snapshot%%$'\n'*}
    if (( events != seen )); then
      last_progress=$SECONDS seen=$events
    elif (( SECONDS - last_progress >= limit )) && kill -0 "$pid" 2>/dev/null; then
      printf 'ERROR: Nextflow made no task progress for %s seconds. Unfinished tasks: %s. See %s.\n' \
        "$limit" "${snapshot#*$'\n'}" "$log" >&2
      kill -USR1 "$owner"
      return
    fi
  done
}

# Wait for the driver here so the launcher can still record status and write
# partial reports on failure. Let Nextflow cancel its tasks before forcing
# the driver to exit if its shutdown also hangs.
run_nextflow() {
  local launch_dir=$1 limit=$2 log=${NXF_LOG_FILE:-.nextflow.log} started
  local nextflow_pid watchdog_pid owner=$BASHPID stop=0 rc=0
  shift 2
  case "$log" in /*) ;; *) log="${launch_dir}/${log}" ;; esac
  started=$(mktemp "${launch_dir}/.watchdog.XXXXXX") || return 1
  (cd "$launch_dir" && exec nextflow "$@") <&0 &
  nextflow_pid=$!
  trap 'stop=130' INT
  trap 'stop=143' TERM
  trap 'stop=124' USR1
  watch_nextflow "$nextflow_pid" "$owner" "$log" "$started" "$limit" &
  watchdog_pid=$!
  wait "$nextflow_pid" || rc=$?
  if (( stop != 124 )); then kill "$watchdog_pid" 2>/dev/null || true; fi
  wait "$watchdog_pid" 2>/dev/null || true
  if (( stop != 0 )); then
    kill -TERM "$nextflow_pid" 2>/dev/null || true
    local shutdown_at=$SECONDS
    while kill -0 "$nextflow_pid" 2>/dev/null && (( SECONDS - shutdown_at < 30 )); do
      command -p sleep 1
    done
    if kill -0 "$nextflow_pid" 2>/dev/null; then
      kill -KILL "$nextflow_pid" 2>/dev/null || true
    fi
    wait "$nextflow_pid" 2>/dev/null || true
    rc=$stop
  fi
  trap - INT TERM USR1
  rm -f "$started"
  return "$rc"
}
