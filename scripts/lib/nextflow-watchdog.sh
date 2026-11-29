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
        / - %% executor .* > tasks in the submission queue: / {
          executor = $0
          sub(/^.* - %% executor /, "", executor)
          sub(/ > tasks in the submission queue: .*$/, "", executor)
          for (key in queued) {
            split(key, task, SUBSEP)
            if (task[1] == executor) delete queued[key]
          }
          next
        }
        executor != "" && /^~> .*; name: .*; status: NEW;/ {
          name = $0
          sub(/^~> .*; name: /, "", name)
          sub(/; status: .*$/, "", name)
          queued[executor, name]++
          next
        }
        { executor = "" }
        / - \[[^]]+\] (Submitted|Re-submitted) process > / {
          name = $0
          sub(/^.*\] (Submitted|Re-submitted) process > /, "", name)
          active[name]++
          for (key in queued) {
            split(key, task, SUBSEP)
            if (task[2] == name && queued[key] > 0) { queued[key]--; break }
          }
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
          for (key in queued) if (queued[key] > 0) {
            split(key, task, SUBSEP)
            if (active[task[2]] <= 0) {
              printf "%s%s", sep, task[2]
              sep = ", "
              active[task[2]] = 1
            }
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

remove_nextflow_daemon_workers() {
  local run_id=$1 pass=0 ids id remaining
  shift
  while (( pass < 2 )); do
    ((++pass))
    ids=$(docker "$@" ps --all --quiet --no-trunc --filter "label=org.owngenome.run=$run_id") || return 1
    while IFS= read -r id; do
      [ -n "$id" ] || continue
      [[ "$id" =~ ^[a-f0-9]{64}$ ]] || return 1
      if ! docker "$@" rm -f "$id" </dev/null >/dev/null; then
        remaining=$(docker "$@" ps --all --quiet --no-trunc --filter "id=$id") || return 1
        [ -z "$remaining" ] || return 1
      fi
    done <<< "$ids"
  done
  remaining=$(docker "$@" ps --all --quiet --no-trunc --filter "label=org.owngenome.run=$run_id") || return 1
  [ -z "$remaining" ]
}

remove_nextflow_containers() (
  local run_id=$1 runtime=$2 receipt key
  local -a options
  local -A seen=()
  shopt -s nullglob
  for receipt in "$runtime"/daemon.*; do
    mapfile -d '' -t options < "$receipt"
    printf -v key '%q ' "${options[@]}"
    [ -z "${seen[$key]:-}" ] || continue
    seen[$key]=1
    remove_nextflow_daemon_workers "$run_id" "${options[@]}" || return 1
  done
)

cancel_nextflow_containers() {
  local run_id=$1 runtime=$2 cleanup_pid until_at job_flags=$-
  compgen -G "$runtime/daemon.*" >/dev/null || return 0
  set -m
  remove_nextflow_containers "$run_id" "$runtime" &
  cleanup_pid=$!
  [[ "$job_flags" == *m* ]] || set +m
  until_at=$((SECONDS + 15))
  while kill -0 "$cleanup_pid" 2>/dev/null && (( SECONDS < until_at )); do
    command -p sleep 1
  done
  if kill -0 "$cleanup_pid" 2>/dev/null; then
    kill -KILL -- "-$cleanup_pid" 2>/dev/null || true
  fi
  wait "$cleanup_pid" 2>/dev/null
}

# The traps call this synchronously. A signal can precede PID assignment or
# arrive just before wait, so starting shutdown cannot depend on wait waking.
stop_nextflow() {
  (( stop != 0 )) || stop=$1
  [ -n "$nextflow_pid" ] && (( ! stopping )) || return 0
  stopping=1
  # Give Nextflow the first chance to cancel its tasks and finish publishing.
  kill -TERM "$nextflow_pid" 2>/dev/null || true
  local grace=$((SECONDS + 4)) until_at=$((SECONDS + 30))
  while kill -0 "$nextflow_pid" 2>/dev/null && (( SECONDS < grace )); do
    command -p sleep 1
  done
  # Once the driver has had a chance to run its shutdown hook, stop all
  # current and newly created members of the same background job.
  kill -TERM -- "-$nextflow_pid" 2>/dev/null || true
  while kill -0 -- "-$nextflow_pid" 2>/dev/null && (( SECONDS < until_at )); do
    command -p sleep 1
  done
  if kill -0 -- "-$nextflow_pid" 2>/dev/null; then
    kill -KILL -- "-$nextflow_pid" 2>/dev/null || true
    command -p sleep 1
    kill -KILL -- "-$nextflow_pid" 2>/dev/null || true
  fi
  if ! cancel_nextflow_containers "$run_id" "$runtime"; then
    echo "ERROR: Could not confirm shutdown of this run's Docker containers." >&2
    NEXTFLOW_OUTPUTS_UNSAFE=true
  fi
}

run_nextflow() {
  local launch_dir=$1 limit=$2 log=${NXF_LOG_FILE:-.nextflow.log} started runtime run_id docker_bin
  local nextflow_pid="" watchdog_pid="" owner=$BASHPID stop=0 stopping=0 rc=0 job_flags=$-
  shift 2
  NEXTFLOW_OUTPUTS_UNSAFE=false
  launch_dir=$(cd "$launch_dir" && pwd -P) || return 1
  case "$log" in /*) ;; *) log="${launch_dir}/${log}" ;; esac
  runtime=$(mktemp -d "${launch_dir}/.watchdog.XXXXXX") || return 1
  started="$runtime/start"
  : > "$started"
  run_id="${runtime##*.}-$owner"
  docker_bin=$(type -P docker || true)
  if [ -n "$docker_bin" ] && ! cp -p "${BASH_SOURCE[0]%/*}/nextflow-docker.sh" "$runtime/docker"; then
    rm -rf "$runtime"
    return 1
  fi
  trap 'stop_nextflow 130' INT
  trap 'stop_nextflow 143' TERM
  trap 'stop_nextflow 124' USR1
  # Bash job control assigns a separate process group even in a script,
  # on both Linux and macOS. Its group ID is the PID returned in $!.
  set -m
  (
    cd "$launch_dir" || exit 1
    launch_nextflow "$runtime" "$run_id" "$docker_bin" "$@"
  ) </dev/null &
  nextflow_pid=$!
  [[ "$job_flags" == *m* ]] || set +m
  if (( stop != 0 )); then
    stop_nextflow "$stop"
  else
    watch_nextflow "$nextflow_pid" "$owner" "$log" "$started" "$limit" &
    watchdog_pid=$!
  fi
  wait "$nextflow_pid" 2>/dev/null || rc=$?
  if (( stop != 0 )); then
    wait "$nextflow_pid" 2>/dev/null || true
    rc=$stop
  fi
  if [ -n "$watchdog_pid" ]; then
    kill "$watchdog_pid" 2>/dev/null || true
    wait "$watchdog_pid" 2>/dev/null || true
  fi
  trap - INT TERM USR1
  if [ -f "$runtime/destination" ] && ! "$NEXTFLOW_OUTPUTS_UNSAFE" &&
    ! publish_nextflow_outputs "$runtime" "$launch_dir/.published" "$rc"; then
    NEXTFLOW_OUTPUTS_UNSAFE=true
  fi
  rm -rf "$runtime"
  if "$NEXTFLOW_OUTPUTS_UNSAFE" && (( rc == 0 )); then rc=1; fi
  return "$rc"
}
