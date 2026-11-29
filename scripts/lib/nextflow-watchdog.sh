# shellcheck shell=bash

# The short hash in a submission line is the first eight digits of the work
# directory hash, with a slash after digit two. A completion carries the full
# work directory. Keep the hash as the identity even when task names coincide.
nextflow_progress() {
  awk '
    BEGIN {
      # Some Linux installations use mawk without interval expressions.
      hex = "[a-f0-9]"
      short_hash = hex hex "/" hex hex hex hex hex hex
      work_hash = short_hash
      for (i=6; i<30; i++) work_hash = work_hash hex
      submitted = " - \\[" short_hash "\\] (Submitted|Re-submitted) process > "
    }
    function name_pending(name) {
      if (name in named) return
      names = names (names == "" ? "" : ", ") name
      named[name] = 1
    }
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
    match($0, submitted) {
      hash = substr($0, RSTART + 4, 9)
      name = substr($0, RSTART + RLENGTH)
      active[hash] = name
      for (key in queued) {
        split(key, task, SUBSEP)
        if (task[2] == name && queued[key] > 0) { queued[key]--; break }
      }
      progress++
    }
    / - \[[^]]+\] Cached process > / { progress++ }
    / - Task (completed|timed-out) > TaskHandler\[/ {
      if (match($0, "/" work_hash)) {
        delete active[substr($0, RSTART+1, 9)]
      }
      progress++
    }
    / - OwnGenome max_time milliseconds: [0-9]+$/ { task_time_ms = $NF; progress++ }
    / - Waiting for file transfers to complete/ {
      if (!publishing++) progress++
    }
    / - Thread pool .PublishDir. shutdown completed/ { progress++ }
    END {
      for (hash in active) name_pending(active[hash])
      for (key in queued) if (queued[key] > 0) {
        split(key, task, SUBSEP)
        name_pending(task[2])
      }
      print progress + 0
      print names == "" ? "none recorded" : names
      print task_time_ms == "" ? "0" : task_time_ms
      for (hash in active) print hash
    }' "$1"
}

# Require one exact id across all engine selectors. A context alias can show
# the same id twice. Different ids are ambiguous.
nextflow_task_container() (
  local run_id=$1 runtime=$2 hash=$3 receipt key ids id target="" attempt
  local -a options route=() filters=(--filter "label=org.owngenome.run=$run_id" --filter "label=org.owngenome.task=$hash")
  local -A seen=()
  shopt -s nullglob
  for receipt in "$runtime"/daemon.*; do
    mapfile -d '' -t options < "$receipt"
    printf -v key '%q ' "${options[@]}"
    [ -z "${seen[$key]:-}" ] || continue
    seen[$key]=1
    ids=$(docker "${options[@]}" ps --quiet --no-trunc "${filters[@]}") || return 1
    while IFS= read -r id; do
      [ -n "$id" ] || continue
      [[ "$id" =~ ^[0-9a-f]{64}$ && ( -z "$target" || "$target" == "$id" ) ]] || return 1
      target=$id
      route=("${options[@]}")
    done <<< "$ids"
  done
  [ -n "$target" ] || return 1
  attempt=$(docker "${route[@]}" inspect --format '{{.State.Running}} {{index .Config.Labels "org.owngenome.task-attempt"}}' "$target") || return 1
  [[ "$attempt" =~ ^true\ nxf-[[:alnum:]]+$ ]] || return 1
  [ "${4:-kill}" != check ] || return 0
  attempt=${attempt#true }
  local pending="$runtime/stopping.$attempt"
  (set -o noclobber; : > "$pending") || return 1
  if ! docker "${route[@]}" kill "$target" </dev/null >/dev/null 2>&1; then
    rm -f "$pending"
    return 1
  fi
  : > "$runtime/stalled" || return 1
  mv -f "$pending" "$runtime/stopped.$attempt" || return 1
  printf 'Stopped Nextflow task [%s] in container %s.\n' "$hash" "$target" >&2
)

watch_nextflow() {
  local pid=$1 owner=$2 log=$3 started=$4 limit=$5 margin=$6 runtime=$7 run_id=$8
  local last_progress=$SECONDS seen_progress=0 last_stop=0 sleep_pid="" poll=1
  local snapshot=$'0\nnone recorded\n0' current warned=0 elapsed
  local fallback_grace=$(( margin < 600 ? margin : 600 ))
  local -a status
  trap 'if [ -n "$sleep_pid" ]; then
    kill "$sleep_pid" 2>/dev/null || true
    wait "$sleep_pid" 2>/dev/null || true
  fi; exit 0' TERM
  while kill -0 "$pid" 2>/dev/null; do
    command -p sleep "$poll" &
    sleep_pid=$!
    wait "$sleep_pid"
    sleep_pid=""
    # Ignore an earlier run's log until Nextflow rotates it.
    if [ -f "$log" ] && [ "$log" -nt "$started" ] && current=$(nextflow_progress "$log"); then
      snapshot=$current
    fi
    mapfile -t status <<< "$snapshot"
    if (( status[2] > 0 )); then
      limit=$(( (status[2] - 1) / 1000 + 1 + margin ))
    fi
    poll=$(( (limit + 3) / 4 ))
    (( poll <= 10 )) || poll=10
    if (( status[0] != seen_progress )); then
      last_progress=$SECONDS seen_progress=${status[0]} warned=0 last_stop=0
    fi
    elapsed=$((SECONDS - last_progress))
    if (( elapsed < limit )) || ! kill -0 "$pid" 2>/dev/null; then continue; fi
    if (( ! warned )); then
      printf 'ERROR: Nextflow made no task progress for %s seconds. Unfinished tasks: %s. See %s.\n' \
        "$limit" "${status[1]}" "$log" >&2
      warned=1
    fi
    if stop_nextflow_tasks "$run_id" "$runtime" kill "${status[@]:3}"; then
      last_stop=$SECONDS
    # Allow normal publishing to enter its logged wait before considering a driver stop.
    elif (( elapsed >= limit + fallback_grace && elapsed >= 6 &&
            (! last_stop || SECONDS - last_stop >= fallback_grace) )); then
      printf '%s\n' "$snapshot" > "$runtime/fallback"
      kill -USR1 "$owner"
    fi
  done
}

stop_nextflow_tasks() {
  local run_id=$1 runtime=$2 action=$3 hash stopped=1
  shift 3
  for hash in "$@"; do
    if nextflow_task_container "$run_id" "$runtime" "$hash" "$action"; then stopped=0; fi
  done
  return "$stopped"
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

# This runs after the driver has exited, including after a task-level stop.
# Cancel any remaining owned workers, including ones created by a TERM trap.
cleanup_nextflow_workers() {
  local deadline=$((SECONDS + 15))
  kill -TERM -- "-$nextflow_pid" 2>/dev/null || true
  while kill -0 -- "-$nextflow_pid" 2>/dev/null && (( SECONDS < deadline )); do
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

# Traps run synchronously. A signal can precede PID assignment or arrive just
# before wait, so shutdown cannot depend on wait waking up.
stop_nextflow() {
  (( stop != 0 )) || stop=$1
  [ -n "$nextflow_pid" ] && (( ! stopping )) || return 0
  if (( stop == 124 )); then
    # Recheck after crossing from the watcher to the launcher. A task or
    # publisher may have progressed, or an image pull may have finished.
    watchdog_interrupt=1
    local observed=$'0\nnone recorded\n0' requested
    local -a status
    requested=$(cat "$runtime/fallback") || { stop=0; return 0; }
    if [ -f "$log" ] && [ "$log" -nt "$started" ]; then
      observed=$(nextflow_progress "$log") || { stop=0; return 0; }
    fi
    if [ "$observed" != "$requested" ] || ! kill -0 "$nextflow_pid" 2>/dev/null; then
      stop=0
      return 0
    fi
    mapfile -t status <<< "$observed"
    if stop_nextflow_tasks "$run_id" "$runtime" check "${status[@]:3}"; then
      stop=0
      return 0
    fi
  fi
  if ! mark_incomplete_pipeline_outputs "$outdir" "$sample" "$run_id"; then
    echo "ERROR: Could not record incomplete outputs in $outdir/$sample." >&2
  fi
  stopping=1
  NEXTFLOW_OUTPUTS_UNSAFE=true
  printf 'ERROR: Outputs may be incomplete. Rerun this sample without -resume.\n' >&2
  kill -TERM "$nextflow_pid" 2>/dev/null || true
  local deadline=$((SECONDS + 4))
  while kill -0 "$nextflow_pid" 2>/dev/null && (( SECONDS < deadline )); do
    command -p sleep 1
  done
  if kill -0 "$nextflow_pid" 2>/dev/null; then
    # Give worker TERM handlers a chance before the forced group cleanup.
    kill -TERM -- "-$nextflow_pid" 2>/dev/null || true
    command -p sleep 1
    kill -KILL -- "-$nextflow_pid" 2>/dev/null || true
  fi
}

run_nextflow() {
  local launch_dir=$1 limit=$2 outdir=$3 sample=$4 grace=$5 log=${NXF_LOG_FILE:-.nextflow.log} started runtime run_id docker_bin
  local nextflow_pid="" watchdog_pid="" owner=$BASHPID stop=0 stopping=0 rc=0 watchdog_interrupt=0 driver_interrupted=0 job_flags=$-
  shift 5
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
  if (( stop != 0 )); then
    stop_nextflow "$stop"
  else
    (
      set +m
      watch_nextflow "$nextflow_pid" "$owner" "$log" "$started" "$limit" "$grace" "$runtime" "$run_id"
    ) &
    watchdog_pid=$!
  fi
  [[ "$job_flags" == *m* ]] || set +m
  while :; do
    rc=0 watchdog_interrupt=0
    wait "$nextflow_pid" 2>/dev/null || rc=$?
    if (( stop != 0 )); then
      wait "$nextflow_pid" 2>/dev/null || true
      rc=$stop
    elif (( watchdog_interrupt && rc > 128 )); then
      # Bash wait can return for a USR1 that the recheck declined to act on.
      continue
    fi
    break
  done
  # Nextflow can catch SIGTERM or SIGINT and exit 1 after logging the signal.
  if (( stop == 0 )) && { (( rc > 128 )) ||
    { (( rc != 0 )) && [ -f "$log" ] && [ "$log" -nt "$started" ] &&
      grep -qE ' - Session aborted -- Cause: SIG(INT|TERM|HUP|QUIT)$' "$log"; }; }; then
    driver_interrupted=1
    if ! mark_incomplete_pipeline_outputs "$outdir" "$sample" "$run_id"; then
      echo "ERROR: Could not record incomplete outputs in $outdir/$sample." >&2
    fi
    NEXTFLOW_OUTPUTS_UNSAFE=true
    printf 'ERROR: Nextflow exited on a signal. Outputs may be incomplete. Rerun this sample without -resume.\n' >&2
  fi
  if [ -n "$watchdog_pid" ]; then
    kill -TERM -- "-$watchdog_pid" 2>/dev/null || true
    wait "$watchdog_pid" 2>/dev/null || true
  fi
  trap - INT TERM USR1
  if (( stop != 0 || driver_interrupted )) || [ -f "$runtime/stalled" ]; then
    cleanup_nextflow_workers
    if (( stop == 0 && ! driver_interrupted )); then
      printf 'Nextflow exited with status %s after task cancellation.\n' "$rc" >&2
      rc=124
    fi
  fi
  rm -rf "$runtime"
  if "$NEXTFLOW_OUTPUTS_UNSAFE" && (( rc == 0 )); then rc=1; fi
  return "$rc"
}
