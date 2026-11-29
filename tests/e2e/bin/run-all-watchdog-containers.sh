#!/usr/bin/env bash
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export CASE_DIR="$work" PATH="$work:$PATH"
export OUTER INNER OTHER
OUTER=$(printf 'a%.0s' {1..64})
INNER=$(printf 'b%.0s' {1..64})
OTHER=$(printf 'c%.0s' {1..64})

cat > "$work/docker" <<'ENGINE'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "$CASE_DIR/commands"
case "${1:-}" in
  --context) shift 2 ;;
esac
case "${1:-}" in
  run) ;;
  ps)
    if [[ " $* " == *' --filter label=org.owngenome.task=12/345678 '* ]]; then
      printf '%s\n' "$OUTER"
    elif [[ " $* " == *' --filter label=org.owngenome.run=control '* ]]; then
      if [ ! -f "$CASE_DIR/removed-outer" ]; then printf '%s\n' "$OUTER"; fi
      if [ -e "$CASE_DIR/late" ] && [ ! -f "$CASE_DIR/removed-inner" ]; then printf '%s\n' "$INNER"; fi
    else
      printf '%s nxf-unrelated\n' "$OTHER"
    fi ;;
  inspect)
    case "$3" in
      *State.Running*) echo 'true nxf-race' ;;
      *) echo nxf-race ;;
    esac ;;
  kill)
    [[ "${@: -1}" == "$OUTER" ]] || exit 2
    touch "$CASE_DIR/finished-before-kill"
    exit 1 ;;
  rm)
    case "${@: -1}" in
      "$OUTER") touch "$CASE_DIR/removed-outer" "$CASE_DIR/late" ;;
      "$INNER") touch "$CASE_DIR/removed-inner" ;;
      "$OTHER") touch "$CASE_DIR/removed-unrelated" ;;
    esac ;;
esac
ENGINE
chmod +x "$work/docker"
mkdir -p "$work/task/work/cc/${OTHER:2:30}"
touch -t 200001010000 "$work/start"
touch "$work/task/work/cc/${OTHER:2:30}/.command.run"
printf '%s\n' "$work/task" > "$work/docker-workdirs"
: > "$work/daemon.default"

# shellcheck source=scripts/lib/nextflow-watchdog.sh
. "$REPO/scripts/lib/nextflow-watchdog.sh"
failed=0
remove_nextflow_containers control "$work"
if [ -f "$work/removed-unrelated" ]; then
  echo "cleanup removed the unlabelled container" >&2
  failed=1
fi
if [ ! -f "$work/removed-inner" ]; then
  echo "cleanup missed the labelled container created during removal" >&2
  failed=1
fi
OWNGENOME_NEXTFLOW_RUN=control OWNGENOME_DOCKER_BIN="$work/docker" OWNGENOME_DOCKER_RUN_DIR="$work" \
  bash "$REPO/scripts/lib/nextflow-docker.sh" --context guarded run example/tool:1.0
if ! grep -Fq -- '--context guarded run --label=org.owngenome.run=control example/tool:1.0' "$work/commands"; then
  echo "Docker global context bypassed the launch label" >&2
  failed=1
fi
remove_nextflow_containers control "$work"
grep -Fq -- "--context guarded ps --all --quiet --no-trunc --filter label=org.owngenome.run=control" "$work/commands" || failed=1
if [ "$failed" -eq 0 ]; then echo "Cleanup selected only the exact label, caught the late worker and reused the launch context."; fi
if nextflow_task_container control "$work" 12/345678 2> "$work/race.log" ||
  [ ! -e "$work/finished-before-kill" ] || [ -e "$work/stalled" ] ||
  grep -Eq 'Stopp(ed|ing)' "$work/race.log"; then
  echo 'A task that finished before kill was recorded as stopped.' >&2
  failed=1
else
  echo 'A task that finished before kill did not mark the run stalled.'
fi
exit "$failed"
