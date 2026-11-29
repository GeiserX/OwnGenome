#!/usr/bin/env bash
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
export CASE_DIR="$work" PATH="$work:$PATH"
sibling=""
trap 'if [ -n "$sibling" ]; then kill "$sibling" 2>/dev/null || true; fi; rm -rf "$work"' EXIT

cat > "$work/nextflow" <<'DRIVER'
#!/usr/bin/env bash
case "$1" in
  resistant)
    trap '' TERM
    sleep 65 &
    echo "$!" > "$CASE_DIR/worker"
    docker run --name nxf-outer example/tool:1.0
    printf "first\nsecond\n" > "$CASE_DIR/complete"
    printf "first\n" > "$CASE_DIR/copied"
    printf "Nov-29 00:00:00.000 [PublishDir] TRACE n.file.FilePublisher - Publishing file: %s -[COPY]-> %s\n" "$CASE_DIR/complete" "$CASE_DIR/copied" > "$CASE_DIR/.nextflow.log"
    wait
    ;;
  *)
    exec sleep 9
    ;;
esac
DRIVER
cat > "$work/docker" <<'ENGINE'
#!/usr/bin/env bash
set -euo pipefail
outer=$(printf 'a%.0s' {1..64})
inner=$(printf 'b%.0s' {1..64})
other=$(printf 'c%.0s' {1..64})
nested="$CASE_DIR/work/bb/${inner:2:30}"
case "$1" in
  run)
    for arg in "$@"; do
      case "$arg" in --label=org.owngenome.run=*) printf '%s\n' "${arg#--label=}" > "$CASE_DIR/label" ;; esac
    done
    mkdir -p "$nested"
    touch "$nested/.command.run"
    ;;
  ps)
    [ -f "$CASE_DIR/label" ] || exit 0
    if [[ " $* " == *" --filter label=$(cat "$CASE_DIR/label") "* ]]; then
      printf '%s\n' "$outer"
    else
      printf '%s nxf-outer\n%s nxf-inner\n%s nxf-other\n' "$outer" "$inner" "$other"
    fi
    ;;
  inspect)
    if [ "${@: -1}" = "$inner" ]; then printf '%s\n' "$nested"
    else printf '%s\n' "$CASE_DIR/unrelated"
    fi
    ;;
  rm) printf '%s\n' "${@: -1}" >> "$CASE_DIR/removed" ;;
esac
ENGINE
cat > "$work/launcher" <<'LAUNCHER'
#!/usr/bin/env bash
set -euo pipefail
# shellcheck source=scripts/lib/nextflow-watchdog.sh
. "$1/scripts/lib/nextflow-watchdog.sh"
# shellcheck source=scripts/lib/nextflow-publish.sh
. "$1/scripts/lib/nextflow-publish.sh"
owner=$BASHPID
mode=$2
if [[ "$mode" == before-* ]]; then
  wait() {
    if [ "$BASHPID" = "$owner" ] && [ ! -e "$CASE_DIR/before-wait" ]; then
      touch "$CASE_DIR/before-wait"
      sleep 3
    fi
    builtin wait "$@"
  }
fi
limit=20
case "$mode" in *watchdog|resistant) limit=1 ;; esac
run_nextflow "$CASE_DIR" "$limit" "$mode"
LAUNCHER
chmod +x "$work/nextflow" "$work/launcher" "$work/docker"

alive() {
  local state
  state=$(ps -o stat= -p "$1") || return 1
  [[ "$state" != *Z* ]]
}

failed=0
sleep 90 &
sibling=$!
for mode in before-term after-term before-watchdog after-watchdog resistant; do
  rm -f "$work/before-wait" "$work/worker"
  started=$SECONDS
  "$work/launcher" "$REPO" "$mode" > "$work/$mode.log" 2>&1 &
  launcher=$!
  want=124
  case "$mode" in
    before-term)
      for ((i=0; i<50; i++)); do [ ! -e "$work/before-wait" ] || break; sleep 0.1; done
      kill -TERM "$launcher"
      want=143 ;;
    after-term)
      sleep 2
      kill -TERM "$launcher"
      want=143 ;;
  esac
  status=0
  wait "$launcher" || status=$?
  if [ "$status" -ne "$want" ] || { [ "$mode" != resistant ] && (( SECONDS - started >= 8 )); }; then
    printf '%s: exit %s, expected %s before natural exit (%ss)\n' "$mode" "$status" "$want" "$((SECONDS - started))" >&2
    cat "$work/$mode.log" >&2
    failed=1
  elif [ "$mode" = resistant ] && { [ ! -s "$work/worker" ] || alive "$(cat "$work/worker")"; }; then
    echo "resistant: worker still running after launcher exited" >&2
    failed=1
  elif [ "$mode" = resistant ] && {
    [ "$(cat "$work/copied")" != $'first\nsecond' ] ||
    [ ! -f "$work/removed" ] ||
    [ "$(sort -u "$work/removed" | cut -c1 | tr '\n' ' ')" != 'a b ' ];
  }; then
    echo "resistant: publication or run-owned container cleanup was incomplete" >&2
    printf "restored lines: %s\n" "$(wc -l < "$work/copied")" >&2
    if [ -f "$work/removed" ]; then printf "removed IDs: %s\n" "$(cut -c1 "$work/removed" | paste -sd " " -)" >&2; fi
    cat "$work/$mode.log" >&2
    failed=1
  elif ! alive "$sibling"; then
    echo "$mode: unrelated sibling was stopped" >&2
    failed=1
  else
    echo "$mode: exit $status and unrelated sibling still running"
  fi
  if [ -s "$work/worker" ]; then
    worker=$(cat "$work/worker")
    if alive "$worker"; then kill -KILL "$worker"; fi
  fi
done
exit "$failed"
