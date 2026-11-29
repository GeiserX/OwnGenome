#!/usr/bin/env bash
# Run only inside the guarded launcher. Capture the actual daemon selectors
# from the Docker argv, after the task shell has expanded them.
set -euo pipefail
engine=${OWNGENOME_DOCKER_BIN:?}
declare -a prefix=() args=("$@")
while [ "$#" -gt 0 ]; do
  case "$1" in
    --context|--host|--config|--tlscacert|--tlscert|--tlskey|--log-level|-c|-H|-l)
      [ "$#" -gt 1 ] || exec "$engine" "${args[@]}"
      prefix+=("$1" "$2"); shift 2 ;;
    --context=*|--host=*|--config=*|--tlscacert=*|--tlscert=*|--tlskey=*|--log-level=*|--tls*|--debug*|-D|-H?*|-c?*|-l?*)
      prefix+=("$1"); shift ;;
    *) break ;;
  esac
done

if [ "${1:-}" = run ]; then
  shift
  receipt=$(mktemp "${OWNGENOME_DOCKER_RUN_DIR:?}/daemon.XXXXXX")
  if [ "${#prefix[@]}" -gt 0 ]; then printf '%s\0' "${prefix[@]}" > "$receipt"; fi
  exec "$engine" "${prefix[@]}" run "--label=org.owngenome.run=${OWNGENOME_NEXTFLOW_RUN:?}" "$@"
fi
exec "$engine" "${args[@]}"
