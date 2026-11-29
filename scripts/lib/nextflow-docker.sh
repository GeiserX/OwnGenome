#!/usr/bin/env bash
# Only the launched Nextflow process group gets this docker command on PATH.
set -euo pipefail
engine=${OWNGENOME_DOCKER_BIN:?}
if [ "${1:-}" = run ]; then
  shift
  # Nested Nextflow containers use a work/ directory within the outer
  # container's task directory. Keep the root even if Nextflow removes the
  # outer container itself while stopping.
  printf '%s\n' "$PWD" >> "${OWNGENOME_DOCKER_RUN_DIR:?}/docker-workdirs"
  exec "$engine" run "--label=org.owngenome.run=${OWNGENOME_NEXTFLOW_RUN:?}" "$@"
fi
exec "$engine" "$@"
