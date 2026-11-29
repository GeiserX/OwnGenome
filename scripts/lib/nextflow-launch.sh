# shellcheck shell=bash

launch_nextflow() {
  local runtime=$1 run_id=$2 docker_bin=$3
  shift 3
  local project profile=docker docker_options arg
  local -a args=("$@") configs=() cfg=()
  if [ "${1:-}" = run ] && [ -f "${2:-}" ]; then
    project=${2%/*}
    shift 2
    while [ "$#" -gt 0 ]; do
      arg=$1; shift
      case "$arg" in
        -c|-config|-C) [ "$#" -gt 0 ] || exit 2; configs+=("$arg" "$1"); shift ;;
        -c=*|-config=*|-C=*) configs+=("${arg%%=*}" "${arg#*=}") ;;
        -profile) [ "$#" -gt 0 ] || exit 2; profile=$1; shift ;;
        -profile=*) profile=${arg#*=} ;;
      esac
    done
    cfg=(-log "$runtime/config.log" "${configs[@]}" config -profile "$profile")
    if [ -n "$docker_bin" ]; then
      # Resolve Docker options before adding the label. Use the same literal
      # environment reference for every run so nested PRS still reuses its cache.
      docker_options=$(nextflow "${cfg[@]}" -value docker.runOptions "$project" 2>/dev/null) || docker_options=""
      export OWNGENOME_DOCKER_RUN_OPTIONS="$docker_options --label=org.owngenome.run=\${OWNGENOME_NEXTFLOW_RUN} -e OWNGENOME_NEXTFLOW_RUN"
      printf "docker.runOptions = env('OWNGENOME_DOCKER_RUN_OPTIONS')\n" > "$runtime/docker.config" || return 1
      args+=(-c "$runtime/docker.config")
    fi
    mkdir "$runtime/publish" || return 1
    export OWNGENOME_PUBLISH_STAGING="$runtime/publish"
    export OWNGENOME_PUBLISH_BOOTSTRAP="${BASH_SOURCE[0]%/*}/nextflow-publish.groovy"
    cat > "$runtime/publish.config" <<'CONFIG' || return 1
params.owngenome_guarded_publish = new groovy.lang.GroovyShell().evaluate(new java.io.File(env('OWNGENOME_PUBLISH_BOOTSTRAP')))
CONFIG
    args+=(-c "$runtime/publish.config")
  fi
  if [ -n "$docker_bin" ]; then
    export OWNGENOME_NEXTFLOW_RUN=$run_id OWNGENOME_DOCKER_BIN=$docker_bin OWNGENOME_DOCKER_RUN_DIR=$runtime
    export PATH="$runtime:$PATH"
  fi
  exec nextflow "${args[@]}"
}
