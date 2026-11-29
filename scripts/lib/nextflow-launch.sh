# shellcheck shell=bash

launch_nextflow() {
  local runtime=$1 run_id=$2 docker_bin=$3
  shift 3
  local project profile=docker final="" publish_mode="" docker_options arg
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
        --outdir) [ "$#" -gt 0 ] || exit 2; final=$1; shift ;;
        --outdir=*) final=${arg#*=} ;;
        --publish_dir_mode) [ "$#" -gt 0 ] || exit 2; publish_mode=$1; shift ;;
        --publish_dir_mode=*) publish_mode=${arg#*=} ;;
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
    if [ -z "$publish_mode" ] && [ "${#configs[@]}" -gt 0 ]; then
      publish_mode=$(nextflow "${cfg[@]}" -value params.publish_dir_mode "$project" 2>/dev/null) || publish_mode=""
    fi
    case "${publish_mode:-copy}" in
      copy|copyNoFollow)
        mkdir "$runtime/outputs" || return 1
        printf '%s\n' "${publish_mode:-copy}" > "$runtime/copy-mode" || return 1
        case "$final" in /*) ;; *) final="$PWD/${final:-results}" ;; esac
        printf '%s\0' "${final:-./results}" > "$runtime/destination" || return 1
        # A symlink is only made once Nextflow has a completed task output.
        # Copy those outputs into place after the engine exits.
        args+=(--outdir "$runtime/outputs" --publish_dir_mode symlink) ;;
    esac
  fi
  if [ -n "$docker_bin" ]; then
    export OWNGENOME_NEXTFLOW_RUN=$run_id OWNGENOME_DOCKER_BIN=$docker_bin OWNGENOME_DOCKER_RUN_DIR=$runtime
    export PATH="$runtime:$PATH"
  fi
  exec nextflow "${args[@]}"
}
