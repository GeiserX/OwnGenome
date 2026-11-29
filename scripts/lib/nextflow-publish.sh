# shellcheck shell=bash

# FilePublisher logs the source and destination before attempting a copy,
# including an attempt that finds an existing file on resume. Check the
# resulting copy against the task output before run-all reads it.
check_nextflow_copies() {
  local log=$1 manifest=$2 mode source target failed=0
  awk '
    / TRACE [^[:space:]]*\.FilePublisher - Publishing file: / {
      sub(/^.*\.FilePublisher - Publishing file: /, "")
      if (!match($0, / -\[COPY(_NO_FOLLOW)?\]-> /)) next
      source = substr($0, 1, RSTART - 1)
      mode = substr($0, RSTART + 3, RLENGTH - 7)
      target = substr($0, RSTART + RLENGTH)
      if (source !~ /^\// || target !~ /^\// || $0 ~ /\t/) exit 1
      copies[target] = mode "\t" source
    }
    END {
      for (target in copies) print copies[target] "\t" target
    }' "$log" > "$manifest" || {
      printf 'ERROR: Could not read Nextflow publication records in %s.\n' "$log" >&2
      return 1
    }
  while IFS=$'\t' read -r mode source target; do
    if ! check_nextflow_copy "$mode" "$source" "$target"; then
      printf 'ERROR: Could not verify or restore the Nextflow copy at %s.\n' "$target" >&2
      failed=1
    fi
  done < "$manifest"
  return "$failed"
}

check_nextflow_copy() (
  local mode=$1 source=$2 target=$3 source_size target_size tmp child
  if [[ "$mode" == COPY_NO_FOLLOW && -L "$source" ]]; then
    if [ -L "$target" ] && [ "$(readlink "$source")" = "$(readlink "$target")" ]; then return 0; fi
  elif [ -d "$source" ]; then
    [ ! -L "$target" ] && mkdir -p "$target" || return 1
    shopt -s dotglob nullglob
    for child in "$source"/*; do
      [ "${child##*/}" = .fusion ] || check_nextflow_copy "$mode" "$child" "$target/${child##*/}" || return 1
    done
    return 0
  else
    [ -f "$source" ] || return 1
    if [ -f "$target" ] && [ ! -L "$target" ]; then
      source_size=$(wc -c < "$source") && target_size=$(wc -c < "$target") || return 1
      [ "$source_size" != "$target_size" ] || return 0
    fi
  fi

  # Copy to a sibling first. A report or the next resume can see only the old
  # destination or the complete replacement, even if this copy is stopped.
  [ ! -d "$target" ] && mkdir -p "${target%/*}" || return 1
  tmp=$(mktemp -d "${target%/*}/.publish.XXXXXX") || return 1
  trap 'rm -rf "$tmp"' EXIT
  if [[ "$mode" == COPY_NO_FOLLOW && -L "$source" ]]; then
    cp -P "$source" "$tmp/output" || return 1
  else
    cp -p "$source" "$tmp/output" || return 1
  fi
  mv -f "$tmp/output" "$target" || return 1
  printf 'Restored complete Nextflow copy at %s.\n' "$target" >&2
)
