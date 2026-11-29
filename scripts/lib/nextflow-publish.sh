# shellcheck shell=bash

nextflow_checksum() {
  if command -v sha256sum >/dev/null; then
    sha256sum
  else
    shasum -a 256
  fi | awk '{print $1}'
}

publish_nextflow_path() (
  local source=$1 target=$2 markers=$3 mode=$4 checksum existing="" key marker temporary marker_temp child link=""
  if [[ "$mode" == copyNoFollow && -L "$source" ]]; then
    link=$(readlink "$source") || return 1
    checksum=$(printf '%s' "$link" | nextflow_checksum) || return 1
  elif [ -d "$source" ]; then
    [ ! -L "$target" ] && mkdir -p "$target" || return 1
    shopt -s dotglob nullglob
    for child in "$source"/*; do
      [ "${child##*/}" = .fusion ] || publish_nextflow_path "$child" "$target/${child##*/}" "$markers" "$mode" || return 1
    done
    return 0
  else
    [ -f "$source" ] || return 1
    checksum=$(nextflow_checksum < "$source") || return 1
  fi
  [[ "$checksum" =~ ^[a-f0-9]{64}$ ]] || return 1
  key=$(printf '%s' "$target" | nextflow_checksum) || return 1
  marker="$markers/$key"
  if [ -e "$target" ] || [ -L "$target" ]; then
    existing=""
    if [ -n "$link" ] && [ -L "$target" ]; then
      existing=$(printf "%s" "$(readlink "$target")" | nextflow_checksum) || return 1
    elif [ -z "$link" ] && [ -f "$target" ] && [ ! -L "$target" ]; then
      existing=$(nextflow_checksum < "$target") || return 1
    fi
    if [ "$existing" = "$checksum" ]; then
      # Adopt byte-identical copies from versions that did not write markers.
      [ -f "$marker" ] && [ "$(cat "$marker")" = "$checksum" ] && return 0
    elif [ ! -f "$marker" ]; then
      echo "ERROR: Existing output differs from the task output at $target. Move it aside or choose another output directory." >&2
      return 1
    fi
  fi

  [ ! -d "$target" ] && mkdir -p "${target%/*}" || return 1
  temporary=$(mktemp -d "${target%/*}/.publish.XXXXXX") || return 1
  marker_temp=""
  trap 'rm -rf "$temporary"; [ -z "$marker_temp" ] || rm -f "$marker_temp"' EXIT
  if [ "$existing" != "$checksum" ]; then
    if [ -n "$link" ]; then
      ln -s "$link" "$temporary/output" || return 1
      [ "$(readlink "$temporary/output")" = "$link" ] || return 1
    else
      cp -p "$source" "$temporary/output" || return 1
      [ "$(nextflow_checksum < "$temporary/output")" = "$checksum" ] || return 1
    fi
  fi
  # Commit the checksum first. If the rename is interrupted the target either
  # does not exist or fails this checksum and will be repaired on resume.
  marker_temp=$(mktemp "$markers/.checksum.XXXXXX") || return 1
  printf '%s\n' "$checksum" > "$marker_temp" && mv -f "$marker_temp" "$marker" || return 1
  if [ "$existing" != "$checksum" ]; then
    mv -f "$temporary/output" "$target" || return 1
  fi
)

publish_nextflow_outputs() {
  local runtime=$1 markers=$2 rc=$3 mode outdir staged source relative
  IFS= read -r -d '' outdir < "$runtime/destination" || return 1
  mode=$(cat "$runtime/copy-mode") || return 1
  mkdir -p "$markers" "$outdir" || return 1
  outdir=$(cd "$outdir" && pwd -P) || return 1
  staged="$runtime/outputs"
  # Task outputs are symlinks to completed work. Other files, such as Nextflow
  # HTML diagnostics, are eligible only after the driver finishes cleanly.
  find "$staged" \( -type l -o -type f \) -print0 > "$runtime/files" || return 1
  while IFS= read -r -d '' source; do
    relative=${source#"$staged/"}
    if [ -L "$source" ]; then
      source=$(readlink "$source") || return 1
    elif [ "$rc" -ne 0 ]; then
      continue
    fi
    if ! publish_nextflow_path "$source" "$outdir/$relative" "$markers" "$mode"; then
      echo "ERROR: Could not publish a verified output at $outdir/$relative." >&2
      return 1
    fi
  done < "$runtime/files"
}
