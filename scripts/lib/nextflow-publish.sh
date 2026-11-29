# shellcheck shell=bash

nextflow_checksum() {
  if command -v sha256sum >/dev/null; then
    sha256sum
  else
    shasum -a 256
  fi | awk '{print $1}'
}

nextflow_path_checksum() {
  local path=$1 kind=$2 link
  if [ "$kind" = symlink ] && [ -L "$path" ]; then
    link=$(readlink "$path" && printf '.') || return 1
    printf '%s' "${link%$'\n.'}" | nextflow_checksum
  elif [ "$kind" = file ] && [ -f "$path" ] && [ ! -L "$path" ]; then
    nextflow_checksum < "$path"
  fi
}

nextflow_fsync() {
  perl -MIO::Handle -e 'open my $f, "<", $ARGV[0] or die "$ARGV[0]: $!\n"; $f->sync or die "$ARGV[0]: $!\n"' "$1"
}

nextflow_recorded_checksum() {
  if [ -f "$1" ] && [ ! -L "$1" ]; then cat "$1"; fi
}

nextflow_checked_destination() {
  local target=$1 kind=$2 desired=$3 marker=$4 overwrite=$5 current prior
  current=$(nextflow_path_checksum "$target" "$kind") || return 1
  if [[ -e "$target" || -L "$target" ]] && [ "$current" != "$desired" ]; then
    prior=$(nextflow_recorded_checksum "$marker") || return 1
    if [[ "$overwrite" != true || -z "$current" || "$current" != "$prior" ]]; then
      echo "ERROR: Existing output differs from the task output at $target. Move it aside or choose another output directory." >&2
      return 1
    fi
  fi
  printf '%s' "$current"
}

nextflow_install_new() {
  # Use exact pathnames even if a directory or symlink appears at the target.
  perl -e '
    my ($from, $to, $kind, $link) = @ARGV;
    my $ok = $kind eq "symlink" ? symlink($link, $to) : link($from, $to);
    exit($ok ? 0 : 1);
  ' "$@"
}

nextflow_replace() {
  perl -e 'rename($ARGV[0], $ARGV[1]) or die "$ARGV[1]: $!\n"' "$1" "$2"
}

publish_nextflow_path() (
  local source=$1 target=$2 markers=$3 mode=$4 overwrite=$5
  local checksum existing key marker temporary="" marker_temp="" child kind=file link="" parent
  if [[ "$mode" == copyNoFollow && -L "$source" ]]; then
    kind=symlink
    link=$(readlink "$source" && printf '.') || return 1
    link=${link%$'\n.'}
    checksum=$(printf '%s' "$link" | nextflow_checksum) || return 1
  elif [ -d "$source" ]; then
    [ ! -L "$target" ] && mkdir -p "$target" || return 1
    shopt -s dotglob nullglob
    for child in "$source"/*; do
      [ "${child##*/}" = .fusion ] || publish_nextflow_path "$child" "$target/${child##*/}" "$markers" "$mode" "$overwrite" || return 1
    done
    return 0
  else
    [ -f "$source" ] || return 1
    checksum=$(nextflow_checksum < "$source") || return 1
  fi
  [[ "$checksum" =~ ^[a-f0-9]{64}$ ]] || return 1

  parent=${target%/*}
  parent=${parent:-/}
  mkdir -p "$parent" || return 1
  IFS= read -r -d '' parent < <(cd -P -- "$parent" && printf '%s\0' "$PWD") || return 1
  target="${parent%/}/${target##*/}"
  key=$(printf '%s' "$target" | nextflow_checksum) || return 1
  marker="$markers/$key"

  # Serialize publishers of the same directory. The subshell retains the
  # locked descriptor, and exiting it releases the lock without a lock file.
  exec 9< "$parent" || return 1
  perl -MFcntl=:flock -e 'open my $dir, "<&=9" or die "$!\n"; flock($dir, LOCK_EX) or die "$!\n"' || return 1
  trap '[ -z "$temporary" ] || rm -rf "$temporary"; [ -z "$marker_temp" ] || rm -f "$marker_temp"' EXIT

  existing=$(nextflow_checked_destination "$target" "$kind" "$checksum" "$marker" "$overwrite") || return 1
  if [ "$existing" = "$checksum" ] && [ "$(nextflow_recorded_checksum "$marker")" = "$checksum" ]; then
    return 0
  fi
  if [ "$existing" != "$checksum" ]; then
    temporary=$(mktemp -d "$parent/.publish.XXXXXX") || return 1
    if [ "$kind" = symlink ]; then
      ln -s -- "$link" "$temporary/output" || return 1
    else
      cp -p "$source" "$temporary/output" || return 1
      [ "$(nextflow_checksum < "$temporary/output")" = "$checksum" ] || return 1
      nextflow_fsync "$temporary/output" || return 1
    fi

    if ! nextflow_install_new "$temporary/output" "$target" "$kind" "$link"; then
      [[ -e "$target" || -L "$target" ]] || return 1
      existing=$(nextflow_checked_destination "$target" "$kind" "$checksum" "$marker" "$overwrite") || return 1
      if [ "$existing" != "$checksum" ]; then
        # The copy can take minutes. Check ownership again immediately before replacing.
        [ -n "$existing" ] && nextflow_replace "$temporary/output" "$target" || return 1
      fi
    fi
  fi

  marker_temp=$(mktemp "$markers/.checksum.XXXXXX") || return 1
  printf '%s\n' "$checksum" > "$marker_temp" && nextflow_fsync "$marker_temp" &&
    nextflow_replace "$marker_temp" "$marker"
)

publish_nextflow_outputs() {
  local runtime=$1 markers=$2 entry source target mode overwrite
  for entry in "$runtime"/publish/*; do
    [ -L "$entry/output" ] || continue
    mkdir -p "$markers" || return 1
    source=$(readlink "$entry/output" && printf '.') || return 1
    source=${source%$'\n.'}
    IFS= read -r -d '' target < "$entry/destination" || return 1
    { IFS= read -r mode && IFS= read -r overwrite; } < "$entry/options" || return 1
    if ! publish_nextflow_path "$source" "$target" "$markers" "$mode" "$overwrite"; then
      echo "ERROR: Could not publish a verified output at $target." >&2
      return 1
    fi
  done
}
