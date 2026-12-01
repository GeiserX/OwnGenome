# shellcheck shell=bash
# Shared by the run launcher and standalone CPSR.

secondary_findings_setting() {
  local dir=$1 explicit=$2 file=$1/.owngenome-secondary-findings value
  if [ -e "$file" ]; then
    value=$(cat "$file") || return
  elif [ -f "$dir/logs/run_status.tsv" ]; then
    value=$(awk -F '\t' '
      $1 == "meta" && $2 == "cpsr_secondary_findings" { setting = $3 }
      $1 == "meta" && $2 == "command" && $3 ~ / CPSR_SECONDARY_FINDINGS=false .*\/run-all\.sh / { legacy = "false" }
      END { print setting != "" ? setting : legacy }
    ' "$dir/logs/run_status.tsv") || return
  fi
  printf '%s\n' "${explicit:-${value:-true}}"
}

save_secondary_findings_setting() {
  local dir=$1 setting=$2 explicit=$3 file=$1/.owngenome-secondary-findings temp
  # The default needs no file. Keep true on disk when it replaces a
  # preference, so an older run_status.tsv cannot turn that preference back.
  if [ "$setting" = true ] && { [ -z "$explicit" ] || [ "$(secondary_findings_setting "$dir" "")" = true ]; }; then
    return 0
  fi
  temp=$(mktemp "$file.XXXXXXXX") || return
  if printf '%s\n' "$setting" > "$temp" && chmod 644 "$temp" && mv -f "$temp" "$file"; then
    return 0
  fi
  rm -f "$temp"
  return 1
}
