# shellcheck shell=bash
# setup.sh pins both the interpreter image and the wheel hashes. A missing
# or stale stamp is a no-call only after the BAM has passed the platform gate.
cyrius_installed() {
  [ -f "$1" ] && [ "$(cat "$1")" = "python=$2 lock=$3" ]
}

cyrius_not_installed() {
  printf 'Sample\tGenotype\tFilter\n%s\tNone\tnot_installed\n' "$1" > "$2"
  echo "NOTICE: Cyrius did not run (not_installed). Run scripts/setup.sh --cyrius for this version (non-commercial licence)."
}
