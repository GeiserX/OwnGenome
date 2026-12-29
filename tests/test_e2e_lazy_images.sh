#!/usr/bin/env bash
# lazy_drop of scripts/ci/e2e-run.sh: after a case, the lazy images stay
# while at least E2E_LAZY_KEEP_GB (default 45) is free under E2E_WORK and
# under Docker's data root, and go when less is free on either. When docker
# info or df fails or prints no number, the images go. When E2E_LAZY_KEEP_GB
# is not a whole number above 0, the limit is 45, and the images stay when
# there is room. lazy_drop never stops e2e-run.sh (set -euo pipefail).
# Fake df and docker; no docker needed.
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
failed=0
ok() { echo "PASS: $1"; }
no() { echo "FAIL: $1"; failed=1; }

fn=$(sed -n '/^lazy_drop() {/,/^}/p' "${REPO}/scripts/ci/e2e-run.sh")
[ -n "$fn" ] || { echo "FAIL: no lazy_drop function in e2e-run.sh"; exit 1; }
eval "$fn"

mkdir -p "${T}/bin" "${T}/work" "${T}/docker-root"
# df PATH: prints what FAKE_WORK (under the work area) or FAKE_ROOT (under
# Docker's data root) says: a number of GB, "fail" (exit 1, no output),
# "header" (only the "Avail" line) or any other text as the value line.
# docker: "info" prints FAKE_INFO ("fail": exit 1, "empty": nothing); every
# image is here, and each image removal is logged in $FAKE_RM.
cat > "${T}/bin/df" <<'FAKE'
#!/usr/bin/env bash
case "${*: -1}" in
  */work) v=$FAKE_WORK ;;
  */docker-root) v=$FAKE_ROOT ;;
  *) echo "fake df: unexpected path ${*: -1}" >&2; exit 1 ;;
esac
case "$v" in
  fail) echo "df: ${*: -1}: No such file or directory" >&2; exit 1 ;;
  header) echo Avail ;;
  *[!0-9]*) printf 'Avail\n%s\n' "$v" ;;
  *) printf 'Avail\n%s\n' "$((v * 1048576))" ;;
esac
FAKE
cat > "${T}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
case "$1 ${2:-}" in
  "info -f")
    case "$FAKE_INFO" in
      fail) echo "Cannot connect to the Docker daemon" >&2; exit 1 ;;
      empty) ;;
      *) echo "$FAKE_INFO" ;;
    esac ;;
  "image rm") echo "${*: -1}" >> "$FAKE_RM" ;;
esac
exit 0
FAKE
chmod +x "${T}/bin/df" "${T}/bin/docker"
export PATH="${T}/bin:${PATH}" FAKE_RM="${T}/rm"
export E2E_WORK="${T}/work" E2E_LAZY_IMAGES="fake-lazy-a fake-lazy-b"
ROOT="${T}/docker-root"
BOTH="fake-lazy-a fake-lazy-b"

# expect WHAT WORK ROOT INFO KEEP_GB WANT: lazy_drop, in a bash of its own
# under set -euo pipefail (a subshell left of || would run with errexit off),
# with df answering WORK and ROOT, docker info answering INFO and
# E2E_LAZY_KEEP_GB=KEEP_GB (empty: unset) must exit 0 and remove WANT
# (empty: nothing).
expect() {
  local got rc=0
  : > "$FAKE_RM"
  FAKE_WORK=$2 FAKE_ROOT=$3 FAKE_INFO=$4 KEEP=$5 bash -c '
    set -euo pipefail
    if [ -n "$KEEP" ]; then export E2E_LAZY_KEEP_GB=$KEEP; else unset E2E_LAZY_KEEP_GB; fi
    eval "$1"
    lazy_drop' _ "$fn" > /dev/null 2>&1 || rc=$?
  got=$(paste -sd' ' - < "$FAKE_RM")
  if [ "$rc" -ne 0 ]; then no "$1 (lazy_drop exited ${rc}, removed '${got}')"
  elif [ "$got" = "$6" ]; then ok "$1"
  else no "$1 (removed '${got}', want '${6}')"; fi
}
expect "60 GB free on both (shard 1's lowest): the lazy images stay" 60 60 "$ROOT" "" ""
expect "45 GB free, the default threshold: the lazy images stay" 45 45 "$ROOT" "" ""
expect "44 GB free under the work area: both lazy images go" 44 90 "$ROOT" "" "$BOTH"
expect "44 GB free under Docker's data root (a spare disk): both go" 90 44 "$ROOT" "" "$BOTH"
expect "E2E_LAZY_KEEP_GB=70 with 60 GB free: both go" 60 60 "$ROOT" 70 "$BOTH"
# Fail safe: a reading lazy_drop cannot trust removes the images.
expect "docker info fails: both go" 90 90 fail "" "$BOTH"
expect "docker info prints nothing: both go" 90 90 empty "" "$BOTH"
expect "df fails on Docker's data root: both go" 90 fail "$ROOT" "" "$BOTH"
expect "df prints only its header for Docker's data root: both go" 90 header "$ROOT" "" "$BOTH"
expect "df prints --- for Docker's data root: both go" 90 --- "$ROOT" "" "$BOTH"
expect "df fails on the work area: both go" fail 90 "$ROOT" "" "$BOTH"
expect "df prints only its header for the work area: both go" header 90 "$ROOT" "" "$BOTH"
expect "df prints --- for the work area: both go" --- 90 "$ROOT" "" "$BOTH"
# A threshold that is not a whole number above 0 counts as 45.
expect "E2E_LAZY_KEEP_GB=abc with 10 GB free: both go" 10 10 "$ROOT" abc "$BOTH"
expect "E2E_LAZY_KEEP_GB=45G with 10 GB free: both go" 10 10 "$ROOT" 45G "$BOTH"
expect "E2E_LAZY_KEEP_GB=0 with 10 GB free: both go" 10 10 "$ROOT" 0 "$BOTH"
expect "E2E_LAZY_KEEP_GB=-5 with 10 GB free: both go" 10 10 "$ROOT" -5 "$BOTH"
expect "E2E_LAZY_KEEP_GB=abc with 60 GB free: 45 counts, the images stay" 60 60 "$ROOT" abc ""

# --lazy-images (the save step of e2e.yml reads it under bash -e) exits 0 and
# prints exactly the images versions.env names for the five lazy names.
rc=0
got=$(bash "${REPO}/scripts/ci/e2e-run.sh" --lazy-images 2> /dev/null | LC_ALL=C sort) || rc=$?
# shellcheck source=../versions.env
want=$(. "${REPO}/versions.env" && printf '%s\n' "$DEEPVARIANT_IMAGE" "$PHARMCAT_IMAGE" "$GATK_IMAGE" \
  "$MEGANE_IMAGE" "$VNTYPER_IMAGE" | LC_ALL=C sort)
if [ "$rc" -ne 0 ]; then no "e2e-run.sh --lazy-images exits 0 (exited ${rc})"
elif [ "$got" = "$want" ] && [ "$(wc -l <<< "$got")" -eq 5 ]; then ok "e2e-run.sh --lazy-images exits 0 and prints the 5 lazy images"
else no "e2e-run.sh --lazy-images printed '${got//$'\n'/ }', want '${want//$'\n'/ }'"; fi

exit "$failed"
