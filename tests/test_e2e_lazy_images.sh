#!/usr/bin/env bash
# lazy_drop of scripts/ci/e2e-run.sh: after a case, the lazy images stay
# while at least E2E_LAZY_KEEP_GB (default 45) is free under E2E_WORK and
# under Docker's data root, and go when less is free on either.
# Fake df and docker; no docker needed.
set -uo pipefail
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
# df PATH: FAKE_WORK_GB free under the work area, FAKE_ROOT_GB under
# Docker's data root. docker: every image is here, its data root is
# $T/docker-root, and each image removal is logged in $FAKE_RM.
cat > "${T}/bin/df" <<'FAKE'
#!/usr/bin/env bash
case "${*: -1}" in
  */work) gb=$FAKE_WORK_GB ;;
  */docker-root) gb=$FAKE_ROOT_GB ;;
  *) echo "fake df: unexpected path ${*: -1}" >&2; exit 1 ;;
esac
printf 'Avail\n%s\n' "$((gb * 1048576))"
FAKE
cat > "${T}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
case "$1 ${2:-}" in
  "info -f") echo "$FAKE_DOCKER_ROOT" ;;
  "image rm") echo "${*: -1}" >> "$FAKE_RM" ;;
esac
exit 0
FAKE
chmod +x "${T}/bin/df" "${T}/bin/docker"
export PATH="${T}/bin:${PATH}" FAKE_RM="${T}/rm" FAKE_DOCKER_ROOT="${T}/docker-root"
export E2E_WORK="${T}/work" E2E_LAZY_IMAGES="lazy/deepvariant:1 lazy/pharmcat:2"
BOTH="lazy/deepvariant:1 lazy/pharmcat:2"

# expect WHAT WORK_GB ROOT_GB KEEP_GB WANT: lazy_drop with WORK_GB free under
# the work area and ROOT_GB under Docker's data root (KEEP_GB in
# E2E_LAZY_KEEP_GB, empty for the default) removes WANT (empty: nothing).
expect() {
  local got
  : > "$FAKE_RM"
  FAKE_WORK_GB=$2 FAKE_ROOT_GB=$3 E2E_LAZY_KEEP_GB=$4 lazy_drop > /dev/null
  got=$(paste -sd' ' - < "$FAKE_RM")
  if [ "$got" = "$5" ]; then ok "$1"; else no "$1 (removed '${got}', want '${5}')"; fi
}
expect "60 GB free on both (shard 1's lowest): the lazy images stay" 60 60 "" ""
expect "45 GB free, the default threshold: the lazy images stay" 45 45 "" ""
expect "44 GB free under the work area: both lazy images go" 44 90 "" "$BOTH"
expect "44 GB free under Docker's data root (a spare disk): both go" 90 44 "" "$BOTH"
expect "E2E_LAZY_KEEP_GB=70 with 60 GB free: both go" 60 60 70 "$BOTH"

exit "$failed"
