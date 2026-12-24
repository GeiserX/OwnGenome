#!/usr/bin/env bash
# Exercise the composite's actual PATH installation, with no daemon or network.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export RUNNER_TEMP=$tmp GITHUB_PATH=$tmp/path GITHUB_WORKSPACE=$repo
export GITHUB_ACTION_PATH=$repo/.github/actions/retry-docker
export LOG=$tmp/log GITHUB_ENV=$tmp/env
mkdir "$tmp/bin"
cat > "$tmp/bin/docker" <<'SH'
#!/usr/bin/env bash
set -eu
case "$1 ${2-}" in
  "image inspect")
    echo inspect >> "$LOG"
    echo "$*" > "$LOG.inspect"
    echo inspect-noise
    cat > "$LOG.stdin"
    exit "${MISS:-1}" ;;
  "pull "*|"image pull")
    echo pull >> "$LOG"
    echo "$*" > "$LOG.pull"
    echo pull-output
    echo pull-diagnostics >&2
    cat
    if (( $(grep -c '^pull$' "$LOG") <= FAILS )); then
      echo "$FAILURE" >&2
      exit 17
    fi ;;
  *)
    echo "$1" >> "$LOG"
    printf '%s\0' "$@" > "$LOG.args"
    cat
    echo '504 Gateway Timeout' >&2
    exit "${STATUS:-0}" ;;
esac
SH
cat > "$tmp/bin/sleep" <<'SH'
#!/usr/bin/env bash
echo "sleep $1" >> "$LOG"
SH
chmod +x "$tmp/bin/"*
export PATH="$tmp/bin:$PATH"
yq -er '.runs.steps[0].run' "$GITHUB_ACTION_PATH/action.yml" | bash -eo pipefail
dir=$(cat "$GITHUB_PATH")
test "$(readlink "$dir/real-docker")" = "$tmp/bin/docker"
export PATH="$dir:$PATH"
test "$(command -v docker)" = "$dir/docker"
img=$(awk -F'"' '/^SAMTOOLS_IMAGE=/{print $2}' "$repo/versions.env")
builder=$(awk -F'"' '/^OG_BUILDER=/{print $2}' "$repo/versions.env")
ghcr=$(awk -F'"' '/^PGSC_REPORT_IMAGE=/{print $2}' "$repo/versions.env")
[[ $ghcr == ghcr.io/* && $img != ghcr.io/* ]]
printf 'payload\0with spaces\n' > "$tmp/input"
export FAILS=2 FAILURE='auth.docker.io/token: 504 Gateway Timeout'

check() {
  local want=$1 calls=$2 rc=0
  shift 2
  : > "$LOG"
  docker "$@" < "$tmp/input" > "$tmp/out" 2> "$tmp/err" || rc=$?
  if [[ $rc != "$want" || $(paste -sd, "$LOG") != "$calls" ]]; then
    cat "$LOG" "$tmp/err" >&2
    echo "Expected exit $want and $calls, got exit $rc" >&2
    exit 1
  fi
  if [[ $calls == *run || $calls == *create ]]; then
    printf '%s\0' "$@" | cmp - "$LOG.args"
    cmp "$tmp/input" "$tmp/out"
  fi
}

check 0 'pull,sleep 5,pull,sleep 10,pull' pull -q "$builder"
printf 'pull-output\n' | cmp - "$tmp/out"
FAILS=1 FAILURE='unexpected status code 503' check 0 'pull,sleep 5,pull' image pull --quiet "$img"
grep -Fxq "image pull --quiet $img" "$LOG.pull"
FAILS=1 FAILURE='Error response from daemon: authentication required - incorrect username or password' check 0 'pull,sleep 5,pull' pull "$img"
FAILS=1 FAILURE='Error response from daemon: toomanyrequests: too many failed login attempts for username or IP address' check 0 'pull,sleep 5,pull' pull "$img"

# Nextflow-style options, including an image as an option value. Even a
# payload reporting a registry failure with exit 125 runs exactly once.
STATUS=125 FAILURE='500 Internal Server Error' check 125 'inspect,pull,sleep 5,pull,sleep 10,pull,run' \
  run -i --rm --cpu-shares 1024 --memory 2g -e "$builder" -v '/a b:/a b' -w /a --network none "$img" cmd --pull=never
grep -Fxq "pull -q $img" "$LOG.pull"
FAILS=1 FAILURE='net/http: TLS handshake timeout' check 0 'inspect,pull,sleep 5,pull,create' create --platform=linux/arm64 "$img"
# og-in-images.sh compares both streams to the version string. A recovered
# implicit pull must leave only the workload's own output on those streams.
check 0 'inspect,pull,sleep 5,pull,sleep 10,pull,run' run -q --rm --pull missing --platform linux/arm64 "$img" version
printf '504 Gateway Timeout\n' | cmp - "$tmp/err"
grep -Fxq "image inspect --platform linux/arm64 $img" "$LOG.inspect"
grep -Fxq "pull -q --platform linux/arm64 $img" "$LOG.pull"
MISS=0 check 0 'inspect,run' run -q --pull missing --platform linux/amd64 "$img"
grep -Fxq "image inspect --platform linux/amd64 $img" "$LOG.inspect"
FAILS=9 FAILURE='dial tcp: i/o timeout' check 17 'inspect,pull,sleep 5,pull,sleep 10,pull,sleep 20,pull' run "$img"
test ! -s "$tmp/out"
grep -Fxq 'dial tcp: i/o timeout' "$tmp/err"
for failure in 'manifest unknown' 'unauthorized' '429 Too Many Requests' 'no space left on device'; do
  FAILURE=$failure check 17 'pull' pull "$img"
  grep -Fxq "$failure" "$tmp/err"
done
# ghcr.io's token service answers "unauthorized" for an image anyone may pull.
# Only that registry and only that answer: "denied" is a missing repository.
FAILURE='Error response from daemon: unauthorized' check 0 'pull,sleep 5,pull,sleep 10,pull' pull -q "$ghcr"
FAILURE='Error response from daemon: unauthorized' check 0 'inspect,pull,sleep 5,pull,sleep 10,pull,run' run "$ghcr"
FAILS=9 FAILURE='Error response from daemon: unauthorized' check 17 'pull,sleep 5,pull,sleep 10,pull,sleep 20,pull' pull "$ghcr"
grep -Fxq 'Error response from daemon: unauthorized' "$tmp/err"
for failure in 'manifest unknown' 'error from registry: denied'; do
  FAILURE=$failure check 17 'pull' pull "$ghcr"
done
check 0 create create --pull=never "$img"
check 0 run run --pull always "$img"
check 0 run run --unknown "$img"
check 0 run run -e "$img" local-fixture "$builder"
check 17 pull pull local-fixture
# A test's own docker earlier on PATH must still win.
PATH="$tmp/bin:$PATH" check 0 run run "$img"
# Exercise the real row driver with one input-free command. The standalone
# path uses the smoke retry helper. Actions must spend only its own budget.
root=$tmp/standalone
mkdir -p "$root/scripts/ci" "$root/tests/smoke" "$root/tests/fixtures"
cp "$repo/scripts/ci/image-smoke.sh" "$root/scripts/ci/"
cp "$repo/tests/smoke/retry.sh" "$root/tests/smoke/"
cp "$repo/versions.env" "$root/"
printf 'fixture\n' > "$root/tests/fixtures/VERSION"
: > "$root/tests/fixtures/mirrors.tsv"
printf 'SAMTOOLS_IMAGE\t-\t-\ttrue\ttrue\n' > "$root/tests/smoke/commands.tsv"
printf '%s\n' '#!/usr/bin/env bash' 'exit 127' > "$root/scripts/ci/check-container-helpers.sh"
chmod +x "$root/scripts/ci/check-container-helpers.sh"
smoke_row() {
  local want=$1 pulls=$2 runs=$3 rc=0
  : > "$LOG"
  SMOKE_WORK="$tmp/work" RETRY_TRIES=3 RETRY_WAIT=0 MISS=0 GITHUB_STEP_SUMMARY=/dev/null \
    bash "$root/scripts/ci/image-smoke.sh" SAMTOOLS_IMAGE </dev/null > "$tmp/row" 2>&1 || rc=$?
  if [[ $rc != "$want" || $(grep -c '^pull$' "$LOG") != "$pulls" || $(grep -c '^run$' "$LOG") != "$runs" ]]; then
    echo "Unexpected smoke exit $rc or Docker call counts" >&2
    cat "$LOG" >&2
    exit 1
  fi
}
FAILURE='503 Service Unavailable'
PATH="$tmp/bin:$PATH" FAILS=1 smoke_row 0 2 1
PATH="$tmp/bin:$PATH" FAILS=9 smoke_row 1 3 0
PATH="$tmp/bin:$PATH" FAILS=0 STATUS=125 smoke_row 1 1 1
export OG_DOCKER_RETRY_BIN
OG_DOCKER_RETRY_BIN=$(sed -n 's/^OG_DOCKER_RETRY_BIN=//p' "$GITHUB_ENV")
[[ $OG_DOCKER_RETRY_BIN == "$dir/docker" ]]
PATH="$tmp/bin:$PATH" FAILS=1 smoke_row 0 2 1
FAILS=1 smoke_row 0 2 1
FAILS=9 smoke_row 1 4 0
FAILURE='manifest unknown' FAILS=9 smoke_row 1 1 0
echo "Docker retry checks passed."
