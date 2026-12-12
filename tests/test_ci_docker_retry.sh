#!/usr/bin/env bash
# Exercise the composite's actual PATH installation, with no daemon or network.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export RUNNER_TEMP=$tmp GITHUB_PATH=$tmp/path GITHUB_WORKSPACE=$repo
export GITHUB_ACTION_PATH=$repo/.github/actions/retry-docker
export LOG=$tmp/log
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
check 0 create create --pull=never "$img"
check 0 run run --pull always "$img"
check 0 run run --unknown "$img"
check 0 run run -e "$img" local-fixture "$builder"
check 17 pull pull local-fixture
# A test's own docker earlier on PATH must still win.
PATH="$tmp/bin:$PATH" check 0 run run "$img"
echo "Docker retry checks passed."
