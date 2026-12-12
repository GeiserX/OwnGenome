#!/usr/bin/env bash
# Run only the hosted disk step. The test PATH has no real sudo, rm or docker.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/bin"
for cmd in awk sleep; do ln -s "$(command -v "$cmd")" "$tmp/bin/$cmd"; done
cat > "$tmp/step.sh" <<'MOCK'
# No cleanup may finish until the other four have started.
cleanup() {
  local task=$1 i
  : > "$dir/$task"
  for ((i=0; i<100; i++)); do
    if [[ -f $dir/android && -f $dir/dotnet && -f $dir/ghc && -f $dir/CodeQL && -f $dir/prune ]]; then
      if [[ $task == "$fail" ]]; then return 7; fi
      return 0
    fi
    sleep 0.02
  done
  echo "Cleanup did not overlap: $task" >&2
  return 8
}
sudo() {
  case "$*" in
    'rm -rf -- /usr/share/dotnet'|'rm -rf -- /usr/local/lib/android'|\
    'rm -rf -- /opt/ghc'|'rm -rf -- /opt/hostedtoolcache/CodeQL') cleanup "${4##*/}" ;;
    'df -h /work /docker') return 0 ;;
    'df -Pk /work'|'df -Pk /docker')
      free=19860840
      if [[ $fail == "$3" || ( ! -e $dir/prune && $fail != ample && $3 == /docker ) ]]; then
        free=19860839
      fi
      if [[ $fail == malformed && $3 == /work ]]; then free=unknown; fi
      printf 'Filesystem\nroot 0 0 %s\n' "$free" ;;
    *) return 9 ;;
  esac
}
docker() {
  case "$1" in
    info) echo /docker ;;
    image) [[ $* == 'image prune --all --force' ]] && cleanup prune ;;
    *) return 9 ;;
  esac
}
MOCK
yq -er '.jobs.accuracy.steps[0] | select(.name == "Free and verify benchmark disk space") | .run' \
  "$repo/.github/workflows/hg002-accuracy.yml" >> "$tmp/step.sh"

check() {
  local dir rc=0
  dir=$(mktemp -d "$tmp/case.XXXXXXXX")
  PATH="$tmp/bin" RUNNER_TEMP=/work dir="$dir" fail="$1" \
    "$BASH" --noprofile --norc -eo pipefail "$tmp/step.sh" > "$dir/log" 2>&1 || rc=$?
  if [[ $1 == ample ]]; then
    [[ ! -e $dir/prune && ! -e $dir/android ]] || { echo "Unnecessary cleanup"; exit 1; }
  else
    [[ -e $dir/prune ]] || { echo "Skipped required cleanup"; exit 1; }
  fi
  if [[ $rc != "$2" ]]; then
    cat "$dir/log" >&2
    echo "FAIL: $1 returned $rc, expected $2" >&2
    exit 1
  fi
}
check ample 0
check success 0
check malformed 1
for task in dotnet android ghc CodeQL prune; do check "$task" 7; done
check /work 1
check /docker 1
echo "PASS: hosted HG002 cleanup overlaps, propagates every failure and checks both disks"
