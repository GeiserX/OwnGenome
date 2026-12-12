#!/usr/bin/env bash
# Offline only. All fixtures, responses and captured diagnostics stay in scratch.
set +x
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "$0")" && pwd)
scratch=$(mktemp -d "$here/.test-transfer.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
export TMPDIR=$scratch PATH="$scratch:$PATH"
export GITHUB_ACTIONS=true RUNNER_ENVIRONMENT=github-hosted GITHUB_REPOSITORY=org/repo
export GITHUB_RUN_ID=41 GITHUB_RUN_ATTEMPT=2 GITHUB_SHA=0123456789012345678901234567890123456789
export GITHUB_TOKEN=offline-only GH_TOKEN=unrelated TRANSFER_WAIT_SECONDS=10 TRANSFER_POLL_SECONDS=1
export scenario=ok
job=A
mkdir "$scratch/source"
printf 'private bytes\0\377' > "$scratch/source/payload.tar.zst"
cat > "$scratch/gh" <<'FAKE'
#!/usr/bin/env bash
set -eu
cd "$TMPDIR"
touch called
[[ $GH_TOKEN == offline-only && -z ${GITHUB_TOKEN+x} && $1 == api && $2 == --hostname && $3 == github.com ]] || exit 2
echo 'offline-only private bytes private producer' >&2
base=repos/org/repo/actions
run=$base/runs/41
name=split-41-2-pack
label="private producer [1]" leg=A producer=705
case $scenario in
  base_matrix) label="Base (Base)"; leg=Base; producer=150462408964 ;;
  serial_matrix) label="Serial (Serial)"; leg=Serial; producer=150462409000 ;;
  renamed) label="unrelated display name" ;;
esac
case "$4" in
  "$run/artifacts?per_page=100")
    [[ $5 == --paginate && $6 == --slurp ]] || exit 2
    prefix="split-41-2-bind-$leg-"
    case $scenario in
      wrong_marker) prefix="split-41-1-bind-$leg-" ;;
      bad_marker) producer=invalid ;;
    esac
    marker="{\"name\":\"$prefix$producer\",\"expired\":false,\"workflow_run\":{\"id\":41,\"head_sha\":\"$GITHUB_SHA\"}}"
    if [[ $scenario == duplicate_marker ]]; then marker="$marker,$marker"; fi
    echo "[{\"artifacts\":[$marker]}]" ;;
  "$run/artifacts?name=$name&per_page=100")
    if [[ $scenario == late && ! -e listed ]]; then touch listed; exit 1; fi
    case $scenario in
      late|missing|failed)
        if [[ $scenario != late || ! -e visible ]]; then echo '{"total_count":0,"artifacts":[]}'; exit; fi ;;
    esac
    count=1 expired=false sha=$GITHUB_SHA id=7 run_id=41
    case $scenario in
      duplicate) count=2 ;;
      expired) expired=true ;;
      sha) sha=wrong ;;
      wrongrun) run_id=40 ;;
      badid) id='"private"' ;;
    esac
    echo "{\"total_count\":$count,\"artifacts\":[{\"name\":\"$name\",\"id\":$id,\"expired\":$expired,\"workflow_run\":{\"id\":$run_id,\"head_sha\":\"$sha\"}}]}" ;;
  "$base/artifacts/7/zip")
    if [[ $scenario == late && ! -e tried ]]; then touch tried; exit 1; fi
    cat artifact.zip ;;
  "$run/attempts/2/jobs?per_page=100")
    [[ $5 == --paginate && $6 == --slurp ]] || exit 2
    attempt=2 sha=$GITHUB_SHA status=completed result='"success"'
    case $scenario in
      late) touch visible; echo '[{"jobs":[]}]'; exit ;;
      queued) status=queued; result=null ;;
      scheduled) if [[ ! -e ready ]]; then touch ready; status=in_progress; result=null; fi ;;
      hung) exec sleep 20 ;;
      earlier) attempt=1 ;;
      jobsha) sha=wrong ;;
      failed) result='"failure"' ;;
      cancelled|skipped|timed_out|neutral) result="\"$scenario\"" ;;
    esac
    if [[ $scenario == different_check ]]; then producer=999; label=A; fi
    row="{\"name\":\"$label\",\"check_run_url\":\"https://api.github.com/repos/org/repo/check-runs/$producer\",\"run_id\":41,\"run_attempt\":$attempt,\"head_sha\":\"$sha\",\"status\":\"$status\",\"conclusion\":$result}"
    if [[ $scenario == twice ]]; then row="$row,$row"; fi
    echo "[{\"jobs\":[{\"name\":\"private producer [10]\"}]},{\"jobs\":[$row]}]" ;;
  *) exit 2 ;;
esac
FAKE
chmod +x "$scratch/gh"
[[ $(command -v gh) == "$scratch/gh" ]] || exit 1
fail() { echo "transfer test failed at check $checks" >&2; exit 1; }
checks=0
check() {
  checks=$((checks + 1))
  local expected=$1 rc=0
  shift
  "$BASH" "$here/transfer.sh" "$@" > "$scratch/log" 2>&1 || rc=$?
  if grep -Eq 'offline-only|unrelated|private|0123456789' "$scratch/log"; then fail; fi
  if [[ $expected == ok ]]; then
    [[ $rc == 0 ]] || fail
  else
    [[ $rc != 0 ]] || fail
    grep -Fq "$expected" "$scratch/log" || fail
    if [[ $1 == fetch && -e $4/payload.tar.zst ]]; then fail; fi
  fi
}
archive() {
  python3 - "$scratch" "${1:-ok}" <<'PY'
import json, pathlib, sys, warnings, zipfile
root = pathlib.Path(sys.argv[1])
mode = sys.argv[2]
src = root / "source"
manifest = json.loads((src / "manifest.json").read_bytes())
blob = (src / "payload.tar.zst").read_bytes()
if mode in manifest:
    manifest[mode] = "wrong"
with zipfile.ZipFile(root / "artifact.zip", "w") as z:
    z.writestr("manifest.json", json.dumps(manifest, sort_keys=True) + "\n")
    z.writestr("payload.tar.zst", blob + (b"x" if mode == "damage" else b""))
    if mode == "duplicate":
        warnings.simplefilter("ignore", UserWarning)
        z.writestr("payload.tar.zst", blob)
PY
}
check ok seal pack "$scratch/source"
archive
RUNNER_ENVIRONMENT=self-hosted check 'GitHub-hosted' finish "$job"
GITHUB_TOKEN='' check 'GITHUB_TOKEN' finish "$job"
[[ ! -e $scratch/called ]] || fail

scenario=late check ok fetch pack "$job" "$scratch/received"
cmp -s "$scratch/source/payload.tar.zst" "$scratch/received/payload.tar.zst" || fail
scenario=scheduled check ok finish "$job"
scenario=base_matrix check ok finish Base
scenario=serial_matrix check ok finish Serial
scenario=renamed check ok finish "$job"
scenario=bad_marker check 'invalid producer check ID' finish "$job"
scenario=duplicate_marker check 'duplicate producer marker' finish "$job"
# An upload is usable before the final step of its producer fails.
scenario=queued check ok fetch pack "$job" "$scratch/early"
for outcome in failed cancelled skipped timed_out neutral; do
  scenario=$outcome check 'did not succeed' finish "$job"
done
scenario=earlier check 'wrong producer run or attempt' finish "$job"
scenario=twice check 'duplicate producer' finish "$job"
scenario=jobsha check 'producer SHA mismatch' finish "$job"
reject() { check "$1" fetch pack "$job" "$scratch/rejected"; }
scenario=failed reject 'did not succeed'
scenario=duplicate reject 'duplicate'
scenario=expired reject 'expired'
scenario=sha reject 'artifact SHA mismatch'
scenario=wrongrun reject 'wrong artifact run or name'
scenario=badid reject 'invalid artifact ID'
for key in GITHUB_RUN_ID GITHUB_RUN_ATTEMPT GITHUB_SHA phase; do
  archive "$key"
  reject "manifest mismatch for $key"
done
archive damage
reject 'digest mismatch'
archive duplicate
reject 'duplicate'
printf 'invalid' > "$scratch/artifact.zip"
reject 'corrupt archive'
export TRANSFER_WAIT_SECONDS=2 TRANSFER_POLL_SECONDS=5
scenario=missing reject 'artifact unavailable after producer success'
scenario=wrong_marker check 'producer marker missing' finish "$job"
scenario=different_check check 'producer not scheduled' finish "$job"
scenario=queued check 'producer pending' finish "$job"
start=$SECONDS
scenario=hung check 'timeout' finish "$job"
(( SECONDS - start < 6 )) || fail
if find "$scratch" -name '.transfer.*' | grep -q .; then fail; fi
printf 'transfer: %d offline checks passed\n' "$checks"
