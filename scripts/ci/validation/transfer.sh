#!/usr/bin/env bash
# Upload manifest.json and payload.tar.zst together at the artifact root.
# Call finish even after a successful fetch. The producer can still fail.
set +x
set +a
set -euo pipefail
umask 077

die() { printf 'transfer: %s\n' "$1" >&2; exit 1; }
usage() { die 'expected seal PHASE DIR | fetch PHASE JOB DIR | finish JOB'; }
unset token
token=${GITHUB_TOKEN-}
unset GITHUB_TOKEN GH_TOKEN GH_DEBUG
operation=${1-}
case $operation in
  seal)   [[ $# == 3 ]] || usage; phase=$2; dir=$3 ;;
  fetch)  [[ $# == 4 ]] || usage; phase=$2; job=$3; dir=$4 ;;
  finish) [[ $# == 2 ]] || usage; job=$2; dir=${TMPDIR:-/tmp} ;;
  *) usage ;;
esac
[[ ${GITHUB_ACTIONS-} == true && ${GITHUB_RUN_ID-} =~ ^[1-9][0-9]*$ &&
   ${GITHUB_RUN_ATTEMPT-} =~ ^[1-9][0-9]*$ && ${GITHUB_SHA-} =~ ^[[:xdigit:]]{40}$ ]] ||
  die 'invalid Actions run identity'
[[ $1 == finish || ${phase-} =~ ^[a-zA-Z0-9_][a-zA-Z0-9_.-]*$ ]] || usage
[[ -n $dir ]] || usage
mkdir -p -- "$dir"
tmp=$(mktemp -d "$dir/.transfer.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT

# Stream only the two named ZIP entries. Never extract archive paths.
payload() {
  "$@" python3 - "$operation" "$phase" "$dir" "$tmp" <<'PY'
import hashlib, json, os, pathlib, sys, zipfile
operation, phase = sys.argv[1:3]
directory, work = map(pathlib.Path, sys.argv[3:])
identity = {k: os.environ[k] for k in ("GITHUB_RUN_ID", "GITHUB_RUN_ATTEMPT", "GITHUB_SHA")}
identity["phase"] = phase

def digest(source, copy=None):
    h = hashlib.sha256()
    for chunk in iter(lambda: source.read(1024 * 1024), b""):
        h.update(chunk)
        if copy is not None:
            copy.write(chunk)
    return h.hexdigest()

try:
    if operation == "seal":
        with (directory / "payload.tar.zst").open("rb") as source:
            identity["sha256"] = digest(source)
        manifest = work / "manifest.json"
        manifest.write_text(json.dumps(identity, sort_keys=True) + "\n")
        manifest.replace(directory / manifest.name)
    else:
        with zipfile.ZipFile(work / "artifact.zip") as archive:
            if sorted(archive.namelist()) != ["manifest.json", "payload.tar.zst"]:
                sys.exit("transfer: missing, duplicate or unexpected archive entry")
            if archive.getinfo("manifest.json").file_size > 4096:
                sys.exit("transfer: oversized manifest")
            raw = archive.read("manifest.json")
            data = json.loads(raw)
            for key, value in identity.items():
                if data.get(key) != value:
                    sys.exit("transfer: manifest mismatch for " + key)
            dest = work / "payload.tar.zst"
            with archive.open(dest.name) as source, dest.open("wb") as out:
                identity["sha256"] = digest(source, out)
            if data.get("sha256") != identity["sha256"]:
                sys.exit("transfer: payload digest mismatch")
            if raw != (json.dumps(identity, sort_keys=True) + "\n").encode():
                sys.exit("transfer: invalid manifest")
        dest.replace(directory / dest.name)
except Exception:
    sys.exit("transfer: corrupt archive or payload I/O error")
PY
}
if [[ $1 == seal ]]; then payload; exit 0; fi

[[ ${RUNNER_ENVIRONMENT-} == github-hosted && -n $token ]] ||
  die 'requires a GitHub-hosted runner and GITHUB_TOKEN'
[[ -n $job && ${GITHUB_REPOSITORY-} =~ ^[a-zA-Z0-9_.-]+/[a-zA-Z0-9_.-]+$ ]] || usage
actions="repos/$GITHUB_REPOSITORY/actions"
run="$actions/runs/$GITHUB_RUN_ID"
name="split-$GITHUB_RUN_ID-$GITHUB_RUN_ATTEMPT-${phase-}"
wait_seconds=${TRANSFER_WAIT_SECONDS:-5400}
poll=${TRANSFER_POLL_SECONDS:-30}
[[ $wait_seconds =~ ^[1-9][0-9]{0,5}$ && $poll =~ ^[1-9][0-9]{0,4}$ ]] || usage
timer=$(command -v gtimeout || command -v timeout) || die 'GNU timeout required'
reason='producer not scheduled'
bounded() {
  local left=$((wait_seconds - SECONDS)) cap=$1
  shift
  (( left > 0 )) || return 124
  if (( cap > left )); then cap=$left; fi
  "$timer" -k 2 "$cap" "$@"
}
api() {
  local cap=$1
  shift
  GH_TOKEN=$token GH_PROMPT_DISABLED=1 bounded "$cap" gh api --hostname github.com "$@" 2>/dev/null
}
retry() {
  reason=$1
  local left=$((wait_seconds - SECONDS))
  (( left > 0 )) || die "timeout ($reason)"
  if (( poll < left )); then left=$poll; fi
  sleep "$left"
}

# A controlled marker carries the producer's check ID. Workflow job names
# are presentation text and can have arbitrary matrix suffixes.
prefix="split-$GITHUB_RUN_ID-$GITHUB_RUN_ATTEMPT-bind-$job-"
check_id=
while (( SECONDS < wait_seconds )); do
  if [[ $1 == fetch ]]; then
    if ! api 30 "$run/artifacts?name=$name&per_page=100" > "$tmp/list"; then
      retry 'artifact listing unavailable'; continue
    fi
    state=$(jq -er --arg name "$name" --arg run "$GITHUB_RUN_ID" --arg sha "$GITHUB_SHA" '
      if .total_count == 0 and .artifacts == [] then "missing"
      elif .total_count != 1 or (.artifacts | length) != 1 then "duplicate or invalid artifact listing"
      else .artifacts[0] |
        if .name != $name or (.workflow_run.id | tostring) != $run then "wrong artifact run or name"
        elif .workflow_run.head_sha != $sha then "artifact SHA mismatch"
        elif .expired != false then "artifact expired"
        elif (.id | type) != "number" or (.id | tostring | test("^[1-9][0-9]*$") | not) then "invalid artifact ID"
        else .id end
      end' "$tmp/list" 2>/dev/null) || die 'invalid artifact response'
    if [[ $state =~ ^[1-9][0-9]*$ ]]; then
      if ! api 600 "$actions/artifacts/$state/zip" > "$tmp/artifact.zip"; then
        retry 'artifact download unavailable'; continue
      fi
      payload bounded "$wait_seconds" || {
        rc=$?
        if (( rc == 124 || rc == 137 )); then die 'timeout verifying artifact'; fi
        exit "$rc"
      }
      exit 0
    fi
    [[ $state == missing ]] || die "$state"
  fi

  if [[ -z $check_id ]]; then
    if ! api 30 "$run/artifacts?per_page=100" --paginate --slurp > "$tmp/markers"; then
      retry 'producer marker listing unavailable'; continue
    fi
    check_id=$(jq -er --arg prefix "$prefix" --arg run "$GITHUB_RUN_ID" --arg sha "$GITHUB_SHA" '
      [.[].artifacts[] | select(.name | startswith($prefix))] |
      if length == 0 then "absent"
      elif length != 1 then error("ambiguous")
      else .[0] |
        if .expired != false or (.workflow_run.id | tostring) != $run or .workflow_run.head_sha != $sha
        then error("invalid") else .name | ltrimstr($prefix) end end' "$tmp/markers" 2>/dev/null) ||
      die 'invalid or duplicate producer marker'
    if [[ $check_id == absent ]]; then check_id=; retry 'producer marker missing'; continue; fi
    [[ $check_id =~ ^[1-9][0-9]*$ ]] || die 'invalid producer check ID'
  fi
  if ! api 30 "$run/attempts/$GITHUB_RUN_ATTEMPT/jobs?per_page=100" --paginate --slurp > "$tmp/jobs"; then
    retry 'producer status unavailable'; continue
  fi
  state=$(jq -er --arg check "$check_id" --arg run "$GITHUB_RUN_ID" --arg attempt "$GITHUB_RUN_ATTEMPT" --arg sha "$GITHUB_SHA" '
    [.[].jobs[] | select(.check_run_url == ("https://api.github.com/repos/" + env.GITHUB_REPOSITORY + "/check-runs/" + $check))] |
    if length == 0 then "producer not scheduled"
    elif length != 1 then "duplicate producer"
    else .[0] |
      if (.run_id | tostring) != $run or (.run_attempt | tostring) != $attempt then "wrong producer run or attempt"
      elif .head_sha != $sha then "producer SHA mismatch"
      elif .status != "completed" and .conclusion == null then "producer pending"
      elif .status == "completed" and .conclusion == "success" then "success"
      else "producer did not succeed" end
    end' "$tmp/jobs" 2>/dev/null) || die 'invalid jobs response'
  case $state in
    success)
      if [[ $1 == finish ]]; then exit 0; fi
      retry 'artifact unavailable after producer success' ;;
    'producer pending'|'producer not scheduled') retry "$state" ;;
    *) die "$state" ;;
  esac
done
die "timeout ($reason)"
