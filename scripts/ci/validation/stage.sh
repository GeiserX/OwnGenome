#!/usr/bin/env bash
# Dispatch-only paired measurement. All state outside the checkout is disposable.
set -euo pipefail
: "${GITHUB_WORKSPACE:?}" "${RUNNER_TEMP:?}" "${E2E_WORK:?}" "${GITHUB_REPOSITORY:?}" "${GITHUB_RUN_ATTEMPT:?}" "${JOB:?}"
V=$GITHUB_WORKSPACE/scripts/ci/validation
TABLE=$V/OwnGenome-48905092164-placement.tsv
OUT=$RUNNER_TEMP/hashes
HOLD=$E2E_WORK-private
export V OUT HOLD
export LC_ALL=C
export GITHUB_STEP_SUMMARY=/dev/null
token=${GITHUB_TOKEN:-}
unset GITHUB_TOKEN GH_TOKEN GITHUB_EVENT_NAME PGSC_MEASURE
transfer() {
  GITHUB_TOKEN=$token bash "$V/transfer.sh" "$@"
}

list() {
  local key=$1
  case $key in
    Replay) printf '%s\n' bash-step-09-str reports-and-pgx-correctness-clinical ;;
    Serial) awk -F'\t' '$3=="base"{print $2}' "$TABLE" | sort ;;
    Ref[1-6]) awk -F'\t' -v i="${key#Ref}" '$3==i {print $2}' "$TABLE" | sort ;;
    *) awk -F'\t' -v k="$key" '$1==k {print $2}' "$TABLE" ;;
  esac
}

check_plan() {
  local i
  awk -F'\t' '$2=="core"{print $1}' scripts/ci/e2e-tiers.tsv | sort > "$RUNNER_TEMP/core"
  [[ $(wc -l < "$RUNNER_TEMP/core") -eq 84 ]]
  diff "$RUNNER_TEMP/core" <( { list Serial; for i in {1..6}; do list "Ref$i"; done; } | sort )
  diff "$RUNNER_TEMP/core" <(for i in Base A{1..3} B{1..4} {C..F}{1,2}; do list "$i"; done | sort)
  diff <(list Serial) <(scripts/ci/e2e-shards.sh base | sort)
}

fixture() {
  local tag file base dir=$E2E_WORK/fixture
  tag=$(tr -d '[:space:]' < tests/fixtures/VERSION)
  base="https://github.com/$GITHUB_REPOSITORY/releases/download/$tag"
  mkdir -p "$dir"
  (
    cd "$dir"
    curl -fsSL --max-time 120 --retry 4 "$base/SHA256SUMS" -o SHA256SUMS
    while read -r _ file; do
      file=${file#\*}
      [[ $file =~ ^[A-Za-z0-9._-]+$ && $file != mirror-* && $file != .* ]]
      curl -fsSL --max-time 600 --retry 4 "$base/$file" -o "$file"
    done < SHA256SUMS
    sha256sum --quiet -c SHA256SUMS
  ) > /dev/null 2>&1
}

binary() {
  if ! rebuild; then
    transfer fetch og og "$RUNNER_TEMP/binary"
    mkdir -p bin/.og
    tar --zstd -xf "$RUNNER_TEMP/binary/payload.tar.zst" -C bin/.og og-linux-x86_64
    transfer finish og
  else
    echo "Building the binary again in attempt $GITHUB_RUN_ATTEMPT"
    scripts/setup.sh --og
  fi
  rust/og.sh check --required
}

phase() {
  local phase=$1 input=${2:-} output=${3:-} probe=${4:-true}
  local list=$RUNNER_TEMP/phase.txt out='' in='' resume=false
  list "$phase" > "$list"
  [[ -s $list ]]
  if [[ -n $input ]]; then
    transfer fetch "$input" "${input%[12]}" "$RUNNER_TEMP/in-$input"
    in="$RUNNER_TEMP/in-$input/payload.tar.zst"
  fi
  if [[ -n $output ]]; then
    mkdir -p "$RUNNER_TEMP/$output"
    out="$RUNNER_TEMP/$output/payload.tar.zst"
  fi
  [[ ! -e $E2E_WORK/.layout-done ]] || resume=true
  echo "Phase $phase, attempt $GITHUB_RUN_ATTEMPT, inventory $probe"
  local trace=false
  if [[ $phase == Ref[1-6] ]]; then trace=true; fi
  E2E_TRACE=$trace PHASE=$phase CONTINUE=$resume PROBE=$probe E2E_BASE_OUT=$out E2E_BASE_IN=$in \
    E2E_CASES=$list E2E_JOB=$JOB bash "$RUNNER_TEMP/phase.sh" 3>&1 > /dev/null 2>&1
  diff -q "$list" <(awk -F'\t' '$2=="pass"{print $1}' "$E2E_WORK/report/results.tsv")
  if [[ -n $output ]]; then
    rm -f "$out.from"
    transfer seal "$output" "$RUNNER_TEMP/$output"
  fi
}

# A job-only retry gets a fresh runner without its producer jobs. Recreate
# their work in order, with their original checks but no duplicate evidence.
consume() {
  local next=$1 source=$2
  if ! rebuild; then
    phase "$next" "$source"
  else
    echo "Recomputing $source locally for $next"
    phase "$source" '' '' false
    phase "$next"
  fi
}

job_cases() {
  case $JOB in
    [A-F]) awk -F'\t' -v j="$JOB" 'substr($1,1,1)==j && length($1)==2 {print $2}' "$TABLE" ;;
    *) list "$JOB" ;;
  esac
}

rebuild() { [[ $GITHUB_RUN_ATTEMPT != 1 || ${LOCAL_REBUILD:-false} == true ]]; }

inputs() {
  if rebuild; then
    case $JOB in
      A) list Base ;;
      B) list Base; list A1; list A2 ;;
      [C-F]) list Base; list A1 ;;
      Ref[1-6]) list Serial ;;
    esac
  fi
  job_cases
}

case $1 in
  inputs) inputs ;;
  plan)
    check_plan
    awk -f "$V/runner.awk" scripts/ci/e2e-run.sh > "$RUNNER_TEMP/phase.sh"
    bash -n "$RUNNER_TEMP/phase.sh"
    job_cases > "$RUNNER_TEMP/list"
    inputs > "$RUNNER_TEMP/inputs"
    [[ -s $RUNNER_TEMP/list ]]
    scripts/ci/e2e-run.sh --data-entries "$RUNNER_TEMP/inputs" | sed 's/^/data_/; s/$/=true/' >> "${GITHUB_OUTPUT:?}" ;;
  first)
    mkdir -p "$HOLD" "$OUT"
    binary
    fixture
    case $JOB in
      Base|Serial) phase "$JOB" '' "$JOB" ;;
      Ref[1-6]) consume "$JOB" Serial ;;
      A)
        if ! rebuild; then phase A1 Base A1
        else phase Base '' '' false; phase A1 '' A1; fi ;;
      [B-F]) consume "${JOB}1" Base ;;
      *) exit 1 ;;
    esac ;;
  second)
    case $JOB in
      A) phase A2 '' A2 ;;
      [B-F]) consume "${JOB}2" A1 ;;
      *) exit 1 ;;
    esac ;;
  third)
    case $JOB in
      A) phase A3 ;;
      B) consume B3 A2; phase B4 ;;
      *) exit 1 ;;
    esac ;;
  replay)
    [[ $JOB == C && $GITHUB_RUN_ATTEMPT == 2 && $E2E_WORK == /mnt/e2e-work ]]
    # The previous C results are sealed. Isolate each replay by restoring
    # mutable output directories, retaining the same installed references.
    mkdir "$RUNNER_TEMP/site-hashes"
    umask 077
    head -c 32 /dev/urandom > "$RUNNER_TEMP/site-key"
    root="$E2E_WORK/genome"
    source_dir="$HOLD/replay-source"
    mkdir "$source_dir"
    move_results() {
      local d
      while IFS= read -r -d '' d; do
        sudo mv -- "$d" "$1/"
      done < <(find "$root" -mindepth 1 -maxdepth 1 ! -name tools ! -name reference ! -name annotations -print0)
    }
    move_results "$source_dir"
    for order in newer older; do
      mkdir "$RUNNER_TEMP/site-hashes/$order"
      sudo cp -a --reflink=auto "$source_dir/." "$root/"
      export REPLAY_ORDER=$order
      phase Replay '' '' false
      scratch="$HOLD/replay-$order"
      mkdir "$scratch"
      move_results "$scratch"
      sudo rm -rf -- "$scratch"
    done
    sudo chown -R "$(id -u):$(id -g)" "$RUNNER_TEMP/site-hashes"
    rm -f "$RUNNER_TEMP/site-key"
    sudo cp -a --reflink=auto "$source_dir/." "$root/"
    echo "Captured two sets of seven fixture fingerprints" ;;
  finish)
    if ! rebuild; then
      case $JOB in
        [B-F]) transfer finish A ;;
        Ref[1-6]) transfer finish Serial ;;
        A) transfer finish Base ;;
      esac
    fi ;;
  *) exit 1 ;;
esac
