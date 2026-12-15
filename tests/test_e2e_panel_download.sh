#!/usr/bin/env bash
# Exercise only the background transport with a synthetic archive and fake curl.
set -Eeuo pipefail
script=$(cd "$(dirname "$0")" && pwd)/e2e/prs-3-panel-measure.sh
T=$(mktemp -d)
bg_pid=
trap '[ -n "${bg_pid:-}" ] && kill "$bg_pid" 2>/dev/null || true; rm -rf "$T"' EXIT
export REPO="$T" E2E_WORK="$T" GENOME_DIR="$T/genome" SAMPLE=test FIXTURE_DIR="$T" E2E_NOTES="$T/notes"
echo PGSC_PANEL=fixture > "$T/versions.env"
export archive=fixture.tar.zst
dir="$GENOME_DIR/reference/pgsc_calc"
panel="$dir/$archive"
status="$T/panel-download.status"
mkdir -p "$T/bin" "$dir"
cat > "$T/bin/sleep" <<'SLEEP'
#!/usr/bin/env bash
echo "$1" >> "$E2E_WORK/sleeps"
exit 0
SLEEP
cat > "$T/bin/curl" <<'CURL'
#!/usr/bin/env bash
set -eu
kind=md5
while (( $# )); do
  case $1 in
    -fsSL) shift ;;
    --connect-timeout) connect=$2; shift 2 ;;
    --max-time) max=$2; shift 2 ;;
    --speed-limit) speed=$2; shift 2 ;;
    --speed-time) stall=$2; shift 2 ;;
    --max-filesize) limit=$2; shift 2 ;;
    -I) kind=head; shift ;;
    -r) kind=$2; shift 2 ;;
    -D) headers=$2; shift 2 ;;
    -o) out=$2; shift 2 ;;
    https://ftp.ebi.ac.uk/*) url=$1; shift ;;
    *) echo "unexpected argument $1" >&2; exit 2 ;;
  esac
done
echo "$kind" >> "$E2E_WORK/calls"
(( connect > 0 && max > 0 && max <= ${PANEL_DOWNLOAD_MAX_SECONDS:-120} && max <= 120 && speed > 0 && stall > 0 && stall < max ))
case $kind in
  head)
    [[ $url == */"$archive" ]]
    if [[ $scenario == offline ]] || { [[ $scenario == recover ]] && (( $(grep -cx head "$E2E_WORK/calls") <= 11 )); }; then exit 7; fi
    printf 'HTTP/1.1 302 Found\r\nContent-Length: 0\r\n\r\nHTTP/2 200\r\ncontent-length: %s\r\n\r\n' "${#payload}" > "$out"
    ;;
  md5)
    [[ $url == */md5s.txt ]]
    if [[ $scenario == recover && ! -e $out ]]; then : > "$out"; exit 28; fi
    if [[ $scenario == missing ]]; then archive=other; fi
    printf '%s  %s\n' "$digest" "$archive" > "$out"
    ;;
  *)
    [[ $url == */"$archive" ]]
    start=${kind%-*}
    length=$((${kind#*-} - start + 1))
    (( length == limit ))
    code=206 range=$kind total=${#payload} body=${payload:start:length}
    if [[ $scenario == recover && ! -e $E2E_WORK/seen-$start ]]; then
      : > "$E2E_WORK/seen-$start"
      case $start in
        0) echo partial > "$out"; exit 28 ;;
        1) code=200 ;;
        2) range=0-0 ;;
        3) total=99 ;;
        4) body= ;;
        8) exit 7 ;;
      esac
    fi
    case $scenario in
      backoff)
        if (( start == 2 && $(grep -cx "$kind" "$E2E_WORK/calls") <= 4 )); then exit 7; fi
        ;;
      corrupt-after-retry)
        if (( $(grep -cx "$kind" "$E2E_WORK/calls") <= 3 )); then exit 7; fi
        body=X
        ;;
      slow-ebi|healthy-capped)
        if (( start == 7 )); then /bin/sleep 1; fi
        ;;
      budget) exit 7 ;;
      corrupt) body=X ;;
      ignored) code=200 ;;
      interrupt) : > "$E2E_WORK/started"; exec /bin/sleep 10 ;;
    esac
    printf 'HTTP/1.1 302 Found\r\n\r\nHTTP/2 %s\r\ncOntent-Range: bytes %s/%s\r\n\r\n' "$code" "$range" "$total" > "$headers"
    printf '%s' "$body" > "$out"
    ;;
esac
CURL
chmod +x "$T/bin/curl" "$T/bin/sleep"
export PATH="$T/bin:$PATH"
download() {
  export scenario=$1 payload=a digest
  local want_stage=${2:-} want_outcome=${3:-fail}
  if [[ $scenario == recover || $scenario == backoff || $scenario == slow-ebi || $scenario == healthy-capped ]]; then
    payload=abcdefghi
  fi
  digest=$(printf '%s' "$payload" | md5sum | cut -d' ' -f1)
  local rc=0 pid
  rm -f "$status" "$T/calls" "$T/sleeps"
  : > "$T/sleeps"
  bash "$script" --download > "$T/log" 2>&1 &
  pid=$!
  bg_pid=$pid
  if [[ $scenario == interrupt ]]; then
    for ((i=0; i<200; i++)); do [[ ! -e $T/started ]] || break; /bin/sleep 0.02; done
    kill -TERM "$pid"
  fi
  wait "$pid" || rc=$?
  bg_pid=
  if [[ $scenario == recover || $scenario == backoff ]]; then
    [[ $rc == 0 && $(cat "$panel") == "$payload" ]]
    grep -Eq "^ok [0-9]+ ${#payload}$" "$status"
  elif [[ $want_outcome == external-slow ]]; then
    [[ $rc == 75 && $(cat "$panel") == original ]]
    grep -Eq "^external-slow ${want_stage} cap [0-9]+ rate [0-9]+\.[0-9]+MB/s refused [0-9]+$" "$status"
  else
    [[ $rc == 1 && $(cat "$panel") == original ]]
    grep -Eq "^fail ${want_stage} [0-9]+$" "$status"
  fi
  [[ ! -e "$status.tmp" && -z $(find "$dir" -mindepth 1 ! -name "$archive") ]]
  echo "PASS $scenario"
}
trap 'cat "$T/log" >&2' ERR
download recover
[[ $(grep -cx head "$T/calls") == 12 && $(grep -cx md5 "$T/calls") == 2 ]]
for i in 0 1 2 3 4 8; do [[ $(grep -cx "$i-$i" "$T/calls") == 2 ]]; done
for i in 5 6 7; do [[ $(grep -cx "$i-$i" "$T/calls") == 1 ]]; done
grep -q 'assembled .*8/9 bytes' "$T/log"
download backoff
[[ $(grep -cx 2-2 "$T/calls") == 5 ]]
for i in 0 1 3 4 5 6 7 8; do [[ $(grep -cx "$i-$i" "$T/calls") == 1 ]]; done
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 45 135 " ]]
printf original > "$panel"
download offline size external-slow
[[ $(wc -l < "$T/calls") -eq 16 ]]
grep -q 'refused 16$' "$status"
download missing md5-list
[[ $(wc -l < "$T/calls") -eq 2 ]]
download ignored range-0-0
[[ $(grep -cx 0-0 "$T/calls") == 6 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 45 135 180 " ]]
download corrupt md5
download corrupt-after-retry md5
[[ $(grep -cx 0-0 "$T/calls") == 4 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 45 " ]]
PANEL_DOWNLOAD_RESERVE_SECONDS=0 PANEL_DOWNLOAD_MAX_SECONDS=40 download budget budget-range-0-0 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 3 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 " ]]
grep -q 'cap 40 rate 0\.0MB/s refused 3$' "$status"
PANEL_DOWNLOAD_MAX_SECONDS=20 download budget-floor size
[[ ! -e "$T/calls" ]]
PANEL_DOWNLOAD_MAX_SECONDS=0 download invalid-max setup
PANEL_DOWNLOAD_MAX_SECONDS=abc download invalid-max setup
PANEL_DOWNLOAD_MAX_SECONDS=119 download budget-reserve budget-range-0-0
[[ $(wc -l < "$T/calls") -eq 2 ]]
PANEL_DOWNLOAD_MAX_SECONDS=120 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=4000000 \
  download slow-ebi budget-range-8-8 external-slow
grep -q 'cap 120 rate 0\.0MB/s refused 0$' "$status"
PANEL_DOWNLOAD_MAX_SECONDS=120 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=4 \
  download healthy-capped budget-range-8-8
download interrupt interrupted-ranges

# Verify prs-3-panel-measure itself and CI merge treat external-slow as neutral, never pass.
echo PGSC_CALC_VERSION=v0 >> "$T/versions.env"
mkdir -p "$GENOME_DIR/tools/pgsc_calc-v0" "$T/logs"
: > "$GENOME_DIR/tools/pgsc_calc-v0/main.nf"
printf '#!/usr/bin/env bash\nexit 0\n' > "$T/bin/nextflow"
chmod +x "$T/bin/nextflow"
echo "external-slow budget-range-8-8 cap 120 rate 0.0MB/s refused 0" > "$status"
: > "$E2E_NOTES"
case_rc=0
PGSC_MEASURE=1 bash "$script" > "$T/case.log" 2>&1 || case_rc=$?
[[ $case_rc == 75 ]]
grep -q '^\[EXTERNAL-SLOW\] the panel download (budget-range-8-8 cap 120 rate 0\.0MB/s refused 0)$' "$T/case.log"
grep -q '^prs-3-panel-measure: external-slow: budget-range-8-8 cap 120 rate 0\.0MB/s refused 0$' "$T/case.log"
if grep -q 'all .* checks passed' "$T/case.log"; then exit 1; fi
echo "PASS prs-3-external-slow"
repo_root=$(cd "$(dirname "$0")/.." && pwd)
printf 'prs-3-panel-measure\n' > "$T/expected.txt"
printf 'prs-3-panel-measure\texternal-slow\t120\tshard 1\n' > "$T/results.tsv"
merge_out=$(bash "$repo_root/scripts/ci/e2e-shards.sh" merge "$T/expected.txt" "$T/results.tsv")
grep -q '^| prs-3-panel-measure | external-slow | 120s | shard 1 |$' <<< "$merge_out"
if grep -q '| pass |' <<< "$merge_out"; then exit 1; fi
grep -q '0 of 1 cases failed or did not run once (1 external-slow, not counted as pass)\.' <<< "$merge_out"
echo "PASS ci-summary-external-slow"
