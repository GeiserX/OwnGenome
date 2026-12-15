#!/usr/bin/env bash
# Exercise only the background transport with a synthetic archive and fake curl.
set -Eeuo pipefail
script=$(cd "$(dirname "$0")" && pwd)/e2e/prs-3-panel-measure.sh
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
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
(( connect > 0 && max > 0 && max <= 120 && speed > 0 && stall > 0 && stall < max ))
echo "$kind" >> "$E2E_WORK/calls"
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
  if [[ $scenario == recover || $scenario == backoff ]]; then payload=abcdefghi; fi
  digest=$(printf '%s' "$payload" | md5sum | cut -d' ' -f1)
  local rc=0 pid
  rm -f "$status" "$T/calls" "$T/sleeps"
  : > "$T/sleeps"
  bash "$script" --download > "$T/log" 2>&1 &
  pid=$!
  if [[ $scenario == interrupt ]]; then
    for ((i=0; i<200; i++)); do [[ ! -e $T/started ]] || break; /bin/sleep 0.02; done
    kill -TERM "$pid"
  fi
  wait "$pid" || rc=$?
  if [[ $scenario == recover || $scenario == backoff ]]; then
    [[ $rc == 0 && $(cat "$panel") == "$payload" ]]
    grep -Eq "^ok [0-9]+ ${#payload}$" "$status"
  else
    [[ $rc != 0 && $(cat "$panel") == original ]]
    grep -Eq "^fail $2 [0-9]+$" "$status"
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
download offline size
[[ $(wc -l < "$T/calls") -eq 16 ]]
download missing md5-list
[[ $(wc -l < "$T/calls") -eq 2 ]]
download ignored range-0-0
[[ $(grep -cx 0-0 "$T/calls") == 6 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 45 135 180 " ]]
download corrupt md5
download corrupt-after-retry md5
[[ $(grep -cx 0-0 "$T/calls") == 4 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 45 " ]]
PANEL_DOWNLOAD_MAX_SECONDS=40 download budget range-0-0
[[ $(grep -cx 0-0 "$T/calls") == 3 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 " ]]
download interrupt interrupted-ranges
