#!/usr/bin/env bash
# Exercise the background transport with a synthetic archive: with a fake curl for
# each exit code and the waits, and with the real curl against a local server that
# refuses, cuts, resets, answers a range wrongly and stays down.
set -Eeuo pipefail
script=$(cd "$(dirname "$0")" && pwd)/e2e/prs-3-panel-measure.sh
T=$(mktemp -d)
bg_pid=
server_pid=
trap 'kill ${bg_pid:-} ${server_pid:-} 2>/dev/null || true; rm -rf "$T"' EXIT
export REPO="$T" E2E_WORK="$T" GENOME_DIR="$T/genome" SAMPLE=test FIXTURE_DIR="$T" E2E_NOTES="$T/notes"
echo PGSC_PANEL=fixture > "$T/versions.env"
export archive=fixture.tar.zst REAL_CURL
REAL_CURL=$(command -v curl)
dir="$GENOME_DIR/reference/pgsc_calc"
panel="$dir/$archive"
status="$T/panel-download.status"
mkdir -p "$T/bin" "$dir"
cat > "$T/bin/sleep" <<'SLEEP'
#!/usr/bin/env bash
echo "$1" >> "$E2E_WORK/sleeps"
if [ -n "${CLOCK_RUNS:-}" ]; then
  now=$(cat "$PANEL_DOWNLOAD_CLOCK_FILE")
  echo $((now + $1)) > "$PANEL_DOWNLOAD_CLOCK_FILE.$$"
  mv -f "$PANEL_DOWNLOAD_CLOCK_FILE.$$" "$PANEL_DOWNLOAD_CLOCK_FILE"
fi
# The local server that went down comes back after 16 waits.
if [ -n "${SERVER:-}" ] && (( $(wc -l < "$E2E_WORK/sleeps") >= 16 )); then : > "$E2E_WORK/www/up"; fi
exit 0
SLEEP
cat > "$T/bin/curl" <<'CURL'
#!/usr/bin/env bash
set -eu
if [ -n "${SERVER:-}" ]; then
  # The real curl, sent to the local server. Records how many run at once.
  : > "$E2E_WORK/running/$$"
  find "$E2E_WORK/running" -type f | wc -l >> "$E2E_WORK/at-once"
  # Stopped, it stops the real curl too: nothing may write to the folder then.
  # It waits for that pid: a bare "wait" in a trap can loop for ever in bash 5.3.
  trap 'if [ -n "${!:-}" ]; then kill "$!" 2>/dev/null || true; wait "$!" || true; fi; exit 143' TERM
  "$REAL_CURL" "${@/https:\/\/ftp.ebi.ac.uk\/pub\/databases\/spot\/pgs\/resources/$SERVER}" &
  rc=0
  wait "$!" || rc=$?
  rm -f "$E2E_WORK/running/$$"
  exit "$rc"
fi
kind=md5
while (( $# )); do
  case $1 in
    -fsSL) shift ;;
    --connect-timeout) connect=$2; shift 2 ;;
    --max-time) max=$2; shift 2 ;;
    --speed-limit) speed=$2; shift 2 ;;
    --speed-time) stall=$2; shift 2 ;;
    --max-filesize) limit=$2; shift 2 ;;
    --retry) shift 2 ;;
    --retry-delay) shift 2 ;;
    --retry-max-time) shift 2 ;;
    --retry-all-errors) shift ;;
    -I) kind=head; shift ;;
    -r) kind=$2; shift 2 ;;
    -D) headers=$2; shift 2 ;;
    -o) out=$2; shift 2 ;;
    https://ftp.ebi.ac.uk/*) url=$1; shift ;;
    *) echo "unexpected argument $1" >&2; exit 2 ;;
  esac
done
if [[ ${scenario:-} == measured-pass ]]; then
  printf 'stub' > "$out"
  exit 0
fi
echo "$kind" >> "$E2E_WORK/calls"
set_clock() { echo "$1" > "$PANEL_DOWNLOAD_CLOCK_FILE.new"; mv -f "$PANEL_DOWNLOAD_CLOCK_FILE.new" "$PANEL_DOWNLOAD_CLOCK_FILE"; }
until_clock() { while [ "$(cat "$PANEL_DOWNLOAD_CLOCK_FILE")" = 0 ]; do /bin/sleep 0.02; done; }
echo "$kind $max" >> "$E2E_WORK/max-times"
if ! (( connect > 0 && max > 0 && max <= ${PANEL_DOWNLOAD_MAX_SECONDS:-120} && max <= 120 && speed > 0 && stall > 0 && stall < max )); then
  echo "bad curl args: connect=$connect max=$max cap=${PANEL_DOWNLOAD_MAX_SECONDS:-120} speed=$speed stall=$stall" >> "$E2E_WORK/bad-curl-args"
  exit 2
fi
case $kind in
  head)
    [[ $url == */"$archive" ]]
    if [[ $scenario == head-final-28 ]]; then
      if (( $(grep -cx head "$E2E_WORK/calls") <= 15 )); then exit 7; else exit 28; fi
    fi
    calls=$(grep -cx head "$E2E_WORK/calls")
    case $scenario in
      head-refused-long) if (( calls <= 20 )); then exit 7; fi ;;
      head-tls) exit 35 ;;
      head-cut-*) exit "${scenario##*-}" ;;
      head-late) if (( calls == 1 )); then exit 7; fi; echo 300 > "$PANEL_DOWNLOAD_CLOCK_FILE" ;;
    esac
    if [[ $scenario == offline ]] || { [[ $scenario == recover ]] && (( $(grep -cx head "$E2E_WORK/calls") <= 11 )); }; then exit 7; fi
    printf 'HTTP/1.1 302 Found\r\nContent-Length: 0\r\n\r\nHTTP/2 200\r\ncontent-length: %s\r\n\r\n' "${#payload}" > "$out"
    ;;
  md5)
    [[ $url == */md5s.txt ]]
    if [[ $scenario == recover && ! -e $out ]]; then : > "$out"; exit 28; fi
    if [[ $scenario == md5-refused-long ]] && (( $(grep -cx md5 "$E2E_WORK/calls") <= 20 )); then exit 7; fi
    if [[ $scenario == md5-tls ]]; then exit 35; fi
    if [[ $scenario == md5-cut-* ]]; then exit "${scenario##*-}"; fi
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
    calls=$(grep -cx "$kind" "$E2E_WORK/calls")
    case $scenario in
      refused-long) if (( start == 8 && calls <= 10 )); then exit 7; fi ;;
      tls-long) if (( start == 8 && calls <= 10 )); then exit 35; fi ;;
      cut-long-*|cut-end-*)
        if (( start == 8 )) && [[ $scenario == cut-end-* || $calls -le 10 ]]; then
          printf part > "$out"
          exit "${scenario##*-}"
        fi
        ;;
      cut-then-*)
        if (( start == 8 && calls <= 8 )); then printf part > "$out"; exit 56; fi
        if (( start == 8 )); then
          case $scenario in
            cut-then-corrupt) body=X ;;
            cut-then-404) exit 22 ;;
            cut-then-short) body= ;;
            cut-then-wrong-size) total=99 ;;
          esac
        fi
        ;;
      refused-then-404)
        if (( start == 8 )); then
          if (( calls <= 5 )); then exit 7; else exit 22; fi
        fi
        ;;
      refused-then-wrong-body)
        if (( start == 8 )); then
          if (( calls <= 5 )); then exit 7; else range=0-0; fi
        fi
        ;;
      refused-then-mixed)
        if (( start == 7 )); then exit 7; fi
        if (( start == 0 )); then
          if (( calls <= 3 )); then exit 7; else exit 22; fi
        fi
        ;;
      mixed-only) if (( start == 0 )); then exit 22; else exit 7; fi ;;
      budget-28) exit 28 ;;
      # One new byte, then the request's time is up.
      slow-range) if (( start < 8 )); then body=${body:0:1} slow=1; fi ;;
      slow-steady) body=${body:0:1} slow=1 ;;
      backoff)
        if (( start == 2 && $(grep -cx "$kind" "$E2E_WORK/calls") <= 4 )); then exit 7; fi
        ;;
      corrupt-after-retry)
        if (( $(grep -cx "$kind" "$E2E_WORK/calls") <= 3 )); then exit 7; fi
        body=X
        ;;
      slow-ebi|healthy-capped)
        if (( start == 7 )); then set_clock 1; else until_clock; fi
        ;;
      blip-healthy-capped)
        if (( start == 0 && calls == 1 )); then exit 7; fi
        if (( start == 31 )); then set_clock 3; elif (( start >= 24 )); then until_clock; fi
        ;;
      run-49410236348)
        if (( start == 8 )); then exit 7; fi
        ;;
      range-final-28)
        if (( start == 8 )); then
          if (( $(grep -cx "$kind" "$E2E_WORK/calls") <= 5 )); then exit 7; else exit 28; fi
        fi
        ;;
      range-final-mixed)
        if (( start == 0 )); then exit 28; fi
        if (( start == 7 )); then exit 7; fi
        ;;
      range-low-rate)
        if (( start == 7 )); then /bin/sleep 1; fi
        if (( start == 8 )); then code=200; fi
        ;;
      exit-28) exit 28 ;;
      budget) exit 7 ;;
      corrupt) body=X ;;
      ignored) code=200 ;;
      interrupt) : > "$E2E_WORK/started"; exec /bin/sleep 10 ;;
      # Range 1 brings 4 bytes, then ignores TERM. Range 0 fails, or waits too.
      stubborn*)
        if (( start == 1 )); then
          trap '' TERM
          printf part > "$out"
          : > "$E2E_WORK/started"
          exec /bin/sleep 40
        fi
        while [ ! -e "$E2E_WORK/started" ]; do /bin/sleep 0.02; done
        if [[ $scenario == stubborn-stopped ]]; then exec /bin/sleep 40; fi
        exit 22
        ;;
    esac
    printf 'HTTP/1.1 302 Found\r\n\r\nHTTP/2 %s\r\ncOntent-Range: bytes %s/%s\r\n\r\n' "$code" "$range" "$total" > "$headers"
    printf '%s' "$body" > "$out"
    if [ -n "${slow:-}" ]; then exit 28; fi
    ;;
esac
CURL
chmod +x "$T/bin/curl" "$T/bin/sleep"
export PATH="$T/bin:$PATH"
download() {
  export scenario=$1 payload=a digest
  local want_stage=${2:-} want_outcome=${3:-fail}
  case $scenario in
    refused-*|cut-*|tls-long|*-refused-long|recover|backoff|slow-ebi|healthy-capped|run-49410236348|range-final-28|range-final-mixed|range-low-rate)
      payload=abcdefghi ;;
    mixed-only|stubborn*) payload=ab ;;
    slow-*) payload=$(seq 400 | tr -d '\n' | cut -c 1-1024) ;;
    blip-healthy-capped) payload=$(printf '%040d' 0) ;;
  esac
  digest=$(printf '%s' "$payload" | md5sum | cut -d' ' -f1)
  local rc=0 pid
  rm -f "$status" "$T/started" "$T/calls" "$T/max-times" "$T/sleeps" "$T/bad-curl-args"
  : > "$T/sleeps"
  printf '0\n' > "$T/clock"
  bash "$script" --download > "$T/log" 2>&1 &
  pid=$!
  bg_pid=$pid
  if [[ $scenario == interrupt ]]; then
    for ((i=0; i<200; i++)); do [[ ! -e $T/started ]] || break; /bin/sleep 0.02; done
    kill -TERM "$pid"
  elif [[ $scenario == stubborn-stopped ]]; then
    for ((i=0; i<200; i++)); do [[ ! -e $T/started ]] || break; /bin/sleep 0.02; done
    # The second signal comes while the first one stops the requests.
    kill -TERM "$pid"
    /bin/sleep 1
    kill -TERM "$pid"
  fi
  wait "$pid" || rc=$?
  bg_pid=
  if [[ $scenario == recover || $scenario == backoff || $want_outcome == ok ]]; then
    [[ $rc == 0 && $(cat "$panel") == "$payload" ]]
    grep -Eq "^ok [0-9]+ ${#payload}$" "$status"
  elif [[ $want_outcome == external-slow ]]; then
    [[ $rc == 75 && $(cat "$panel") == original ]]
    grep -Eq "^external-slow ${want_stage} cap [0-9]+ rate [0-9]+\.[0-9]+MB/s refused [0-9]+$" "$status"
  else
    [[ $rc == 1 && $(cat "$panel") == original ]]
    grep -Eq "^fail ${want_stage} [0-9]+$" "$status"
  fi
  [[ ! -e "$T/bad-curl-args" ]]
  [[ ! -e "$status.tmp" && -z $(find "$dir" -mindepth 1 ! -name "$archive") ]]
  echo "PASS $scenario"
}
trap 'echo "FAIL at line $LINENO: $BASH_COMMAND" >&2; cat "$T/log" >&2' ERR
# A download at the floor rate ends inside the cap, the cap inside prs-1's
# timeout, and that inside the time prs-3 waits. The panel is 7,434,464,202 bytes.
# The case's own limit leaves pgsc_calc's 36 minutes after that wait, and 15 for
# the site list and two downloads; the shard's 240 minutes leave its other cases
# (26 minutes measured) an hour.
value() { sed -nE "s/$1/\\1/p" "$2"; }
cap=$(value '.*PANEL_DOWNLOAD_MAX_SECONDS:-([0-9]+).*' "$script")
reserve=$(value '.*PANEL_DOWNLOAD_RESERVE_SECONDS:-([0-9]+).*' "$script")
floor=$(value '.*PANEL_MIN_RATE_BPS:-([0-9]+).*' "$script")
wait_min=$(value '^deadline=.* ([0-9]+) \* 60 .*' "$script")
outer=$(value '.*timeout -k 30 ([0-9]+) bash .*' "$(dirname "$script")/prs-1-agreement.sh")
(( (cap - reserve) * floor >= 7434464202 && outer >= cap + 30 && wait_min * 60 >= outer + 30 ))
limit=$(value '^# case-timeout: ([0-9]+)$' "$script")
(( limit >= wait_min * 60 + (36 + 15) * 60 && limit <= (240 - 60) * 60 ))
echo "PASS the floor rate ends inside the cap"
download recover
[[ $(grep -cx head "$T/calls") == 12 && $(grep -cx md5 "$T/calls") == 2 ]]
for i in 0 1 2 3 4 8; do [[ $(grep -cx "$i-$i" "$T/calls") == 2 ]]; done
for i in 5 6 7; do [[ $(grep -cx "$i-$i" "$T/calls") == 1 ]]; done
grep -q '^0-0 120$' "$T/max-times"
grep -q 'assembled .*8/9 bytes' "$T/log"
download backoff
[[ $(grep -cx 2-2 "$T/calls") == 5 ]]
for i in 0 1 3 4 5 6 7 8; do [[ $(grep -cx "$i-$i" "$T/calls") == 1 ]]; done
[[ $(tr '\n' ' ' < "$T/sleeps") == "2 4 8 16 " ]]
# EBI can refuse connections for longer than 6 attempts last. A refusal is not
# one of those, for a range or for a list. Its wait doubles from 2 s to 60 s.
sleeps() { tr '\n' ' ' < "$T/sleeps"; }
export PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" CLOCK_RUNS=1
for i in refused-long tls-long; do
  download "$i" - ok
  [[ $(grep -cx 8-8 "$T/calls") == 11 && $(wc -l < "$T/calls") -eq 21 ]]
  [[ $(sleeps) == "2 4 8 16 32 60 60 60 60 60 " ]]
done
# The same for a connection that EBI ends early: 18, 52 and 56.
for i in 18 52 56; do
  download "cut-long-$i" - ok
  [[ $(grep -cx 8-8 "$T/calls") == 11 && $(wc -l < "$T/calls") -eq 21 ]]
  [[ $(sleeps) == "2 4 8 16 32 60 60 60 60 60 " ]]
done
download head-refused-long - ok
[[ $(grep -cx head "$T/calls") == 21 ]]
download md5-refused-long - ok
[[ $(grep -cx md5 "$T/calls") == 21 && $(grep -cx head "$T/calls") == 1 ]]
unset PANEL_DOWNLOAD_CLOCK_FILE CLOCK_RUNS
printf original > "$panel"
# Refused until the budget ends: external-slow, at any stage, also with no byte
# done, and whatever the rate was before.
export PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" CLOCK_RUNS=1
PANEL_DOWNLOAD_MAX_SECONDS=1000 download offline size external-slow
[[ $(wc -l < "$T/calls") -eq 19 ]]
grep -q 'refused 19$' "$status"
# With time left, 30 refusals in a row end it.
for i in offline:size md5-tls:md5-list; do
  PANEL_DOWNLOAD_MAX_SECONDS=5000 download "${i%:*}" "${i#*:}" external-slow
  grep -q 'refused 30$' "$status"
  [[ $(sleeps) == "2 4 8 16 32 $(printf '60 %.0s' {1..24})" ]]
done
PANEL_DOWNLOAD_MAX_SECONDS=5000 download budget range-0-0 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 30 ]]
PANEL_DOWNLOAD_MAX_SECONDS=1000 download md5-tls md5-list external-slow
[[ $(grep -cx md5 "$T/calls") == 19 ]]
PANEL_DOWNLOAD_MAX_SECONDS=400 download head-late budget-range-0-0 external-slow
[[ $(tr '\n' ' ' < "$T/calls") == "head head md5 " ]]
PANEL_DOWNLOAD_RESERVE_SECONDS=0 PANEL_DOWNLOAD_MAX_SECONDS=100 download budget budget-range-0-0 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 6 && $(sleeps) == "2 4 8 16 32 " ]]
PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_DOWNLOAD_MAX_SECONDS=220 download budget budget-range-0-0 external-slow
[[ $(grep '^0-0' "$T/max-times" | tr '\n' ' ') == "0-0 100 0-0 98 0-0 94 0-0 86 0-0 70 0-0 38 " ]]
PANEL_DOWNLOAD_MAX_SECONDS=400 PANEL_MIN_RATE_BPS=1 download run-49410236348 budget-range-8-8 external-slow
[[ $(grep -cx 8-8 "$T/calls") == 9 ]]
grep -q 'refused 9$' "$status"
for i in 18 52 56; do
  PANEL_DOWNLOAD_MAX_SECONDS=400 PANEL_MIN_RATE_BPS=1 download "cut-end-$i" budget-range-8-8 external-slow
  [[ $(grep -cx 8-8 "$T/calls") == 9 ]]
  grep -q 'refused 9$' "$status"
  PANEL_DOWNLOAD_MAX_SECONDS=1000 download "md5-cut-$i" md5-list external-slow
  [[ $(grep -cx md5 "$T/calls") == 19 ]]
done
# A request that ran out of time after new bytes is not a failed attempt: the
# next one asks for the rest, here 7 more times. A server that is slow all the time
# ends as external-slow, by the rate, when the budget ends.
download slow-range - ok
[[ $(grep -cE '^[0-7]-7$' "$T/calls") == 8 ]]
printf original > "$panel"
PANEL_DOWNLOAD_MAX_SECONDS=300 download slow-steady 'budget-range-[0-9]+-[0-9]+' external-slow
grep -q 'refused 0$' "$status"
[[ $(sort -u "$T/sleeps") == 2 ]]
# Resets do not hide an archive with the wrong md5, an HTTP error, or a
# complete range of the wrong length or from a file of the wrong size.
download cut-then-corrupt md5
[[ $(grep -cx 8-8 "$T/calls") == 9 ]]
for i in 404 short wrong-size; do
  download "cut-then-$i" range-8-8
  [[ $(grep -cx 8-8 "$T/calls") == 14 && $(sleeps) == "2 4 8 16 32 60 60 60 5 15 45 135 180 " ]]
done
# Any other error still ends after 6 attempts, not counting the refusals before
# it. When another range is refused at that time, the outcome names that one.
download refused-then-404 range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 11 && $(sleeps) == "2 4 8 16 32 5 15 45 135 180 " ]]
download refused-then-wrong-body range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 11 && $(sleeps) == "2 4 8 16 32 5 15 45 135 180 " ]]
download refused-then-mixed range-7-7 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 9 ]]
# The budget ends with one range refused and one at a 404: the 404 is not hidden.
PANEL_DOWNLOAD_MAX_SECONDS=300 download mixed-only 'budget-range-(0-0|1-1)'
unset PANEL_DOWNLOAD_CLOCK_FILE CLOCK_RUNS
# Before any answer from EBI, a broken TLS handshake can be our own fault, and
# so can a connection that ends early.
for i in head-tls head-cut-18 head-cut-52 head-cut-56; do
  PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" CLOCK_RUNS=1 download "$i" size
  [[ $(grep -cx head "$T/calls") == 16 ]]
done
download missing md5-list
[[ $(wc -l < "$T/calls") -eq 2 ]]
download ignored range-0-0
[[ $(grep -cx 0-0 "$T/calls") == 6 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 45 135 180 " ]]
download exit-28 range-0-0
[[ $(grep -cx 0-0 "$T/calls") == 6 ]]
download corrupt md5
download corrupt-after-retry md5
[[ $(grep -cx 0-0 "$T/calls") == 4 ]]
[[ $(sleeps) == "2 4 8 " ]]
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_RESERVE_SECONDS=0 PANEL_DOWNLOAD_MAX_SECONDS=40 download budget-28 budget-range-0-0
[[ $(grep -cx 0-0 "$T/calls") == 3 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 " ]]
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_DOWNLOAD_MAX_SECONDS=160 download budget-28 budget-range-0-0
[[ $(grep -cx 0-0 "$T/calls") == 3 ]]
[[ $(tr '\n' ' ' < "$T/sleeps") == "5 15 " ]]
grep -q '^0-0 40$' "$T/max-times"
if grep -q '^0-0 120$' "$T/max-times"; then exit 1; fi
PANEL_DOWNLOAD_MAX_SECONDS=20 download budget-floor size
[[ ! -e "$T/calls" ]]
PANEL_DOWNLOAD_MAX_SECONDS=0 download invalid-max setup
PANEL_DOWNLOAD_MAX_SECONDS=abc download invalid-max setup
PANEL_DOWNLOAD_RESERVE_SECONDS=0120 download invalid-reserve setup
PANEL_DOWNLOAD_MAX_SECONDS=119 download budget-reserve budget-range-0-0
[[ $(wc -l < "$T/calls") -eq 2 ]]
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_MAX_SECONDS=141 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=4000000 \
  download slow-ebi budget-range-8-8 external-slow
grep -q 'cap 141 rate 0\.0MB/s refused 0$' "$status"
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_MAX_SECONDS=141 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=1 \
  download healthy-capped budget-range-8-8
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_MAX_SECONDS=143 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=1 \
  download blip-healthy-capped budget-range-32-32
download range-final-28 range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 11 ]]
# The last attempt of a timeout (range 0, exit 28), while range 7 is refused
# (exit 7), names the refused range.
download range-final-mixed range-7-7 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 6 ]]
refused=$(sed -n 's/.* refused //p' "$status")
[[ $refused -ge 1 && $refused -le $(grep -cx 7-7 "$T/calls") ]]
download head-final-28 size
[[ $(grep -cx head "$T/calls") == 31 ]]
PANEL_MIN_RATE_BPS=4000000 download range-low-rate range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 6 ]]
download interrupt interrupted-ranges
# A request that ignores TERM is killed after 5 s, and what it had brought
# counts. The status is written, also when the download itself gets two TERMs.
for i in stubborn:range-0-0 stubborn-stopped:interrupted-ranges; do
  t0=$SECONDS
  download "${i%:*}" "${i#*:}"
  (( SECONDS - t0 < 25 ))
  grep -q '^panel download: measured 4 bytes ' "$T/log"
  # Without this, a download that never sends KILL would pass here.
  [[ $(< "$T/log") != *"did not end after KILL"* ]]
done
# In bash 5.3 a bare "wait" that runs from a trap can loop for ever. It depends
# on when a child ends, so no case above shows it on every run.
if grep -nE '(^|[;{(&|]) *wait *($|[;})&|]|[0-9]*>)' "$script"; then exit 1; fi

# The real curl against a server on this computer. SERVER sends the fake curl
# there. The server writes each range it was asked for to $T/www/requests.
mkdir -p "$T/www" "$T/running"
cat > "$T/server.pl" <<'SERVER'
use strict; use warnings;
use IO::Socket::INET; use Socket qw(SOL_SOCKET SO_LINGER); use Time::HiRes qw(sleep);
my ($dir, $mode) = @ARGV;
$SIG{CHLD} = 'IGNORE';
$SIG{PIPE} = 'IGNORE';
my ($port, $listener, %seen, $count) = (0);
sub start {
  $listener = IO::Socket::INET->new(Listen => 64, LocalAddr => '127.0.0.1', LocalPort => $port, ReuseAddr => 1) or die "listen: $!";
  $port = $listener->sockport;
}
sub lines { open my $h, '<', "$dir/requests" or return 0; my @l = <$h>; scalar @l }
start();
open my $h, '>', "$dir/port.new" or die; print $h $port; close $h;
rename "$dir/port.new", "$dir/port" or die;
open my $log, '>>', "$dir/requests" or die; $log->autoflush(1);
while (my $c = $listener->accept) {
  my ($request, $from, $to) = ('');
  while (my $l = <$c>) { last if $l =~ /^\r?$/; $request ||= $l; ($from, $to) = ($1, $2) if $l =~ /^Range: bytes=(\d+)-(\d+)/i }
  my ($method, $path) = $request =~ m{^(\w+) /(\S+)} or next;
  my $nth = defined $from ? ++$seen{$to} : 0;
  if (defined $from) { print $log "$from-$to\n"; $count++ }
  my $pid = fork // die;
  if (!$pid) {
    close $listener;
    open my $f, '<:raw', "$dir/$path" or die; my $data = do { local $/; <$f> };
    my $size = length $data;
    if (!defined $from) {
      print $c "HTTP/1.1 200 OK\r\nContent-Length: $size\r\nConnection: close\r\n\r\n", $method eq 'HEAD' ? '' : $data;
      close $c; exit 0;
    }
    my ($code, $at, $give) = (206, $from, $to - $from + 1);
    # The first 16 ranges (of 501 bytes): the first answer is cut after 100 bytes,
    # or every answer after 200. The first range: every answer after 1.
    my $early = $to < 16 * 501;
    $give = 200 if $mode =~ /^(cut|reset)$/ && $early && $give > 200;
    $give = 100 if $mode =~ /^cut-then-/ && $early && $nth == 1;
    $give = 1 if $mode eq 'drip' && $to == 500;
    # The wrong bytes, with the length that was asked for.
    ($code, $at) = (200, 0) if $mode eq 'always-200' || ($mode eq 'cut-then-200' && $early && $nth == 2);
    $at = $from >= 100 ? $from - 100 : $from + 100 if $mode eq 'always-offset' || ($mode eq 'cut-then-offset' && $early && $nth == 2);
    sleep 0.2 if $mode eq 'plain'; # so that 8 requests overlap
    if ($mode eq 'hold' && $from == 0) {
      for (1 .. 100) { last if lines() >= 20; sleep 0.1 }
      if (lines() < 20) { print $c "HTTP/1.1 500 Held\r\nContent-Length: 0\r\n\r\n"; close $c; exit 0 }
    }
    my $long = $to - $from + 1;
    my $range = $code == 206 ? "Content-Range: bytes $at-" . ($at + $long - 1) . "/$size\r\n" : '';
    print $c "HTTP/1.1 $code X\r\nContent-Length: $long\r\n${range}Connection: close\r\n\r\n", substr($data, $at, $give);
    $c->flush;
    if ($mode eq 'reset' && $give < $long) { sleep 0.05; setsockopt $c, SOL_SOCKET, SO_LINGER, pack('ii', 1, 0) }
    close $c; exit 0;
  }
  close $c;
  if (($mode eq 'dead' && $path =~ /md5s/) || ($mode eq 'down' && defined $from && $count == 20)) {
    close $listener;
    exit 0 if $mode eq 'dead';
    sleep 0.02 until -e "$dir/up";
    start();
  }
}
SERVER
head -c 64001 /dev/urandom > "$T/www/$archive"
(cd "$T/www" && md5sum "$archive") > "$T/www/md5s.txt"
served() { # SCENARIO OUTCOME [STAGE]: a download from the server in that mode
  local mode=$1 outcome=$2 stage=${3:-} rc=0 i
  rm -f "$T/www/port" "$T/www/requests" "$T/www/up" "$T/at-once" "$T/running/"* "$status"
  : > "$T/sleeps"
  printf original > "$panel"
  # server.pl is written above, not a script of the repository.
  perl "$T/server.pl" "$T/www" "$mode" 2> "$T/server.log" &
  server_pid=$!
  for ((i=0; i<500; i++)); do [[ ! -e $T/www/port ]] || break; /bin/sleep 0.02; done
  SERVER="http://127.0.0.1:$(cat "$T/www/port")" timeout -k 10 300 bash "$script" --download > "$T/log" 2>&1 || rc=$?
  kill "$server_pid" 2>/dev/null || true
  wait "$server_pid" 2>/dev/null || true
  server_pid=
  if [[ $outcome == ok ]]; then
    [[ $rc == 0 ]]
    cmp "$T/www/$archive" "$panel"
    grep -q '^ok [0-9]* 64001$' "$status"
  else
    [[ $rc == "$([[ $outcome == external-slow ]] && echo 75 || echo 1)" && $(cat "$panel") == original ]]
    grep -Eq "^${outcome} ${stage} " "$status"
  fi
  [[ -z $(find "$dir" -mindepth 1 ! -name "$archive") ]]
  echo "PASS server $mode"
}
requests() { wc -l < "$T/www/requests" | tr -d ' '; }
# 128 ranges, one request each, 8 at a time and never more.
served plain ok
[[ $(requests) == 128 && $(sort -n "$T/at-once" | tail -1 | tr -d ' ') == 8 ]]
# The server holds the first range until it was asked for 20: a range that takes
# long does not stop the others.
served hold ok
[[ $(requests) == 128 ]]
# Transfers are cut after 200 bytes. The next request starts where the last one
# stopped, so no byte comes twice: 501 bytes are 3 requests, for 16 ranges.
served cut ok
[[ $(requests) == 160 && $(grep -c -- '-500$' "$T/www/requests") == 3 ]]
grep -qx '200-500' "$T/www/requests"
grep -qx '400-500' "$T/www/requests"
[[ $(sort -u "$T/sleeps") == 2 ]]
served reset ok
# The server goes down after 20 requests and comes back after 16 waits.
served down ok
[[ $(sort -n "$T/sleeps" | head -1) == 2 && $(sort -n "$T/sleeps" | tail -1) -ge 4 ]]
# After a cut, the rest is answered with a 200 or from another offset, with the
# right length. It is not added, and the range is asked for again from there.
for i in cut-then-200 cut-then-offset; do
  served "$i" ok
  [[ $(requests) == 160 && $(grep -cx '100-500' "$T/www/requests") == 2 ]]
done
served always-200 fail 'range-[0-9]+-[0-9]+'
served always-offset fail 'range-[0-9]+-[0-9]+'
# One new byte for each request: the range stops at 60 of them.
served drip external-slow range-0-500
[[ $(grep -c -- '-500$' "$T/www/requests") == 60 && $(requests) -le 187 ]]
# A server that stays down: 8 ranges wait up to 60 s between tries and one of
# them stops at 30, so it gets 240 requests at most.
served dead external-slow 'range-[0-9]+-[0-9]+'
[[ ! -s "$T/www/requests" && $(tail -n 8 "$T/sleeps" | sort -u) == 60 ]]
refused=$(sed -n 's/.* refused //p' "$status")
[[ $refused -ge 30 && $refused -le 240 ]]

# Verify prs-3-panel-measure writes outcome=external-slow and outcome=measured-pass,
# and CI merge prints EXTERNAL-SLOW in the heading plus a ::warning:: annotation.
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
grep -q '^prs-3-panel-measure: external-slow: outcome=external-slow budget-range-8-8 cap 120 rate 0\.0MB/s refused 0$' "$T/case.log"
grep -q '^outcome	external-slow$' "$T/logs/pgsc-measure.tsv"
grep -q '^prs-3-panel-measure: external-slow: outcome=external-slow budget-range-8-8 cap 120 rate 0\.0MB/s refused 0$' "$E2E_NOTES"
if grep -q 'all .* checks passed' "$T/case.log"; then exit 1; fi
echo "PASS prs-3-external-slow"

cat > "$T/bin/og" <<'SHIM'
#!/usr/bin/env bash
seq 100000 > "${GENOME_DIR}/reference/pgsc_calc/fixture_GRCh38_sites.tsv"
SHIM
cat > "$T/bin/tar" <<'SHIM'
#!/usr/bin/env bash
echo x > "$2/test.pgen"
SHIM
cat > "$T/bin/nextflow" <<'SHIM'
#!/usr/bin/env bash
mkdir -p results/pipeline_info
printf 'name\tpeak_rss\trealtime\nTASK1\t100 MB\t1s\n' > results/pipeline_info/execution_trace_1.txt
exit "${NEXTFLOW_RC:-0}"
SHIM
cat > "$T/bin/free" <<'SHIM'
#!/usr/bin/env bash
printf 'Mem: 16 4\n'
SHIM
cat > "$T/bin/df" <<'SHIM'
#!/usr/bin/env bash
printf 'Avail\n10485760\n'
SHIM
cat > "$T/bin/nproc" <<'SHIM'
#!/usr/bin/env bash
printf '4\n'
SHIM
cat > "$T/bin/du" <<'SHIM'
#!/usr/bin/env bash
printf '1024\twork\n'
SHIM
chmod +x "$T/bin/og" "$T/bin/tar" "$T/bin/nextflow" "$T/bin/free" "$T/bin/df" "$T/bin/nproc" "$T/bin/du"
echo "ok 10 50000000" > "$status"
: > "$E2E_NOTES"
scenario=measured-pass PGSC_MEASURE=1 bash "$script" > "$T/case-pass.log" 2>&1
grep -q '^outcome	measured-pass$' "$T/logs/pgsc-measure.tsv"
grep -q '^panel_download_rate_mb_s	5\.0$' "$T/logs/pgsc-measure.tsv"
grep -q '^prs-3-panel-measure: outcome=measured-pass rate=5\.0MB/s bytes=50000000 seconds=10$' "$E2E_NOTES"
echo "PASS prs-3-measured-pass"

: > "$E2E_NOTES"
case_rc=0
NEXTFLOW_RC=1 scenario=measured-pass PGSC_MEASURE=1 bash "$script" > "$T/case-fail.log" 2>&1 || case_rc=$?
[[ $case_rc == 1 ]]
grep -q '^outcome	fail$' "$T/logs/pgsc-measure.tsv"
if grep -q 'measured-pass' "$T/logs/pgsc-measure.tsv" "$E2E_NOTES"; then exit 1; fi
echo "PASS prs-3-measured-fail"

repo_root=$(cd "$(dirname "$0")/.." && pwd)
printf 'prs-3-panel-measure\n' > "$T/expected.txt"
printf 'prs-3-panel-measure\texternal-slow\t120\tshard 1\n' > "$T/results.tsv"
merge_out=$(bash "$repo_root/scripts/ci/e2e-shards.sh" merge "$T/expected.txt" "$T/results.tsv" 2>"$T/merge.err")
grep -q '^| prs-3-panel-measure | external-slow | 120s | shard 1 |$' <<< "$merge_out"
if grep -q '| pass |' <<< "$merge_out"; then exit 1; fi
grep -q '^EXTERNAL-SLOW: 0 of 1 cases failed or did not run once (1 external-slow, not counted as pass)\.$' <<< "$merge_out"
grep -q '^::warning::prs-3-panel-measure external-slow: not counted as pass$' "$T/merge.err"
echo "PASS ci-summary-external-slow"

# Verify scripts/ci/e2e-run.sh puts EXTERNAL-SLOW in the per-shard report heading.
mkdir -p "$T/report"
printf '[EXTERNAL-SLOW] the panel download (budget-range-8-8 cap 120 rate 0.0MB/s refused 0)\n' > "$T/logs/prs-3-panel-measure.log"
: > "$T/summary.md"
: > "$E2E_NOTES"
report_block=$(sed -n '/^# --- 5\. Report/,/^# --- 6\. Pack/p' "$repo_root/scripts/ci/e2e-run.sh" | sed '$d')
(
  # shellcheck disable=SC2034
  TAG=v0 failed=0 neutral=1 names=(prs-3-panel-measure) results=(external-slow) times=(120s)
  # shellcheck disable=SC2034
  LOG_DIR="$T/logs" REPORT_DIR="$T/report" SUMMARY="$T/summary.md"
  eval "$report_block" >/dev/null
)
grep -q '^### E2E on fixture v0: EXTERNAL-SLOW: 0 of 1 cases failed (1 external-slow, not counted as pass)$' "$T/summary.md"
echo "PASS e2e-run-heading-external-slow"
