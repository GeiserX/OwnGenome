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
if [ -n "${CLOCK_RUNS:-}" ]; then
  now=$(cat "$PANEL_DOWNLOAD_CLOCK_FILE")
  echo $((now + $1)) > "$PANEL_DOWNLOAD_CLOCK_FILE"
fi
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
      backoff)
        if (( start == 2 && $(grep -cx "$kind" "$E2E_WORK/calls") <= 4 )); then exit 7; fi
        ;;
      corrupt-after-retry)
        if (( $(grep -cx "$kind" "$E2E_WORK/calls") <= 3 )); then exit 7; fi
        body=X
        ;;
      slow-ebi|healthy-capped)
        if (( start == 7 )); then printf '6\n' > "$PANEL_DOWNLOAD_CLOCK_FILE"; fi
        ;;
      blip-healthy-capped)
        if (( start == 0 && calls == 1 )); then exit 7; fi
        if (( start == 31 )); then printf '26\n' > "$PANEL_DOWNLOAD_CLOCK_FILE"; fi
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
  case $scenario in
    refused-*|cut-*|tls-long|*-refused-long|recover|backoff|slow-ebi|healthy-capped|run-49410236348|range-final-28|range-final-mixed|range-low-rate)
      payload=abcdefghi ;;
    mixed-only) payload=ab ;;
    blip-healthy-capped) payload=$(printf '%040d' 0) ;;
  esac
  digest=$(printf '%s' "$payload" | md5sum | cut -d' ' -f1)
  local rc=0 pid
  rm -f "$status" "$T/calls" "$T/max-times" "$T/sleeps" "$T/bad-curl-args"
  : > "$T/sleeps"
  printf '0\n' > "$T/clock"
  bash "$script" --download > "$T/log" 2>&1 &
  pid=$!
  bg_pid=$pid
  if [[ $scenario == interrupt ]]; then
    for ((i=0; i<200; i++)); do [[ ! -e $T/started ]] || break; /bin/sleep 0.02; done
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
trap 'cat "$T/log" >&2' ERR
# A download at the floor rate ends inside the cap, the cap inside prs-1's
# timeout, and that inside the time prs-3 waits. The panel is 7,434,464,202 bytes.
value() { sed -nE "s/$1/\\1/p" "$2"; }
cap=$(value '.*PANEL_DOWNLOAD_MAX_SECONDS:-([0-9]+).*' "$script")
reserve=$(value '.*PANEL_DOWNLOAD_RESERVE_SECONDS:-([0-9]+).*' "$script")
floor=$(value '.*PANEL_MIN_RATE_BPS:-([0-9]+).*' "$script")
wait_min=$(value '^deadline=.* ([0-9]+) \* 60 .*' "$script")
outer=$(value '.*timeout -k 30 ([0-9]+) bash .*' "$(dirname "$script")/prs-1-agreement.sh")
(( (cap - reserve) * floor >= 7434464202 && outer >= cap + 30 && wait_min * 60 >= outer + 30 ))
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
[[ $(tr '\n' ' ' < "$T/sleeps") == "20 20 20 20 " ]]
# EBI can refuse connections for longer than 6 attempts last. A round whose
# only failures are refusals is not an attempt, for a range or for a list.
sleeps() { tr '\n' ' ' < "$T/sleeps"; }
export PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" CLOCK_RUNS=1
for i in refused-long tls-long; do
  download "$i" - ok
  [[ $(grep -cx 8-8 "$T/calls") == 11 && $(wc -l < "$T/calls") -eq 21 ]]
  [[ $(sleeps) == "20 20 20 20 20 20 20 20 20 20 " ]]
done
# The same for a connection that EBI ends early: 18, 52 and 56.
for i in 18 52 56; do
  download "cut-long-$i" - ok
  [[ $(grep -cx 8-8 "$T/calls") == 11 && $(wc -l < "$T/calls") -eq 21 ]]
  [[ $(sleeps) == "20 20 20 20 20 20 20 20 20 20 " ]]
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
[[ $(wc -l < "$T/calls") -eq 29 ]]
grep -q 'refused 29$' "$status"
PANEL_DOWNLOAD_MAX_SECONDS=1000 download md5-tls md5-list external-slow
[[ $(grep -cx md5 "$T/calls") == 29 ]]
PANEL_DOWNLOAD_MAX_SECONDS=400 download head-late budget-range-0-0 external-slow
[[ $(tr '\n' ' ' < "$T/calls") == "head head md5 " ]]
PANEL_DOWNLOAD_RESERVE_SECONDS=0 PANEL_DOWNLOAD_MAX_SECONDS=100 download budget budget-range-0-0 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 4 && $(sleeps) == "20 20 20 " ]]
PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_DOWNLOAD_MAX_SECONDS=220 download budget budget-range-0-0 external-slow
[[ $(grep '^0-0' "$T/max-times" | tr '\n' ' ') == "0-0 100 0-0 80 0-0 60 0-0 40 " ]]
PANEL_DOWNLOAD_MAX_SECONDS=400 PANEL_MIN_RATE_BPS=1 download run-49410236348 budget-range-8-8 external-slow
[[ $(grep -cx 8-8 "$T/calls") == 13 ]]
grep -q 'refused 13$' "$status"
for i in 18 52 56; do
  PANEL_DOWNLOAD_MAX_SECONDS=400 PANEL_MIN_RATE_BPS=1 download "cut-end-$i" budget-range-8-8 external-slow
  [[ $(grep -cx 8-8 "$T/calls") == 13 ]]
  grep -q 'refused 13$' "$status"
  PANEL_DOWNLOAD_MAX_SECONDS=1000 download "md5-cut-$i" md5-list external-slow
  [[ $(grep -cx md5 "$T/calls") == 29 ]]
done
# Resets do not hide an archive with the wrong md5, an HTTP error, or a
# complete range of the wrong length or from a file of the wrong size.
download cut-then-corrupt md5
[[ $(grep -cx 8-8 "$T/calls") == 9 ]]
for i in 404 short wrong-size; do
  download "cut-then-$i" range-8-8
  [[ $(grep -cx 8-8 "$T/calls") == 14 && $(sleeps) == "20 20 20 20 20 20 20 20 5 15 45 135 180 " ]]
done
# Any other error still ends after 6 attempts, not counting the refused rounds
# before it, and a round with both kinds is an attempt.
download refused-then-404 range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 11 && $(sleeps) == "20 20 20 20 20 5 15 45 135 180 " ]]
download refused-then-wrong-body range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 11 && $(sleeps) == "20 20 20 20 20 5 15 45 135 180 " ]]
download refused-then-mixed range-7-7 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 9 && $(grep -cx 7-7 "$T/calls") == 9 ]]
[[ $(sleeps) == "20 20 20 5 15 45 135 180 " ]]
# The budget ends after a round with both kinds: the 404 is not hidden.
PANEL_DOWNLOAD_MAX_SECONDS=300 download mixed-only budget-range-0-0
[[ $(sleeps) == "5 15 45 " ]]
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
[[ $(tr '\n' ' ' < "$T/sleeps") == "20 20 20 " ]]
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
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_MAX_SECONDS=146 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=4000000 \
  download slow-ebi budget-range-8-8 external-slow
grep -q 'cap 146 rate 0\.0MB/s refused 0$' "$status"
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_MAX_SECONDS=146 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=1 \
  download healthy-capped budget-range-8-8
PANEL_DOWNLOAD_CLOCK_FILE="$T/clock" PANEL_DOWNLOAD_MAX_SECONDS=166 PANEL_DOWNLOAD_RESERVE_SECONDS=120 PANEL_MIN_RATE_BPS=1 \
  download blip-healthy-capped budget-range-32-32
download range-final-28 range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 11 ]]
# A final attempt that mixes a timeout (range 0, exit 28) with a refused
# connection (range 7, exit 7) names the refused range, not the first failure.
download range-final-mixed range-7-7 external-slow
[[ $(grep -cx 0-0 "$T/calls") == 6 && $(grep -cx 7-7 "$T/calls") == 6 ]]
grep -q 'refused 6$' "$status"
download head-final-28 size
[[ $(grep -cx head "$T/calls") == 31 ]]
PANEL_MIN_RATE_BPS=4000000 download range-low-rate range-8-8
[[ $(grep -cx 8-8 "$T/calls") == 6 ]]
download interrupt interrupted-ranges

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
