#!/usr/bin/env bash
# What the 1000 Genomes ancestry panel costs on a GitHub-hosted runner, for
# docs/25-prs.md: the download, the disk at its fullest and the memory at its
# highest while pgsc_calc projects a genome-wide target onto the panel and
# scores it. Runs on an E2E run dispatched on a branch other than main (not a
# release tag) and not traced, or with PGSC_MEASURE=1 (panel_measure_on in
# lib.sh): it adds 35 to 150 minutes to its shard, which the scheduled, pull
# request, main and release-tag runs do not pay. A traced run skips it, so
# the time table keeps its row at 0 s and the one traced leg stays in its limit.
#
#   --download   (started in the background by case prs-1, so the download
#                runs while other cases do) fetches the panel with 8 byte
#                ranges at once: EBI serves one connection at about 1.2 MB/s
#                to a runner, 100 minutes for the whole file. A range that was
#                cut continues from where it stopped. The parts are joined and
#                checked against the md5 the PGS Catalog lists.
#                Environment overrides (honoured in any run):
#                  PANEL_DOWNLOAD_MAX_SECONDS     hard total cap in seconds (default 5520)
#                  PANEL_DOWNLOAD_RESERVE_SECONDS finalize reserve before cap (default 120)
#                  PANEL_MIN_RATE_BPS             throughput floor in B/s for external-slow
#                                                 (default 1400000, 1.4 MB/s, from docs/25-prs.md)
#                  PANEL_DOWNLOAD_CLOCK_FILE      tests only: a file holding the elapsed seconds the
#                                                 budget reads instead of the real clock (unset: real clock)
#   (no option)  waits for that download; setup.sh --ancestry-panel then
#                writes the panel's site list beside it; pgsc_calc (the
#                release step 25 installed) runs with --run_ancestry on the
#                PGS Catalog's synthetic genome-wide test target (HAPNEST, 600
#                samples) and PGS000018 (1.7 million variants), so the panel
#                side of the work (intersection, QC, PCA, projection) is the
#                size a real genome gives, which the fixture's slices are not.
#                A sampler records used memory and free disk every 5 s; the
#                trace adds each task's peak RSS. pgsc_calc gets 35 minutes:
#                a run that does not finish is reported as such, with what it
#                used until then.
# Case prs-2 projects HG002 onto the small synthetic panel on every run.
# Removes the panel and everything else it made.
# Its own limit, above the runner's 3600 s: the wait for the download (up to
# 94 minutes, when EBI is slow), the site list, the target and pgsc_calc's 35
# minutes add up to about 145. The other cases of its shard took 26 minutes at
# most, so the shard stays inside its job's 240.
# case-timeout: 9000
. "$(dirname "$0")/lib.sh"

measure_on() { panel_measure_on; }
RES=https://ftp.ebi.ac.uk/pub/databases/spot/pgs/resources
DIR="${GENOME_DIR}/reference/pgsc_calc"
PANEL="${DIR}/${PGSC_PANEL}.tar.zst"
STATUS="${E2E_WORK}/panel-download.status"
MEASURE="${E2E_WORK}/logs/pgsc-measure.tsv"

# --- background download ----------------------------------------------------------
if [ "${1:-}" = --download ]; then
  t0=$SECONDS
  elapsed_seconds() {
    local now
    if [ -n "${PANEL_DOWNLOAD_CLOCK_FILE:-}" ] && [ -r "$PANEL_DOWNLOAD_CLOCK_FILE" ] &&
       IFS= read -r now < "$PANEL_DOWNLOAD_CLOCK_FILE" && [[ "$now" =~ ^(0|[1-9][0-9]*)$ ]]; then
      echo "$now"
    else
      echo $((SECONDS - t0))
    fi
  }
  max_seconds=${PANEL_DOWNLOAD_MAX_SECONDS:-5520}
  reserve_seconds=${PANEL_DOWNLOAD_RESERVE_SECONDS:-120}
  # docs/25-prs.md: the lowest rate, rounded up, that brings the 7.43 GB inside
  # the 5400 s before the reserve.
  min_rate_bps=${PANEL_MIN_RATE_BPS:-1400000}
  url="${RES}/${PGSC_PANEL}.tar.zst"
  stage=setup
  scratch=
  job=()
  bytes_done=0
  refused=0
  last_connect_fail=0
  size=
  # EBI refused the connection or ended it early: a broken TLS handshake (35),
  # a body cut short (18), no answer at all (52) or a reset (56). Those four
  # count only once the HEAD has worked: before that, the fault could be ours.
  # An HTTP error status is curl exit 22, and a complete answer with the wrong
  # length is exit 0 or 63, so neither counts.
  is_connection_error() {
    case "$1" in
      6|7) return 0 ;;
      18|35|52|56) [ -n "$size" ] ;;
      *) return 1 ;;
    esac
  }
  # Stop the requests and waits that still run: TERM, then KILL for what is
  # left after 5 s, so a request that does not stop cannot hold the job. No
  # bare "wait" here: run from a trap, it can loop for ever in bash 5.3, when a
  # child ends at that moment. A pid is gone once bash has collected it.
  stop_jobs() {
    local pids signal i
    for signal in TERM KILL; do
      # Read again before KILL: a pid that ended after TERM can be another
      # process by then.
      mapfile -t pids <<< "$(jobs -p)"
      kill -s "$signal" "${pids[@]}" 2>/dev/null || return 0
      for ((i=0; i<100; i++)); do
        /bin/sleep 0.05
        kill -0 "${pids[@]}" 2>/dev/null || return 0
      done
    done
    echo "panel download: a request did not end after KILL"
  }
  finish_download() {
    local rc=$1 new result elapsed rate_secs rate_bps rate_mb out_rc=$1
    # A second signal must not end this before the status is written: timeout
    # sends one to the script and one to its process group.
    trap '' TERM INT
    trap - EXIT
    # A child that gets the signal before it has become curl can run this trap
    # too. Only the script itself cleans up and writes the status.
    [ "$BASHPID" = "$$" ] || exit 143
    stop_jobs
    # What the stopped requests had brought counts for the rate.
    if [ -n "$scratch" ]; then
      for new in "$scratch"/*.new; do
        if [ -f "$new" ]; then bytes_done=$((bytes_done + $(wc -c < "$new"))); fi
      done
    fi
    if [ -n "$scratch" ]; then rm -rf "$scratch"; fi
    elapsed=$(elapsed_seconds)
    if (( rc == 0 )); then
      result="ok $elapsed $size"
    else
      rate_secs=$((elapsed > 0 ? elapsed : 1))
      rate_bps=$((bytes_done / rate_secs))
      rate_mb=$(awk -v bps="$rate_bps" 'BEGIN { printf "%.1f", bps / 1000000 }')
      echo "panel download: measured ${bytes_done} bytes in ${elapsed}s (${rate_bps} B/s, ${rate_mb}MB/s), refused ${refused}"
      case "$stage" in
        budget-range-*)
          if (( last_connect_fail == 1 || (bytes_done > 0 && rate_bps < min_rate_bps) )); then
            result="external-slow $stage cap $max_seconds rate ${rate_mb}MB/s refused $refused"
            out_rc=75
          else
            result="fail $stage $elapsed"
            out_rc=1
          fi
          ;;
        size|md5-list|range-*)
          if (( last_connect_fail == 1 )); then
            result="external-slow $stage cap $max_seconds rate ${rate_mb}MB/s refused $refused"
            out_rc=75
          else
            result="fail $stage $elapsed"
            out_rc=1
          fi
          ;;
        *)
          result="fail $stage $elapsed"
          out_rc=1
          ;;
      esac
    fi
    echo "panel download: $result"
    echo "$result" > "$STATUS.tmp" && mv -f "$STATUS.tmp" "$STATUS" || exit 1
    exit "$out_rc"
  }
  trap 'finish_download "$?"' EXIT
  trap 'trap "" TERM INT; stage="interrupted-$stage"; finish_download 1' TERM INT
  [[ "$max_seconds" =~ ^[1-9][0-9]*$ ]] || exit 1
  [[ "$reserve_seconds" =~ ^(0|[1-9][0-9]*)$ ]] || exit 1
  [[ "$min_rate_bps" =~ ^[1-9][0-9]*$ ]] || exit 1
  mkdir -p "$DIR" || exit 1
  scratch=$(mktemp -d "${DIR}/.panel.XXXXXXXX") || exit 1

  # Give a connection outage several minutes to clear, within the hard
  # download budget and prs-1's overall timeout. Keep a successful HEAD
  # while retrying the digest.
  transport=(-fsSL --connect-timeout 10 --speed-limit 16384 --speed-time 20)
  curl_timeout() {
    local want=$1 reserve=${2:-0} now rem
    now=$(elapsed_seconds)
    rem=$((max_seconds - reserve - now))
    if (( rem <= 20 )); then
      echo "panel download: budget of ${max_seconds}s exhausted at ${now}s (reserve ${reserve}s)" >&2
      return 1
    fi
    if (( rem < want )); then echo "$rem"; else echo "$want"; fi
  }
  wait_fits_budget() {
    local delay=$1 reserve=${2:-0} now rem
    now=$(elapsed_seconds)
    rem=$((max_seconds - reserve - now))
    if (( rem <= delay + 20 )); then
      echo "panel download: budget of ${max_seconds}s exhausted at ${now}s (needed ${delay}s backoff, reserve ${reserve}s)"
      return 1
    fi
  }
  sleep_within_budget() { wait_fits_budget "$@" && sleep "$1"; }
  # EBI refuses a connection and takes the next one seconds later, so the first
  # wait is 2 s. It doubles up to 60 s, and 30 connection errors in a row end
  # the download: a server that stays down gets about one request a minute from
  # each of the 8 ranges, for about 25 minutes.
  connect_errors_max=30
  connect_wait() {
    local seconds=2 i
    for ((i=1; i<$1 && seconds<60; i++)); do seconds=$((seconds * 2)); done
    echo $((seconds < 60 ? seconds : 60))
  }
  # A refused or broken connection does not use up one of the 16 attempts.
  metadata() {
    local attempt=1 errors=0 max rc
    while (( attempt <= 16 )); do
      max=$(curl_timeout 30) || return 1
      last_connect_fail=0
      echo "panel download: $stage attempt $attempt/16 at $(elapsed_seconds)s"
      rc=0
      curl "${transport[@]}" --max-time "$max" "$@" || rc=$?
      if (( rc == 0 )); then return 0; fi
      if is_connection_error "$rc"; then
        refused=$((refused + 1))
        errors=$((errors + 1))
        last_connect_fail=1
        (( errors < connect_errors_max )) || return 1
        sleep_within_budget "$(connect_wait "$errors")" "$reserve_seconds" || return 1
        continue
      fi
      errors=0
      (( attempt == 16 )) || sleep_within_budget 30 || return 1
      attempt=$((attempt + 1))
    done
    return 1
  }
  stage=size
  metadata -I -o "$scratch/head" "$url" || exit 1
  size=$(tr -d '\r' < "$scratch/head" | awk '
    /^HTTP\// { n = "" }
    tolower($1) == "content-length:" { n = $2 }
    END { print n }') || exit 1
  [[ "$size" =~ ^[1-9][0-9]{0,17}$ ]] || exit 1
  stage=md5-list
  metadata --max-filesize 1048576 -o "$scratch/md5s" "${RES}/md5s.txt" || exit 1
  want=$(awk -v f="${PGSC_PANEL}.tar.zst" '$2 == f {print tolower($1)}' "$scratch/md5s") || exit 1
  [[ "$want" =~ ^[0-9a-f]{32}$ ]] || exit 1

  # The final response after redirects must be a 206 for exactly the bytes
  # asked for: a 200 or another offset must not get into a part.
  right_answer() {
    [ -f "$1" ] && tr -d '\r' < "$1" | awk -v expected="$2/$size" '
      /^HTTP\// { code = $2; range = "" }
      tolower($1) == "content-range:" && tolower($2) == "bytes" { range = $3 }
      END { exit !(code == 206 && range == expected) }'
  }

  # About 55 MiB per range for the 7.4 GB panel, 8 at a time: when one is
  # complete, the next starts. A request goes to its own file, and what came of
  # it is added to the part once the headers are right, also when the transfer
  # was cut or ran out of its 120 s. The next request asks for the rest only.
  #   connection error        connect_wait (above); the count starts again when
  #                           new bytes came
  #   120 s or a stall, with  2 s; whether EBI is too slow is for the time
  #   new bytes               budget and the floor to say
  #   anything else           5/15/45/135/180 s, 6 without a new byte in between
  # A range gets 60 requests at most, whatever they give.
  chunk=$(( (size + 127) / 128 ))
  requests_max=60
  declare -A length have requests errors others failure
  ranges=()
  for ((a=0; a<size; a+=chunk)); do
    b=$((a + chunk - 1)); (( b < size )) || b=$((size - 1))
    range="$a-$b"
    ranges+=("$range")
    length[$range]=$((b - a + 1))
    have[$range]=0 requests[$range]=0 errors[$range]=0 others[$range]=0 failure[$range]=
  done
  # The time budget ended. EBI is the cause when a missing range last met a
  # connection error and no missing range last met another one, which must stay
  # visible. Before the first range, refusals of the size or the list took it.
  end_of_budget() {
    local r connect=0 other=0
    for r in "${ranges[@]}"; do
      case "${failure[$r]}" in connect) connect=1 ;; other) other=1 ;; esac
    done
    if (( ${requests[${ranges[0]}]} == 0 )); then
      last_connect_fail=$((refused > 0))
    else
      last_connect_fail=$((connect && ! other))
    fi
    stage="budget-range-$1"
    exit 1
  }
  # A range used up its tries. Name a range EBI refuses, when there is one.
  end_of_tries() {
    local r
    stage="range-$1"
    last_connect_fail=0
    for r in "$1" "${ranges[@]}"; do
      [ "${failure[$r]}" = connect ] || continue
      stage="range-$r"
      last_connect_fail=1
      break
    done
    exit 1
  }
  request() {
    local range=$1 max from
    max=$(curl_timeout 120 "$reserve_seconds") || end_of_budget "$range"
    from=$((${range%-*} + ${have[$range]}))
    requests[$range]=$((${requests[$range]} + 1))
    curl "${transport[@]}" --max-time "$max" --max-filesize $((${length[$range]} - ${have[$range]})) \
      -r "$from-${range#*-}" -D "$scratch/$range.headers" -o "$scratch/$range.new" "$url" &
    job[$!]="request $range"
  }
  # Add what a request brought to its part, or set the wait before the next one.
  take() {
    local range=$1 rc=$2 new="$scratch/$1.new" headers="$scratch/$1.headers" missing from got=0 delay i
    missing=$((${length[$range]} - ${have[$range]}))
    from=$((${range%-*} + ${have[$range]}))
    if (( rc == 0 || rc == 28 )) || is_connection_error "$rc"; then
      if [ -f "$new" ]; then got=$(wc -c < "$new"); fi
      if (( got > missing || (rc == 0 && got < missing) )) || ! right_answer "$headers" "$from-${range#*-}"; then
        got=0
      fi
    fi
    if (( got > 0 )); then
      cat "$new" >> "$scratch/$range" || exit 1
      have[$range]=$((${have[$range]} + got))
      bytes_done=$((bytes_done + got))
      errors[$range]=0 others[$range]=0
    fi
    # Nothing of this request may be left for the next one to take again.
    rm -f "${new:?}" "${headers:?}" || exit 1
    failure[$range]=
    (( ${have[$range]} < ${length[$range]} )) || return 0
    if (( rc != 0 )) && is_connection_error "$rc"; then
      refused=$((refused + 1))
      failure[$range]=connect
      errors[$range]=$((${errors[$range]} + 1))
      delay=$(connect_wait "${errors[$range]}")
    elif (( rc == 28 && got > 0 )); then
      delay=2
    else
      failure[$range]=other
      others[$range]=$((${others[$range]} + 1))
      delay=5
      for ((i=1; i<${others[$range]}; i++)); do delay=$((delay * 3)); done
      (( delay <= 180 )) || delay=180
    fi
    echo "panel download: failed range $range/$size request ${requests[$range]}/$requests_max at $(elapsed_seconds)s (curl exit $rc), has ${have[$range]} of ${length[$range]} bytes"
    if (( ${errors[$range]} >= connect_errors_max || ${others[$range]} >= 6 || ${requests[$range]} >= requests_max )); then
      end_of_tries "$range"
    fi
    wait_fits_budget "$delay" "$reserve_seconds" || end_of_budget "$range"
    sleep "$delay" &
    job[$!]="wait $range"
  }
  stage=ranges
  echo "panel download: $size bytes in ranges of $chunk, 8 at a time"
  next=0
  joined=0
  while (( joined < ${#ranges[@]} )); do
    while (( ${#job[@]} < 8 && next < ${#ranges[@]} )); do
      request "${ranges[next]}"
      next=$((next + 1))
    done
    rc=0
    pid=
    wait -n -p pid "${!job[@]}" || rc=$?
    [ -n "$pid" ] || exit 1
    read -r what range <<< "${job[$pid]}"
    unset "job[$pid]"
    if [ "$what" = wait ]; then request "$range"; else take "$range" "$rc"; fi
    # Join in order as soon as the next part is complete, to hold the panel
    # on the disk once and not twice.
    while (( joined < ${#ranges[@]} )); do
      range=${ranges[joined]}
      part="$scratch/$range"
      (( ${have[$range]} == ${length[$range]} )) || break
      cat "$part" >> "$scratch/archive" && rm -f "${part:?}" || exit 1
      joined=$((joined + 1))
      if (( joined % 8 == 0 || joined == ${#ranges[@]} )); then
        echo "panel download: assembled $(wc -c < "$scratch/archive")/$size bytes at $(elapsed_seconds)s"
      fi
    done
  done
  stage=md5
  got=$(md5sum "$scratch/archive" | cut -d' ' -f1) || exit 1
  [ "$got" = "$want" ] || exit 1
  stage=publish
  mv -f "$scratch/archive" "$PANEL" || exit 1
  finish_download 0
fi

if ! measure_on; then
  NO_CHECKS_REASON="the 1000 Genomes panel measurement runs on an E2E run dispatched on a branch (not main, not a release tag) and not traced, or with PGSC_MEASURE=1"
  finish
fi
command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }
CALC="${GENOME_DIR}/tools/pgsc_calc-${PGSC_CALC_VERSION}"
check "step 25 (case prs-1) installed pgsc_calc" test -f "${CALC}/main.nf"
mkdir -p "$(dirname "$MEASURE")"

# --- the download prs-1 started -------------------------------------------------------
deadline=$(( $(date +%s) + 94 * 60 ))
until [ -s "$STATUS" ] || [ "$(date +%s)" -ge "$deadline" ]; do sleep 20; done
echo "panel download: $(cat "$STATUS" 2>/dev/null || echo 'not finished after 94 minutes')"
read -r D_STATE D_REST < "$STATUS" 2>/dev/null || true
if [ "${D_STATE:-}" = external-slow ]; then
  echo "[EXTERNAL-SLOW] the panel download (${D_REST})"
  tail -n 5 "${E2E_WORK}/logs/panel-download.log" 2>/dev/null || true
  printf 'item\tvalue\noutcome\texternal-slow\npanel\t%s\ndownload\t%s\n' "$PGSC_PANEL" "$(cat "$STATUS" 2>/dev/null || echo unfinished)" > "$MEASURE"
  EXTERNAL_SLOW_REASON="outcome=external-slow ${D_REST}"
  finish
fi
read -r D_STATE D_SECONDS D_BYTES < "$STATUS" 2>/dev/null || true
check_eq "the panel download (up to 8 concurrent ranges, md5 checked)" "${D_STATE:-none}" ok
if [ "${D_STATE:-}" != ok ]; then
  tail -n 5 "${E2E_WORK}/logs/panel-download.log" 2>/dev/null || true
  printf 'item\tvalue\noutcome\tfail\npanel\t%s\ndownload\t%s\n' "$PGSC_PANEL" "$(cat "$STATUS" 2>/dev/null || echo unfinished)" > "$MEASURE"
  finish
fi

# --- sampler: used memory (MB) and free disk of the work area (KB) -----------------
SAMPLES="${CASE_TMP}/samples.tsv"
: > "$SAMPLES"
( trap 'exit 0' TERM
  while :; do
    printf '%s\t%s\t%s\n' "$(date +%s)" "$(free -m | awk '/^Mem:/ {print $3}')" "$(df -k --output=avail "$E2E_WORK" | tail -1)" >> "$SAMPLES"
    sleep 5
  done ) &
SAMPLER=$!
trap 'kill "$SAMPLER" 2>/dev/null || true; rm -rf "${CASE_TMP}/genomewide" "$DIR"' EXIT
sleep 6
BASE_MEM=$(awk -F'\t' 'NR == 1 {print $2}' "$SAMPLES")
BASE_DISK=$(awk -F'\t' 'NR == 1 {print $3}' "$SAMPLES")

# --- the site list ----------------------------------------------------------------------
t0=$(date +%s)
"${REPO}/bin/og" setup install --ancestry-panel "$GENOME_DIR" 2>&1 | tee "$STEP_LOG"
check_eq "setup.sh --ancestry-panel exits 0" "${PIPESTATUS[0]}" 0
T_SITES=$(( $(date +%s) - t0 ))
N_SITES=$(wc -l < "${PANEL%.tar.zst}_GRCh38_sites.tsv" 2>/dev/null | tr -d ' ')
check_ge "GRCh38 SNVs in the site list" "${N_SITES:-0}" 100000

# --- a genome-wide target projected and scored ---------------------------------
G="${CASE_TMP}/genomewide"
rm -rf "$G"
mkdir -p "$G"
curl -fsSL --retry 10 --retry-delay 30 --retry-max-time 360 --retry-all-errors --connect-timeout 30 \
  -o "${G}/target.tar.zst" "${RES}/GRCh38_HAPNEST_target.tar.zst" \
  || { fail "the HAPNEST target download"; finish; }
tar -C "$G" --zstd -xf "${G}/target.tar.zst" && rm -f "${G}/target.tar.zst"
PREFIX=$(find "$G" -name '*.pgen' | head -1); PREFIX=${PREFIX%.pgen}
check "the HAPNEST target is unpacked" test -s "${PREFIX}.pgen"
curl -fsSL --retry 10 --retry-delay 30 --retry-max-time 360 --retry-all-errors --connect-timeout 30 \
  -o "${G}/PGS000018_hmPOS_GRCh38.txt.gz" \
  https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000018/ScoringFiles/Harmonized/PGS000018_hmPOS_GRCh38.txt.gz \
  || { fail "the PGS000018 score download"; finish; }
printf 'sampleset,path_prefix,chrom,format\ntest,%s,,pfile\n' "$PREFIX" > "${G}/samplesheet.csv"
t0=$(date +%s)
( cd "$G" && timeout -k 60 2100 nextflow -log "${G}/nextflow.log" run "${CALC}/main.nf" -profile docker -ansi-log false -work-dir "${G}/work" \
    --input "${G}/samplesheet.csv" --target_build GRCh38 --scorefile "${G}/PGS000018_hmPOS_GRCh38.txt.gz" \
    --run_ancestry "$PANEL" --min_overlap 0.5 --outdir "${G}/results" \
    --max_cpus "$(nproc)" --max_memory "$(( $(free -g | awk '/^Mem:/ {print $2}') - 1 )).GB" ) > "${CASE_TMP}/genomewide.log" 2>&1
RC=$?
tail -n 40 "${CASE_TMP}/genomewide.log"
T_RUN=$(( $(date +%s) - t0 ))
case "$RC" in
  0) RESULT=finished ;;
  124|137) RESULT="stopped after 35 minutes" ;;
  *) RESULT="failed (exit ${RC})" ;;
esac
check_eq "pgsc_calc with the 1000 Genomes panel on the genome-wide target" "$RESULT" finished
sleep 6
kill "$SAMPLER" 2>/dev/null || true
WORK_BYTES=$(du -sb "${G}/work" 2>/dev/null | cut -f1)
TRACE=$(find "${G}/results/pipeline_info" -name 'execution_trace_*.txt' 2>/dev/null | head -1)
# The tasks with the highest peak RSS, as Nextflow's trace gives it (e.g. "3.2 GB").
TOP=$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
  { v = $c["peak_rss"]; n = v + 0; if (v ~ /GB/) n *= 1024; else if (v ~ /KB/) n /= 1024; else if (v !~ /MB/) n /= 1048576
    printf "%.0f\t%s\t%s\n", n, $c["name"], $c["realtime"] }' "${TRACE:-/dev/null}" 2>/dev/null | sort -rn | head -6)
PEAK_TASK_MB=$(head -1 <<< "$TOP" | cut -f1)
PEAK_MEM=$(awk -F'\t' 'NR == 1 || $2 > m {m = $2} END {print m}' "$SAMPLES")
MIN_DISK=$(awk -F'\t' 'NR == 1 || $3 < m {m = $3} END {print m}' "$SAMPLES")
DISK_GB=$(awk -v b="$BASE_DISK" -v m="$MIN_DISK" 'BEGIN {printf "%.1f", (b - m) / 1048576}')
MEM_GB=$(awk -v b="$BASE_MEM" -v p="$PEAK_MEM" 'BEGIN {printf "%.1f", (p - b) / 1024}')
check_ge "a task's peak RSS was recorded (MB)" "${PEAK_TASK_MB:-0}" 1
D_RATE_MB=$(awk -v b="${D_BYTES:-0}" -v s="${D_SECONDS:-0}" 'BEGIN { if (s <= 0) s = 1; printf "%.1f", (b / s) / 1000000 }')
OUTCOME=measured-pass
if [ "$FAILS" -gt 0 ]; then OUTCOME=fail; fi
{
  printf 'item\tvalue\n'
  printf 'outcome\t%s\n' "$OUTCOME"
  printf 'panel\t%s\n' "$PGSC_PANEL"
  printf 'panel_download_bytes\t%s\n' "$D_BYTES"
  printf 'panel_download_seconds_8_ranges\t%s\n' "$D_SECONDS"
  printf 'panel_download_rate_mb_s\t%s\n' "$D_RATE_MB"
  printf 'panel_grch38_snvs\t%s\n' "$N_SITES"
  printf 'site_list_seconds\t%s\n' "$T_SITES"
  printf 'genomewide_run\t%s\n' "$RESULT"
  printf 'genomewide_run_seconds\t%s\n' "$T_RUN"
  printf 'disk_peak_gb_beyond_the_panel\t%s\n' "$DISK_GB"
  printf 'pgsc_calc_work_bytes_at_end\t%s\n' "${WORK_BYTES:-0}"
  printf 'memory_peak_gb_above_start\t%s\n' "$MEM_GB"
  printf 'task_peak_rss_mb\t%s\n' "${PEAK_TASK_MB:-0}"
  printf 'runner_memory_gb\t%s\n' "$(free -g | awk '/^Mem:/ {print $2}')"
  printf 'runner_cpus\t%s\n' "$(nproc)"
} > "$MEASURE"
cat "$MEASURE"; echo "tasks with the highest peak RSS (MB, name, time):"; echo "$TOP"
{
  printf 'prs-3-panel-measure: outcome=%s rate=%sMB/s bytes=%s seconds=%s\n\n' "$OUTCOME" "$D_RATE_MB" "$D_BYTES" "$D_SECONDS"
  printf '#### pgsc_calc with the 1000 Genomes panel (%s), genome-wide target\n\n```\n' "$PGSC_PANEL"
  cat "$MEASURE"; echo "top tasks by peak RSS (MB, name, time):"; echo "$TOP"
  printf '```\n\n'
} >> "$E2E_NOTES"
finish
