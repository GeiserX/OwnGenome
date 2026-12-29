#!/usr/bin/env bash
# The data cache entries hla, pgs and catalogs of scripts/ci/e2e-run.sh:
# --data-check passes a whole entry and fails a changed, missing or partial
# one (the e2e workflow saves and uses only an entry that passes), and
# --data-key names the releases; --data-entries gives each case list's
# entries once; an entry several cases of a run read is downloaded once and
# deleted after the last of them; kill_tree stops a parent before its
# children; a data fill that runs past E2E_DATA_BUDGET stops with its
# message (a planted slow mirror on 127.0.0.1, the sources blocked); and
# .github/actions/free-disk names a cleanup that failed in
# its summary (fake sudo, docker and df). No network, no docker.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
RUN="${REPO}/scripts/ci/e2e-run.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
failed=0
# expect DESC 0|1 NAME: --data-check NAME on $T exits as said.
expect() {
  local rc=0
  # PINS, when set, replaces e2e-run.sh's PGS_MD5.
  env ${PINS+"E2E_PGS_MD5=$PINS"} E2E_DATA_CACHE="$T" "$RUN" --data-check "$3" > /dev/null 2>&1 || rc=$?
  if { [ "$2" = 0 ] && [ "$rc" -eq 0 ]; } || { [ "$2" = 1 ] && [ "$rc" -ne 0 ]; }; then echo "PASS: $1"
  else echo "FAIL: $1 (exit ${rc})"; failed=1; fi
}

# hla: four files and the SHA256SUMS data_fetch writes for them.
mkdir -p "${T}/hla/hla/IPD-IMGT-HLA_1/" "${T}/hla/hla/IPD-IMGT-HLA_2" "${T}/hla/reference"
for f in hla/IPD-IMGT-HLA_1/hla.dat hla/IPD-IMGT-HLA_2/hla.dat reference/genes.gtf reference/exons.bed; do
  echo "$f" > "${T}/hla/${f}"
done
(cd "${T}/hla" && find . -type f ! -name SHA256SUMS | LC_ALL=C sort | xargs sha256sum > SHA256SUMS)
expect "hla: a whole entry passes" 0 hla
echo changed >> "${T}/hla/reference/genes.gtf"
expect "hla: a changed file fails" 1 hla
sed -i.bak '$d' "${T}/hla/reference/genes.gtf" && rm -f "${T}/hla/reference/genes.gtf.bak"
expect "hla: the file put back passes again" 0 hla
sed -i.bak '$d' "${T}/hla/SHA256SUMS" && rm -f "${T}/hla/SHA256SUMS.bak"
expect "hla: a SHA256SUMS with three of the four files fails" 1 hla
rm -f "${T}/hla/SHA256SUMS"
expect "hla: no SHA256SUMS fails" 1 hla

# pgs: each score id of the case, with its .md5 beside it.
ids=$(sed -n 's/^NEW_IDS="\(.*\)"$/\1/p' "${REPO}/tests/e2e/prs-scores-and-run-options-1-strand-sex.sh")
[ -n "$ids" ] || { echo "FAIL: no NEW_IDS line in prs-scores-and-run-options-1-strand-sex.sh"; exit 1; }
mkdir -p "${T}/pgs"
for id in $ids; do
  echo "$id" | gzip -c > "${T}/pgs/${id}.txt.gz"
  echo "$(md5sum < "${T}/pgs/${id}.txt.gz" | cut -d' ' -f1)  ${id}_hmPOS_GRCh38.txt.gz" > "${T}/pgs/${id}.txt.gz.md5"
done
# PINS stands in for PGS_MD5 of e2e-run.sh: these files are made up.
PINS=$(for id in $ids; do echo "${id} $(awk '{print $1}' "${T}/pgs/${id}.txt.gz.md5")"; done)
expect "pgs: every score that matches its .md5 and its pin passes" 0 pgs
saved=$PINS; unset PINS
expect "pgs: a score that matches its .md5 but not its pin (the real PGS_MD5) fails" 1 pgs
PINS=$saved
last=${ids##* }
echo x | gzip -c > "${T}/pgs/${last}.txt.gz"
expect "pgs: a score that does not match its .md5 fails" 1 pgs
rm -f "${T}/pgs/${last}.txt.gz" "${T}/pgs/${last}.txt.gz.md5"
expect "pgs: a missing score fails" 1 pgs
expect "an unknown entry fails" 1 nosuch

key=$("$RUN" --data-key hla)
pin=$(sed -n 's/^HLA_DB_RELEASE="\(.*\)"$/\1/p' "${REPO}/versions.env")
other=$(sed -n 's/^OTHER=//p' "${REPO}/tests/e2e/bash-step-08-hla.sh")
gencode=$(sed -n 's/^GENCODE_RELEASE="\(.*\)"$/\1/p' "${REPO}/versions.env")
if [ -n "$other" ] && [ -n "$pin" ] && [ -n "$gencode" ] \
   && [[ "$key" =~ ^e2e-data-hla-${other//./\\.}-${pin//./\\.}-gencode${gencode}-[0-9a-f]{16}$ ]]; then
  echo "PASS: the hla key names ${other}, ${pin}, GENCODE ${gencode} and a hash: ${key}"
else echo "FAIL: the hla key does not match its inputs (${other:-?} ${pin:-?} ${gencode:-?}): ${key}"; failed=1; fi
if "$RUN" --data-key pgs | grep -E '^e2e-data-pgs-[0-9a-f]{16}$' > /dev/null; then echo "PASS: the pgs key is a hash"
else echo "FAIL: the pgs key"; failed=1; fi

# --data-entries: the e2e workflow restores and saves the entries it prints.
printf '%s\n' consumer-export-1 mocha-1 archaic-ancestry-1 bash-step-08-hla prs-scores-and-run-options-1-strand-sex \
  callability-1-catalog cn-intervals-1-catalog followups-ci-3-sv-rule-regions gene-overlap-1-catalog i411-sf-mechanism-1-acmg-lof > "${T}/cases.txt"
got=$("$RUN" --data-entries "${T}/cases.txt" | paste -sd' ' -)
if [ "$got" = "mocha archaic hla pgs catalogs" ]; then echo "PASS: --data-entries gives each entry of the listed cases once"
else echo "FAIL: --data-entries gave '${got}'"; failed=1; fi
echo consumer-export-1 > "${T}/cases.txt"
got=$("$RUN" --data-entries "${T}/cases.txt")
if [ -z "$got" ]; then echo "PASS: --data-entries gives nothing for a case that reads no entry"
else echo "FAIL: --data-entries gave '${got}' for a case that reads no entry"; failed=1; fi

# catalogs: the downloads of four table builders, each in its folder.
if "$RUN" --data-key catalogs | grep -E '^e2e-data-catalogs-[0-9a-f]{16}$' > /dev/null; then echo "PASS: the catalogs key is a hash"
else echo "FAIL: the catalogs key"; failed=1; fi
# Every row must be "NAME URL SHA256": a malformed row would reach the fill.
list=$( { bash "${REPO}/scripts/ci/build-callability.sh" --list; bash "${REPO}/scripts/ci/build-cn-intervals.sh" --list; bash "${REPO}/scripts/ci/build-sv-rule-regions.sh" --list; bash "${REPO}/scripts/ci/build-gene-overlap.sh" --list; } )
n=$(awk 'NF == 3 && $2 ~ /^https:/ && $3 ~ /^[0-9a-f]{64}$/' <<< "$list" | wc -l | tr -d ' ')
all=$(wc -l <<< "$list" | tr -d ' ')
if [ "$n" = 18 ] && [ "$all" = 18 ]; then echo "PASS: the four builders list 18 pinned downloads (7, 4, 4 and 3), every row well formed"
else echo "FAIL: the builders list ${all} rows, ${n} of them well formed; want 18 and 18"; failed=1; fi
mkdir -p "${T}/catalogs/callability"
expect "catalogs: an entry with no file fails" 1 catalogs
bash "${REPO}/scripts/ci/build-callability.sh" --list | head -n 1 | { read -r name _ _; echo planted > "${T}/catalogs/callability/${name}"; }
expect "catalogs: a file that does not match its pin fails" 1 catalogs

# --- the data fill: the mirror, its deadline and the budget ------------------
# A mirror on 127.0.0.1; every other host is sent to a closed port, so the
# PGS Catalog, the source after the mirror, always fails. Its modes:
#   slow  answers every file at about 2 KB/s, fast enough that fetch's stall
#         limit (1 KB/s) never cuts it;
#   404   has no file;
#   DIR   serves the files of DIR.
# Checks: a slow mirror is cut at E2E_MIRROR_BUDGET and the source is tried
# within the fill's budget; a fill still running at E2E_DATA_BUDGET stops
# with its message (exit 124); a mirror with every file pinned fills the
# entry; a mirror whose bytes do not match the pins fills nothing. The 404
# mirror is the control: it fails at once, with no budget message.
SL="${T}/slow"
mkdir -p "$SL"
# The mirror is og dev stub-http, one rule per mode. Guard's unit tests set OG.
OG=${OG:-${REPO}/bin/og}
"$OG" version > /dev/null 2>&1 || { echo "FAIL: og is needed to run this test (OG, or bin/og: scripts/setup.sh --og)"; exit 1; }
mirror() {
  case "$1" in
    404) echo '*=404' ;;
    slow) echo '*=drip:100000000:512:250' ;;
    *) echo "*=flat:$1" ;;
  esac
}
# fill TAG MODE DATA_BUDGET MIRROR_BUDGET: "EXIT SECONDS" of --data-fill pgs
# against the mirror; its log in ${SL}/TAG.log, the entry in ${SL}/TAG.cache.
fill() {
  local port pid rc=0 t0
  "$OG" dev stub-http "$(mirror "$2")" > "${SL}/port.$1" & pid=$!
  for _ in $(seq 50); do [ -s "${SL}/port.$1" ] && break; sleep 0.1; done
  port=$(head -n 1 "${SL}/port.$1")
  t0=$(date +%s)
  env http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 HTTP_PROXY=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9 \
    no_proxy=127.0.0.1 NO_PROXY=127.0.0.1 E2E_FETCH_TRIES=1 E2E_FETCH_WAIT=0 E2E_DATA_BUDGET="$3" E2E_MIRROR_BUDGET="$4" \
    E2E_PGS_MD5="$PINS" E2E_DATA_CACHE="${SL}/$1.cache" E2E_DATA_MIRROR="http://127.0.0.1:${port}" \
    timeout 60 "$RUN" --data-fill pgs > "${SL}/$1.log" 2>&1 || rc=$?
  kill "$pid" 2> /dev/null; wait "$pid" 2> /dev/null
  echo "$rc $(( $(date +%s) - t0 ))"
}
read -r rc secs <<< "$(fill slow slow 3 30)"
if [ "$rc" = 124 ] && [ "$secs" -lt 30 ] && grep -q 'filling pgs took more than E2E_DATA_BUDGET=3 s' "${SL}/slow.log"; then
  echo "PASS: a slow mirror stops the fill at its 3 s budget (exit ${rc} after ${secs} s) with its message"
else echo "FAIL: the slow fill gave exit ${rc} after ${secs} s: $(tail -n 3 "${SL}/slow.log")"; failed=1; fi
if pgrep -f "${SL}/slow.cache" > /dev/null 2>&1; then echo "FAIL: a download of the stopped fill still runs"; failed=1
else echo "PASS: nothing of the stopped fill still runs"; fi
read -r rc secs <<< "$(fill deadline slow 50 2)"
if [ "$rc" != 0 ] && [ "$rc" != 124 ] && [ "$secs" -lt 30 ] && grep -q 'took more than 2 s on the mirror; downloading it from its source' "${SL}/deadline.log" \
   && ! grep -q 'E2E_DATA_BUDGET' "${SL}/deadline.log"; then
  echo "PASS: a slow mirror is cut at its 2 s deadline and the source gets its turn inside the budget (exit ${rc} after ${secs} s)"
else echo "FAIL: the mirror deadline gave exit ${rc} after ${secs} s: $(tail -n 3 "${SL}/deadline.log")"; failed=1; fi
read -r rc secs <<< "$(fill 404 404 30 10)"
if [ "$rc" != 0 ] && [ "$rc" != 124 ] && [ "$secs" -lt 30 ] && ! grep -q 'E2E_DATA_BUDGET' "${SL}/404.log"; then
  echo "PASS: control: a mirror that answers 404, with the source blocked, fails at once (exit ${rc} after ${secs} s) with no budget message"
else echo "FAIL: control gave exit ${rc} after ${secs} s: $(tail -n 3 "${SL}/404.log")"; failed=1; fi
# The release names the score files as the PGS Catalog does.
mkdir -p "${SL}/good" "${SL}/bad"
for id in $ids; do
  echo "$id" | gzip -c > "${SL}/good/${id}_hmPOS_GRCh38.txt.gz"
  echo "not ${id}" | gzip -c > "${SL}/bad/${id}_hmPOS_GRCh38.txt.gz"
done
PINS=$(for id in $ids; do echo "${id} $(md5sum < "${SL}/good/${id}_hmPOS_GRCh38.txt.gz" | cut -d' ' -f1)"; done)
read -r rc secs <<< "$(fill good "${SL}/good" 30 10)"
if [ "$rc" = 0 ] && E2E_PGS_MD5=$PINS E2E_DATA_CACHE="${SL}/good.cache" "$RUN" --data-check pgs \
   && grep -q "_hmPOS_GRCh38.txt.gz from the mirror" "${SL}/good.log"; then
  echo "PASS: a mirror with every score pinned fills the entry, with the source blocked, logs each file as from the mirror, and it checks out (${secs} s)"
else echo "FAIL: the good mirror gave exit ${rc}: $(tail -n 3 "${SL}/good.log")"; failed=1; fi
read -r rc secs <<< "$(fill bad "${SL}/bad" 30 10)"
if [ "$rc" != 0 ] && [ -z "$(find "${SL}/bad.cache" -name '*.txt.gz' 2> /dev/null)" ] && grep -q 'not on the mirror' "${SL}/bad.log"; then
  echo "PASS: a mirror whose bytes do not match the pins is refused and leaves no score in the entry (exit ${rc})"
else echo "FAIL: the bad mirror gave exit ${rc}: $(find "${SL}/bad.cache" -type f 2> /dev/null | head -3) $(tail -n 3 "${SL}/bad.log")"; failed=1; fi

# The exon case reads only the callability folder of entry catalogs, so its
# fill asks for that folder's files alone (data_name's fourth field, passed
# as E2E_CATALOG_ONLY): a download of another builder that trickles cannot
# stop it. A 404 mirror with the sources blocked ends each fill at its first
# file, which names the folder the fill began with; with no filter that is
# callability's first file (the control).
fns=$(sed -n '/^data_name() {/,/^}/p' "$RUN")
only=$(eval "$fns"; data_name i411-callability-exons-2-catalog.sh | awk '{print $4}')
if [ "$only" = callability ]; then echo "PASS: data_name gives the exon case the callability folder alone"
else echo "FAIL: data_name gives the exon case '${only}', want callability"; failed=1; fi
catfill() {  # catfill TAG [ONLY]: --data-fill catalogs; its log in ${SL}/TAG.log
  local port pid
  "$OG" dev stub-http '*=404' > "${SL}/port.$1" & pid=$!
  for _ in $(seq 50); do [ -s "${SL}/port.$1" ] && break; sleep 0.1; done
  port=$(head -n 1 "${SL}/port.$1")
  env http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 HTTP_PROXY=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9 \
    no_proxy=127.0.0.1 NO_PROXY=127.0.0.1 E2E_FETCH_TRIES=1 E2E_FETCH_WAIT=0 E2E_CATALOG_ONLY="${2:-}" \
    E2E_DATA_CACHE="${SL}/$1.cache" E2E_DATA_MIRROR="http://127.0.0.1:${port}" \
    timeout 60 "$RUN" --data-fill catalogs > "${SL}/$1.log" 2>&1
  kill "$pid" 2> /dev/null; wait "$pid" 2> /dev/null
}
first_of() { bash "${REPO}/scripts/ci/build-$1.sh" --list | head -n 1 | awk '{ n = $2; sub(/.*\//, "", n); print n }'; }
cal=$(first_of callability) cn=$(first_of cn-intervals)
catfill cat-all
catfill cat-cn cn-intervals
if grep -qF "Data cache: ${cal} not on the mirror" "${SL}/cat-all.log"; then echo "PASS: control: an unfiltered catalogs fill begins with callability's ${cal}"
else echo "FAIL: control: the unfiltered fill did not ask for ${cal}: $(tail -n 3 "${SL}/cat-all.log")"; failed=1; fi
if grep -qF "Data cache: ${cn} not on the mirror" "${SL}/cat-cn.log" && ! grep -qF "$cal" "${SL}/cat-cn.log"; then
  echo "PASS: E2E_CATALOG_ONLY=cn-intervals fills that folder alone (${cn}, never ${cal})"
else echo "FAIL: E2E_CATALOG_ONLY=cn-intervals: $(tail -n 3 "${SL}/cat-cn.log")"; failed=1; fi

# --- data_drop: an entry stays until its last case ---------------------------
# The runner's own lines, from data_seed to data_drop, run for each case of a
# short list, with fake cases and a fake fill that notes each download. On
# 2026-12-29 the entry went after its first case, so the next one in the leg
# asked the Internet Archive again and failed on its HTTP 429.
DD="${T}/drop"
mkdir -p "${DD}/repo/scripts/ci" "${DD}/repo/tests/e2e" "${DD}/logs"
echo 'exit 0' > "${DD}/repo/scripts/ci/mirror.sh"
for f in callability-1-catalog cn-intervals-1-catalog consumer-export-1 prs-scores-and-run-options-1-strand-sex; do
  echo "echo '[PASS] ${f}'" > "${DD}/repo/tests/e2e/${f}.sh"
done
echo 'exit 1' > "${DD}/repo/tests/e2e/followups-ci-3-sv-rule-regions.sh"
steps=$(sed -n '/^  data_seed "\$c"$/,/^  data_drop "\$c"/p' "$RUN")
drops=$(sed -n '/^data_seed() {/,/^}/p; /^data_drop() {/,/^}/p' "$RUN")
if ! grep -q '^  data_drop ' <<< "$steps" || [ "$(grep -c '^data_[a-z]*() {' <<< "$drops")" -ne 2 ]; then
  echo "FAIL: could not read the data_seed to data_drop lines of e2e-run.sh"; exit 1
fi
# drop_run KEEP LATE CASE...: "DOWNLOADS | ENTRIES LEFT AFTER EACH CASE" of a
# run of the cases, with E2E_DATA_KEEP=KEEP. The fill of case LATE runs past
# its budget, so that case does not run.
drop_run() {
  rm -rf "${DD}/cache" "${DD}/downloads" "${DD}/left"
  mkdir -p "${DD}/cache"
  : > "${DD}/downloads"
  E2E_DATA_KEEP=$1 LATE=$2 DD=$DD bash -c '
    set -euo pipefail
    eval "$1"; eval "$2"; steps=$3; shift 3
    REPO=${DD}/repo GENOME_DIR=${DD}/genome DATA_CACHE=${DD}/cache CASE_TIMEOUT=60
    data_fill() {
      if [ "$name" = "$LATE" ]; then return 124; fi
      [ ! -d "${DATA_CACHE}/$1" ] || return 0
      echo "$1" >> "${DD}/downloads"
      mkdir -p "${DATA_CACHE}/$1" && echo x > "${DATA_CACHE}/$1/file"
    }
    RUN=("$@") ri=0
    for name in "$@"; do
      c="${name}.sh" ri=$((ri + 1)) log="${DD}/logs/${name}.log" ctimeout=60
      eval "$steps"
      echo "$(ls "$DATA_CACHE" | paste -sd, -)" >> "${DD}/left"
    done' _ "$fns" "$drops" "$steps" "${@:3}" > "${DD}/log" 2>&1 || echo "exit $?"
  echo "$(paste -sd' ' - < "${DD}/downloads") | $(sed 's/^$/-/' "${DD}/left" | paste -sd' ' -)"
}
# dropped WHAT WANT KEEP LATE CASE...
dropped() {
  local got
  got=$(drop_run "${@:3}")
  if [ "$got" = "$2" ]; then echo "PASS: $1"
  else echo "FAIL: $1 (got '${got}', want '$2'): $(tail -n 3 "${DD}/log")"; failed=1; fi
}
sv=followups-ci-3-sv-rule-regions
dropped "two cases on one entry download it once, and it goes after the second" "catalogs | catalogs -" \
  false none callability-1-catalog cn-intervals-1-catalog
dropped "a case that reads nothing between them changes nothing" "catalogs | catalogs catalogs -" \
  false none callability-1-catalog consumer-export-1 cn-intervals-1-catalog
dropped "another entry goes after its own last case" "catalogs pgs | catalogs catalogs -" \
  false none callability-1-catalog prs-scores-and-run-options-1-strand-sex cn-intervals-1-catalog
dropped "the entry goes when its last case fails" "catalogs | catalogs -" false none callability-1-catalog "$sv"
dropped "the entry goes when its last case does not run" "catalogs | catalogs -" \
  false cn-intervals-1-catalog callability-1-catalog cn-intervals-1-catalog
dropped "the entry of one case goes after it" "pgs | -" false none prs-scores-and-run-options-1-strand-sex
dropped "E2E_DATA_KEEP=true keeps the entry after its last case" "catalogs | catalogs catalogs" \
  true none callability-1-catalog cn-intervals-1-catalog

# --- kill_tree: the parent stops before its children ------------------------
# A parent that starts its next command when its child dies (mfetch starts
# the source download when the mirror try ends) must not get to start it: a
# bash whose first sleep is killed would start a second one. Stopped
# children first, the second sleep ran on after kill_tree returned.
fn=$(sed -n '/^kill_tree() {/,/^}/p' "$RUN")
[ -n "$fn" ] || { echo "FAIL: no kill_tree function in e2e-run.sh"; exit 1; }
eval "$fn"
KT="${T}/kill-tree"
mkdir -p "$KT"
bash -c 'sleep 30 & first=$!; sleep 40 & wait "$first"; sleep 31 & echo $! > "$1/second"; wait' _ "$KT" & kp=$!
for _ in $(seq 50); do [ "$(pgrep -P "$kp" 2> /dev/null | wc -l)" -ge 2 ] && break; sleep 0.1; done
kill_tree "$kp"
wait "$kp" 2> /dev/null
sleep 1
if [ -s "${KT}/second" ] && kill -0 "$(cat "${KT}/second")" 2> /dev/null; then
  echo "FAIL: kill_tree let the parent start a new child after its first one was stopped"; failed=1
  kill "$(cat "${KT}/second")" 2> /dev/null
elif pgrep -P "$kp" > /dev/null 2>&1 || kill -0 "$kp" 2> /dev/null; then
  echo "FAIL: kill_tree left the parent or its child running"; failed=1
else echo "PASS: kill_tree stops the parent first, so it starts nothing after its child is stopped"; fi

# --- within: the watchdog finishes cleanup after stopping the job ------------
fn=$(sed -n '/^within() {/,/^}/p' "$RUN")
[ -n "$fn" ] || { echo "FAIL: no within function in e2e-run.sh"; exit 1; }
if (
  eval "$fn"
  owner=$BASHPID
  # shellcheck disable=SC2329 # called by within, which is loaded above
  kill_tree() {
    if [ "$BASHPID" = "$owner" ]; then
      : > "${KT}/watchdog-cancelled"
    fi
    kill -TERM "$1" 2> /dev/null || true
    if [ "$BASHPID" != "$owner" ]; then
      sleep 0.1
      : > "${KT}/cleanup-finished"
    fi
  }
  rc=0
  within 0 sleep 30 || rc=$?
  [ "$rc" = 124 ] && [ -f "${KT}/cleanup-finished" ] && [ ! -f "${KT}/watchdog-cancelled" ]
); then echo "PASS: within waits for the timeout cleanup to finish"
else echo "FAIL: within cancelled its watchdog before timeout cleanup finished"; failed=1; fi

# Use the real kill_tree to check a descendant whose arguments carry no cache path.
eval "$fn"
rc=0
# shellcheck disable=SC2016 # the inner Bash reads its own $! and $1
within 1 bash -c 'sleep 30 & echo "$!" > "$1"; wait' _ "${KT}/descendant.pid" || rc=$?
descendant=$(cat "${KT}/descendant.pid" 2> /dev/null)
if [[ ! "$descendant" =~ ^[1-9][0-9]*$ ]]; then
  echo "FAIL: the timed job did not record its descendant PID (exit ${rc})"; failed=1
else
  # SIGTERM can still be taking effect. A zombie has already stopped running.
  for _ in {1..20}; do
    if ! kill -0 "$descendant" 2> /dev/null; then state=gone; break; fi
    state=$(ps -o state= -p "$descendant" 2> /dev/null) || state=unknown
    if [[ "$state" == Z* ]]; then break; fi
    sleep 0.05
  done
  if [ "$rc" = 124 ] && [[ "$state" == gone || "$state" == Z* ]]; then
    echo "PASS: within returned 124 and the recorded descendant stopped"
  else
    echo "FAIL: timeout descendant ${descendant} (state ${state}, exit ${rc})"; failed=1
    if [[ "$state" != gone && "$state" != Z* ]]; then kill "$descendant" 2> /dev/null; fi
  fi
fi

# --- free-disk: a cleanup that fails is named in the summary -----------------
# The action's script, run as GitHub runs a composite bash step, with sudo,
# docker and df faked on PATH: sudo fails for the planted path, docker's prune
# fails in the second run. The control run, with nothing failing, must not
# name a failure.
FD="${T}/free-disk"
mkdir -p "${FD}/bin" "${FD}/ok" "${FD}/planted-fail"
awk '/^      run: \|/ {on = 1; next} on && /^        / {sub(/^        /, ""); print; next} on && NF {exit}' \
  "${REPO}/.github/actions/free-disk/action.yml" > "${FD}/run.sh"
grep -q 'failed' "${FD}/run.sh" || { echo "FAIL: could not read the free-disk script"; failed=1; }
cat > "${FD}/bin/sudo" <<'EOF'
#!/usr/bin/env bash
case "$*" in
  *planted-fail*) echo "rm: cannot remove: Permission denied" >&2; exit 1 ;;
  *"${FD_ROOT:?}"/*) exec "$@" ;;
  *) echo "fake sudo: refused, outside the test folder: $*" >&2; exit 9 ;;
esac
EOF
cat > "${FD}/bin/docker" <<'EOF'
#!/usr/bin/env bash
[ "${FAKE_PRUNE_FAILS:-false}" = true ] && exit 3
exit 0
EOF
cat > "${FD}/bin/df" <<'EOF'
#!/usr/bin/env bash
printf 'Avail\n10485760\n'
EOF
chmod +x "${FD}/bin/"*
freedisk() {  # freedisk PATHS [PRUNE_FAILS]: the summary the script wrote
  : > "${FD}/summary"
  FD_ROOT=$FD PATH="${FD}/bin:${PATH}" FREE_DISK_PATHS="$1" FAKE_PRUNE_FAILS="${2:-false}" GITHUB_STEP_SUMMARY="${FD}/summary" \
    bash --noprofile --norc -eo pipefail "${FD}/run.sh" > "${FD}/log" 2>&1
  echo "exit $?: $(cat "${FD}/summary")"
}
out=$(freedisk "${FD}/ok")
if [[ "$out" == "exit 0: Free disk:"* ]] && [[ "$out" != *failed* ]] && [ ! -e "${FD}/ok" ]; then
  echo "PASS: free-disk control: nothing failed, nothing named (${out})"
else echo "FAIL: free-disk control: ${out}"; failed=1; fi
mkdir -p "${FD}/ok"
out=$(freedisk "${FD}/ok ${FD}/planted-fail" true)
if [[ "$out" == "exit 0: "* ]] && [[ "$out" == *"cleanup failed"*"rm -rf ${FD}/planted-fail (exit 1)"* ]] \
   && [[ "$out" == *"docker image prune -a (exit 3)"* ]] && [[ "$out" != *"rm -rf ${FD}/ok "* ]]; then
  echo "PASS: free-disk names the planted failing rm and the failed prune, and still exits 0 (${out})"
else echo "FAIL: free-disk did not name the planted failures: ${out}"; failed=1; fi

# The network-block control: curl's error must name the closed proxy, in
# either wording curl uses, and an error that never reached the proxy must
# not pass for it (a host that is down, a name that does not resolve).
fn=$(sed -n '/^offline_blocked() {/,/^}/p' "$RUN")
[ -n "$fn" ] || { echo "FAIL: no offline_blocked function in e2e-run.sh"; exit 1; }
eval "$fn"
blocked() {
  local rc=0
  offline_blocked "$3" || rc=1
  if [ "$rc" = "$2" ]; then echo "PASS: $1"; else echo "FAIL: $1 (got ${rc}, want $2)"; failed=1; fi
}
blocked "the block: older curl wording" 0 "curl: (7) Failed to connect to 127.0.0.1 port 9 after 0 ms: Couldn't connect to server"
blocked "the block: newer curl wording (via the proxy)" 0 "curl: (7) Failed to connect to raw.githubusercontent.com port 443 via 127.0.0.1 after 0 ms: Could not connect to server"
blocked "not the block: the host refused, no proxy" 1 "curl: (7) Failed to connect to raw.githubusercontent.com port 443 after 12 ms: Connection refused"
blocked "not the block: the name did not resolve" 1 "curl: (6) Could not resolve host: raw.githubusercontent.com"
blocked "not the block: no error at all" 1 ""
exit "$failed"
