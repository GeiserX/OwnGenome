#!/usr/bin/env bash
# The HG002 benchmark scripts' own guards, with no network, Docker or data.
#   hg002-accuracy.sh score refuses an empty or relative EVIDENCE_DIR before
#   it creates anything, and its provenance record fails, rather than writing
#   an empty field, when a checksum cannot be read.
#   hg002_fetch bounds a stalled transfer (as og's fetch does) and tries again.
#   hg002-release-evidence.sh scores a row that misses every call as 0, so the
#   floors reject it by name, and still refuses a row with no denominator;
#   measure refuses a WORK_DIR that would split the samplesheet CSV.
#   hg002-runner-resources.sh marks its report incomplete when the sampler
#   stops early, and keeps the benchmark's exit status.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
CI="${REPO}/scripts/ci"
T=$(mktemp -d)
REL="og-test-relative-evidence-$$"
trap 'rm -rf "$T" "${REPO:?}/${REL}"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# A curl that never reaches the network.
mkdir -p "${T}/nonet"
printf '#!/usr/bin/env bash\nexit 22\n' > "${T}/nonet/curl"
chmod +x "${T}/nonet/curl"

# --- hg002-accuracy.sh score: EVIDENCE_DIR -----------------------------------
mkdir -p "${T}/data"
for evidence in "" "$REL"; do
  rc=0
  err=$(PATH="${T}/nonet:${PATH}" FETCH_TRIES=1 bash "${CI}/hg002-accuracy.sh" score "${T}/data" "$evidence" 2>&1 >/dev/null) || rc=$?
  if [ "$rc" = 2 ] && grep -qF 'EVIDENCE_DIR must be an absolute path' <<< "$err"; then
    ok "score refuses EVIDENCE_DIR '${evidence}'"
  else
    bad "score with EVIDENCE_DIR '${evidence}' (exit ${rc}): ${err}"
  fi
done
if [ ! -e "${REPO}/${REL}" ]; then ok "a refused relative EVIDENCE_DIR creates nothing"; else bad "a relative EVIDENCE_DIR created ${REPO}/${REL}"; fi

# --- hg002-accuracy.sh: provenance with an unreadable checksum ----------------
# The two functions, as the script defines them.
awk '
  /^(sha|provenance)\(\) \{/ { on = 1 }
  on { print }
  on && (/^\}/ || /; \}$/) { on = 0 }
' "${CI}/hg002-accuracy.sh" > "${T}/provenance.sh"
if grep -q '^provenance() {' "${T}/provenance.sh" && grep -q '^sha() {' "${T}/provenance.sh"; then
  ok "sha and provenance found in hg002-accuracy.sh"
else
  bad "sha or provenance not found in hg002-accuracy.sh"
fi
E="${T}/evidence"
mkdir -p "${E}/input"
for f in difficult.bed.gz outside.bed.gz tandem.bed.gz truth.vcf.gz confident.bed; do echo "$f" > "${E}/input/${f}"; done
echo summary > "${E}/v421.extended.csv"
echo query > "${T}/query.vcf.gz"
prov() {
  # shellcheck disable=SC2034 # read by the sourced provenance
  (set -euo pipefail
   evidence=$E difficult=difficult.bed.gz outside=outside.bed.gz tandem=tandem.bed.gz
   reference_sha=$(printf '%064d' 0)
   # shellcheck source=/dev/null
   source "${T}/provenance.sh"
   provenance 'GIAB v4.2.1 small' v421.extended.csv truth.vcf.gz confident.bed "$1")
}
rc=0
prov "${T}/query.vcf.gz" 2> "${T}/err" || rc=$?
record="${E}/v421.extended.csv.provenance.json"
if [ "$rc" = 0 ] && jq -e '[.query_sha256, .summary_sha256, .truth_vcf_sha256, .confident_bed_sha256, .difficult_sha256]
    | all(test("^[0-9a-f]{64}$"))' "$record" > /dev/null; then
  ok "provenance records every digest of readable inputs"
else
  bad "provenance of readable inputs (exit ${rc}): $(cat "${T}/err")"
fi
rm -f "$record"
rc=0
prov "${T}/missing.vcf.gz" 2> "${T}/err" || rc=$?
if [ "$rc" != 0 ] && [ ! -e "$record" ]; then
  ok "provenance fails and writes no record when the query checksum cannot be read"
else
  bad "provenance with an unreadable query (exit ${rc}) wrote: $(cat "$record" 2>/dev/null)"
fi

# --- hg002_fetch: a stalled transfer is bounded and tried again ---------------
mkdir -p "${T}/stall"
cat > "${T}/stall/curl" <<'EOF'
#!/usr/bin/env bash
# Logs its arguments. The first call times out as a stalled curl would; the
# second writes the file.
printf '%s\n' "$*" >> "${CURL_LOG:?}"
if [ "$(wc -l < "$CURL_LOG")" -lt 2 ]; then exit 28; fi
while [ $# -gt 0 ]; do [ "$1" = --output ] && out=$2; shift; done
echo data > "$out"
EOF
chmod +x "${T}/stall/curl"
fetch() {
  # shellcheck disable=SC2030 # the stub curl is meant for this subshell only
  (export PATH="${T}/stall:${PATH}" CURL_LOG="${T}/curl.log"
   # shellcheck source=../scripts/ci/hg002-download.sh
   source "${CI}/hg002-download.sh"
   hg002_fetch https://x.test/file "${T}/file.partial")
}
rc=0
FETCH_TRIES=2 FETCH_WAIT=0 fetch 2> "${T}/err" || rc=$?
calls=$(wc -l < "${T}/curl.log" | tr -d ' ')
bounded=$(grep -c -- '--connect-timeout 30 --speed-limit 1024 --speed-time 120 ' "${T}/curl.log")
if [ "$rc" = 0 ] && [ "$calls" = 2 ] && [ "$bounded" = 2 ] && [ -s "${T}/file.partial" ]; then
  ok "hg002_fetch bounds each attempt (1 KB/s for 120 s) and tries again after a stall"
else
  bad "hg002_fetch (exit ${rc}, ${calls} calls, ${bounded} bounded): $(cat "${T}/curl.log" "${T}/err")"
fi
rm -f "${T}/curl.log" "${T}/file.partial"
FETCH_TRIES=1 FETCH_STALL=5 fetch 2> /dev/null
if grep -q -- '--speed-time 5 ' "${T}/curl.log"; then ok "FETCH_STALL sets the stall time"; else bad "FETCH_STALL=5: $(cat "${T}/curl.log")"; fi
rm -f "${T}/curl.log"
rc=0
FETCH_STALL=soon fetch 2> "${T}/err" || rc=$?
if [ "$rc" != 0 ] && [ ! -e "${T}/curl.log" ] && grep -qF 'FETCH_STALL must be' "${T}/err"; then
  ok "a FETCH_STALL that is not a number fails before any download"
else
  bad "FETCH_STALL=soon (exit ${rc}): $(cat "${T}/err")"
fi

# --- hg002-release-evidence.sh scores: zero scores ----------------------------
# summary ROW...: a hap.py summary.csv with the SNP and INDEL PASS rows given
# as TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK.
summary() {
  echo 'Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK'
  echo "SNP,PASS,$1"
  echo "INDEL,PASS,$2"
}
summary 0,100,10,10,0 0,100,10,10,0 > "${T}/miss.csv"
rc=0
out=$(bash "${CI}/hg002-release-evidence.sh" scores "${T}/miss.csv" 2> "${T}/err") || rc=$?
if [ "$rc" = 1 ] && grep -qF 'SNP precision 0.000000000 is below the chr20 floor' "${T}/err" &&
   grep -qF 'INDEL recall 0.000000000 is below the chr20 floor' "${T}/err" &&
   grep -qF "$(printf 'chr20\tSNP\t0\t0\t100\t10\t0.000000000\t0.000000000\t0.000000000')" <<< "$out"; then
  ok "a row that misses every call scores 0 and the floors reject it by name"
else
  bad "all-miss summary (exit ${rc}): ${out} $(cat "${T}/err")"
fi
summary 0,100,0,0,0 0,100,0,0,0 > "${T}/nocalls.csv"
rc=0
bash "${CI}/hg002-release-evidence.sh" scores "${T}/nocalls.csv" > /dev/null 2> "${T}/err" || rc=$?
if [ "$rc" = 1 ] && ! grep -qF 'below the chr20 floor' "${T}/err" && grep -qF 'failed the chr20 accuracy check' "${T}/err"; then
  ok "a row with no assessed query calls has no score and is refused"
else
  bad "no-calls summary (exit ${rc}): $(cat "${T}/err")"
fi

# --- hg002-release-evidence.sh measure: the samplesheet path ------------------
for work in "${T}/hg002,trial" "${T}/hg002\"trial"; do
  rc=0
  # shellcheck disable=SC2031 # the PATH of the fetch subshell is not wanted here
  PATH="${T}/nonet:${PATH}" FETCH_TRIES=1 bash "${CI}/hg002-release-evidence.sh" measure "$work" "${T}/evidence-measure" > /dev/null 2> "${T}/err" || rc=$?
  if [ "$rc" = 1 ] && grep -qF 'WORK_DIR must not hold a comma, a double quote or a line break' "${T}/err" && [ ! -e "$work" ]; then
    ok "measure refuses WORK_DIR ${work##*/} before it creates anything"
  else
    bad "measure with WORK_DIR ${work##*/} (exit ${rc}): $(tail -3 "${T}/err")"
  fi
  rm -rf "$work" "${T}/evidence-measure"
done

# --- hg002-runner-resources.sh: a sampler that stops early --------------------
# The script with its two Linux-only paths pointed at test doubles.
R="${T}/resources.sh"
# shellcheck disable=SC2016 # the replacement is script text, not shell to expand
sed -e "s#/proc/meminfo#\"\$OG_TEST_MEMINFO\"#" -e 's#/usr/bin/time -v -o "\$report/time.txt"#env#' \
  "${CI}/hg002-runner-resources.sh" > "$R"
# shellcheck disable=SC2016 # script text, not shell to expand
if grep -qF '"$OG_TEST_MEMINFO"' "$R" && ! grep -qF /usr/bin/time "$R"; then
  ok "the resource script's meminfo and time paths were replaced"
else
  bad "the resource script no longer reads /proc/meminfo or runs /usr/bin/time as this test expects"
fi
mkdir -p "${T}/rbin"
printf 'MemTotal: 1000 kB\nMemAvailable: 400 kB\n' > "${T}/meminfo"
printf '#!/usr/bin/env bash\necho /docker-root\n' > "${T}/rbin/docker"
printf '#!/usr/bin/env bash\nexec "$@"\n' > "${T}/rbin/sudo"
# df: call FAIL_AT fails, as a df that cannot read its filesystem once.
cat > "${T}/rbin/df" <<'EOF'
#!/usr/bin/env bash
echo x >> "${DF_COUNT:?}"
if [ "$(wc -l < "$DF_COUNT")" -eq "${FAIL_AT:-0}" ]; then exit 1; fi
printf 'Filesystem 1024-blocks Used Available Capacity Mounted\n/dev/x 100 50 1000 50%% /\n'
EOF
chmod +x "${T}/rbin/"*
# resources FAIL_AT COMMAND...: run the script; sets rc and the report rows.
resources() {
  local fail_at=$1
  shift
  rm -rf "${T}/report" "${T}/df.count"
  : > "${T}/summary.md"
  rc=0
  # shellcheck disable=SC2031 # the PATH of the fetch subshell is not wanted here
  PATH="${T}/rbin:${PATH}" OG_TEST_MEMINFO="${T}/meminfo" DF_COUNT="${T}/df.count" FAIL_AT=$fail_at \
    RUNNER_TEMP="$T" GITHUB_STEP_SUMMARY="${T}/summary.md" bash "$R" "${T}/report" "$@" > "${T}/out" 2>&1 || rc=$?
  sampling=$(awk -F '\t' '$1 == "resource_sampling" {print $2}' "${T}/report/resources.tsv" 2>/dev/null)
}
resources 0 sleep 1
if [ "$rc" = 0 ] && [ "$sampling" = complete ]; then ok "a run whose sampler lasts is reported complete"; else bad "normal run: exit ${rc}, sampling '${sampling}': $(cat "${T}/out")"; fi
# Calls 1 and 2 are the first sample; call 3 is the sampler's first, at 2 s.
resources 3 sleep 4
if [ "$rc" = 0 ] && [ "$sampling" = incomplete ] && grep -qF '::warning::The resource sampler stopped' "${T}/out"; then
  ok "a sampler that stops early marks the report incomplete"
else
  bad "early sampler exit: exit ${rc}, sampling '${sampling}': $(cat "${T}/out")"
fi
resources 3 bash -c 'sleep 4; exit 7'
if [ "$rc" = 7 ] && [ "$sampling" = incomplete ]; then ok "the benchmark's exit status survives an early sampler exit"; else bad "early sampler exit with a failing benchmark: exit ${rc}, sampling '${sampling}'"; fi

# A sampler that exits 1 only when cleanup TERMs it: kill finds a live process
# and returns 0, so wait's status (1, not 0 or 143) must mark the report
# incomplete. The stub stays alive until TERM, and the benchmark ends only once
# the stub has set its trap: a TERM before that would kill it with 143, which
# reads as a normal end.
RZ="${T}/resources-zombie.sh"
# shellcheck disable=SC2016 # the replacement is script text, not shell to expand
sed -e 's/(while sleep 2; do sample_resources >> "\$sample" || exit 1; done)/(trap "exit 1" TERM; : > "$report\/trap-set"; while :; do sleep 1; done)/' \
    -e 's/^env "\$@"$/for _ in {1..300}; do [ ! -e "$report\/trap-set" ] || break; sleep 0.1; done/' "$R" > "$RZ"
rm -rf "${T}/report" "${T}/df.count"
: > "${T}/summary.md"
rc=0
# shellcheck disable=SC2031 # the PATH of the fetch subshell is not wanted here
PATH="${T}/rbin:${PATH}" OG_TEST_MEMINFO="${T}/meminfo" DF_COUNT="${T}/df.count" FAIL_AT=0 \
  RUNNER_TEMP="$T" GITHUB_STEP_SUMMARY="${T}/summary.md" bash "$RZ" "${T}/report" true > "${T}/out" 2>&1 || rc=$?
sampling=$(awk -F '\t' '$1 == "resource_sampling" {print $2}' "${T}/report/resources.tsv" 2>/dev/null)
if [ "$rc" = 0 ] && [ "$sampling" = incomplete ] && grep -qF '::warning::The resource sampler stopped' "${T}/out"; then
  ok "a zombie sampler that exited 1 is reported incomplete"
else
  bad "zombie sampler exit 1: exit ${rc}, sampling '${sampling}': $(cat "${T}/out")"
fi

if [ "$fails" -gt 0 ]; then echo "${fails} check(s) failed"; exit 1; fi
echo "All HG002 script checks passed"
