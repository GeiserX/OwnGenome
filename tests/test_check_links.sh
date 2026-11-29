#!/usr/bin/env bash
# scripts/ci/check-links.sh --self-test asks github.com for a page that
# exists (200) and one that does not (404). When github.com answers 5xx for a
# while, the self-test must try again, and if the host still answers 5xx it
# must fail with a message that names the outage. A 5xx is never a pass.
#
# A fake `curl` on PATH answers instead of the network: 503 for the first
# FAKE_CURL_5XX_CALLS requests of each URL, then the real answer (404 for the
# missing page, 200 otherwise, no answer for 192.0.2.1).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
export OG=${OG:-$REPO/bin/og}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/curl" <<'FAKE'
#!/usr/bin/env bash
url=${*: -1}
key=$(printf '%s' "$url" | tr -c 'A-Za-z0-9' _)
n=$(( $(cat "${FAKE_CURL_STATE}/${key}" 2>/dev/null || echo 0) + 1 ))
echo "$n" > "${FAKE_CURL_STATE}/${key}"
printf '%s\n' "$url" >> "${FAKE_CURL_STATE}/calls"
case "$url" in
  */slow-first) sleep 2; printf '000'; exit 28 ;;
  https://192.0.2.1/*) printf '000'; exit 28 ;;
esac
case "$url" in
  */literal/\$TOKEN) printf 404; exit 0 ;;
  */timeout-once)
    if [ "$n" -eq 1 ]; then printf '000'; exit 28; fi
    printf 200; exit 0 ;;
  */timeout-twice) printf '000'; exit 28 ;;
  */head-503)
    if [[ " $* " == *' -I '* ]]; then printf 503; else printf 206; fi
    exit 0 ;;
  */body-stalls)
    if [[ " $* " == *' -I '* ]]; then printf 405; exit 0; fi
    printf 200
    if [[ " $* " == *' --max-filesize 1 '* ]]; then exit 63; fi
    exit 28 ;;
  */body-times-out)
    if [[ " $* " == *' -I '* ]]; then printf 405; exit 0; fi
    if [[ " $* " == *' --max-time 1 '* ]]; then
      printf '200'; exit 28
    fi
    printf 200; exit 0 ;;
  */stream-cap|*/stream-error)
    if [[ " $* " == *' -I '* ]]; then printf 405; exit 0; fi
    if [[ "$url" == */stream-cap ]]; then
      printf '200\t%s\t1\tExceeded the maximum allowed file size (1) with 1 bytes' "$url"
    else
      printf '200\t%s\t1\tRecv failure: Connection reset by peer' "$url"
    fi
    exit 56 ;;
  */redirect-root)
    printf 200
    if [[ "$*" == *'%{url_effective}'* ]]; then printf '\t%s' 'https://redirected.test/?key=synthetic-query'; fi
    exit 0 ;;
  */redirect-deep)
    printf 200
    if [[ "$*" == *'%{url_effective}'* ]]; then printf '\t%s' 'https://redirected.test/files/replacement'; fi
    exit 0 ;;
  */persistent-503) printf 503; exit 0 ;;
  */outage) printf '%s' "${FAKE_OUTAGE_CODE:-502}"; exit 0 ;;
  */gone)
    if [[ " $* " == *' -I '* ]]; then printf 410; else printf 200; fi
    exit 0 ;;
esac
if [ "$n" -le "${FAKE_CURL_5XX_CALLS:-0}" ]; then printf '%s' "${FAKE_CURL_RETRY_CODE:-503}"; exit 0; fi
case "$url" in
  *no-such-file*) printf '404' ;;
  *) printf '200' ;;
esac
FAKE
chmod +x "${WORK}/bin/curl"

GOOD=https://github.com/GeiserX/OwnGenome/blob/main/LICENSE

# run_self_test NAME 5XX_CALLS: the self-test with the fake curl; sets RC and OUT
run_self_test() {
  local state="${WORK}/$1"
  mkdir -p "$state"
  RC=0
  OUT=$(PATH="${WORK}/bin:${PATH}" FAKE_CURL_STATE="$state" FAKE_CURL_5XX_CALLS="$2" FAKE_CURL_RETRY_CODE="${3:-503}" \
    LINKS_5XX_TRIES=3 LINKS_5XX_DELAY=0 bash "${REPO}/scripts/ci/check-links.sh" --self-test 2>&1) || RC=$?
  CALLS=$(grep -cxF "$GOOD" "${state}/calls" || true)
}

# Two 503 responses, then the real answer on the final attempt.
run_self_test flaky 2
if [ "$RC" -eq 0 ] && grep -qF 'SELF-TEST OK' <<<"$OUT"; then
  pass "503 then 200: the self-test passes"
else
  echo "$OUT"; fail "503 then 200: the self-test exited ${RC}"
fi
if [ "$CALLS" -ge 3 ]; then pass "the 200 URL was asked again after its 503 (${CALLS} requests)"
else fail "the 200 URL was not asked again after its 503 (${CALLS} requests)"; fi

run_self_test throttled 2 429
if [ "$RC" -eq 0 ] && [ "$CALLS" -eq 3 ]; then
  pass "429 then 200: the self-test passes after two retries"
else
  echo "$OUT"; fail "429 responses did not retry and recover"
fi

# 503 on every try: a failure that names the outage, after a bounded number of tries.
run_self_test down 1000
if [ "$RC" -ne 0 ]; then pass "a persistent 503 fails the self-test"; else fail "a persistent 503 passed the self-test"; fi
if grep -qE 'SELF-TEST FAIL: github\.com answered 503 .*after its allowed attempts.*outage at github\.com' <<<"$OUT"; then
  pass "the failure names the github.com outage"
else
  echo "$OUT"; fail "the failure does not name the github.com outage"
fi
if [ "$CALLS" -eq 3 ]; then pass "3 tries, one request per transient failure (${CALLS} requests)"
else fail "expected 3 requests of the 200 URL (one request per try), got ${CALLS}"; fi
if grep -qF 'SELF-TEST OK' <<<"$OUT"; then fail "a persistent 503 printed SELF-TEST OK"; fi

# The PR scope must run on a table-only commit. Test the workflow's own shell
# step and then run its --since check on the resulting checkout.
tree="$WORK/table-only"
mkdir -p "$tree/assets" "$tree/scripts/lib" "$tree/docs"
cat > "$tree/versions.env" <<'PINS'
TABLE_PUNCT="https://fixture.test/folder/../end."
TABLE_CHECKSUM="0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef"
PINS
printf '%s\n' 'TABLE_RELEASE=42' > "$tree/scripts/lib/common.sh"
printf '%s\n' 'fetch https://fixture.test/from-script' > "$tree/scripts/fetch.sh"
cat > "$tree/docs/install.md" <<'DOC'
~~~sh
fetch https://fixture.test/from-fence
~~~
DOC
cat <<'TABLE' | tr '|' '\t' > "$tree/assets/data-sources.tsv"
id|installers|steps|path|parts|url|check|value|bytes|licence|installed
ok|setup|1|files/ok||https://fixture.test/ok|||||-
TABLE
git -C "$tree" init -q
git -C "$tree" add assets scripts docs versions.env
git -C "$tree" -c user.name=link-check -c user.email=link-check@example.invalid commit -qm base
base=$(git -C "$tree" rev-parse HEAD)
cat <<'TABLE' | tr '|' '\t' >> "$tree/assets/data-sources.tsv"
punct|setup|1|files/punct||${TABLE_PUNCT}|sha256|$TABLE_CHECKSUM|||-
encoded|setup|1|files/encoded||https://fixture.test/no-such-file%20data|||||-
default|setup|1|files/default||${CHECK_LINKS_TEST_UNSET:-https://fixture.test/no-such-file-default}|||||-
release|setup|1|files/release||https://fixture.test/release${TABLE_RELEASE}/file|md5|https://fixture.test/release${TABLE_RELEASE}/MD5SUMS|||-
runtime|setup|1|files/runtime||https://fixture.test/runtime-%s|||||-
TABLE
git -C "$tree" add assets/data-sources.tsv
git -C "$tree" -c user.name=link-check -c user.email=link-check@example.invalid commit -qm add-table-links
scope=$(awk '
  /id: scope$/ { scope=1 }
  scope && /^        run: \|$/ { body=1; next }
  body && /^          / { print substr($0, 11); next }
  body { exit }
' "$REPO/.github/workflows/freshness.yml")
(
  cd "$tree"
  EVENT=pull_request BASE="$base" HEAD_SHA=HEAD RUNNER_TEMP="$WORK" GITHUB_OUTPUT="$WORK/scope" bash -euo pipefail -c "$scope"
) > "$WORK/gate"
if grep -qxF 'run=true' "$WORK/scope"; then pass "Freshness runs for a table-only PR"
else fail "Freshness skipped a table-only PR"; fi

checker="$REPO/scripts/ci/check-links.sh"
state="$WORK/table-curl"
mkdir "$state"
rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" bash "$checker" --since "$base" "$tree") || rc=$?
if [ "$rc" -eq 1 ] \
  && grep -qF '| 404 | https://fixture.test/no-such-file%20data | assets/data-sources.tsv:4 |' <<<"$out" \
  && grep -qF '| 404 | https://fixture.test/no-such-file-default | assets/data-sources.tsv:5 |' <<<"$out" \
  && grep -qxF 'https://fixture.test/folder/../end.' "$state/calls" \
  && grep -qxF 'https://fixture.test/release42/file' "$state/calls" \
  && grep -qxF 'https://fixture.test/release42/MD5SUMS' "$state/calls" \
  && grep -qF 'https://fixture.test/runtime-%s' <<<"$out" \
  && ! grep -qxF -e 'https://fixture.test/folder/../end' -e 'https://fixture.test/ok' "$state/calls"; then
  pass "table-only check preserves paths, expands settings and defaults, and reports unresolved templates"
else
  echo "$out"; fail "table-only check missed a URL or rewrote its path"
fi

if bash "$checker" --list "$tree" > "$WORK/source-types" \
  && grep -qF $'https://fixture.test/from-script\tscripts/fetch.sh:1' "$WORK/source-types" \
  && grep -qF $'https://fixture.test/from-fence\tdocs/install.md:2' "$WORK/source-types" \
  && grep -qF $'https://fixture.test/ok\tassets/data-sources.tsv:2' "$WORK/source-types"; then
  pass "inventory covers scripts, fenced docs and the source table"
else fail "inventory lost a URL source"; fi

# Compare every real table row and part against the installer CLI. Call that
# CLI directly so checker-specific assumptions about URL fields stay visible.
awk -F '\t' -v OFS='\t' '
  !/^#/ && $1 != "id" && NF > 1 { print $1, FNR, ($8 ~ /^@/ ? "url" : "url value"), $5 }
' "$REPO/assets/data-sources.tsv" | while IFS=$'\t' read -r id line fields parts; do
  parts_to_check=()
  for part in $parts; do
    case "$part" in
      *..*) while read -r n; do parts_to_check+=("$n"); done < <(seq "${part%..*}" "${part#*..}") ;;
      *) parts_to_check+=("$part") ;;
    esac
  done
  if [ "${#parts_to_check[@]}" -eq 0 ]; then parts_to_check=(""); fi
  for part in "${parts_to_check[@]}"; do
    for field in $fields; do
      args=(setup source "$id" "$field" --root "$REPO")
      if [ -n "$part" ]; then args+=(--part "$part"); fi
      value=$("$OG" "${args[@]}")
      case "$value" in
        http://*|https://*) printf '%s\tassets/data-sources.tsv:%s\n' "$value" "$line" ;;
      esac
    done
  done
done | LC_ALL=C sort -u > "$WORK/oracle"
bash "$checker" --list "$REPO" | awk -F '\t' '
  { count = split($2, loc, ", ")
    for (i = 1; i <= count; i++) if (loc[i] ~ /^assets\/data-sources[.]tsv:/) print $1 "\t" loc[i] }
' | LC_ALL=C sort -u > "$WORK/inventory"
if [ -s "$WORK/oracle" ] && diff -u "$WORK/oracle" "$WORK/inventory"; then
  pass "every source-table URL matches og setup source for its row and part"
else fail "the checker and setup disagree on the table URL inventory"; fi

printf '%s\n' 'fetch https://slow.test/slow-first' 'fetch https://slow.test/never-started' > "$tree/scripts/slow.sh"
state="$WORK/slow-curl"
mkdir "$state"
rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" LINKS_BATCH_TIMEOUT=2 LINKS_REQUEST_TIMEOUT=1 \
  bash "$checker" "$tree") || rc=$?
if [ "$rc" -eq 1 ] \
  && grep -qF '| timed out | https://slow.test/slow-first |' <<<"$out" \
  && grep -qF '| batch budget exhausted | https://slow.test/never-started |' <<<"$out" \
  && ! grep -qxF 'https://slow.test/never-started' "$state/calls"; then
  pass "request timeout and the shared deadline both report failed URLs"
else
  echo "$out"; fail "a timed-out request exceeded the budget or passed"
fi

# An unknown pin fails collection even when a healthy URL is present.
cat <<'TABLE' | tr '|' '\t' >> "$tree/assets/data-sources.tsv"
unknown|setup|1|files/unknown||${UNKNOWN_LINK_CHECK_PIN}|||||-
TABLE
if out=$(bash "$checker" --list "$tree" 2>&1); then
  fail "an unresolved table pin passed"
elif grep -qF 'assets/data-sources.tsv:8: cannot resolve url for unknown' <<<"$out"; then
  pass "an unresolved table URL names its field and row"
else
  echo "$out"; fail "an unresolved table URL lost its location"
fi


transport="$WORK/transport"
mkdir -p "$transport/assets"
printf '%s\n' 'TOKEN="substituted"' > "$transport/versions.env"
cat <<'TABLE' | tr '|' '\t' > "$transport/assets/data-sources.tsv"
id|installers|steps|path|parts|url|check|value|bytes|licence|installed
literal|setup|1|files/literal||https://transport.test/literal/$TOKEN|||||-
retry|setup|1|files/retry||https://transport.test/timeout-once|||||-
timeout|setup|1|files/timeout||https://transport.test/timeout-twice|||||-
fallback|setup|1|files/fallback||https://transport.test/head-503|||||-
headers|setup|1|files/headers||https://transport.test/body-stalls|||||-
gone|setup|1|files/gone||https://transport.test/gone|||||-
stalled|setup|1|files/stalled||https://transport.test/body-times-out|||||-
streamcap|setup|1|files/streamcap||https://transport.test/stream-cap|||||-
streamerror|setup|1|files/streamerror||https://transport.test/stream-error|||||-
homepage|setup|1|files/homepage||https://transport.test/redirect-root|||||-
moved|setup|1|files/moved||https://transport.test/redirect-deep|||||-
TABLE
state="$WORK/transport-curl"
mkdir "$state"
rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" LINKS_5XX_DELAY=0 LINKS_REQUEST_TIMEOUT=1 bash "$checker" "$transport") || rc=$?

# shellcheck disable=SC2016  # the literal dollar path is the control
if [ "$rc" -eq 1 ] \
  && grep -qF '| 404 | https://transport.test/literal/$TOKEN | assets/data-sources.tsv:2 |' <<<"$out" \
  && [ "$(grep -cxF 'https://transport.test/literal/$TOKEN' "$state/calls")" -eq 1 ] \
  && ! grep -qxF 'https://transport.test/literal/substituted' "$state/calls"; then
  pass "literal dollar path returns its own 404 on the first request"
else fail "a literal dollar path was changed or retried"; fi

if [ "$(grep -cxF 'https://transport.test/timeout-once' "$state/calls")" -eq 2 ] \
  && ! grep -Fq 'https://transport.test/timeout-once' <<<"$out" \
  && [ "$(grep -cxF 'https://transport.test/timeout-twice' "$state/calls")" -eq 2 ] \
  && grep -qF '| timed out | https://transport.test/timeout-twice |' <<<"$out"; then
  pass "one timeout retries, and a second timeout still fails"
else fail "the timeout retry did not recover or report the final timeout"; fi

if [ "$(grep -cxF 'https://transport.test/head-503' "$state/calls")" -eq 2 ] \
  && ! grep -Fq 'https://transport.test/head-503' <<<"$out"; then
  pass "HEAD 503 recovers through a Range GET"
else fail "HEAD 503 blocked the working Range GET"; fi

if [ "$(grep -cxF 'https://transport.test/body-stalls' "$state/calls")" -eq 2 ] \
  && ! grep -Fq 'https://transport.test/body-stalls' <<<"$out" \
  && grep -qF '| 410 | https://transport.test/gone |' <<<"$out" \
  && [ "$(grep -cxF 'https://transport.test/gone' "$state/calls")" -eq 1 ]; then
  pass "a capped body preserves HTTP 200, and a 410 fails on its first response"
else fail "the body hid an HTTP status or a 410 was retried"; fi
if [ "$(grep -cxF 'https://transport.test/body-times-out' "$state/calls")" -eq 3 ] \
  && grep -qF '| timed out | https://transport.test/body-times-out |' <<<"$out"; then
  pass "a GET with 200 headers still times out and obeys the one-second request limit"
else fail "a stalled GET was passed or did not use the request limit"; fi
if grep -qF '| homepage redirect to https://redirected.test/ | https://transport.test/redirect-root |' <<<"$out" \
  && ! grep -qF 'synthetic-query' <<<"$out" \
  && ! grep -qF 'https://transport.test/redirect-deep' <<<"$out"; then
  pass "a final homepage is broken and a final resource passes"
else fail "a homepage redirect passed or the deeper redirect failed"; fi
if ! grep -qF 'https://transport.test/stream-cap' <<<"$out" \
  && grep -qF '| no answer | https://transport.test/stream-error |' <<<"$out"; then
  pass "a streaming byte cap passes and a connection reset still fails"
else fail "the streaming cap and an ordinary receive error were not distinguished"; fi
if [ "$FAILS" -gt 0 ]; then echo "$out"; fi


outage_tree="$WORK/outage-tree"
mkdir -p "$outage_tree/scripts"
printf '%s\n' 'fetch https://transport.test/outage' > "$outage_tree/scripts/one.sh"
allowlist="$WORK/outages.tsv"
state="$WORK/outage-curl"
mkdir "$state"
printf '2099-01-01\t502\thttps://transport.test/outage\tfixture outage\n' > "$allowlist"
rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" LINKS_OUTAGES_FILE="$allowlist" LINKS_5XX_DELAY=0 \
  bash "$checker" "$outage_tree") || rc=$?
if [ "$rc" -eq 0 ] \
  && [ "$(grep -cxF 'https://transport.test/outage' "$state/calls")" -eq 3 ] \
  && grep -qF 'HTTP 502 https://transport.test/outage (scripts/one.sh:1)' <<<"$out"; then
  pass "an active exact-status exception still probes and reports the outage"
else echo "$out"; fail "an active exception hid the outage or stopped probing"; fi

rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" FAKE_OUTAGE_CODE=404 LINKS_OUTAGES_FILE="$allowlist" \
  bash "$checker" "$outage_tree") || rc=$?
if [ "$rc" -eq 1 ] && grep -qF '| 404 | https://transport.test/outage |' <<<"$out"; then
  pass "the 502 exception cannot hide a 404"
else echo "$out"; fail "an exception matched a different HTTP status"; fi


# A recovered exception is an actionable note. It must not fail the check.
rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" FAKE_OUTAGE_CODE=200 LINKS_OUTAGES_FILE="$allowlist" \
  bash "$checker" "$outage_tree") || rc=$?
if [ "$rc" -eq 0 ] && grep -qF 'Exception no longer needed, remove it.' <<<"$out"; then
  pass "a recovered URL reports its unnecessary exception and passes"
else echo "$out"; fail "a recovered URL did not report its unnecessary exception"; fi

printf '2000-01-01\t502\thttps://transport.test/outage\tfixture outage\n' > "$allowlist"
rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" FAKE_OUTAGE_CODE=200 LINKS_OUTAGES_FILE="$allowlist" \
  bash "$checker" "$outage_tree" 2>&1) || rc=$?
if [ "$rc" -eq 1 ] && grep -qF 'outage exception expired on 2000-01-01 UTC' <<<"$out" \
  && grep -qFx '1 of 1 answered successfully.' <<<"$out" \
  && ! grep -qF 'Exception no longer needed' <<<"$out"; then
  pass "an expired exception fails even after the URL recovers"
else echo "$out"; fail "an expired exception passed"; fi


rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" FAKE_OUTAGE_CODE=502 LINKS_OUTAGES_FILE="$allowlist" \
  LINKS_5XX_DELAY=0 bash "$checker" "$outage_tree") || rc=$?
if [ "$rc" -eq 1 ] && grep -qF 'outage exception expired on 2000-01-01 UTC' <<<"$out" \
  && grep -qF '| 502 | https://transport.test/outage |' <<<"$out" \
  && ! grep -qF 'Temporary upstream outages' <<<"$out"; then
  pass "an expired exception cannot suppress its formerly allowed status"
else echo "$out"; fail "an expired exception still matched a probe"; fi

# Exercise the actual scheduled-report shell blocks with an expired entry.
# The two unrelated checks and issue writer have local stand-ins.
monthly="$WORK/monthly"
mkdir -p "$monthly/rust/target/release" "$monthly/scripts/ci" "$monthly/out"
cat > "$monthly/scripts/links.sh" <<'SOURCES'
fetch https://transport.test/no-such-file
fetch https://transport.test/gone
fetch https://transport.test/persistent-503
fetch https://transport.test/outage
SOURCES
monthly_state="$WORK/monthly-curl"
mkdir "$monthly_state"
ln -s "$checker" "$monthly/scripts/ci/check-links.sh"
cat > "$monthly/rust/target/release/og" <<'MOCK'
#!/usr/bin/env bash
case "$3" in
  --out) printf 'PIN REPORT\n' > "$4" ;;
  --update-issue) cp "$4" "$RUNNER_TEMP/issue.md" ;;
  *) exit 2 ;;
esac
MOCK
printf '#!/usr/bin/env bash\nprintf "PGS REPORT\\n"\n' > "$monthly/scripts/ci/check-pgs-labels.sh"
chmod +x "$monthly/rust/target/release/og" "$monthly/scripts/ci/check-pgs-labels.sh"
workflow="$REPO/.github/workflows/freshness.yml"
workflow_run() {
  awk -v marker="$1" '
    index($0, marker) { step=1 }
    step && /^        run: \|$/ { body=1; next }
    body && /^          / { print substr($0, 11); next }
    body { exit }
  ' "$workflow"
}
reports=$(workflow_run 'id: checks')
fail_check=$(workflow_run 'name: Fail when a check needs attention')
issue_write=$(awk '
  /name: Create or edit the one freshness issue/ { step=1 }
  step && /^        run: / {
    sub(/^        run: /, "")
    sub(/ --repo .*/, " --repo fixture/example")
    print
    exit
  }
' "$workflow")
if (
  cd "$monthly"
  export RUNNER_TEMP="$monthly/out" GITHUB_STEP_SUMMARY="$monthly/summary" GITHUB_OUTPUT="$monthly/status"
  export RUN_URL=https://fixture.test/scheduled-run LINKS_OUTAGES_FILE="$allowlist"
  PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$monthly_state" FAKE_OUTAGE_CODE=200 LINKS_5XX_DELAY=0 \
    bash -euo pipefail -c "$reports" || exit 1
  grep -qxF 'rc=1' "$GITHUB_OUTPUT" || exit 1
  grep -qF 'PIN REPORT' "$GITHUB_STEP_SUMMARY" || exit 1
  grep -qF 'outage exception expired on 2000-01-01 UTC' "$GITHUB_STEP_SUMMARY" || exit 1
  grep -qF '| 404 | https://transport.test/no-such-file | scripts/links.sh:1 |' "$GITHUB_STEP_SUMMARY" || exit 1
  grep -qF '| 410 | https://transport.test/gone | scripts/links.sh:2 |' "$GITHUB_STEP_SUMMARY" || exit 1
  grep -qF '| 503 | https://transport.test/persistent-503 | scripts/links.sh:3 |' "$GITHUB_STEP_SUMMARY" || exit 1
  grep -qxF '1 of 4 answered successfully.' "$GITHUB_STEP_SUMMARY" || exit 1
  grep -qxF 'https://transport.test/outage' "$monthly_state/calls" || exit 1
  grep -qF 'PGS REPORT' "$GITHUB_STEP_SUMMARY" || exit 1
  bash -euo pipefail -c "$issue_write" || exit 1
  cmp -s "$GITHUB_STEP_SUMMARY" "$RUNNER_TEMP/issue.md" || exit 1
  rc=0
  bash -euo pipefail -c "$fail_check" >/dev/null || rc=$?
  [ "$rc" -eq 1 ]
) && awk '
  /^  report:$/ { in_report=1; next }
  in_report && /^  [a-zA-Z-]+:/ { exit }
  in_report && /self-tests/ { bad=1 }
  END { exit (!in_report || bad) }
' "$workflow"; then
  pass "the scheduled job publishes all link failures and the expired URL before failing"
else fail "an expired exception blocked or disappeared from the scheduled report"; fi

rc=0
out=$(PATH="$WORK/bin:$PATH" FAKE_CURL_STATE="$state" FAKE_OUTAGE_CODE=200 LINKS_OUTAGES_FILE="$allowlist" \
  bash "$checker" --self-test 2>&1) || rc=$?
if [ "$rc" -eq 0 ] && grep -Fq 'SELF-TEST OK' <<<"$out"; then
  pass "the smoke test uses a fixture outage list"
else echo "$out"; fail "the smoke test picked up the expired production exception"; fi


# A failed result sort must fail the check without reporting any probe totals.
mkdir "$WORK/failing-sort" "$WORK/sort-curl"
: > "$WORK/no-outages"
real_sort=$(command -v sort)
cat > "$WORK/failing-sort/sort" <<'SORT'
#!/usr/bin/env bash
case "${*: -1}" in */codes) exit 2 ;; esac
exec "$REAL_SORT" "$@"
SORT
chmod +x "$WORK/failing-sort/sort"
rc=0
out=$(PATH="$WORK/failing-sort:$WORK/bin:$PATH" REAL_SORT="$real_sort" \
  FAKE_CURL_STATE="$WORK/sort-curl" FAKE_OUTAGE_CODE=200 LINKS_5XX_DELAY=0 \
  LINKS_OUTAGES_FILE="$WORK/no-outages" bash "$checker" "$monthly" 2>&1) || rc=$?
if [ "$rc" -eq 1 ] && grep -qF 'could not sort results' <<<"$out" \
  && [ "$(wc -l < "$WORK/sort-curl/calls")" -eq 6 ] \
  && ! grep -Eq 'answered successfully|\| (404|410|503) \|' <<<"$out"; then
  pass "a failed result sort fails the check without printing partial results"
else echo "$out"; fail "a failed result sort passed or printed probe results"; fi


# Inject failures at the count and scan boundaries. Each fault would omit the
# broken URL if the checker used the remaining output.
scan_tree="$WORK/scan-tree"
mkdir -p "$scan_tree/scripts" "$scan_tree/docs" "$WORK/scan-bin" "$WORK/scan-curl"
git -C "$scan_tree" init -q
git -C "$scan_tree" -c user.name=link-check -c user.email=link-check@example.invalid commit -qm base --allow-empty
printf '%s\n' 'fetch https://fixture.test/no-such-file' > "$scan_tree/scripts/a-broken.sh"
printf '%s\n' 'fetch https://fixture.test/script-ok' > "$scan_tree/scripts/b-good.sh"
printf '%s\n' '~~~sh' 'fetch https://fixture.test/docs-ok' '~~~' > "$scan_tree/docs/good.md"
real_awk=$(command -v awk)
real_grep=$(command -v grep)
real_wc=$(command -v wc)
cat > "$WORK/scan-bin/sort" <<'SORT'
#!/usr/bin/env bash
if [ "$SOURCE_FAULT" = sort ] && [ "$#" -eq 0 ]; then
  input=$(cat) || exit 2
  if [[ "$input" == *'/scripts/a-broken.sh'* ]]; then exit 2; fi
  exec "$REAL_SORT" <<<"$input"
fi
exec "$REAL_SORT" "$@"
SORT
cat > "$WORK/scan-bin/awk" <<'AWK'
#!/usr/bin/env bash
case "$SOURCE_FAULT:${*: -1}" in awk:*/scripts/a-broken.sh) exit 2 ;; esac
exec "$REAL_AWK" "$@"
AWK
cat > "$WORK/scan-bin/grep" <<'GREP'
#!/usr/bin/env bash
case "$SOURCE_FAULT:$1:${*: -1}" in count:-c:*/check|grep:-oE:*) exit 2 ;; esac
exec "$REAL_GREP" "$@"
GREP
cat > "$WORK/scan-bin/wc" <<'WC'
#!/usr/bin/env bash
if [ "$SOURCE_FAULT" = count ] && [ "$1" = -l ]; then exit 2; fi
exec "$REAL_WC" "$@"
WC
chmod +x "$WORK/scan-bin/"*
for fault in count sort awk grep; do
  : > "$WORK/scan-curl/calls"
  args=("$scan_tree")
  diagnostic='could not scan sources'
  if [ "$fault" = count ]; then
    args=(--since HEAD "$scan_tree")
    diagnostic='could not count URLs'
  fi
  rc=0
  out=$(PATH="$WORK/scan-bin:$WORK/bin:$PATH" SOURCE_FAULT="$fault" \
    REAL_SORT="$real_sort" REAL_AWK="$real_awk" REAL_GREP="$real_grep" REAL_WC="$real_wc" \
    FAKE_CURL_STATE="$WORK/scan-curl" LINKS_OUTAGES_FILE="$WORK/no-outages" \
    bash "$checker" "${args[@]}" 2>&1) || rc=$?
  if [ "$rc" -ne 0 ] && grep -qF "$diagnostic" <<<"$out" && [ ! -s "$WORK/scan-curl/calls" ] \
    && ! grep -qF 'No new or changed download URL' <<<"$out"; then
    pass "the $fault fault fails before probing"
  else echo "$out"; fail "the $fault fault was discarded"; fi
done

[ "$FAILS" -eq 0 ]
