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
if grep -qE 'SELF-TEST FAIL: github\.com answered 503 .*on all 3 tries.*outage at github\.com' <<<"$OUT"; then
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

[ "$FAILS" -eq 0 ]
