#!/usr/bin/env bash
# Every outside download of the smoke and fixture paths retries a transient
# error, so one 503 from GitHub or EBI does not fail a smoke row or a fixture
# download and restart a 2-hour run.
#
# The paths: tests/smoke/ (its scripts and commands.tsv), the .sh files of
# tests/fixtures/, scripts/ci/ and scripts/ci/lib/, and the e2e, guard and
# container-test workflows. In them, each call of curl, wget,
# `gh release download` and `git clone` must retry: curl with --retry, wget
# with --tries, or any of them as the command `retry` runs
# (tests/smoke/retry.sh). A call is found wherever it stands on its line,
# after &&, ;, | or $( too, and a line continued with \ is one line. A
# download a loop of its own retries, or a call that is no download, carries a
# `download-retry: <why>` comment on its line or in the comment block right
# above it.
#
# The planted control: a file with calls that lack a retry, first on their
# line and after another command, with the URL first or an option first, and
# calls that have one; the check must
# name exactly the first kind. Then retry itself: a command that fails twice
# succeeds on its third try, and one that always fails stops after
# RETRY_TRIES tries with its exit status non-zero.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# shellcheck disable=SC2016  # awk's own $0
SCAN='
function check(L, start,   rest, off, p, tok, name, before, pre, seg, i, cut, good) {
  rest = L; off = 0
  while (match(rest, /(curl|wget)[[:space:]]+([-"$\047]|[a-z]+:\/\/)|gh[[:space:]]+release[[:space:]]+download|git[[:space:]]+clone/)) {
    p = RSTART; tok = substr(rest, p, RLENGTH)
    before = substr(L, 1, off + p - 1)
    seg = substr(L, off + p)
    off += p + RLENGTH - 1; rest = substr(rest, p + RLENGTH)
    # Part of a longer word or a path (--with-curl, x/curl): not a call.
    if (before ~ /[A-Za-z0-9_.\/-]$/) continue
    # The call ends at the next command: |, ; or &&.
    cut = 0
    for (i = 1; i <= 3; i++) {
      p = index(substr(seg, 2), i == 1 ? "|" : i == 2 ? ";" : "&&")
      if (p && (!cut || p < cut)) cut = p
    }
    if (cut) seg = substr(seg, 1, cut)
    # The command it belongs to starts after the last |, ;, &&, $(, ( or {.
    pre = before
    while (match(pre, /\||;|&&|\$\(|\(|\{|`/)) pre = substr(pre, RSTART + RLENGTH)
    name = tok; if (name ~ /^(curl|wget)/) sub(/[[:space:]].*$/, "", name)
    good = (pre ~ /(^|[^A-Za-z0-9_])retry[[:space:]]/)
    if (name == "curl" && seg ~ /--retry[[:space:]=]/) good = 1
    if (name == "wget" && seg ~ /--tries/) good = 1
    if (!good) printf "%s:%d: %s without a retry: %s\n", FILENAME, start, name, substr(seg, 1, 100)
  }
}
FNR == 1 { buf = ""; above = 0 }
{
  line = $0
  if (buf == "" && line ~ /^[[:space:]]*#/) { if (line ~ /download-retry:/) above = 1; next }
  if (buf == "") { start = FNR; mark = above; above = 0 }
  if (line ~ /download-retry:/) mark = 1
  if (line ~ /\\$/) { buf = buf substr(line, 1, length(line) - 1) " "; next }
  L = buf line; buf = ""
  if (mark) next
  sub(/[[:space:]]#[[:space:]].*$/, "", L)
  check(L, start)
}'
# scan FILE...: one line per call without a retry.
scan() { awk "$SCAN" "$@"; }

# --- the planted control ----------------------------------------------------------
P="${T}/planted.sh"
cat > "$P" <<'EOF'
curl -fsSL -o a https://x.test/a
x=$(date) && curl -fsSL -o b https://x.test/b
v=1; wget -q -O c https://x.test/c
gh release download v1 -R o/r -p d
cd w && git clone -q https://x.test/e.git e
curl -fsSL \
  -o f https://x.test/f
curl -fsSL --retry 5 -o k https://x.test/k | wget -q -O l https://x.test/l
curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 -o g https://x.test/g
x=1 && retry wget -q -O h https://x.test/h
wget --tries=5 -O i https://x.test/i
y=$(retry gh release download v1 -R o/r -p m) && retry git clone -q https://x.test/n.git n
# download-retry: the loop around it retries
while ! curl -fsS -o j https://x.test/j; do sleep 1; done
curl -fsS -o /dev/null https://x.test/probe  # download-retry: a probe that must fail
command -v curl >/dev/null
# curl -fsSL https://x.test/in-a-comment
echo "a curl (23) write error is expected"; for tool in docker curl wget md5sum; do :; done
curl https://x.test/o -o o
curl https://x.test/p --retry 5 -o p
wget https://x.test/q
EOF
want="${T}/want"
printf '%s\n' \
  "${P}:1: curl" "${P}:2: curl" "${P}:3: wget" "${P}:4: gh release download" \
  "${P}:5: git clone" "${P}:6: curl" "${P}:8: wget" "${P}:19: curl" "${P}:21: wget" > "$want"
got=$(scan "$P" | sed 's/ without a retry:.*//')
if [ "$got" = "$(cat "$want")" ]; then
  ok "planted: the 9 calls without a retry are named, first on their line or not, URL first or not, and no other"
else
  bad "planted: want"; sed 's/^/  /' "$want"; echo "  got:"; printf '%s\n' "$got" | sed 's/^/  /'
fi

# --- retry itself -----------------------------------------------------------------
# shellcheck disable=SC2016  # the inner sh expands them
out=$(cd "$T" && RETRY_WAIT=0 sh -c '. "$1"; n=0; flaky() { n=$((n + 1)); echo "$n" > tries; [ "$n" -ge 3 ]; }; retry flaky' _ "${REPO}/tests/smoke/retry.sh" 2>&1); rc=$?
if [ "$rc" -eq 0 ] && [ "$(cat "${T}/tries")" = 3 ]; then ok "retry: a command that fails twice succeeds on its third try"
else bad "retry: a command that fails twice should succeed on try 3 (rc ${rc}, tries $(cat "${T}/tries" 2>/dev/null)): ${out}"; fi
# shellcheck disable=SC2016
out=$(cd "$T" && RETRY_WAIT=0 RETRY_TRIES=4 sh -c '. "$1"; n=0; never() { n=$((n + 1)); echo "$n" > tries; return 7; }; retry never' _ "${REPO}/tests/smoke/retry.sh" 2>&1); rc=$?
if [ "$rc" -ne 0 ] && [ "$(cat "${T}/tries")" = 4 ] && grep -q 'failed 4 times' <<< "$out"; then ok "retry: a command that always fails stops after RETRY_TRIES (4) tries, non-zero"
else bad "retry: an always-failing command should stop after 4 tries, non-zero (rc ${rc}, tries $(cat "${T}/tries" 2>/dev/null)): ${out}"; fi

# --- the real paths ---------------------------------------------------------------
cd "$REPO" || exit 1
shopt -s nullglob
mapfile -t files < <(printf '%s\n' tests/smoke/*.sh tests/smoke/commands.tsv scripts/ci/*.sh scripts/ci/lib/*.sh \
  .github/workflows/e2e.yml .github/workflows/guard.yml .github/workflows/container-test.yml; find tests/fixtures -name '*.sh' | sort)
if [ "${#files[@]}" -lt 50 ]; then bad "only ${#files[@]} files to scan; the path list is wrong"; fi
# scripts/ci/build-fixture.sh runs only when the fixture is rebuilt, and a change to it needs a new
# tests/fixtures/VERSION, so a new fixture release. Its read of md5checksums.txt gets the retry with
# the next VERSION bump (docs/testing.md); until then that one call is exempt, nothing else there.
# shellcheck disable=SC2016  # the call's text, never expanded
bf_md5='scripts/ci/build-fixture.sh:[0-9]*: curl without a retry: curl -fsSL "${REF_BASE}/md5checksums.txt"'
all=$(scan "${files[@]}")
if ! grep -q "^${bf_md5}" <<< "$all"; then
  bad "the build-fixture.sh md5checksums.txt exemption matches nothing: the call retries now, drop the exemption"
fi
found=$(grep -v "^${bf_md5}" <<< "$all" || true)
if [ -z "$found" ]; then
  ok "${#files[@]} files: every outside curl, wget, gh release download and git clone retries"
else
  bad "outside downloads without a retry (curl --retry, wget --tries, or retry CMD from tests/smoke/retry.sh):"
  printf '%s\n' "$found" | sed 's/^/  /'
fi

if [ "$fails" -gt 0 ]; then echo "${fails} check(s) failed"; exit 1; fi
echo "All download retry checks passed."
