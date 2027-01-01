#!/usr/bin/env bash
# fetch_pinned (scripts/ci/lib/fetch-pinned.sh) tells every server who asks:
# the Internet Archive answers 429 to curl's own name. A fake curl records its
# arguments and serves the file; no network. og setup fetch must send the same.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
AGENT="OwnGenome/1.0 (+https://github.com/GeiserX/OwnGenome)"
FAILS=0
check() { if [ "$2" = "$3" ]; then echo "ok:   $1"; else echo "FAIL: $1: got '$2', want '$3'"; FAILS=$((FAILS + 1)); fi; }

mkdir "${WORK}/bin"
cat > "${WORK}/bin/curl" <<'FAKE'
#!/usr/bin/env bash
agent=none out=""
while [ $# -gt 0 ]; do
  case "$1" in
    -A|--user-agent) agent=$2; shift 2 ;;
    -o) out=$2; shift 2 ;;
    *) shift ;;
  esac
done
echo "$agent" >> "${CURL_LOG:?}"
echo body > "$out"
printf 200
FAKE
chmod +x "${WORK}/bin/curl"
export CURL_LOG="${WORK}/curl.log" PATH="${WORK}/bin:${PATH}"
# shellcheck source=scripts/ci/lib/fetch-pinned.sh
. "${REPO}/scripts/ci/lib/fetch-pinned.sh"

echo body > "${WORK}/want"
fetch_pinned "${WORK}/cache" asset https://fixture.test/asset "$(pinned_sha256 "${WORK}/want")"
check "the file is there" "$(cat "${WORK}/cache/asset")" body
check "curl ran once, with our user agent" "$(cat "$CURL_LOG")" "$AGENT"
check "og setup fetch sends the same" \
  "$(sed -n 's/^pub const USER_AGENT: &str = "\(.*\)";$/\1/p' "${REPO}/rust/crates/og-setup/src/fetch.rs")" "$AGENT"

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "All user agent checks passed."
