#!/usr/bin/env bash
# scripts/ci/mirror.sh and tests/fixtures/mirrors.tsv: the real list is well
# formed and its check refuses malformed rows; seed puts each file in place
# from the fixture release first (mirror-first) or from its source first
# (live-first), warns when it took the second place, and fails, with the
# case not run, when neither copy matches the pinned sha256 (the red control
# of a corrupted pin); a broken transfer is tried again; split assets are
# joined; drop keeps what a later case reads; publish uploads only the
# missing assets, splits a file over its parts, warns on a source that is
# down and fails on a source whose bytes differ from the pin. A fake curl
# serves https://mirror.test/ and https://live.test/ from two folders and a
# fake gh holds the release, so nothing touches the network.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
M="${REPO}/scripts/ci/mirror.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
failed=0
ok() { echo "PASS: $1"; }
no() { echo "FAIL: $1"; failed=1; }
sha() { if command -v sha256sum > /dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }

# --- the real list -------------------------------------------------------------
if out=$("$M" check 2>&1); then ok "tests/fixtures/mirrors.tsv is well formed: ${out}"; else echo "$out"; no "tests/fixtures/mirrors.tsv is well formed"; fi

# --- fakes ---------------------------------------------------------------------
mkdir -p "${T}/bin" "${T}/mirror" "${T}/live" "${T}/rel"
cat > "${T}/bin/curl" <<'EOF'
#!/usr/bin/env bash
# Fake curl: -o OUT URL. https://mirror.test/X is $FAKE_MIRROR/X and
# https://live.test/X is $FAKE_LIVE/X; a missing file is a 404 (exit 22), a
# host in $FAKE_DOWN does not answer (exit 7), and $FAKE_FLAKY=N fails the
# first N requests (exit 56) to show the retry.
out="" url=""
while [ "$#" -gt 0 ]; do
  case "$1" in -o) out=$2; shift 2 ;; -C|--connect-timeout|--speed-limit|--speed-time|--max-time|-r) shift 2 ;; -*) shift ;; *) url=$1; shift ;; esac
done
echo "$url" >> "${FAKE_LOG:-/dev/null}"
if [ -n "${FAKE_FLAKY:-}" ]; then
  n=$(cat "${FAKE_FLAKY_COUNT}" 2> /dev/null || echo 0)
  if [ "$n" -lt "$FAKE_FLAKY" ]; then echo $((n + 1)) > "$FAKE_FLAKY_COUNT"; echo "curl: (56) Recv failure: Connection reset by peer" >&2; exit 56; fi
fi
host=${url#https://}; host=${host%%/*}; path=${url#https://"$host"/}
case " ${FAKE_DOWN:-} " in *" ${host} "*) echo "curl: (7) Failed to connect to ${host} port 443" >&2; exit 7 ;; esac
case "$host" in mirror.test) src="${FAKE_MIRROR}/${path}" ;; live.test) src="${FAKE_LIVE}/${path}" ;; *) echo "curl: (6) Could not resolve host: ${host}" >&2; exit 6 ;; esac
[ -f "$src" ] || { echo "curl: (22) The requested URL returned error: 404" >&2; exit 22; }
cat "$src" > "$out"
EOF
cat > "${T}/bin/gh" <<'EOF'
#!/usr/bin/env bash
# Fake gh: release view TAG --json assets --jq ... lists $FAKE_REL; release
# upload TAG -R R --clobber FILE... copies the files there.
if [ "$1 $2" = "release view" ]; then ls "$FAKE_REL"; exit 0; fi
if [ "$1 $2" = "release upload" ]; then
  shift 3
  while [ "$#" -gt 0 ]; do case "$1" in -R) shift 2 ;; --clobber) shift ;; *) cp "$1" "$FAKE_REL/"; echo "$1" >> "$FAKE_UPLOADS"; shift ;; esac; done
  exit 0
fi
exit 1
EOF
chmod +x "${T}/bin/curl" "${T}/bin/gh"
export PATH="${T}/bin:${PATH}" FAKE_MIRROR="${T}/mirror" FAKE_LIVE="${T}/live" FAKE_REL="${T}/rel" FAKE_UPLOADS="${T}/uploads" \
  E2E_FIXTURE_MIRROR=https://mirror.test MIRROR_WAIT=0 MIRROR_TRIES=2

# Three files: A goes to GENOME_DIR, B (two assets) to E2E_WORK, C stays in
# the mirror folder for the case. A and B are read by exomiser-1, C by
# vntyper-1 and exomiser-1.
printf 'genome file\n' > "${T}/live/a.tar.gz"
head -c 5000 /dev/urandom > "${T}/live/b.zip"
printf 'case file\n' > "${T}/live/c.bam"
cp "${T}/live/a.tar.gz" "${T}/mirror/mirror-a.tar.gz"
head -c 2500 "${T}/live/b.zip" > "${T}/mirror/mirror-b.zip.1"
tail -c 2500 "${T}/live/b.zip" > "${T}/mirror/mirror-b.zip.2"
cp "${T}/live/c.bam" "${T}/mirror/mirror-c.bam"
SA=$(sha "${T}/live/a.tar.gz") SB=$(sha "${T}/live/b.zip") SC=$(sha "${T}/live/c.bam")
list() {
  printf 'path\tsha256\tbytes\tsource\tassets\tcases\n'
  printf 'genome/downloads/x/a.tar.gz\t%s\t12\thttps://live.test/a.tar.gz\tmirror-a.tar.gz\texomiser-1\n' "${1:-$SA}"
  printf 'work/b.zip\t%s\t5000\thttps://live.test/b.zip\tmirror-b.zip.1+mirror-b.zip.2\texomiser-1\n' "$SB"
  printf 'case/c/c.bam\t%s\t10\thttps://live.test/c.bam\tmirror-c.bam\tvntyper-1,exomiser-1\n' "$SC"
}
list > "${T}/good.tsv"
export MIRROR_LIST="${T}/good.tsv"

# run NAME ORDER CMD...: mirror.sh with a fresh work area; output in $T/NAME.out.
run() {
  local name=$1 order=$2; shift 2
  rm -rf "${T}/w" && mkdir -p "${T}/w/genome"
  RC=0
  E2E_FETCH_ORDER=$order E2E_WORK="${T}/w" GENOME_DIR="${T}/w/genome" E2E_MIRROR_CACHE="${T}/w/mirror" \
    FAKE_LOG="${T}/${name}.urls" "$M" "$@" > "${T}/${name}.out" 2>&1 || RC=$?
}
placed() {
  [ "$(sha "${T}/w/genome/downloads/x/a.tar.gz")" = "$SA" ] && [ "$(sha "${T}/w/b.zip")" = "$SB" ] \
    && [ "$(sha "${T}/w/mirror/case/c/c.bam")" = "$SC" ]
}
has() { grep -q -- "$2" "${T}/$1.out"; }

# --- check refuses malformed rows ------------------------------------------------
refuse() {
  local desc=$1 row=$2
  { printf 'path\tsha256\tbytes\tsource\tassets\tcases\n'; printf '%b\n' "$row"; } > "${T}/bad.tsv"
  if MIRROR_LIST="${T}/bad.tsv" "$M" check > "${T}/bad.out" 2>&1; then no "check refuses ${desc}"; else ok "check refuses ${desc}: $(grep -m1 ERROR "${T}/bad.out" | cut -c1-120)"; fi
}
refuse "a short sha256" "genome/x\tabc\t1\thttps://live.test/x\tmirror-x\texomiser-1"
refuse "a path with .." "genome/../x\t${SA}\t1\thttps://live.test/x\tmirror-x\texomiser-1"
refuse "a root other than genome, work, case" "tmp/x\t${SA}\t1\thttps://live.test/x\tmirror-x\texomiser-1"
refuse "an asset without the mirror- prefix" "genome/x\t${SA}\t1\thttps://live.test/x\tMANIFEST.txt\texomiser-1"
refuse "a case that does not exist" "genome/x\t${SA}\t1\thttps://live.test/x\tmirror-x\tno-such-case-1"
refuse "a plain-http source" "genome/x\t${SA}\t1\thttp://live.test/x\tmirror-x\texomiser-1"
refuse "an empty field" "genome/x\t${SA}\t\thttps://live.test/x\tmirror-x\texomiser-1"
refuse "one asset of 2 GiB or more" "genome/x\t${SA}\t2147483648\thttps://live.test/x\tmirror-x\texomiser-1"
refuse "an asset named twice" "genome/x\t${SA}\t1\thttps://live.test/x\tmirror-x\texomiser-1\ngenome/y\t${SA}\t1\thttps://live.test/y\tmirror-x\texomiser-1"
refuse "a vntyper row whose sha256 is not the script's pin" "case/v.bam\t${SA}\t1\tvntyper:positive.bam\tmirror-v\tvntyper-1"

# --- seed, mirror-first ----------------------------------------------------------
run m1 mirror-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && has m1 'from the fixture release' && ! has m1 '::warning::' && ! grep -q live.test "${T}/m1.urls"; then
  ok "mirror-first: every file from the fixture release (split assets joined), no warning, no request to the source"
else cat "${T}/m1.out"; no "mirror-first: every file from the fixture release"; fi
FAKE_DOWN=live.test run m2 mirror-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && ! has m2 '::warning::'; then ok "mirror-first with the sources unreachable: passes from the fixture release"
else cat "${T}/m2.out"; no "mirror-first with the sources unreachable"; fi
mv "${T}/mirror/mirror-c.bam" "${T}/c.bam.away"
run m3 mirror-first seed vntyper-1
if [ "$RC" -eq 0 ] && has m3 '::warning::Mirror: case/c/c.bam: not had from the fixture release' && [ "$(sha "${T}/w/mirror/case/c/c.bam")" = "$SC" ]; then
  ok "mirror-first, an asset missing from the release: a warning, then the source"
else cat "${T}/m3.out"; no "mirror-first, an asset missing from the release"; fi
FAKE_DOWN=live.test run m4 mirror-first seed vntyper-1
if [ "$RC" -ne 0 ] && has m4 '::error::Mirror: case/c/c.bam: no copy matches'; then ok "mirror-first, asset missing and source down: red"
else cat "${T}/m4.out"; no "mirror-first, asset missing and source down: red"; fi
mv "${T}/c.bam.away" "${T}/mirror/mirror-c.bam"

# --- seed, live-first (the scheduled runs) -----------------------------------------
run l1 live-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && has l1 'from its source' && ! has l1 '::warning::' && ! grep -q mirror.test "${T}/l1.urls"; then
  ok "live-first with the sources up: every file from its source, no fallback, no warning"
else cat "${T}/l1.out"; no "live-first with the sources up"; fi
FAKE_DOWN=live.test run l2 live-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && [ "$(grep -c '::warning::Mirror: .*the download users make failed' "${T}/l2.out")" -eq 3 ]; then
  ok "live-first with the sources down: one warning per file, then the fixture release"
else cat "${T}/l2.out"; no "live-first with the sources down"; fi
cp "${T}/live/a.tar.gz" "${T}/a.keep"; echo changed >> "${T}/live/a.tar.gz"
run l3 live-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && has l3 'gave sha256 .* the list pins'; then ok "live-first, a source whose bytes changed: a warning naming the sha256, then the fixture release"
else cat "${T}/l3.out"; no "live-first, a source whose bytes changed"; fi
mv "${T}/a.keep" "${T}/live/a.tar.gz"

# --- red control: a corrupted pin --------------------------------------------------
list 0000000000000000000000000000000000000000000000000000000000000000 > "${T}/corrupt.tsv"
for order in mirror-first live-first; do
  MIRROR_LIST="${T}/corrupt.tsv" run "c-${order}" "$order" seed exomiser-1
  if [ "$RC" -ne 0 ] && has "c-${order}" '::error::Mirror: genome/downloads/x/a.tar.gz: no copy matches sha256 0000' && [ ! -e "${T}/w/genome/downloads/x/a.tar.gz" ]; then
    ok "${order}: a corrupted sha256 in the list turns seed red and places nothing for that file"
  else cat "${T}/c-${order}.out"; no "${order}: a corrupted sha256 turns seed red"; fi
done

# --- a broken transfer is tried again ---------------------------------------------
rm -f "${T}/flaky.count"
FAKE_FLAKY=1 FAKE_FLAKY_COUNT="${T}/flaky.count" run f1 mirror-first seed vntyper-1
if [ "$RC" -eq 0 ] && has f1 'try 1 of 2 failed' && ! has f1 '::warning::'; then ok "a connection reset is tried again, on the same place"
else cat "${T}/f1.out"; no "a connection reset is tried again"; fi

# --- a case no row names -----------------------------------------------------------
run n1 mirror-first seed mocha-1
if [ "$RC" -eq 0 ] && [ ! -s "${T}/n1.urls" ]; then ok "a case no row names: nothing fetched"; else cat "${T}/n1.out"; no "a case no row names"; fi

# --- drop ---------------------------------------------------------------------------
rm -rf "${T}/w" && mkdir -p "${T}/w/genome"
E2E_WORK="${T}/w" GENOME_DIR="${T}/w/genome" E2E_MIRROR_CACHE="${T}/w/mirror" "$M" seed exomiser-1 > /dev/null 2>&1
E2E_WORK="${T}/w" GENOME_DIR="${T}/w/genome" E2E_MIRROR_CACHE="${T}/w/mirror" "$M" drop exomiser-1 pgx-4-parascopy vntyper-1
if [ ! -e "${T}/w/mirror/genome/downloads/x/a.tar.gz" ] && [ ! -e "${T}/w/mirror/work/b.zip" ] && [ -s "${T}/w/mirror/case/c/c.bam" ] \
   && [ -s "${T}/w/genome/downloads/x/a.tar.gz" ] && [ -s "${T}/w/b.zip" ]; then
  ok "drop: the mirror folder keeps only what a later case reads; the placed copies stay"
else no "drop"; fi

# --- publish ---------------------------------------------------------------------------
: > "$FAKE_UPLOADS"
cp "${T}/mirror/mirror-a.tar.gz" "${T}/rel/"
run p1 mirror-first publish fixture-test
cat "${T}/rel/mirror-b.zip.1" "${T}/rel/mirror-b.zip.2" > "${T}/joined" 2> /dev/null
if [ "$RC" -eq 0 ] && ! grep -q mirror-a.tar.gz "$FAKE_UPLOADS" && grep -qx mirror-b.zip.1 "$FAKE_UPLOADS" && grep -qx mirror-b.zip.2 "$FAKE_UPLOADS" \
   && grep -qx mirror-c.bam "$FAKE_UPLOADS" && [ "$(sha "${T}/joined")" = "$SB" ]; then
  ok "publish: uploads only the missing assets; the two parts join to the pinned file"
else cat "${T}/p1.out"; cat "$FAKE_UPLOADS"; no "publish: uploads only the missing assets"; fi
rm -f "${T}/rel/mirror-c.bam"
FAKE_DOWN=live.test run p2 mirror-first publish fixture-test
if [ "$RC" -eq 0 ] && has p2 '::warning::Mirror: case/c/c.bam:.*stays missing'; then ok "publish, a source that is down: a warning, exit 0"
else cat "${T}/p2.out"; no "publish, a source that is down"; fi
echo changed >> "${T}/live/c.bam"
run p3 mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p3 '::error::Mirror: case/c/c.bam:.*the list pins' && [ ! -e "${T}/rel/mirror-c.bam" ]; then
  ok "publish, a source whose bytes differ from the pin: red, nothing uploaded"
else cat "${T}/p3.out"; no "publish, a source whose bytes differ from the pin"; fi

exit "$failed"
