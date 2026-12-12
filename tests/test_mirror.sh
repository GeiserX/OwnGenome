#!/usr/bin/env bash
# scripts/ci/mirror.sh and tests/fixtures/mirrors.tsv: the real list is well
# formed and its check refuses malformed rows; seed puts each file in place
# from the fixture release first (mirror-first) or from its source first
# (live-first), warns when it took the second place, and fails, with the
# case not run, when neither copy matches the pinned sha256 (the red control
# of a corrupted pin); a broken transfer is tried again and resumed, but a
# 404 or bytes that do not match are never tried again; split assets are
# joined; a corrupted copy in the mirror folder is fetched again; drop keeps
# what a later case reads; publish uploads only the missing assets (a part
# whose upload broke off counts as missing), splits a file over its parts,
# fails (after a warning) on a source that is down or an upload that fails,
# since every listed asset is required, takes an asset
# another run uploaded meanwhile, and fails on a source whose bytes differ
# from the pin, VNtyper's archive included. Each case has MIRROR_SEED_BUDGET
# seconds for its downloads (the first place at most half) and publish stops
# at MIRROR_PUBLISH_BUDGET; a checked copy that cannot be moved into place is
# red; publish never uses --clobber, deletes only an upload that broke off
# over 2 hours ago, and refuses a part already there with other bytes (a new
# split under old names). A build: row is taken from the fixture release
# alone at seed time (its recipe never runs there) and made by its recipe at
# publish time; a smoke:VAR row is seeded for image-smoke.sh, which stops the
# row before its image runs when the pin matches nowhere (the red control)
# and runs it, with SMOKE_MIRROR, when it matches. A fake curl serves
# https://mirror.test/ and https://live.test/ from two folders, a fake gh
# holds the release and a fake vntyper_testdata.sh stands in for Zenodo, so
# nothing touches the network.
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
mkdir -p "${T}/bin" "${T}/mirror" "${T}/live" "${T}/rel" "${T}/tmp"
cat > "${T}/bin/curl" <<'EOF'
#!/usr/bin/env bash
# Fake curl: [-C -] -o OUT URL. https://mirror.test/X is $FAKE_MIRROR/X and
# https://live.test/X is $FAKE_LIVE/X; with -C - and OUT there it appends
# the rest, as curl resumes. A missing file is a 404 (exit 22), a host in
# $FAKE_DOWN does not answer (exit 7). The first $FAKE_FLAKY requests fail
# with no bytes (exit 56); the first $FAKE_BREAK write half the file and
# fail (exit 56); the first $FAKE_33 write other bytes and say the server
# cannot resume (exit 33). Counters live in $FAKE_COUNT.
out="" url="" resume=false
while [ "$#" -gt 0 ]; do
  case "$1" in
    -o) out=$2; shift 2 ;;
    -C) [ "$2" = - ] && resume=true; shift 2 ;;
    --max-time) echo "max-time $2" >> "${FAKE_MAXLOG:-/dev/null}"; shift 2 ;;
    --connect-timeout|--speed-limit|--speed-time|-r) shift 2 ;;
    -*) shift ;;
    *) url=$1; shift ;;
  esac
done
echo "$url" >> "${FAKE_LOG:-/dev/null}"
[ -z "${FAKE_SLOW:-}" ] || sleep "$FAKE_SLOW"
n=$(cat "${FAKE_COUNT}" 2> /dev/null || echo 0); echo $((n + 1)) > "$FAKE_COUNT"
if [ "$n" -lt "${FAKE_FLAKY:-0}" ]; then echo "curl: (56) Recv failure: Connection reset by peer" >&2; exit 56; fi
host=${url#https://}; host=${host%%/*}; path=${url#https://"$host"/}
case " ${FAKE_DOWN:-} " in *" ${host} "*) echo "curl: (7) Failed to connect to ${host} port 443" >&2; exit 7 ;; esac
case "$host" in mirror.test) src="${FAKE_MIRROR}/${path}" ;; live.test) src="${FAKE_LIVE}/${path}" ;; *) echo "curl: (6) Could not resolve host: ${host}" >&2; exit 6 ;; esac
[ -f "$src" ] || { echo "curl: (22) The requested URL returned error: 404" >&2; exit 22; }
if [ "$n" -lt "${FAKE_33:-0}" ]; then printf 'not the file' > "$out"; echo "curl: (33) HTTP server doesn't seem to support byte ranges. Cannot resume." >&2; exit 33; fi
have=0
if $resume && [ -f "$out" ]; then have=$(wc -c < "$out" | tr -d ' '); else : > "$out"; fi
if [ "$n" -lt "${FAKE_BREAK:-0}" ]; then
  total=$(wc -c < "$src" | tr -d ' ')
  tail -c +$((have + 1)) "$src" | head -c $(( (total - have) / 2 )) >> "$out"
  echo "curl: (56) Recv failure: Connection reset by peer" >&2; exit 56
fi
tail -c +$((have + 1)) "$src" >> "$out"
EOF
cat > "${T}/bin/gh" <<'EOF'
#!/usr/bin/env bash
# Fake gh. release view lists $FAKE_REL; a file NAME whose NAME.open exists
# is an upload that broke off ("old" in NAME.open: over 2 hours ago). It
# answers the three --jq of mirror.sh as GitHub would: the finished assets
# as "NAME<TAB>sha256:HEX", the stale ones as "NAME<TAB>URL", else names.
# release upload TAG -R R [--clobber] FILE... copies the files there and
# refuses a name already there without --clobber, as GitHub does;
# $FAKE_UPLOAD=fail fails it, =race copies and then fails (another run won).
# api -X DELETE URL deletes that asset. Every call goes to $FAKE_GH_LOG.
echo "$*" >> "${FAKE_GH_LOG:-/dev/null}"
sha() { if command -v sha256sum > /dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
if [ "$1 $2" = "release view" ]; then
  mode=all
  case "$*" in *'select(.state == "uploaded")'*) mode=done ;; *'select(.state != "uploaded"'*) mode=stale ;; esac
  for f in "$FAKE_REL"/*; do
    [ -e "$f" ] || continue
    case "$f" in *.open) continue ;; esac
    n=$(basename "$f")
    case $mode in
      all) echo "$n" ;;
      done) [ -e "${f}.open" ] || printf '%s\tsha256:%s\n' "$n" "$(sha "$f")" ;;
      stale) if [ "$(cat "${f}.open" 2> /dev/null)" = old ]; then printf '%s\thttps://api.test/assets/%s\n' "$n" "$n"; fi ;;
    esac
  done
  exit 0
fi
if [ "$1 $2 $3" = "api -X DELETE" ]; then
  n=${4##*/}; rm -f "${FAKE_REL:?}/$n" "${FAKE_REL}/$n.open"; exit 0
fi
if [ "$1 $2" = "release upload" ]; then
  [ "${FAKE_UPLOAD:-}" = fail ] && { echo "HTTP 422: Validation Failed" >&2; exit 1; }
  shift 3
  clobber=false files=()
  while [ "$#" -gt 0 ]; do case "$1" in -R) shift 2 ;; --clobber) clobber=true; shift ;; *) files+=("$1"); shift ;; esac; done
  if [ "${FAKE_UPLOAD:-}" != race ] && ! $clobber; then
    for x in "${files[@]}"; do [ ! -e "$FAKE_REL/$x" ] || { echo "HTTP 422: already_exists: $x" >&2; exit 1; }; done
  fi
  for x in "${files[@]}"; do cp "$x" "$FAKE_REL/"; rm -f "$FAKE_REL/$x.open"; echo "$x" >> "$FAKE_UPLOADS"; done
  [ "${FAKE_UPLOAD:-}" = race ] && { echo "HTTP 422: already_exists" >&2; exit 1; }
  exit 0
fi
exit 1
EOF
# Fake vntyper_testdata.sh OUTDIR NAME: $FAKE_VNT=mismatch fails the archive's
# sha256 check, =down fails as a refused connection does.
cat > "${T}/bin/vntyper_testdata.sh" <<'EOF'
echo x >> "$FAKE_VNT_LOG"
case "${FAKE_VNT:-}" in
  mismatch) echo "data/x.bam: sha256 1111, pinned 2222" >&2; exit 1 ;;
  hang) sleep 30; exit 7 ;;
  *) echo "curl: (7) Failed to connect to zenodo.org port 443" >&2; exit 7 ;;
esac
EOF
# Fake split: the real one, or with $FAKE_SPLIT=bad one part too few.
cat > "${T}/bin/split" <<EOF
#!/usr/bin/env bash
[ "\${FAKE_SPLIT:-}" = bad ] || exec $(command -v split) "\$@"
for a in "\$@"; do last=\$a; done
: > "\${last}000"
EOF
# Fake mv: the real one, or with $FAKE_MV_FAIL a failure for a target that
# ends in it (a full disk, a lost permission).
cat > "${T}/bin/mv" <<EOF
#!/usr/bin/env bash
for a in "\$@"; do last=\$a; done
if [ -n "\${FAKE_MV_FAIL:-}" ] && [[ "\$last" == *"\${FAKE_MV_FAIL}" ]]; then echo "mv: \$last: Permission denied" >&2; exit 1; fi
exec $(command -v mv) "\$@"
EOF
chmod +x "${T}/bin/curl" "${T}/bin/gh" "${T}/bin/split" "${T}/bin/mv"
export PATH="${T}/bin:${PATH}" FAKE_MIRROR="${T}/mirror" FAKE_LIVE="${T}/live" FAKE_REL="${T}/rel" FAKE_UPLOADS="${T}/uploads" \
  FAKE_COUNT="${T}/count" FAKE_VNT_LOG="${T}/vnt.log" MIRROR_VNTYPER="${T}/bin/vntyper_testdata.sh" \
  E2E_FIXTURE_MIRROR=https://mirror.test MIRROR_WAIT=0 MIRROR_TRIES=2 TMPDIR="${T}/tmp"

# Three files: A goes to GENOME_DIR, B (two assets) to E2E_WORK, C stays in
# the mirror folder for the case. A and B are read by exomiser-1, C by
# vntyper-1 and exomiser-1.
printf 'genome file\n' > "${T}/live/a.tar.gz"
head -c 5000 /dev/urandom > "${T}/live/b.zip"
printf 'case file\n' > "${T}/live/c.bam"
SA=$(sha "${T}/live/a.tar.gz") SB=$(sha "${T}/live/b.zip") SC=$(sha "${T}/live/c.bam")
AA="mirror-${SA:0:12}-a.tar.gz" AB1="mirror-${SB:0:12}-b.zip.1" AB2="mirror-${SB:0:12}-b.zip.2" AC="mirror-${SC:0:12}-c.bam"
cp "${T}/live/a.tar.gz" "${T}/mirror/${AA}"
head -c 2500 "${T}/live/b.zip" > "${T}/mirror/${AB1}"
tail -c 2500 "${T}/live/b.zip" > "${T}/mirror/${AB2}"
cp "${T}/live/c.bam" "${T}/mirror/${AC}"
list() {
  printf 'path\tsha256\tbytes\tsource\tassets\tcases\n'
  printf 'genome/downloads/x/a.tar.gz\t%s\t12\thttps://live.test/a.tar.gz\tmirror-%s-a.tar.gz\texomiser-1\n' "${1:-$SA}" "$(printf %.12s "${1:-$SA}")"
  printf 'work/b.zip\t%s\t5000\thttps://live.test/b.zip\t%s+%s\texomiser-1\n' "$SB" "$AB1" "$AB2"
  printf 'case/c/c.bam\t%s\t10\thttps://live.test/c.bam\t%s\tvntyper-1,exomiser-1\n' "$SC" "$AC"
}
list > "${T}/good.tsv"
export MIRROR_LIST="${T}/good.tsv"

# run NAME ORDER CMD...: mirror.sh with a fresh work area (KEEP=1 keeps the
# last one); output in $T/NAME.out, the URLs it asked for in $T/NAME.urls.
run() {
  local name=$1 order=$2; shift 2
  [ -n "${KEEP:-}" ] || { rm -rf "${T}/w" && mkdir -p "${T}/w/genome"; }
  rm -f "$FAKE_COUNT" "${T}/${name}.urls"
  RC=0
  E2E_FETCH_ORDER=$order E2E_WORK="${T}/w" GENOME_DIR="${T}/w/genome" E2E_MIRROR_CACHE="${T}/w/mirror" \
    FAKE_LOG="${T}/${name}.urls" "$M" "$@" > "${T}/${name}.out" 2>&1 || RC=$?
}
placed() {
  [ "$(sha "${T}/w/genome/downloads/x/a.tar.gz")" = "$SA" ] && [ "$(sha "${T}/w/b.zip")" = "$SB" ] \
    && [ "$(sha "${T}/w/mirror/case/c/c.bam")" = "$SC" ]
}
has() { grep -q -- "$2" "${T}/$1.out"; }
# asked NAME TEXT: how many requests of run NAME had TEXT in the URL.
asked() { grep -c -- "$2" "${T}/$1.urls" 2> /dev/null || true; }

# --- check refuses malformed rows ------------------------------------------------
H=$'path\tsha256\tbytes\tsource\tassets\tcases'
refuse() {
  local desc=$1 row=$2
  { printf '%s\n' "${HEAD:-$H}"; [ -z "$row" ] || printf '%b\n' "$row"; } > "${T}/bad.tsv"
  if MIRROR_LIST="${T}/bad.tsv" "$M" check > "${T}/bad.out" 2>&1; then no "check refuses ${desc}"; else ok "check refuses ${desc}: $(grep -m1 ERROR "${T}/bad.out" | cut -c1-140)"; fi
}
X="mirror-${SA:0:12}-x" Y="mirror-${SA:0:12}-y"
refuse "a short sha256" "genome/x\tabc\t1\thttps://live.test/x\tmirror-abc-x\texomiser-1"
refuse "a path with .." "genome/../x\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
refuse "a root other than genome, work, case" "tmp/x\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
refuse "a path that ends in /" "genome/x/\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
refuse "an asset without the mirror- prefix" "genome/x\t${SA}\t1\thttps://live.test/x\tMANIFEST.txt\texomiser-1"
refuse "an asset without the sha256 prefix (a new pin would keep the old name)" "genome/x\t${SA}\t1\thttps://live.test/x\tmirror-x\texomiser-1"
refuse "an asset with another file's sha256 prefix" "genome/x\t${SA}\t1\thttps://live.test/x\tmirror-${SB:0:12}-x\texomiser-1"
refuse "a case that does not exist" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}\tno-such-case-1"
refuse "a plain-http source" "genome/x\t${SA}\t1\thttp://live.test/x\t${X}\texomiser-1"
refuse "an empty field" "genome/x\t${SA}\t\thttps://live.test/x\t${X}\texomiser-1"
refuse "zero bytes" "genome/x\t${SA}\t0\thttps://live.test/x\t${X}\texomiser-1"
refuse "one asset of 2 GiB or more" "genome/x\t${SA}\t2147483648\thttps://live.test/x\t${X}\texomiser-1"
refuse "an asset named twice" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1\ngenome/y\t${SA}\t1\thttps://live.test/y\t${X}\texomiser-1"
refuse "a path listed twice" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1\ngenome/x\t${SA}\t1\thttps://live.test/y\t${Y}\texomiser-1"
refuse "a trailing + in assets" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}+\texomiser-1"
refuse "a leading + in assets" "genome/x\t${SA}\t1\thttps://live.test/x\t+${X}\texomiser-1"
refuse "a doubled + in assets" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}++${Y}\texomiser-1"
refuse "a trailing , in cases" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1,"
refuse "a doubled , in cases" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1,,vntyper-1"
refuse "a vntyper row whose sha256 is not the script's pin" "case/v.bam\t${SA}\t1\tvntyper:positive.bam\t${X}\tvntyper-1"
refuse "a list with no file" ""
refuse "a path with a '.' part (a second spelling of one file)" "case/x/./y\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
refuse "a path with an empty part" "case/x//y\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
refuse "a split publish cannot make (5 bytes over 4 assets is 3 chunks of 2)" "genome/x\t${SA}\t5\thttps://live.test/x\tmirror-${SA:0:12}-1+mirror-${SA:0:12}-2+mirror-${SA:0:12}-3+mirror-${SA:0:12}-4\texomiser-1"
refuse "the case lib (the cases' library, which never runs)" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}\tlib"
refuse "a build: source with no recipe" "smoke/x\t${SA}\t1\tbuild:no-such-recipe\t${X}\tsmoke:T1K_IMAGE"
refuse "a smoke: consumer with no row in commands.tsv" "smoke/x\t${SA}\t1\thttps://live.test/x\t${X}\tsmoke:NO_SUCH_IMAGE"
refuse "a smoke: consumer that is not an *_IMAGE name" "smoke/x\t${SA}\t1\thttps://live.test/x\t${X}\tsmoke:t1k"
HEAD=$'path\tsha256\tbytes\tsource\tasset\tcases' refuse "a wrong header" "genome/x\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
# The control for the refusals: the same row, well formed, passes.
{ echo "$H"; printf '%b\n' "genome/x\t${SA}\t2\thttps://live.test/x\t${X}+${Y}\texomiser-1,vntyper-1"; } > "${T}/fine.tsv"
if MIRROR_LIST="${T}/fine.tsv" "$M" check > /dev/null 2>&1; then ok "control: the well-formed row the refusals start from passes"; else no "control: the well-formed row passes"; fi
{ echo "$H"; printf '%b\n' "smoke/x\t${SA}\t2\tbuild:na12878-header-cram\t${X}\tsmoke:SAMTOOLS_HTTPS_IMAGE,exomiser-1"; } > "${T}/fine2.tsv"
if MIRROR_LIST="${T}/fine2.tsv" "$M" check > /dev/null 2>&1; then ok "control: a smoke/ path, a build: source with its recipe and a smoke:VAR consumer pass"; else MIRROR_LIST="${T}/fine2.tsv" "$M" check; no "control: smoke/, build: and smoke:VAR pass"; fi

# --- seed, mirror-first ----------------------------------------------------------
run m1 mirror-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && has m1 'from the fixture release' && ! has m1 '::warning::' && [ "$(asked m1 live.test)" -eq 0 ]; then
  ok "mirror-first: every file from the fixture release (split assets joined), no warning, no request to the source"
else cat "${T}/m1.out"; no "mirror-first: every file from the fixture release"; fi
FAKE_DOWN=live.test run m2 mirror-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && ! has m2 '::warning::'; then ok "mirror-first with the sources unreachable: passes from the fixture release"
else cat "${T}/m2.out"; no "mirror-first with the sources unreachable"; fi
mv "${T}/mirror/${AC}" "${T}/c.bam.away"
run m3 mirror-first seed vntyper-1
if [ "$RC" -eq 0 ] && has m3 '::warning::Mirror: case/c/c.bam: not had from the fixture release' && [ "$(sha "${T}/w/mirror/case/c/c.bam")" = "$SC" ] \
   && [ "$(asked m3 mirror.test)" -eq 1 ]; then
  ok "mirror-first, an asset missing from the release: asked once (a 404 is not tried again), a warning, then the source"
else cat "${T}/m3.out"; no "mirror-first, an asset missing from the release: one request, then the source"; fi
FAKE_DOWN=live.test run m4 mirror-first seed vntyper-1
if [ "$RC" -ne 0 ] && has m4 '::error::Mirror: case/c/c.bam: no copy matches' && ! has m4 'in place'; then ok "mirror-first, asset missing and source down: red, and not reported as in place"
else cat "${T}/m4.out"; no "mirror-first, asset missing and source down: red"; fi
mv "${T}/c.bam.away" "${T}/mirror/${AC}"
# A corrupted asset, and a corrupted part of a split one: one request each
# (bytes that do not match give the same answer again), then the source.
cp "${T}/mirror/${AC}" "${T}/c.keep"; echo corrupted >> "${T}/mirror/${AC}"
cp "${T}/mirror/${AB2}" "${T}/b2.keep"; echo corrupted >> "${T}/mirror/${AB2}"
run m5 mirror-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && [ "$(grep -c '::warning::Mirror: .*the list pins' "${T}/m5.out")" -eq 2 ] \
   && [ "$(asked m5 "$AC")" -eq 1 ] && [ "$(asked m5 "$AB2")" -eq 1 ]; then
  ok "mirror-first, a corrupted asset and a corrupted part: each asked once, a warning naming the sha256, then the source"
else cat "${T}/m5.out"; cat "${T}/m5.urls"; no "mirror-first, corrupted assets: asked once each, then the source"; fi
mv "${T}/c.keep" "${T}/mirror/${AC}"; mv "${T}/b2.keep" "${T}/mirror/${AB2}"
# A corrupted copy already in the mirror folder is not used: it is fetched again.
run m6 mirror-first seed vntyper-1
echo corrupted >> "${T}/w/mirror/case/c/c.bam"
KEEP=1 run m7 mirror-first seed vntyper-1
if [ "$RC" -eq 0 ] && [ "$(sha "${T}/w/mirror/case/c/c.bam")" = "$SC" ] && [ "$(asked m7 "$AC")" -eq 1 ]; then
  ok "a corrupted copy in the mirror folder is fetched again"
else cat "${T}/m7.out"; no "a corrupted copy in the mirror folder is fetched again"; fi
KEEP=1 run m8 mirror-first seed vntyper-1
if [ "$RC" -eq 0 ] && [ ! -s "${T}/m8.urls" ]; then ok "control: a good copy in the mirror folder is used as it is, no request"
else cat "${T}/m8.out"; no "control: a good copy in the mirror folder is used as it is"; fi

# --- seed, live-first (the scheduled runs) -----------------------------------------
run l1 live-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && has l1 'from its source' && ! has l1 '::warning::' && [ "$(asked l1 mirror.test)" -eq 0 ]; then
  ok "live-first with the sources up: every file from its source, no fallback, no warning"
else cat "${T}/l1.out"; no "live-first with the sources up"; fi
FAKE_DOWN=live.test run l2 live-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && [ "$(grep -c '::warning::Mirror: .*the download users make failed' "${T}/l2.out")" -eq 3 ]; then
  ok "live-first with the sources down: one warning per file, then the fixture release"
else cat "${T}/l2.out"; no "live-first with the sources down"; fi
cp "${T}/live/a.tar.gz" "${T}/a.keep"; echo changed >> "${T}/live/a.tar.gz"
run l3 live-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && has l3 'gave sha256 .* the list pins' && [ "$(asked l3 live.test/a.tar.gz)" -eq 1 ]; then
  ok "live-first, a source whose bytes changed: asked once, a warning naming the sha256, then the fixture release"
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
run o1 any-first seed exomiser-1
if [ "$RC" -ne 0 ] && has o1 '::error::mirror.sh: E2E_FETCH_ORDER must be'; then ok "an E2E_FETCH_ORDER other than mirror-first or live-first is red"
else cat "${T}/o1.out"; no "an unknown E2E_FETCH_ORDER is red"; fi

# --- a broken transfer is tried again, and resumed --------------------------------
FAKE_FLAKY=1 run f1 mirror-first seed vntyper-1
if [ "$RC" -eq 0 ] && has f1 'try 1 of 2 failed' && ! has f1 '::warning::'; then ok "a connection reset is tried again, on the same place"
else cat "${T}/f1.out"; no "a connection reset is tried again"; fi
FAKE_BREAK=1 run f2 mirror-first seed exomiser-1
if [ "$RC" -eq 0 ] && placed && has f2 'try 1 of 2 failed' && ! has f2 '::warning::'; then ok "a transfer cut half way is resumed by the next try and matches its sha256"
else cat "${T}/f2.out"; no "a cut transfer is resumed"; fi
FAKE_33=1 run f3 mirror-first seed vntyper-1
if [ "$RC" -eq 0 ] && [ "$(sha "${T}/w/mirror/case/c/c.bam")" = "$SC" ] && ! has f3 '::warning::'; then
  ok "a server that cannot resume (curl 33): the partial file is dropped and the next try starts over"
else cat "${T}/f3.out"; no "curl 33: the next try starts over"; fi

# --- the time a case has for its downloads ------------------------------------------
: > "${T}/max.log"
FAKE_MAXLOG="${T}/max.log" MIRROR_SEED_BUDGET=100 run b1 mirror-first seed vntyper-1
first=$(head -n 1 "${T}/max.log" | cut -d' ' -f2)
if [ "$RC" -eq 0 ] && [ -n "$first" ] && [ "$first" -le 50 ] && [ "$first" -ge 45 ]; then
  ok "the first place of a file gets at most half of MIRROR_SEED_BUDGET (curl --max-time ${first} of 100)"
else cat "${T}/b1.out" "${T}/max.log"; no "the first place gets at most half of MIRROR_SEED_BUDGET (got --max-time ${first:-none})"; fi
FAKE_SLOW=2 MIRROR_SEED_BUDGET=1 run b2 mirror-first seed exomiser-1
if [ "$RC" -ne 0 ] && has b2 'MIRROR_SEED_BUDGET) ran out' && ! has b2 'file(s) in place'; then
  ok "a case whose MIRROR_SEED_BUDGET runs out: red, with the reason, so the case fails instead of the leg running out"
else cat "${T}/b2.out"; no "a MIRROR_SEED_BUDGET that runs out turns seed red"; fi

# --- a checked copy that cannot be moved into place ---------------------------------
FAKE_MV_FAIL=c/c.bam run mv1 mirror-first seed vntyper-1
if [ "$RC" -ne 0 ] && has mv1 '::error::Mirror: case/c/c.bam: the checked copy could not be moved' && ! has mv1 'file(s) in place'; then
  ok "a checked copy that cannot be moved into place: red, and not reported as in place"
else cat "${T}/mv1.out"; no "a failed move of the checked copy turns seed red"; fi

# A directory where the file goes: red before any download, never "in place".
rm -rf "${T}/w" && mkdir -p "${T}/w/genome" "${T}/w/mirror/case/c/c.bam/inside"
KEEP=1 run dir1 mirror-first seed vntyper-1
if [ "$RC" -ne 0 ] && has dir1 '::error::Mirror: case/c/c.bam: .* is a directory' && [ ! -s "${T}/dir1.urls" ]; then
  ok "a directory at a file's path in the mirror folder: red before any download"
else cat "${T}/dir1.out"; no "a directory at a file's path is red before any download"; fi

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
cp "${T}/mirror/${AA}" "${T}/mirror/${AB1}" "${T}/rel/"
run p1 mirror-first publish fixture-test
cat "${T}/rel/${AB1}" "${T}/rel/${AB2}" > "${T}/joined" 2> /dev/null
if [ "$RC" -eq 0 ] && ! grep -q "$AA" "$FAKE_UPLOADS" && ! grep -qx "$AB1" "$FAKE_UPLOADS" && grep -qx "$AB2" "$FAKE_UPLOADS" \
   && grep -qx "$AC" "$FAKE_UPLOADS" && [ "$(sha "${T}/joined")" = "$SB" ]; then
  ok "publish: uploads only the missing assets (one part of two missing: that part); the two parts join to the pinned file"
else cat "${T}/p1.out"; cat "$FAKE_UPLOADS"; no "publish: uploads only the missing assets"; fi
if [ -z "$(ls -A "${T}/tmp")" ]; then ok "publish leaves no work folder behind"; else ls -A "${T}/tmp"; no "publish leaves no work folder behind"; fi
rm -f "${T}/rel/${AB2}"
FAKE_SPLIT=bad run p1a mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p1a 'split work/b.zip into a different number' && [ -z "$(ls -A "${T}/tmp")" ]; then
  ok "publish that stops on an error (die, exit 1) still removes its work folder"
else cat "${T}/p1a.out"; ls -A "${T}/tmp"; no "publish that stops on an error still removes its work folder"; fi
rm -rf "${T}/tmp"/*
cp "${T}/mirror/${AB2}" "${T}/rel/"
# An upload that broke off over 2 hours ago is listed but not "uploaded":
# publish deletes that asset on its own, then uploads it, with no --clobber.
: > "$FAKE_UPLOADS"; : > "${T}/gh.log"; echo partial > "${T}/rel/${AC}"; echo old > "${T}/rel/${AC}.open"
FAKE_GH_LOG="${T}/gh.log" run p1b mirror-first publish fixture-test
if [ "$RC" -eq 0 ] && grep -qx "$AC" "$FAKE_UPLOADS" && [ "$(sha "${T}/rel/${AC}")" = "$SC" ] && [ ! -e "${T}/rel/${AC}.open" ] \
   && grep -q "^api -X DELETE .*/${AC}$" "${T}/gh.log" && ! grep -q -- '--clobber' "${T}/gh.log"; then
  ok "publish: an upload that broke off over 2 hours ago is deleted on its own and uploaded again, never with --clobber"
else cat "${T}/p1b.out" "${T}/gh.log"; no "publish: an old broken-off upload is deleted, then uploaded, never with --clobber"; fi
# A newer one may be another run's upload in progress: left alone.
: > "$FAKE_UPLOADS"; : > "${T}/gh.log"; echo partial > "${T}/rel/${AC}"; echo new > "${T}/rel/${AC}.open"
FAKE_GH_LOG="${T}/gh.log" run p1c mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p1c "::warning::Mirror: case/c/c.bam: uploading ${AC}" && [ "$(cat "${T}/rel/${AC}")" = partial ] \
   && has p1c "::error::Mirror: case/c/c.bam: ${AC} is still missing" \
   && ! grep -q 'api -X DELETE' "${T}/gh.log" && ! grep -q -- '--clobber' "${T}/gh.log"; then
  ok "publish: an upload in progress (under 2 hours) is neither deleted nor replaced; still missing at the end: red"
else cat "${T}/p1c.out" "${T}/gh.log"; no "publish: an upload in progress is left alone"; fi
rm -f "${T}/rel/${AC}.open"; cp "${T}/mirror/${AC}" "${T}/rel/${AC}"
rm -f "${T}/rel/${AC}"
FAKE_DOWN=live.test run p2 mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p2 '::warning::Mirror: case/c/c.bam: https://live.test/c.bam could not be downloaded' && has p2 "::error::Mirror: case/c/c.bam: ${AC} is still missing.*every listed asset is required"; then
  ok "publish, a source that is down: the asset stays missing, red"
else cat "${T}/p2.out"; no "publish, a source that is down"; fi
FAKE_UPLOAD=fail run p2b mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p2b '::warning::Mirror: case/c/c.bam: uploading' && has p2b '::error::Mirror: case/c/c.bam: .*still missing' && [ ! -e "${T}/rel/${AC}" ]; then
  ok "publish, an upload that fails: the asset stays missing, red"
else cat "${T}/p2b.out"; no "publish, an upload that fails"; fi
FAKE_UPLOAD=race run p2c mirror-first publish fixture-test
if [ "$RC" -eq 0 ] && has p2c 'another run uploaded' && ! has p2c '::warning::'; then ok "publish, another run uploaded the asset first: taken as done, no warning"
else cat "${T}/p2c.out"; no "publish, another run uploaded the asset first"; fi
rm -f "${T}/rel/${AC}"
echo changed >> "${T}/live/c.bam"
run p3 mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p3 '::error::Mirror: case/c/c.bam:.*the list pins' && [ ! -e "${T}/rel/${AC}" ] && [ "$(asked p3 live.test/c.bam)" -eq 1 ]; then
  ok "publish, a source whose bytes differ from the pin: red, asked once, nothing uploaded"
else cat "${T}/p3.out"; no "publish, a source whose bytes differ from the pin"; fi

printf 'case file\n' > "${T}/live/c.bam"
# A new split of b.zip under its old names: the part already there differs.
rm -f "${T}/rel/"*; : > "$FAKE_UPLOADS"
cp "${T}/mirror/${AB1}" "${T}/rel/"
AB3="mirror-${SB:0:12}-b.zip.3"
{ echo "$H"; printf 'work/b.zip\t%s\t5000\thttps://live.test/b.zip\t%s+%s+%s\texomiser-1\n' "$SB" "$AB1" "$AB2" "$AB3"; } > "${T}/three.tsv"
MIRROR_LIST="${T}/three.tsv" run p4 mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p4 "::error::Mirror: work/b.zip: fixture-test holds ${AB1} with other bytes" && [ ! -s "$FAKE_UPLOADS" ]; then
  ok "publish: a new split under old names (a part there with other bytes) is red and uploads nothing"
else cat "${T}/p4.out"; cat "$FAKE_UPLOADS"; no "publish: a new split under old names is red"; fi
rm -f "${T}/rel/"*; : > "$FAKE_UPLOADS"
{ echo "$H"; printf 'work/b.zip\t%s\t4999\thttps://live.test/b.zip\t%s+%s\texomiser-1\n' "$SB" "$AB1" "$AB2"; } > "${T}/bytes.tsv"
MIRROR_LIST="${T}/bytes.tsv" run p5 mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p5 '::error::Mirror: work/b.zip: the pinned file has 5000 bytes, the row says 4999' && [ ! -s "$FAKE_UPLOADS" ]; then
  ok "publish: a row whose bytes is not the pinned file's size is red before any split"
else cat "${T}/p5.out"; no "publish: a wrong bytes field is red"; fi
# MIRROR_PUBLISH_BUDGET: the first row's slow download ends after it, so
# the second row is not tried: a warning, then red, as it stays missing.
rm -f "${T}/rel/"*; : > "$FAKE_UPLOADS"
list | head -n 3 > "${T}/ab.tsv"
FAKE_SLOW=2 MIRROR_PUBLISH_BUDGET=1 MIRROR_LIST="${T}/ab.tsv" run p6 mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has p6 '::warning::Mirror: work/b.zip: not tried: MIRROR_PUBLISH_BUDGET=1 s ran out' && has p6 '::error::Mirror: work/b.zip: .*still missing' \
   && ! grep -qx "$AB1" "$FAKE_UPLOADS"; then
  ok "publish stops at MIRROR_PUBLISH_BUDGET: the rows left warn, stay missing and make it red"
else cat "${T}/p6.out"; no "publish stops at MIRROR_PUBLISH_BUDGET"; fi

# --- VNtyper's archive -------------------------------------------------------------
# The real pin of positive.bam (check holds the row to it); the fake script
# never yields the bytes, so these runs cover the failures only.
VS=$(sed -n 's/^ *positive.bam) echo ".* \([0-9a-f]\{64\}\)" ;;$/\1/p' "${REPO}/tests/smoke/vntyper_testdata.sh")
{ echo "$H"; printf 'case/v/positive.bam\t%s\t6194149\tvntyper:positive.bam\tmirror-%s-v.bam\tvntyper-1\n' "$VS" "${VS:0:12}"; } > "${T}/vnt.tsv"
for mode in mismatch down; do
  rm -f "$FAKE_VNT_LOG"
  FAKE_VNT=$mode MIRROR_LIST="${T}/vnt.tsv" run "v-${mode}" mirror-first publish fixture-test
  calls=$(wc -l < "$FAKE_VNT_LOG" | tr -d ' ')
  if [ "$mode" = mismatch ]; then
    if [ "$RC" -ne 0 ] && has v-mismatch '::error::Mirror: case/v/positive.bam: vntyper_testdata.sh positive.bam: .*the list pins' && [ "$calls" -eq 1 ]; then
      ok "publish, VNtyper's archive fails its sha256: red, and not tried again (${calls} call)"
    else cat "${T}/v-mismatch.out"; no "publish, VNtyper's archive fails its sha256: red, one call (got ${calls})"; fi
  else
    if [ "$RC" -ne 0 ] && has v-down '::warning::Mirror: case/v/positive.bam: vntyper_testdata.sh positive.bam failed 2 times' && [ "$calls" -eq 2 ] \
       && has v-down '::error::Mirror: case/v/positive.bam: .*still missing'; then
      ok "publish, VNtyper's archive unreachable: a warning after 2 tries, then red, as it stays missing"
    else cat "${T}/v-down.out"; no "publish, VNtyper's archive unreachable: a warning after 2 tries (got ${calls})"; fi
  fi
done

# A VNtyper download that hangs is cut at the deadline too.
rm -f "$FAKE_VNT_LOG"
t0=$(date +%s)
FAKE_VNT=hang MIRROR_PUBLISH_BUDGET=2 MIRROR_LIST="${T}/vnt.tsv" run v-hang mirror-first publish fixture-test
secs=$(( $(date +%s) - t0 ))
calls=$(wc -l < "$FAKE_VNT_LOG" 2> /dev/null | tr -d ' ')
# The child must have started (once) and been cut by the deadline: a wrapper
# that never starts it would also end fast with the same warning.
if [ "$RC" -ne 0 ] && [ "$secs" -lt 20 ] && [ "${calls:-0}" -eq 1 ] \
   && has v-hang '::error::Mirror: case/v/positive.bam: .*still missing' \
   && has v-hang '::warning::Mirror: case/v/positive.bam:.*the time for this download ran out'; then
  ok "publish, a VNtyper download that hangs: started once, cut at MIRROR_PUBLISH_BUDGET (${secs} s), a warning, then red"
else cat "${T}/v-hang.out"; no "publish, a hanging VNtyper download must start once and stop at MIRROR_PUBLISH_BUDGET (${secs} s, ${calls:-0} call(s))"; fi

# --- build: sources ---------------------------------------------------------------
# A fake recipe writes the pinned bytes, or with FAKE_BUILD=other other
# bytes, and logs each run.
mkdir -p "${T}/build"
printf 'built file\n' > "${T}/built"
SD=$(sha "${T}/built") AD="mirror-$(printf %.12s "$(sha "${T}/built")")-d.cram"
cat > "${T}/build/hdr.sh" <<EOF2
echo x >> "${T}/build.log"
case "\${FAKE_BUILD:-}" in
  other) printf 'other\\n' > "\$1" ;;
  fail) echo "recipe exited nonzero" >&2; exit 1 ;;
  race) cp "${T}/built" "${T}/rel/${AD}"; echo "recipe exited nonzero after concurrent publish" >&2; exit 1 ;;
  *) cp "${T}/built" "\$1" ;;
esac
EOF2
{ echo "$H"; printf 'smoke/d.cram\t%s\t11\tbuild:hdr\t%s\tsmoke:SAMTOOLS_HTTPS_IMAGE\n' "$SD" "$AD"; } > "${T}/build.tsv"
export MIRROR_BUILD_DIR="${T}/build"
rm -f "${T}/rel/"* "${T}/build.log"; : > "$FAKE_UPLOADS"
for order in mirror-first live-first; do
  MIRROR_LIST="${T}/build.tsv" run "bs-${order}" "$order" seed smoke:SAMTOOLS_HTTPS_IMAGE
  if [ "$RC" -ne 0 ] && has "bs-${order}" '::error::Mirror: smoke/d.cram: the fixture release has no copy' && [ ! -e "${T}/build.log" ] && [ ! -e "${T}/w/mirror/smoke/d.cram" ]; then
    ok "${order}: a build: file missing from the release is red at seed, and its recipe does not run there"
  else cat "${T}/bs-${order}.out"; no "${order}: a build: file missing from the release is red at seed, without the recipe"; fi
done
MIRROR_LIST="${T}/build.tsv" FAKE_BUILD=other run bp1 mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has bp1 '::error::Mirror: smoke/d.cram: build:hdr gave sha256 .*the list pins' && [ ! -s "$FAKE_UPLOADS" ]; then
  ok "publish, a recipe that makes other bytes than the pin: red, nothing uploaded"
else cat "${T}/bp1.out"; no "publish, a recipe that makes other bytes: red"; fi
MIRROR_LIST="${T}/build.tsv" FAKE_BUILD=fail run bp1_fail mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has bp1_fail '::error::Mirror: smoke/d.cram: .* still missing' && [ ! -s "$FAKE_UPLOADS" ]; then
  ok "publish, a build: recipe that exits nonzero and stays missing: red"
else cat "${T}/bp1_fail.out"; no "publish, a build: recipe that exits nonzero and stays missing: red"; fi
MIRROR_LIST="${T}/build.tsv" FAKE_UPLOAD=fail run bp1_upfail mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has bp1_upfail '::error::Mirror: smoke/d.cram: .* still missing' && [ ! -e "${T}/rel/${AD}" ]; then
  ok "publish, a build: upload that fails and stays missing: red"
else cat "${T}/bp1_upfail.out"; no "publish, a build: upload that fails and stays missing: red"; fi
MIRROR_LIST="${T}/build.tsv" FAKE_BUILD=race run bp1_race mirror-first publish fixture-test
if [ "$RC" -eq 0 ] && has bp1_race 'another run uploaded' && [ "$(sha "${T}/rel/${AD}")" = "$SD" ]; then
  ok "publish, a build: recipe that fails after a concurrent publisher uploaded the asset: green"
else cat "${T}/bp1_race.out"; no "publish, a build: recipe that fails after a concurrent publisher uploaded: green"; fi
rm -f "${T}/rel/${AD}"
MIRROR_LIST="${T}/build.tsv" FAKE_UPLOAD=race run bp1_uprace mirror-first publish fixture-test
if [ "$RC" -eq 0 ] && has bp1_uprace 'another run uploaded' && [ "$(sha "${T}/rel/${AD}")" = "$SD" ]; then
  ok "publish, a build: upload that loses a race to a concurrent publisher: green"
else cat "${T}/bp1_uprace.out"; no "publish, a build: upload race to a concurrent publisher: green"; fi
rm -f "${T}/rel/${AD}"; : > "$FAKE_UPLOADS"
MIRROR_LIST="${T}/build.tsv" run bp2 mirror-first publish fixture-test
if [ "$RC" -eq 0 ] && grep -qx "$AD" "$FAKE_UPLOADS" && [ "$(sha "${T}/rel/${AD}")" = "$SD" ]; then
  ok "publish: a build: row is made by its recipe, held to its sha256 and uploaded"
else cat "${T}/bp2.out"; no "publish: a build: row is made by its recipe and uploaded"; fi
cp "${T}/rel/${AD}" "${T}/mirror/${AD}"
rm -f "${T}/build.log"
MIRROR_LIST="${T}/build.tsv" run bs2 live-first seed smoke:SAMTOOLS_HTTPS_IMAGE
if [ "$RC" -eq 0 ] && [ "$(sha "${T}/w/mirror/smoke/d.cram")" = "$SD" ] && [ ! -e "${T}/build.log" ] && ! has bs2 '::warning::'; then
  ok "live-first: a build: file comes from the release, into the mirror folder's smoke/, with no warning and no recipe run"
else cat "${T}/bs2.out"; no "a build: file is seeded from the release into smoke/"; fi

# --- image-smoke.sh: a wrong pin stops the row before its image runs ----------------
# A fake docker logs each call; the row reads its mirrored file over https
# (SAMTOOLS_HTTPS_IMAGE) and must get SMOKE_MIRROR. Red control: the release
# serves other bytes than the pin.
cat > "${T}/bin/docker" <<'EOF2'
#!/usr/bin/env bash
echo "$*" >> "$FAKE_DOCKER_LOG"
exit 0
EOF2
chmod +x "${T}/bin/docker"
# shellcheck disable=SC2016  # ${SMOKE_MIRROR} is row text, expanded in the container
printf 'SAMTOOLS_HTTPS_IMAGE\tnet\t-\tsamtools view -H "${SMOKE_MIRROR}/%s" > h.sam\tsame "control" 1 1\n' "$AD" > "${T}/smoke.tsv"
for pin in bad good; do
  if [ "$pin" = bad ]; then printf 'other bytes\n' > "${T}/mirror/${AD}"; else cp "${T}/built" "${T}/mirror/${AD}"; fi
  rm -rf "${T}/smoke-w"; : > "${T}/docker.log"; RC=0
  FAKE_DOCKER_LOG="${T}/docker.log" MIRROR_LIST="${T}/build.tsv" SMOKE_TABLE="${T}/smoke.tsv" SMOKE_WORK="${T}/smoke-w" \
    bash "${REPO}/scripts/ci/image-smoke.sh" SAMTOOLS_HTTPS_IMAGE > "${T}/smoke-${pin}.out" 2>&1 || RC=$?
  ran=$(grep -c '^run .*samtools view -H' "${T}/docker.log" || true)
  if [ "$pin" = bad ]; then
    if [ "$RC" -ne 0 ] && [ "$ran" -eq 0 ] && grep -q '::error::Mirror: smoke/d.cram' "${T}/smoke-bad.out" && grep -q 'the image did not run' "${T}/smoke-bad.out"; then
      ok "image-smoke.sh, a release copy whose sha256 is not the pin: the row fails at the check and its image never runs"
    else cat "${T}/smoke-bad.out" "${T}/docker.log"; no "image-smoke.sh, a copy that does not match the pin: the row fails before its image runs"; fi
  else
    if [ "$RC" -eq 0 ] && [ "$ran" -eq 1 ] && grep -q -- '-e SMOKE_MIRROR=https://mirror.test ' "${T}/docker.log" && [ "$(sha "${T}/smoke-w/in/mirror/smoke/d.cram")" = "$SD" ]; then
      ok "image-smoke.sh, the right pin: the file is checked, then the image runs once with SMOKE_MIRROR"
    else cat "${T}/smoke-good.out" "${T}/docker.log"; no "image-smoke.sh, the right pin: the image runs with SMOKE_MIRROR"; fi
  fi
done
# With retained SMOKE_WORK, replacing the mirror asset must still fail before
# the HTTPS row runs (a stale local cache in SMOKE_WORK must not bypass it).
printf 'replaced bytes\n' > "${T}/mirror/${AD}"
: > "${T}/docker.log"; RC=0
FAKE_DOCKER_LOG="${T}/docker.log" MIRROR_LIST="${T}/build.tsv" SMOKE_TABLE="${T}/smoke.tsv" SMOKE_WORK="${T}/smoke-w" \
  bash "${REPO}/scripts/ci/image-smoke.sh" SAMTOOLS_HTTPS_IMAGE > "${T}/smoke-retained.out" 2>&1 || RC=$?
ran=$(grep -c '^run .*samtools view -H' "${T}/docker.log" || true)
if [ "$RC" -ne 0 ] && [ "$ran" -eq 0 ] && grep -q '::error::Mirror: smoke/d.cram' "${T}/smoke-retained.out" && grep -q 'the image did not run' "${T}/smoke-retained.out"; then
  ok "image-smoke.sh, retained SMOKE_WORK with replaced mirror asset: re-checks SMOKE_MIRROR and fails before the image runs"
else cat "${T}/smoke-retained.out" "${T}/docker.log"; no "image-smoke.sh, retained SMOKE_WORK with replaced mirror asset: fails before the image runs"; fi
# Even for an https:// source row, an asset read via SMOKE_MIRROR must match on
# SMOKE_MIRROR itself rather than falling back to live.test and running with
# bad bytes at SMOKE_MIRROR.
cp "${T}/built" "${T}/live/d.cram"
{ echo "$H"; printf 'smoke/d.cram\t%s\t11\thttps://live.test/d.cram\t%s\tsmoke:SAMTOOLS_HTTPS_IMAGE\n' "$SD" "$AD"; } > "${T}/https-smoke.tsv"
rm -rf "${T}/smoke-w2"; : > "${T}/docker.log"; RC=0
FAKE_DOCKER_LOG="${T}/docker.log" MIRROR_LIST="${T}/https-smoke.tsv" SMOKE_TABLE="${T}/smoke.tsv" SMOKE_WORK="${T}/smoke-w2" \
  bash "${REPO}/scripts/ci/image-smoke.sh" SAMTOOLS_HTTPS_IMAGE > "${T}/smoke-nofallback.out" 2>&1 || RC=$?
ran=$(grep -c '^run .*samtools view -H' "${T}/docker.log" || true)
if [ "$RC" -ne 0 ] && [ "$ran" -eq 0 ] && grep -q '::error::Mirror: smoke/d.cram' "${T}/smoke-nofallback.out" && grep -q 'the image did not run' "${T}/smoke-nofallback.out"; then
  ok "image-smoke.sh, replaced SMOKE_MIRROR asset on an https source row: fails without falling back to source"
else cat "${T}/smoke-nofallback.out" "${T}/docker.log"; no "image-smoke.sh, replaced SMOKE_MIRROR asset on an https source row: fails without falling back to source"; fi

# --- fetch/: a pinned download og setup or a case takes from the mirror folder ---
# A fetch/sha256-HEX row stays in the mirror folder under that name (og setup
# finds it through OG_FETCH_CACHE, the cases through pinned_get). Red control:
# the release holds a copy whose sha256 is not the pin.
printf 'fetched file\n' > "${T}/live/f.json"
SF=$(sha "${T}/live/f.json") AF="mirror-${SF:0:12}-f.json"
{ echo "$H"; printf 'fetch/sha256-%s\t%s\t13\thttps://live.test/f.json\t%s\texomiser-1\n' "$SF" "$SF" "$AF"; } > "${T}/fetch.tsv"
if MIRROR_LIST="${T}/fetch.tsv" "$M" check > "${T}/fc.out" 2>&1; then ok "check: a fetch/sha256-HEX row that names its own sha256 passes"
else cat "${T}/fc.out"; no "check: a fetch/sha256-HEX row passes"; fi
{ echo "$H"; printf 'fetch/md5-0123456789abcdef0123456789abcdef\t%s\t13\thttps://live.test/f.json\t%s\texomiser-1\n' "$SF" "$AF"; } > "${T}/fetch-md5.tsv"
if MIRROR_LIST="${T}/fetch-md5.tsv" "$M" check > "${T}/fc5.out" 2>&1; then ok "check: a fetch/md5-HEX row passes"
else cat "${T}/fc5.out"; no "check: a fetch/md5-HEX row passes"; fi
refuse "a fetch/sha256- path that names another file's sha256" "fetch/sha256-${SB}\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
refuse "a fetch/ path that is not KIND-HEX" "fetch/f.json\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
refuse "a fetch/sha256- path with a short hex" "fetch/sha256-${SA:0:12}\t${SA}\t1\thttps://live.test/x\t${X}\texomiser-1"
for planted in wrong right; do
  if [ "$planted" = wrong ]; then printf 'other bytes!\n' > "${T}/mirror/${AF}"; else cp "${T}/live/f.json" "${T}/mirror/${AF}"; fi
  MIRROR_LIST="${T}/fetch.tsv" FAKE_DOWN=live.test run "fd-${planted}" mirror-first seed exomiser-1
  if [ "$planted" = wrong ]; then
    if [ "$RC" -ne 0 ] && [ ! -e "${T}/w/mirror/fetch/sha256-${SF}" ] && has fd-wrong '::error::Mirror: fetch/sha256-'; then
      ok "seed, a planted release copy of a fetch/ row with the wrong sha256 and the source down: red, nothing in the mirror folder"
    else cat "${T}/fd-wrong.out"; no "seed, a wrong release copy of a fetch/ row with the source down must be red"; fi
  elif [ "$RC" -eq 0 ] && [ "$(sha "${T}/w/mirror/fetch/sha256-${SF}")" = "$SF" ] && [ ! -e "${T}/w/genome/fetch" ]; then
    ok "seed, the right release copy of a fetch/ row: kept in the mirror folder under fetch/sha256-HEX, nothing else placed"
  else cat "${T}/fd-right.out"; no "seed, a fetch/ row lands in the mirror folder"; fi
done
printf 'other bytes!\n' > "${T}/mirror/${AF}"
MIRROR_LIST="${T}/fetch.tsv" run fd-live mirror-first seed exomiser-1
if [ "$RC" -eq 0 ] && [ "$(sha "${T}/w/mirror/fetch/sha256-${SF}")" = "$SF" ] && has fd-live '::warning::Mirror: fetch/sha256-'; then
  ok "seed, a wrong release copy of a fetch/ row with the source up: a warning, and the source's checked copy"
else cat "${T}/fd-live.out"; no "seed, a wrong release copy with the source up: a warning and the source's copy"; fi
rm -f "${T}/rel/"*; : > "$FAKE_UPLOADS"
MIRROR_LIST="${T}/fetch.tsv" FAKE_DOWN=live.test run fp-down mirror-first publish fixture-test
if [ "$RC" -ne 0 ] && has fp-down "::error::Mirror: fetch/sha256-${SF}: ${AF} is still missing" && [ ! -s "$FAKE_UPLOADS" ]; then
  ok "publish, a fetch/ asset missing from the release while its source is down: red"
else cat "${T}/fp-down.out"; no "publish, a missing fetch/ asset with its source down: red"; fi
MIRROR_LIST="${T}/fetch.tsv" run fp-up mirror-first publish fixture-test
if [ "$RC" -eq 0 ] && grep -qx "$AF" "$FAKE_UPLOADS" && [ "$(sha "${T}/rel/${AF}")" = "$SF" ]; then
  ok "publish, a fetch/ asset with its source up: uploaded, held to its sha256"
else cat "${T}/fp-up.out"; no "publish, a fetch/ asset with its source up: uploaded"; fi

# --- pinned_get (tests/e2e/lib.sh): the mirror folder first, always checked ------
# pg MODE: pinned_get of https://live.test/f.json with fetch/sha256-SF in the
# mirror folder holding MODE (right, wrong or none); $T/pg.out gets the file.
pg() {
  rm -rf "${T}/pg" && mkdir -p "${T}/pg/mirror/fetch" "${T}/pg/work" "${T}/pg/genome"
  case "$1" in right) cp "${T}/live/f.json" "${T}/pg/mirror/fetch/sha256-${SF}" ;; wrong) printf 'other bytes!\n' > "${T}/pg/mirror/fetch/sha256-${SF}" ;; esac
  rm -f "${T}/pg.urls" "$FAKE_COUNT"; RC=0
  ( export REPO GENOME_DIR="${T}/pg/genome" SAMPLE=s FIXTURE_DIR="${T}/pg" E2E_WORK="${T}/pg/work" E2E_NOTES="${T}/pg/notes" \
      E2E_MIRROR_CACHE="${T}/pg/mirror" FAKE_LOG="${T}/pg.urls"
    # shellcheck source=e2e/lib.sh
    . "${REPO}/tests/e2e/lib.sh"
    pinned_get https://live.test/f.json "$SF" "${T}/pg/out" ) > "${T}/pg-$1.out" 2>&1 || RC=$?
}
pg right
if [ "$RC" -eq 0 ] && [ "$(sha "${T}/pg/out")" = "$SF" ] && [ ! -s "${T}/pg.urls" ]; then
  ok "pinned_get: the right copy in the mirror folder, no download"
else cat "${T}/pg-right.out"; no "pinned_get: the right copy in the mirror folder, no download"; fi
pg wrong
if [ "$RC" -ne 0 ] && [ ! -e "${T}/pg/out" ] && grep -q "pinned ${SF}" "${T}/pg-wrong.out"; then
  ok "pinned_get: a planted copy with the wrong sha256 is refused and removed: red"
else cat "${T}/pg-wrong.out"; no "pinned_get: a wrong planted copy must be red"; fi
pg none
if [ "$RC" -eq 0 ] && [ "$(sha "${T}/pg/out")" = "$SF" ] && [ "$(grep -c live.test/f.json "${T}/pg.urls")" -eq 1 ]; then
  ok "pinned_get: no copy in the mirror folder: one download from the source, checked"
else cat "${T}/pg-none.out"; no "pinned_get: no copy, one checked download"; fi
echo changed >> "${T}/live/f.json"
pg none
if [ "$RC" -ne 0 ] && [ ! -e "${T}/pg/out" ]; then ok "pinned_get: a source whose bytes moved off the pin: red"
else cat "${T}/pg-none.out"; no "pinned_get: a source off its pin must be red"; fi

# --- pypgx_bundle (tests/e2e/lib.sh): step 32 accepts the unpacked archive -----
# The archive of the tag has no .git; step 32 runs `git describe --tags` on the
# bundle and refuses anything but PYPGX_BUNDLE_VERSION. Red control: before
# pypgx_bundle tagged its unpacked copy, the describe came back empty.
mkdir -p "${T}/pb/src/pypgx-bundle-x/1kgp" "${T}/pb/mirror/fetch" "${T}/pb/work" "${T}/pb/genome/reference"
printf 'panel\n' > "${T}/pb/src/pypgx-bundle-x/1kgp/panel.txt"
tar -czf "${T}/pb/b.tar.gz" -C "${T}/pb/src" pypgx-bundle-x
SPB=$(sha "${T}/pb/b.tar.gz")
cp "${T}/pb/b.tar.gz" "${T}/pb/mirror/fetch/sha256-${SPB}"
RC=0
# shellcheck disable=SC2016  # the inner bash expands its own variables
env REPO="$REPO" GENOME_DIR="${T}/pb/genome" SAMPLE=s FIXTURE_DIR="${T}/pb" E2E_WORK="${T}/pb/work" E2E_NOTES="${T}/pb/notes" \
  E2E_MIRROR_CACHE="${T}/pb/mirror" FAKE_LOG="${T}/pb.urls" SPB="$SPB" bash -c '
  . "${REPO}/tests/e2e/lib.sh"
  PYPGX_BUNDLE_SHA256=$SPB
  pypgx_bundle "$PYPGX_BUNDLE_VERSION" "${GENOME_DIR}/reference/pypgx-bundle"' > "${T}/pb.out" 2>&1 || RC=$?
B="${T}/pb/genome/reference/pypgx-bundle"
PBV=$(sed -n 's/^PYPGX_BUNDLE_VERSION=//p' "${REPO}/versions.env" | tr -d "\"'")
TAG=$(git -c safe.directory="$B" -C "$B" describe --tags 2> /dev/null || true)
# shellcheck disable=SC2016  # the grep pattern is step 32's literal line
if [ "$RC" -eq 0 ] && [ -s "${B}/1kgp/panel.txt" ] && [ -n "$PBV" ] && [ "$TAG" = "$PBV" ] && [ ! -s "${T}/pb.urls" ] \
  && grep -q 'BUNDLE_TAG=$(git -c safe.directory="$PYPGX_BUNDLE" -C "$PYPGX_BUNDLE" describe --tags' "${REPO}/scripts/32-pypgx.sh"; then
  ok "pypgx_bundle: the checked archive from the mirror folder unpacks to a bundle whose git describe --tags is ${PBV}, as step 32 checks"
else cat "${T}/pb.out"; no "pypgx_bundle: step 32's tag check must accept the unpacked bundle (describe '${TAG}', want '${PBV}')"; fi

# --- get of tests/e2e/exomiser-1.sh: a partial file left in place -------------
# A partial download left at the destination must not hide the checked copy
# in the mirror folder: with the source down, get still finishes from the
# mirror. Red control: before the fix get skipped the mirror copy whenever
# the destination was non-empty, then failed against the dead source.
mkdir -p "${T}/xg/mirror/fetch"
printf 'exomiser test release\n' > "${T}/xg/rel.zip"
SXG=$(sha "${T}/xg/rel.zip")
cp "${T}/xg/rel.zip" "${T}/xg/mirror/fetch/sha256-${SXG}"
head -c 5 "${T}/xg/rel.zip" > "${T}/xg/dest.zip"
awk '/^get\(\) \{/, /^}/' "${REPO}/tests/e2e/exomiser-1.sh" > "${T}/xg/get.sh"
# get checks with GNU `sha256sum -c --status` (the runner's); a stand-in
# keeps the test running where sha256sum lacks --status (macOS).
mkdir -p "${T}/xg/bin"
cat > "${T}/xg/bin/sha256sum" <<'EOF'
#!/usr/bin/env bash
[ "$*" = "-c --status" ] || exit 2
read -r want f
[ "$(shasum -a 256 "$f" 2> /dev/null | cut -d' ' -f1)" = "$want" ]
EOF
chmod +x "${T}/xg/bin/sha256sum"
RC=0
# shellcheck disable=SC2016  # the inner bash expands its own variables
env E2E_MIRROR_CACHE="${T}/xg/mirror" FAKE_DOWN=live.test PATH="${T}/xg/bin:${PATH}" XG="${T}/xg" SXG="$SXG" bash -c '
  . "${XG}/get.sh"
  get https://live.test/rel.zip "$SXG" "${XG}/dest.zip"' > "${T}/xg.out" 2>&1 || RC=$?
if [ -s "${T}/xg/get.sh" ] && [ "$RC" -eq 0 ] && [ "$(sha "${T}/xg/dest.zip")" = "$SXG" ]; then
  ok "exomiser-1 get: a partial file at the destination is replaced by the mirror folder's checked copy, the source down"
else cat "${T}/xg.out"; no "exomiser-1 get: a partial file at the destination must be replaced from the mirror folder"; fi

exit "$failed"
