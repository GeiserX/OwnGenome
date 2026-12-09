#!/usr/bin/env bash
# The order and the limits of the e2e downloads that have a mirror:
#   - scripts/ci/fixture-download.sh takes the files SHA256SUMS lists and
#     none of the mirror-* copies the fixture release also holds;
#   - mfetch of scripts/ci/e2e-run.sh with E2E_FETCH_ORDER=live-first gives
#     the source E2E_MIRROR_BUDGET seconds, so a source that trickles still
#     leaves the mirror its turn, with a ::warning::;
#   - setup_ancestry_panel of tests/e2e/lib.sh follows E2E_FETCH_ORDER: EBI
#     first on the scheduled runs, with a ::warning:: and the mirror when EBI
#     fails, and the mirror first otherwise.
# Fake gh, fetch, curl and og; no network, no docker.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
failed=0
ok() { echo "PASS: $1"; }
no() { echo "FAIL: $1"; failed=1; }
mkdir -p "${T}/bin"

# --- fixture-download.sh -------------------------------------------------------
cat > "${T}/bin/gh" <<'EOF'
#!/usr/bin/env bash
# Fake gh release download TAG -R R -D DIR --clobber [-p GLOB]...: the assets
# of $FAKE_REL that match a GLOB, or every one without -p.
[ "$1 $2" = "release download" ] || exit 1
shift 3
dir="" pats=()
while [ "$#" -gt 0 ]; do case "$1" in -R) shift 2 ;; -D) dir=$2; shift 2 ;; -p) pats+=("$2"); shift 2 ;; *) shift ;; esac; done
echo "download ${pats[*]:-ALL}" >> "$FAKE_GH_LOG"
for f in "$FAKE_REL"/*; do
  n=${f##*/} take=false
  [ "${#pats[@]}" -eq 0 ] && take=true
  for p in "${pats[@]}"; do
    # shellcheck disable=SC2254  # a glob, as gh reads -p
    case "$n" in $p) take=true ;; esac
  done
  $take && cp "$f" "$dir/"
done
exit 0
EOF
chmod +x "${T}/bin/gh"
mkdir -p "${T}/rel"
for f in fixture_ref.fa.gz HG002_slice.bam clinvar.vcf.gz; do echo "$f" > "${T}/rel/${f}"; done
(cd "${T}/rel" && sha256sum fixture_ref.fa.gz HG002_slice.bam clinvar.vcf.gz > SHA256SUMS)
head -c 1000 /dev/zero > "${T}/rel/mirror-0123456789ab-exomiser.zip.1"
echo x > "${T}/rel/mirror-0123456789ab-aadr.snp"
rc=0
PATH="${T}/bin:${PATH}" FAKE_REL="${T}/rel" FAKE_GH_LOG="${T}/gh.log" "${REPO}/scripts/ci/fixture-download.sh" fixture-test "${T}/fx" > "${T}/fd.out" 2>&1 || rc=$?
if [ "$rc" -eq 0 ] && [ -z "$(find "${T}/fx" -name 'mirror-*')" ] && (cd "${T}/fx" && sha256sum --quiet -c SHA256SUMS) \
   && [ "$(find "${T}/fx" -type f | wc -l | tr -d ' ')" -eq 4 ] && ! grep -q 'download ALL' "${T}/gh.log"; then
  ok "fixture-download: every file SHA256SUMS lists, no mirror-* asset, never a download of the whole release"
else cat "${T}/fd.out" "${T}/gh.log"; ls "${T}/fx"; no "fixture-download takes the fixture files only"; fi
# A SHA256SUMS that names a mirror copy or a glob is refused, not followed.
for bad in 'mirror-0123456789ab-aadr.snp' 'fixture_*'; do
  rm -rf "${T}/fx2"; cp "${T}/rel/SHA256SUMS" "${T}/SHA256SUMS.keep"
  echo "0000000000000000000000000000000000000000000000000000000000000000  ${bad}" >> "${T}/rel/SHA256SUMS"
  rc=0
  PATH="${T}/bin:${PATH}" FAKE_REL="${T}/rel" FAKE_GH_LOG="${T}/gh.log" "${REPO}/scripts/ci/fixture-download.sh" fixture-test "${T}/fx2" > "${T}/fd2.out" 2>&1 || rc=$?
  if [ "$rc" -ne 0 ] && grep -q 'not a fixture file name' "${T}/fd2.out"; then ok "fixture-download refuses a SHA256SUMS line naming '${bad}'"
  else cat "${T}/fd2.out"; no "fixture-download refuses '${bad}'"; fi
  mv "${T}/SHA256SUMS.keep" "${T}/rel/SHA256SUMS"
done

# --- mfetch, live-first ----------------------------------------------------------
RUN="${REPO}/scripts/ci/e2e-run.sh"
fns=$(sed -n '/^kill_tree() {/,/^}/p; /^within() {/,/^}/p; /^mfetch() {/,/^}/p' "$RUN")
[ "$(grep -c '^[a-z_]*() {' <<< "$fns")" -eq 3 ] || { echo "FAIL: kill_tree, within or mfetch is missing from e2e-run.sh"; exit 1; }
# mf ORDER SOURCE: mfetch with a fake fetch; SOURCE is up, down or slow (it
# trickles for 30 s). "EXIT SECONDS" out, its log in $T/mf.out.
mf() {
  (
    eval "$fns"
    # shellcheck disable=SC2329  # mfetch, loaded by the eval above, calls it
    fetch() {
      case "$1" in
        https://mirror.test/*) echo mirror > "$2" ;;
        *) case "$SRC" in up) echo source > "$2" ;; down) return 1 ;; slow) sleep 30; echo source > "$2" ;; esac ;;
      esac
    }
    export SRC=$2
    export E2E_FETCH_ORDER=$1 E2E_DATA_MIRROR=https://mirror.test E2E_MIRROR_BUDGET=2
    t0=$(date +%s) rc=0
    mfetch https://source.test/f.txt.gz "${T}/mf.file" md5 x > "${T}/mf.out" 2>&1 || rc=$?
    echo "$rc $(( $(date +%s) - t0 ))"
  )
}
read -r rc secs <<< "$(mf live-first slow)"
if [ "$rc" -eq 0 ] && [ "$secs" -lt 15 ] && grep -q '::warning::Data cache: f.txt.gz: the download from its source took more than 2 s' "${T}/mf.out" \
   && [ "$(cat "${T}/mf.file")" = mirror ]; then
  ok "live-first, a source that trickles: cut at E2E_MIRROR_BUDGET (2 s), a warning, then the mirror (${secs} s)"
else cat "${T}/mf.out"; no "live-first, a trickling source is cut and the mirror gets its turn (exit ${rc} after ${secs} s)"; fi
read -r rc secs <<< "$(mf live-first down)"
if [ "$rc" -eq 0 ] && grep -q '::warning::.*from its source failed' "${T}/mf.out" && [ "$(cat "${T}/mf.file")" = mirror ]; then
  ok "live-first, a source that is down: a warning, then the mirror"
else cat "${T}/mf.out"; no "live-first, a source that is down"; fi
read -r rc secs <<< "$(mf live-first up)"
if [ "$rc" -eq 0 ] && ! grep -q '::warning::' "${T}/mf.out" && [ "$(cat "${T}/mf.file")" = source ]; then
  ok "live-first, the source up: from the source, no warning"
else cat "${T}/mf.out"; no "live-first, the source up"; fi
read -r rc secs <<< "$(mf mirror-first down)"
if [ "$rc" -eq 0 ] && grep -q 'from the mirror' "${T}/mf.out" && [ "$(cat "${T}/mf.file")" = mirror ]; then
  ok "mirror-first: from the mirror, the source never asked"
else cat "${T}/mf.out"; no "mirror-first: from the mirror"; fi

# --- setup_ancestry_panel ------------------------------------------------------------
# A planted repo: the real versions.env, a fake og. og setup install
# --ancestry-panel writes the panel when EBI is up ($FAKE_EBI) and the
# network is not blocked, and passes blocked only with the panel in place.
FR="${T}/repo"
mkdir -p "${FR}/bin" "${T}/work" "${T}/genome" "${T}/fixture" "${T}/cases"
cp "${REPO}/versions.env" "${FR}/"
cat > "${FR}/bin/og" <<'EOF'
#!/usr/bin/env bash
if [ "${https_proxy:-}" = http://127.0.0.1:9 ]; then
  echo "og blocked" >> "$FAKE_OG_LOG"
  [ -s "$FAKE_PANEL" ] && { echo "panel in place"; exit 0; }
  echo "Downloading the panel"; echo "curl: (7) Failed to connect to 127.0.0.1 port 9" >&2; exit 1
fi
echo "og online" >> "$FAKE_OG_LOG"
[ "${FAKE_EBI:-up}" = up ] || { echo "curl: (7) Failed to connect to ftp.ebi.ac.uk port 443" >&2; exit 1; }
echo "Downloading the panel"; mkdir -p "${FAKE_PANEL%/*}"; echo panel > "$FAKE_PANEL"
EOF
cat > "${T}/bin/curl" <<'EOF'
#!/usr/bin/env bash
out=""
while [ "$#" -gt 0 ]; do case "$1" in -o) out=$2; shift 2 ;; *) shift ;; esac; done
echo "curl" >> "$FAKE_OG_LOG"
echo panel > "$out"
EOF
chmod +x "${FR}/bin/og" "${T}/bin/curl"
PANEL_SHA=$(echo panel | sha256sum | cut -d' ' -f1)
# panel NAME ORDER EBI: the case, its output in $T/NAME.out, what it asked
# in $T/NAME.log.
panel() {
  local f="${T}/cases/${1}.sh" rc=0
  printf '. "%s/tests/e2e/lib.sh"\nHAPNEST_SHA256=%s\nsetup_ancestry_panel GRCh38_HAPNEST_reference "%s"\nfinish\n' "$REPO" "$PANEL_SHA" "${T}/genome/panel/p.tar.zst" > "$f"
  rm -rf "${T}/genome/panel"; : > "${T}/notes.md"; : > "${T}/${1}.log"
  PATH="${T}/bin:${PATH}" REPO="$FR" GENOME_DIR="${T}/genome" SAMPLE=HG002 FIXTURE_DIR="${T}/fixture" E2E_WORK="${T}/work" \
    E2E_NOTES="${T}/notes.md" E2E_DATA_MIRROR=https://mirror.test E2E_FETCH_ORDER="$2" FAKE_EBI="$3" \
    FAKE_PANEL="${T}/genome/panel/p.tar.zst" FAKE_OG_LOG="${T}/${1}.log" bash "$f" > "${T}/${1}.out" 2>&1 || rc=$?
  RC=$rc
}
panel live-up live-first up
if [ "$RC" -eq 0 ] && [ "$(cat "${T}/live-up.log")" = "og online" ] && ! grep -q '::warning::' "${T}/live-up.out" && grep -q 'ancestry panel from EBI' "${T}/notes.md"; then
  ok "panel, live-first with EBI up: from EBI, the mirror never asked, no warning"
else cat "${T}/live-up.out" "${T}/live-up.log"; no "panel, live-first with EBI up"; fi
panel live-down live-first down
if [ "$RC" -eq 0 ] && [ "$(tr '\n' ' ' < "${T}/live-down.log")" = "og online curl og blocked " ] && grep -q '::warning::Ancestry panel: the download from EBI failed' "${T}/live-down.out" \
   && grep -q 'ancestry panel from the mirror' "${T}/notes.md"; then
  ok "panel, live-first with EBI down: EBI first, a warning, then the mirror with the network blocked"
else cat "${T}/live-down.out" "${T}/live-down.log"; no "panel, live-first with EBI down"; fi
panel mirror-up mirror-first up
if [ "$RC" -eq 0 ] && [ "$(tr '\n' ' ' < "${T}/mirror-up.log")" = "curl og blocked " ] && ! grep -q '::warning::' "${T}/mirror-up.out"; then
  ok "panel, mirror-first: the mirror, then setup with the network blocked; EBI never asked"
else cat "${T}/mirror-up.out" "${T}/mirror-up.log"; no "panel, mirror-first"; fi

exit "$failed"
