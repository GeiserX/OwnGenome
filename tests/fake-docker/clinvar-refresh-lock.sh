#!/usr/bin/env bash
# ClinVar has one lock, clinvar/.refresh.lock, for the runs that read it and
# for everything that replaces it:
#   1. setup.sh --refresh clinvar waits while a run holds the lock, says so,
#      replaces nothing until the run ends, then finishes. A second reader
#      still gets in beside the first one while the refresh waits;
#   2. a full setup.sh with a whole ClinVar has nothing to write there, so it
#      does not wait for the run;
#   3. og recheck --rerun --refresh-clinvar holds the lock and starts setup.sh,
#      which needs it too: setup.sh takes it over instead of waiting for its
#      own parent for ever, and no run can start reading meanwhile;
#   4. the handover is checked: with the switch set and any other stdin,
#      setup.sh stops and replaces nothing;
#   5. a full setup.sh lets go of the lock while it pulls the images. A refresh
#      that starts then and dies halfway leaves clinvar/.refresh-incomplete:
#      setup.sh builds no subset from the files of two releases, and only a
#      whole refresh removes that marker.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
C="${G}/clinvar"
LOCK="${C}/.refresh.lock"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
use_output_hook

# og builds the conflicting subset: a stand-in for each Linux build bin/.og
# lacks satisfies setup.sh's og check, and goes when the case ends.
OGDIR="${REPO_ROOT}/bin/.og"
TREE=$("${REPO_ROOT}/rust/og.sh" tree-hash) || fail "could not compute the rust/ tree hash"
STANDINS=()
holder=""
trap 'if [ -n "$holder" ]; then kill "$holder" 2>/dev/null || true; fi; for f in "${STANDINS[@]}"; do rm -f "$f"; done' EXIT
for a in x86_64 aarch64; do
  [ ! -e "${OGDIR}/og-linux-${a}" ] || continue
  mkdir -p "$OGDIR"
  printf 'stand-in og-tree-hash:%s;\n' "$TREE" > "${OGDIR}/og-linux-${a}"; chmod 755 "${OGDIR}/og-linux-${a}"
  STANDINS+=("${OGDIR}/og-linux-${a}")
done

SERVED="${CASE_WORK}/served"
mkdir -p "$SERVED"
printf '##fileformat=VCFv4.1\n##fileDate=2026-09-28\n##source=ClinVar\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t1\tA\tG\t.\t.\tCLNSIG=Pathogenic\n' \
  | gzip -c > "${SERVED}/clinvar.vcf.gz"
printf 'new index\n' > "${SERVED}/clinvar.vcf.gz.tbi"
export FAKE_DOWNLOAD_DIR=$SERVED

# wait_for FILE|PATTERN...: up to 60 s for a file, or for a line in one.
wait_for() {
  local i
  for ((i = 0; i < 600; i++)); do
    if [ "$#" -eq 1 ]; then [ ! -e "$1" ] || return 0; else ! grep -qE -- "$2" "$1" 2>/dev/null || return 0; fi
    sleep 0.1
  done
  return 1
}
# hold_shared FILE READY RELEASE: what run-all.sh does with flock -s, in perl,
# so the case also runs where flock(1) is missing: hold the lock from READY
# until RELEASE exists.
hold_shared() {
  exec perl -e 'use Fcntl qw(:flock); open(F, ">>", $ARGV[0]) or die; flock(F, LOCK_SH) or die;
    open(R, ">", $ARGV[1]) or die; close R; for (1..3000) { last if -e $ARGV[2]; select(undef, undef, undef, 0.1) }' "$@"
}

# 1. A refresh by hand waits for a run that reads ClinVar
echo 2025-01-01 > "${C}/RELEASE"
before=$(cd "$C" && cksum clinvar.vcf.gz clinvar_chr.vcf.gz clinvar_pathogenic_chr.vcf.gz RELEASE)
hold_shared "$LOCK" "${CASE_WORK}/ready" "${CASE_WORK}/release" &
holder=$!
wait_for "${CASE_WORK}/ready" || fail "the reader never took ${LOCK}"
timeout 240 "${SCRIPTS}/setup.sh" --refresh clinvar "$G" > "${CASE_WORK}/by-hand.out" 2>&1 &
refresh=$!
wait_for "${CASE_WORK}/by-hand.out" 'Waiting for .*/clinvar/[.]refresh[.]lock \(held by a run|ClinVar refreshed' \
  || fail "the refresh neither waited nor ended: $(cat "${CASE_WORK}/by-hand.out")"
[ "$(cd "$C" && cksum clinvar.vcf.gz clinvar_chr.vcf.gz clinvar_pathogenic_chr.vcf.gz RELEASE)" = "$before" ] \
  || fail "setup.sh --refresh clinvar replaced the files a run was reading"
perl -e 'use Fcntl qw(:flock); open(F, "<", $ARGV[0]) or die; exit(flock(F, LOCK_SH | LOCK_NB) ? 0 : 1)' "$LOCK" \
  || fail "a waiting refresh kept a second reader out"

# 2. A full setup with a whole ClinVar goes on beside the run
timeout 240 "${SCRIPTS}/setup.sh" --no-clinical-data "$G" > "${CASE_WORK}/full.out" 2>&1 &
full=$!
wait_for "${CASE_WORK}/full.out" 'Phase 3: |Waiting for .*[.]refresh[.]lock' || fail "setup never reached Phase 3: $(cat "${CASE_WORK}/full.out")"
grep -q 'Phase 3: ' "${CASE_WORK}/full.out" || fail "setup with a whole ClinVar waited for the run: $(cat "${CASE_WORK}/full.out")"
kill "$full" 2>/dev/null || true
wait "$full" 2>/dev/null || true

: > "${CASE_WORK}/release"
wait "$holder"; holder=""
rc=0; wait "$refresh" || rc=$?
cat "${CASE_WORK}/by-hand.out"
[ "$rc" -eq 0 ] || fail "the refresh exited ${rc} after the run ended"
[ "$(cat "${C}/RELEASE")" = 2026-09-28 ] || fail "the refresh after the wait did not install the new release"

# 3. The refresh recheck starts: same lock, no deadlock
# The setup.sh recheck runs tries, on its way, to read ClinVar as a run would.
export PROBE="${CASE_WORK}/probe"
cat > "${CASE_WORK}/setup-probe.sh" <<SETUP
#!/usr/bin/env bash
perl -e 'use Fcntl qw(:flock); open(F, "<", \$ARGV[0]) or die; print flock(F, LOCK_SH | LOCK_NB) ? "free\n" : "held\n"' "${LOCK}" > "\$PROBE"
exec "${SCRIPTS}/setup.sh" "\$@"
SETUP
chmod +x "${CASE_WORK}/setup-probe.sh"
echo 2025-01-01 > "${C}/RELEASE"
printf 'key\tvalue\nCLINVAR_RELEASE\t2025-01-01\n' > "${G}/sample1/run_manifest.tsv"
run_rc nested timeout 120 "${REPO_ROOT}/bin/og" recheck --sample sample1 --genome-dir "$G" \
  --offline "${REPO_ROOT}/tests/fixtures/recheck/offline-nothing-newer.json" \
  --rerun --refresh-clinvar --setup-script "${CASE_WORK}/setup-probe.sh"
[ "$RC" -ne 124 ] || fail "og recheck --refresh-clinvar never ended: setup.sh waits for the lock its parent holds"
output_has nested 'ClinVar refreshed'
output_lacks nested 'Waiting for .*[.]refresh[.]lock'
[ "$(cat "${C}/RELEASE")" = 2026-09-28 ] || fail "the refresh recheck started did not install the new release"
[ "$(cat "$PROBE")" = held ] || fail "a run could read ClinVar while recheck refreshed it"

# 4. The switch alone is not the lock
echo 2025-01-01 > "${C}/RELEASE"
OWNGENOME_CLINVAR_LOCK=stdin run_expect 1 not-handed timeout 120 "${SCRIPTS}/setup.sh" --refresh clinvar "$G" < /dev/null
output_has not-handed 'OWNGENOME_CLINVAR_LOCK is set, but stdin is not .*/clinvar/[.]refresh[.]lock'
[ "$(cat "${C}/RELEASE")" = 2025-01-01 ] || fail "setup.sh refreshed ClinVar under a lock it did not hold"

# 5. A refresh dies while a full setup pulls the images
# The first image question of setup.sh is that moment: this docker replaces
# one file as the refresh would, with its marker, and dies there.
FAKE=$(command -v docker)
mkdir -p "${CASE_WORK}/halfway-bin"
cat > "${CASE_WORK}/halfway-bin/docker" <<DOCKER
#!/usr/bin/env bash
if [ "\${1:-}" = image ] && [ ! -e "${CASE_WORK}/halfway" ]; then
  : > "${CASE_WORK}/halfway"
  : > "${C}/.refresh-incomplete"
  printf 'the next release\n' > "${C}/clinvar_chr.vcf.gz"
fi
exec "${FAKE}" "\$@"
DOCKER
chmod +x "${CASE_WORK}/halfway-bin/docker"
SUBSET="${C}/clinvar_conflicting_plp_chr.vcf.gz"
rm -f "$SUBSET" "${SUBSET}.tbi"
[ ! -e "${C}/.refresh-incomplete" ] || fail "the case starts with a marker"
run_rc halfway env PATH="${CASE_WORK}/halfway-bin:${PATH}" timeout 240 "${SCRIPTS}/setup.sh" --no-clinical-data "$G"
[ -e "${CASE_WORK}/halfway" ] || fail "setup.sh asked for no image, so nothing was tested"
[ -f "${C}/.refresh-incomplete" ] || fail "setup.sh removed the marker of a refresh that did not finish"
[ ! -e "$SUBSET" ] || fail "setup.sh built the conflicting subset from the files of two releases"
output_has halfway 'A ClinVar refresh stopped before it had replaced every file'
run_expect 1 halfway-again timeout 240 "${SCRIPTS}/setup.sh" --no-clinical-data "$G"
output_has halfway-again 'ClinVar refresh is incomplete'
run_expect 0 halfway-refresh timeout 240 "${SCRIPTS}/setup.sh" --refresh clinvar "$G"
[ ! -e "${C}/.refresh-incomplete" ] && [ -e "$SUBSET" ] || fail "a whole refresh did not finish the one that died"
