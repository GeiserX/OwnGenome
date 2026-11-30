#!/usr/bin/env bash
# validate-setup.sh and a Nextflow work directory on another disk (-w).
# run-all.sh hands validate-setup.sh the work directory its run gives
# Nextflow, as NXF_WORK: -w or -work-dir, else NXF_WORK, else
# work. Nextflow resolves a relative work path against its file root or its
# physical launch directory. Before,
# validate-setup.sh looked for a resume only at <sample>/nextflow/work and
# measured free space only where GENOME_DIR is, so:
#   1. a resume whose work directory is elsewhere, with GENOME_DIR under the
#      200 GB minimum, was a FAIL and stopped run-all.sh; it is a WARN. A
#      resume needs the sample's own Nextflow cache too, and its last log
#      (<sample>/nextflow/.nextflow.log) must name that work directory, so a
#      shared work directory that holds only other samples' tasks is no resume;
#   2. a work disk under the minimum was never seen; it is a FAIL on a fresh
#      run and a WARN on a resume, and a work directory on GENOME_DIR's disk
#      adds no second line. A disk with 0 free, either one, is a FAIL, on a
#      resume too;
#   3. run-all.sh passes -w (absolute or relative) and NXF_WORK on, so the
#      resume of case 1 starts Nextflow instead of stopping at validation.
# A df in front of the fake one answers per path: the work disk's paths get
# FAKE_FREE_WORK_GB on mount /work-disk, every other path FAKE_FREE_GB on /.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
WDISK="${CASE_WORK}/workdisk"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
mkdir -p "$WDISK"

mkdir -p "${CASE_WORK}/df-bin"
cat > "${CASE_WORK}/df-bin/df" <<SHIM
#!/usr/bin/env bash
p=\${*: -1}
echo "Filesystem 1024-blocks Used Available Capacity Mounted on"
case "\$p" in
  ${WDISK}|${WDISK}/*) echo "workfs 4294967296 0 \$(( \${FAKE_FREE_WORK_GB:?} * 1048576 )) 0% /work-disk" ;;
  *) echo "fakefs 4294967296 0 \$(( \${FAKE_FREE_GB:?} * 1048576 )) 0% /" ;;
esac
SHIM
chmod +x "${CASE_WORK}/df-bin/df"
# with_free GENOME_GB WORK_GB COMMAND...: run COMMAND with that much free on each disk.
with_free() { local g=$1 w=$2; shift 2; PATH="${CASE_WORK}/df-bin:${PATH}" FAKE_FREE_GB=$g FAKE_FREE_WORK_GB=$w "$@"; }
# nf_log DIR [LOG]: the sample's last Nextflow log (default .nextflow.log) names DIR as its work directory,
# in the line Nextflow 26.10.5 writes at the start of every run.
nf_log() {
  printf 'Nov-27 04:40:42.300 [main] DEBUG nextflow.Session - Work-dir: %s [ext2/ext3]\n' "$1" > "${G}/sample1/nextflow/${2:-.nextflow.log}"
}

# 1. GENOME_DIR under the minimum, the run's work directory elsewhere and there: a resume.
WD="${WDISK}/owngenome/sample1"
mkdir -p "${WD}/ab"
# A -w directory that several samples share holds another sample's tasks, so it
# is never empty. Without this sample's own Nextflow cache it is no resume of
# this sample: a fresh run under the minimum on both disks fails.
SHARED="${WDISK}/shared"
mkdir -p "${SHARED}/cd/0123"
with_free 150 150 run_expect 1 shared-fresh env NXF_WORK="$SHARED" "${SCRIPTS}/validate-setup.sh" sample1
output_has shared-fresh '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_has shared-fresh "\[FAIL\].*Free disk space for Nextflow's work directory ${SHARED}: 150 GB, under the 200 GB minimum"
output_lacks shared-fresh 'a resume'
# A resume is the work directory's tasks plus the cache that run-all.sh's
# Nextflow keeps in the sample's launch directory, which -resume reads.
mkdir -p "${G}/sample1/nextflow/.nextflow/cache/5e55-10n/db"
nf_log "$WD"
with_free 150 600 run_expect 0 resume-elsewhere env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-elsewhere "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${WD} exists: a resume"
output_lacks resume-elsewhere '\[FAIL\].*Free disk space'
output_has resume-elsewhere "\[OK\].*Free disk space for Nextflow's work directory ${WD}: 600 GB in /work-disk"
# A full disk (0 free) fails on a resume too: it cannot write what the unfinished tasks need.
with_free 0 600 run_expect 1 resume-genome-full env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-genome-full '\[FAIL\].*Free disk space: 0 GB, under the 200 GB minimum \(500 GB'
with_free 600 0 run_expect 1 resume-work-full env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-work-full "\[FAIL\].*Free disk space for Nextflow's work directory ${WD}: 0 GB, under the 200 GB minimum"
# A sample that ran before in its own work directory, now run with a shared -w
# directory, reuses nothing from it: its last log names the other directory, so
# this is a fresh run. An older, rotated log (.nextflow.log.1) that names the
# shared directory does not count: -resume continues the last session.
nf_log "$SHARED" .nextflow.log.1
with_free 150 150 run_expect 1 stale-shared env NXF_WORK="$SHARED" "${SCRIPTS}/validate-setup.sh" sample1
output_has stale-shared '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_has stale-shared "\[FAIL\].*Free disk space for Nextflow's work directory ${SHARED}: 150 GB, under the 200 GB minimum"
output_lacks stale-shared 'a resume'
rm -f "${G}/sample1/nextflow/.nextflow.log.1"
# Without the log nothing names the session's work directory: no resume.
rm -f "${G}/sample1/nextflow/.nextflow.log"
with_free 150 600 run_expect 1 no-log env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has no-log '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
nf_log "$WD"
# The same directory reached through a link is the same work directory: Nextflow
# logs an absolute -w as given and a relative one from the physical launch directory.
ln -s "$WDISK" "${CASE_WORK}/wlink"
with_free 150 600 run_expect 0 resume-via-link env NXF_WORK="${CASE_WORK}/wlink/owngenome/sample1" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-via-link "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${CASE_WORK}/wlink/owngenome/sample1 exists: a resume"
# Each part of the rule guards a real input. A deleted <sample>/nextflow/.nextflow
# leaves no cache, so -resume reuses nothing: no resume.
mv "${G}/sample1/nextflow/.nextflow/cache" "${G}/sample1/nextflow/.nextflow/cache.off"
with_free 150 600 run_expect 1 no-cache env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has no-cache '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_lacks no-cache 'a resume'
mv "${G}/sample1/nextflow/.nextflow/cache.off" "${G}/sample1/nextflow/.nextflow/cache"
# A user who frees space by deleting work/'s contents keeps the cache and a log
# that names work/: an empty work directory holds no task to reuse, so no resume.
E="${WDISK}/owngenome/emptied"
mkdir -p "$E"
nf_log "$E"
with_free 150 600 run_expect 1 work-emptied env NXF_WORK="$E" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-emptied '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'
output_lacks work-emptied 'a resume'
rmdir "$E"
# The same symlinked -w on every run: Nextflow logs an absolute -w as given, so
# the log names the link path, and the run is a resume.
nf_log "${CASE_WORK}/wlink/owngenome/sample1"
with_free 150 600 run_expect 0 resume-link-as-given env NXF_WORK="${CASE_WORK}/wlink/owngenome/sample1" "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-link-as-given "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${CASE_WORK}/wlink/owngenome/sample1 exists: a resume"
nf_log "$WD"
# Control: without NXF_WORK the same run is not a resume, so the old FAIL stands.
with_free 150 600 run_expect 1 resume-unseen "${SCRIPTS}/validate-setup.sh" sample1
output_has resume-unseen '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum \(500 GB'

# 2. The work disk under the minimum: a FAIL on a fresh run, a WARN on a resume.
FRESH="${WDISK}/owngenome/fresh"
with_free 600 150 run_expect 1 work-low env NXF_WORK="$FRESH" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-low "\[FAIL\].*Free disk space for Nextflow's work directory ${FRESH}: 150 GB, under the 200 GB minimum"
output_has work-low '\[OK\].*Free disk space: 600 GB in /'
# A full work disk (0 free) is measured too, not skipped.
with_free 600 0 run_expect 1 work-full env NXF_WORK="$FRESH" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-full "\[FAIL\].*Free disk space for Nextflow's work directory ${FRESH}: 0 GB, under the 200 GB minimum"
# An empty work directory, made ahead of a first run, is no resume.
mkdir -p "$FRESH"
with_free 600 150 run_expect 1 work-empty env NXF_WORK="$FRESH" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-empty "\[FAIL\].*Free disk space for Nextflow's work directory ${FRESH}: 150 GB, under the 200 GB minimum"
rmdir "$FRESH"
with_free 600 150 run_expect 0 work-low-resume env NXF_WORK="$WD" "${SCRIPTS}/validate-setup.sh" sample1
output_has work-low-resume "\[WARN\].*Free disk space for Nextflow's work directory ${WD}: 150 GB, under the 200 GB minimum, but ${WD} exists"
# The default work directory sits on GENOME_DIR's disk: one line, as before.
with_free 600 150 run_expect 0 same-disk "${SCRIPTS}/validate-setup.sh" sample1
output_lacks same-disk "work directory"
# A full GENOME_DIR disk (0 free) is measured too, not skipped.
with_free 0 600 run_expect 1 genome-full "${SCRIPTS}/validate-setup.sh" sample1
output_has genome-full '\[FAIL\].*Free disk space: 0 GB, under the 200 GB minimum'
# A relative NXF_WORK is under <sample>/nextflow, where run-all.sh starts Nextflow.
mkdir -p "${G}/sample1/nextflow/rel/ab"
nf_log "${G}/sample1/nextflow/rel"
with_free 150 600 run_expect 0 relative env NXF_WORK=rel "${SCRIPTS}/validate-setup.sh" sample1
output_has relative "but ${G}/sample1/nextflow/rel exists"

# Check the expected work path as well as Bash/og parity. Each control can
# report its own failure even when an earlier one fails on a pre-fix validator.
validate="${SCRIPTS}/validate-setup.sh"
resolution_rc=0
resolution_case() { ( "$@" ) || resolution_rc=1; }
expect_resume() {
  local name=$1 work=$2
  shift 2
  mkdir -p "$work/ab"
  nf_log "$work"
  with_free 150 600 run_expect 0 "$name" "$@"
  output_has "$name" "but $work exists: a resume"
}
# Nextflow collapses link/.. before accessing the filesystem. The work
# directory is UTF-8 even though traversing the link would land elsewhere.
raw=$(printf '\377')
mkdir -p "${CASE_WORK}/logical/work" "${WDISK}/raw-${raw}/child" "${WDISK}/raw-${raw}/work"
ln -s "${WDISK}/raw-${raw}/child" "${CASE_WORK}/logical/link"
probe="${CASE_WORK}/workdir-probe"
cat > "$probe" <<'PROBE'
#!/usr/bin/env bash
printf 'workdir probe: %s\n' "$*" >> "$FAKE_DOCKER_LOG"
exit 42
PROBE
chmod +x "$probe"
check_lexical_parent() {
  run_expect 42 workdir-link-parent env CONTAINER_ENGINE="$probe" \
    NXF_WORK="${CASE_WORK}/logical/link/../work" "$validate" sample1
  [ "$(grep -c '^workdir probe: --version$' "$FAKE_DOCKER_LOG")" -eq 1 ] || fail 'workdir-link-parent did not reach the engine probe once'
}
resolution_case check_lexical_parent

# The tasks and session log belong to the normalized relative path.
mkdir -p "${WDISK}/other/child" "${WDISK}/other/rel/ab"
ln -s "${WDISK}/other/child" "${G}/sample1/nextflow/link"
resolution_case expect_resume relative-link-parent "${G}/sample1/nextflow/rel" \
  env NXF_WORK=link/../rel "$validate" sample1

# 3. run-all.sh passes -w on: the resume of case 1 reaches Nextflow.
use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
case "${*:2}" in
  "cat /usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json") echo '[{"LocusId": "HTT"}]' ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"
nf_log "$WD"
: > "$FAKE_DOCKER_LOG"
with_free 150 600 run_expect 0 run-all-w "${SCRIPTS}/run-all.sh" sample1 male -w "$WD"
output_has run-all-w "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${WD} exists"
output_lacks run-all-w 'setup validation failed'
grep -qF -- "-w ${WD}" <(grep '^nextflow :: ' "$FAKE_DOCKER_LOG") || fail "nextflow did not get -w ${WD}"
mkdir -p "${G}/sample1/nextflow/w2/ab"
nf_log "${G}/sample1/nextflow/w2"
: > "$FAKE_DOCKER_LOG"
with_free 150 600 run_expect 0 run-all-w-relative "${SCRIPTS}/run-all.sh" sample1 male -work-dir w2
output_has run-all-w-relative "but ${G}/sample1/nextflow/w2 exists"
# NXF_WORK in run-all.sh's environment names the work directory as -w does.
nf_log "$WD"
: > "$FAKE_DOCKER_LOG"
with_free 150 600 run_expect 0 run-all-env env NXF_WORK="$WD" "${SCRIPTS}/run-all.sh" sample1 male
output_has run-all-env "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but ${WD} exists"
output_lacks run-all-env 'setup validation failed'
# Control: the same run without -w is no resume (no <sample>/nextflow/work), so validation stops it.
rm -rf "${G}/sample1/nextflow/rel" "${G}/sample1/nextflow/w2"
with_free 150 600 run_expect 1 run-all-no-w "${SCRIPTS}/run-all.sh" sample1 male
output_has run-all-no-w 'setup validation failed'
launch="${WDISK}/physical/deep/launch"
mkdir -p "$(dirname "$launch")"
mv "${G}/sample1/nextflow" "$launch"
ln -s "$launch" "${G}/sample1/nextflow"

resolution_case expect_resume symlink-launch "${launch%/*}/work" \
  env NXF_WORK=../work "$validate" sample1
resolution_case expect_resume run-all-symlink-launch "${launch%/*}/work" \
  "${SCRIPTS}/run-all.sh" sample1 male -w ../work
resolution_case expect_resume file-root-unset "$launch/work" \
  env -u NXF_FILE_ROOT -u NXF_WORK "$validate" sample1

root="${WDISK}/file-root"
mkdir -p "$root"
ln -s "${WDISK}/other/child" "$root/link"
resolution_case expect_resume file-root-absolute "$root/tasks" \
  env NXF_FILE_ROOT="$root/link/.." NXF_WORK=./tasks "$validate" sample1
resolution_case expect_resume file-root-default "$root/work" \
  env -u NXF_WORK NXF_FILE_ROOT="$root" "$validate" sample1
resolution_case expect_resume file-root-uri "$root/tasks" \
  env NXF_FILE_ROOT="file://$root" NXF_WORK=tasks "$validate" sample1
resolution_case expect_resume run-all-file-root "$root/tasks" \
  env NXF_FILE_ROOT="$root" NXF_WORK=ignored "${SCRIPTS}/run-all.sh" sample1 male -w ./tasks

check_invalid_root() {
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 file-root-relative env NXF_FILE_ROOT=relative NXF_WORK=./tasks "$validate" sample1
  output_has file-root-relative 'NXF_FILE_ROOT must be an absolute path or a path URI'
  [ ! -s "$FAKE_DOCKER_LOG" ] || fail 'file-root-relative reached the engine'
}
resolution_case check_invalid_root

# These inputs resolve to distinct paths. The old path handling could address
# the same inode but still report the unnormalized spelling as the work path.
resolution_case expect_resume leading-parent "${launch%/*}/leading-parent" \
  env NXF_WORK=../leading-parent "$validate" sample1
resolution_case expect_resume past-root "${WDISK}/past-root" \
  env NXF_WORK="/../../..${WDISK}/past-root" "$validate" sample1
resolution_case expect_resume trailing-slash "$launch/trailing" \
  env NXF_WORK="trailing/" "$validate" sample1
resolution_case expect_resume dot-segments "$launch/dots/work" \
  env NXF_WORK="./dots/./work/." "$validate" sample1

# With no launch directory yet, use its existing symlinked parent. The
# predicted work path falls on the work disk, so its free space is checked.
check_missing_launch() {
  mv "${G}/sample1" "${G}/sample1.saved"
  mkdir -p "${WDISK}/not-launched"
  ln -s "${WDISK}/not-launched" "${G}/sample1"
  with_free 600 150 run_rc missing-launch env NXF_WORK=../work "$validate" sample1
  rm -f "${G}/sample1"
  mv "${G}/sample1.saved" "${G}/sample1"
  expect_rc missing-launch 1
  output_has missing-launch "Free disk space for Nextflow's work directory ${WDISK}/not-launched/work: 150 GB"
}
resolution_case check_missing_launch

# The retained symlink is looked up after normalization. Its physical target
# is still invalid UTF-8, unlike the symlink removed in workdir-link-parent.
check_raw_target() {
  ln -s "${WDISK}/raw-${raw}/work" "${launch%/*}/raw-target"
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 retained-raw-target env NXF_WORK=../raw-target CONTAINER_ENGINE="$probe" "$validate" sample1
  output_has retained-raw-target 'work directory is not valid UTF-8'
  [ ! -s "$FAKE_DOCKER_LOG" ] || fail 'retained-raw-target reached the engine'
}
resolution_case check_raw_target
[ "$resolution_rc" -eq 0 ] || fail 'Nextflow work path resolution'

echo "PASS validate-setup.sh sees a -w work directory: a resume there is a WARN, its disk is checked, run-all.sh passes it on"
