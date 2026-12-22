#!/usr/bin/env bash
# Step 06 (scripts/06-clinvar-screen.sh) never publishes a partial or
# mismatched ClinVar screen:
#   - a failed first bcftools of a nested pipeline (view | norm when ClinVar
#     is normalised, view | norm when the sample is filtered, annotate | view
#     when the hits are written), or of the probe for PASS records, fails the
#     step and leaves no hits file. The container's sh has no pipefail, so each
#     pipeline must run in bash with pipefail; a failed probe read as "no PASS
#     record" would switch the filter to '.,PASS';
#   - two samples screened at the same time against a normalised ClinVar
#     older than its source build it once, and the published VCF and its
#     .tbi come from that one write (with flock, which every Linux runner
#     has; a mkdir lock is not exclusive with the uutils mkdir of Ubuntu
#     26.04);
#   - every build holds lock_acquire's folder clinvar/.norm.lock.d, and flock
#     on clinvar/.norm.lock too where flock is installed, so a run with flock
#     and a run without it exclude each other; the folder is removed after;
#   - a build that stops between its two moves leaves a copy the next run
#     rebuilds, never an old VCF beside a new .tbi;
#   - a .norm.lock the user can read but not write does not stop a rebuild,
#     and one they cannot read stops it with an error that names the file;
#   - a stale copy in a clinvar/ folder the user cannot write stops the step;
#   - a rerun that stops while it publishes never leaves the cDNA read check of
#     the earlier run beside the new hits: the hits have their own check, or none;
#   - the sample's contigs come from its records, not its index, so an index
#     older than the VCF (one that misses chr17) does not drop chr17 from
#     the screen.
# The docker run hook runs each container command for real, with /genome
# mapped to GENOME_DIR and a fake bcftools and og first on PATH. The fake
# tools write plain text and stamp every write with an id, which an index
# copies, so a VCF and a .tbi of two different writes can be told apart.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
C="${GENOME_DIR}/clinvar"
NORM="${C}/clinvar_pathogenic_chr.norm.vcf.gz"
seed_reference "$GENOME_DIR"
# chr17 too, the contig the stale-index case below hides.
printf 'chr17\t83257441\t253105752\t60\t61\n' >> "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
seed_clinvar "$GENOME_DIR"
# The fake indexer copies the write ID from each VCF, including both staged inputs.
for sample in sample1 sample2; do
  seed_sample "$GENOME_DIR" "$sample"
  printf '##write=%s\n' "$sample" > "$GENOME_DIR/$sample/vcf/$sample.vcf.gz"
done

TOOLS="${CASE_WORK}/tools"
mkdir -p "$TOOLS"
export FAKE_TOOL_LOG="${CASE_WORK}/tools.log"

# bcftools: writes a header and a write id to -o (or stdout), indexes by
# copying the data file's id into FILE.tbi (with --write-index, into the
# index of the file it writes), and fails like the real one on a
# missing input. FAKE_FAIL (a regex over the arguments) makes the matching
# call write a header and exit 1. FAKE_NORM_SLEEP slows the norm that
# writes the normalised ClinVar, to hold two runs in that window together.
# That norm also fails unless the run holds the build lock: the folder
# clinvar/.norm.lock.d with its pid file, and, when flock is on PATH, the
# flock on clinvar/.norm.lock (a second open of the file cannot take it).
# ClinVar's index lists chr1 and chr17. A sample's index lists the contigs
# of FAKE_SAMPLE_INDEX and its records are on those of FAKE_SAMPLE_CHROMS
# (both chr1 by default), and a view with -T logs the target contigs.
cat > "${TOOLS}/bcftools" <<'TOOL'
#!/usr/bin/env bash
set -uo pipefail
args="$*"
printf '%s\n' "bcftools ${args}" >> "$FAKE_TOOL_LOG"
if [ -n "${FAKE_FAIL:-}" ] && [[ "$args" =~ $FAKE_FAIL ]]; then
  printf '##fileformat=VCFv4.2\n'
  echo "fake bcftools: failing on purpose: ${args}" >&2
  exit 1
fi
sub=$1
shift
out="" last="" h=false n=false s=false windex="" targets=""
while [ $# -gt 0 ]; do
  case "$1" in
    -o) out=$2; shift 2; continue ;;
    --write-index=*) windex=${1#--write-index=}; shift; continue ;;
    -T) targets=$2 ;;
    -h) h=true ;;
    -n) n=true ;;
    -s) s=true ;;
  esac
  last=$1
  shift
done
# No file after the options (or -): bcftools reads stdin.
case "$last" in -*|"") last=-; cat > /dev/null ;; esac
if [ "$last" != - ] && [ ! -e "$last" ]; then echo "fake bcftools: ${last}: No such file" >&2; exit 1; fi
if [ -n "$targets" ] && [ -f "$targets" ]; then
  printf 'targets of %s: %s\n' "${last##*/}" "$(cut -f1 "$targets" | tr '\n' ' ')" >> "$FAKE_TOOL_LOG"
fi
case "$sub" in
  index)
    if $s && [[ "${last##*/}" == clinvar* ]]; then printf 'chr1\t248956422\t3\nchr17\t83257441\t2\n'
    elif $s; then for c in ${FAKE_SAMPLE_INDEX:-chr1}; do printf '%s\t.\t3\n' "$c"; done
    elif $n; then echo 3
    else grep -m1 '^##write=' "$last" > "${last}.tbi" || { echo "fake bcftools: ${last} has no write id" >&2; exit 1; }
    fi
    exit 0 ;;
  view)
    if $h; then printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'; exit 0; fi
    case " ${args} " in *" -H "*) printf 'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'; exit 0 ;; esac ;;
  query)
    case "$args" in *%CHROM*) for c in ${FAKE_SAMPLE_CHROMS:-chr1}; do printf '%s\n' "$c"; done ;; esac
    [ -z "$out" ] || : > "$out"; exit 0 ;;
esac
if [ "$sub" = norm ] && [[ "$out" == *clinvar_pathogenic_chr.norm* ]]; then
  lock="${GENOME_DIR}/clinvar/.norm.lock"
  [ -f "${lock}.d/pid" ] || { echo "fake bcftools: building without the folder lock ${lock}.d" >&2; exit 1; }
  if command -v flock >/dev/null 2>&1 && flock -n "$lock" true; then
    echo "fake bcftools: building without the flock on ${lock}" >&2; exit 1
  fi
  /bin/sleep "${FAKE_NORM_SLEEP:-0}"
fi
body=$(printf '##fileformat=VCFv4.2\n##write=%s.%s.%s\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' "$sub" "$$" "$RANDOM")
if [ -n "$out" ]; then printf '%s\n' "$body" > "$out"; else printf '%s\n' "$body"; fi
# --write-index: the index carries the write id of the file just written.
if [ -n "$windex" ]; then grep -m1 '^##write=' "$out" > "${out}.${windex}"; fi
TOOL

# og: the subcommands step 06 calls, writing what the step reads next.
cat > "${TOOLS}/og" <<'TOOL'
#!/usr/bin/env bash
set -uo pipefail
printf '%s\n' "og $*" >> "$FAKE_TOOL_LOG"
case "$1 $2" in
  "clinvar ref-check") echo "ClinVar build check: passed (fake)" ;;
  "clinvar join-adjacent")
    if [ "$4" = tag ]; then cat "$5"; else cat; fi ;;
  "clinvar hits")
    # FAKE_RESULT tells the hits of two runs apart.
    printf 'chrom\tpos\tref\talt\tgenotype%s\n' "${FAKE_RESULT:+ ${FAKE_RESULT}}" ;;
  "clinvar deep-intronic")
    cat > /dev/null
    printf 'chrom\tpos\tref\talt\tgenotype\n' ;;
  "clinvar conflicting-hits")
    # Step 06 always writes this table: "not checked" with --skip, else the rows of stdin.
    case " $* " in *" --skip "*) printf "# not checked: %s\\n" "${*##*--skip }" ;; *) cat > /dev/null ;; esac
    printf 'chrom\tpos\tref\talt\tgenotype\n' ;;
  "cdna check"|"cdna scan")
    # The check names the hits it read. FAKE_SCAN_FAIL stops the step after it.
    if [ "$2" = scan ] && [ -n "${FAKE_SCAN_FAIL:-}" ]; then echo "fake og: failing on purpose" >&2; exit 1; fi
    hits="" out=""
    while [ $# -gt 0 ]; do
      case "$1" in --hits) hits=$2 ;; --out) out=$2 ;; esac
      shift
    done
    if [ -n "$hits" ]; then { printf 'check of: '; cat "$hits"; } > "$out"; else printf 'header\n' > "$out"; fi ;;
  *) echo "fake og: no answer for: $*" >&2; exit 1 ;;
esac
TOOL
chmod +x "${TOOLS}/bcftools" "${TOOLS}/og"

# The docker run hook: each container path under /genome becomes the host
# path, /pgp-bin/og the fake og; the command runs from the sample's clinvar
# folder (step 06 runs og cdna with -w there and a relative --out).
cat > "${CASE_WORK}/hook-run" <<'HOOK'
#!/usr/bin/env bash
set -uo pipefail
shift   # the image
validator=''
while IFS= read -r v; do
  case "$v" in
    *:/pgp-input-validation.sh:ro) validator=${v%:/pgp-input-validation.sh:ro} ;;
    *:/genome/clinvar*) ;;
    *:/genome/*) [ -d "${v%%:*}/clinvar" ] && cd "${v%%:*}/clinvar" ;;
  esac
done <<<"${FAKE_DOCKER_VOLUMES:-}"
cmd=()
for a in "$@"; do
  if [ "$a" = /pgp-input-validation.sh ]; then
    [ -f "$validator" ] || { echo 'fixture: no input validator mounted' >&2; exit 1; }
    a=$validator
  fi
  a=${a//\/pgp-bin\/og/og}
  cmd+=("${a//\/genome\//${GENOME_DIR}/}")
done
PATH="${FAKE_TOOLS}:${PATH}" exec "${cmd[@]}"
HOOK
chmod +x "${CASE_WORK}/hook-run"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-run" FAKE_TOOLS="$TOOLS"

write_id() { grep -m1 '^##write=' "$1" 2>/dev/null || echo none; }
# wait_for FILE: wait up to 30 s for FILE to exist.
wait_for() {
  local _
  for _ in $(seq 60); do [ -e "$1" ] && return 0; /bin/sleep 0.5; done
  return 1
}
# stale_norm: a normalised ClinVar older than its source, and no screen yet.
stale_norm() {
  printf '##write=old\n' > "$NORM"
  printf '##write=old\n' > "${NORM}.tbi"
  touch -t 202001010000 "$NORM" "${NORM}.tbi"
  rm -rf "${GENOME_DIR}"/sample[12]/clinvar
  : > "$FAKE_TOOL_LOG"
}

# --- A full screen with the fake tools succeeds -------------------------------------
# The positive control: the cases below fail only because of the failure they plant.
run_rc clean "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc clean 0
[ -f "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf" ] || fail "a clean screen wrote no hits file"
[ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "a clean screen published a .tbi of another write than the normalised ClinVar"
[ ! -e "${C}/.norm.lock.d" ] || fail "a clean screen left the lock folder clinvar/.norm.lock.d behind"
docker_log_has '--cpus 2 --memory 2g .*/pgp-bin/og clinvar hits --table' \
  "hits table generation did not cap docker at 2 CPUs and 2 GB"

# --- A rerun that stops while it publishes ---------------------------------------------
# The step runs once, then again with another result, and stops after each
# publishing command in turn (a mv or rm that does its work, then fails).
D="${GENOME_DIR}/sample1/clinvar"
STOPS="${CASE_WORK}/stops"
mkdir -p "$STOPS"
for tool in mv rm; do
  real=$(command -v "$tool")
  # shellcheck disable=SC2016 # the wrapper expands its own $@ and FAKE_STOP_AFTER
  printf '#!/usr/bin/env bash\n"%s" "$@" || exit\n[ -z "${FAKE_STOP_AFTER:-}" ] || ! [[ "%s ${*##*/}" =~ $FAKE_STOP_AFTER ]] || exit 1\n' \
    "$real" "$tool" > "${STOPS}/${tool}"
  chmod +x "${STOPS}/${tool}"
done
# files_of FILE: which run a published file is from: first, second or none.
files_of() {
  [ -e "$1" ] || { echo none; return; }
  case "$(cat "$1")" in *first*) echo first ;; *second*) echo second ;; *) echo unknown ;; esac
}
rm -rf "$D"
FAKE_RESULT=first run_rc publish-first "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc publish-first 0
FIRST="${CASE_WORK}/first"
cp -R "$D" "$FIRST"
first_id=$(write_id "${FIRST}/sample1_clinvar_hits.vcf")
# name|the command it stops after|hits VCF, hits table and check table then there
for stop in \
  "built||first first first" \
  "old-check-removed|^rm -f sample1_clinvar_cdna_check\.tsv$|first first none" \
  "hits-vcf-published|^mv sample1_clinvar_hits\.vcf\.part sample1_clinvar_hits\.vcf$|second first none" \
  "hits-table-published|^mv sample1_clinvar_hits\.tsv\.part sample1_clinvar_hits\.tsv$|second second none" \
  "check-published|^mv sample1_clinvar_cdna_check\.tsv\.part sample1_clinvar_cdna_check\.tsv$|second second second"; do
  IFS='|' read -r name after want <<<"$stop"
  rm -rf "$D"
  cp -R "$FIRST" "$D"
  scan_fail=""
  [ -n "$after" ] || scan_fail=1
  PATH="${STOPS}:${PATH}" FAKE_RESULT=second FAKE_STOP_AFTER=$after FAKE_SCAN_FAIL=$scan_fail \
    run_rc "stop-${name}" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  [ "$RC" -ne 0 ] || fail "${name}: the planted stop never happened"
  vcf=second
  [ "$(write_id "${D}/sample1_clinvar_hits.vcf")" != "$first_id" ] || vcf=first
  table=$(files_of "${D}/sample1_clinvar_hits.tsv")
  check=$(files_of "${D}/sample1_clinvar_cdna_check.tsv")
  [ "$check" = none ] || [ "$check $check" = "$vcf $table" ] ||
    fail "${name}: the check of the ${check} run stands beside the hits of the ${vcf} (VCF) and ${table} (table) run"
  [ "$vcf $table $check" = "$want" ] || fail "${name}: found hits VCF, hits table and check '${vcf} ${table} ${check}', expected '${want}'"
  echo "a rerun stopped at ${name} leaves hits VCF ${vcf}, hits table ${table}, check ${check}: PASS"
done
# The same rerun without a stop publishes all three, and no .part file is left.
FAKE_RESULT=second run_rc publish-second "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc publish-second 0
[ "$(files_of "${D}/sample1_clinvar_hits.tsv") $(files_of "${D}/sample1_clinvar_cdna_check.tsv")" = "second second" ] ||
  fail "a full rerun did not publish the new hits with their check"
[ -z "$(find "$D" -name '*.part')" ] || fail "a full rerun left .part files: $(find "$D" -name '*.part')"

# --- An index older than the VCF does not hide a contig ------------------------------
# The VCF holds records on chr1 and chr17, but its index was built before the
# chr17 records were added. The sample's records go to the screen on both.
rm -rf "${GENOME_DIR}/sample1/clinvar"
: > "$FAKE_TOOL_LOG"
FAKE_SAMPLE_INDEX=chr1 FAKE_SAMPLE_CHROMS='chr1 chr17' run_rc stale-index "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc stale-index 0
grep -q '^targets of sample1\.vcf\.gz: chr1 chr17 $' "$FAKE_TOOL_LOG" ||
  fail "with an index that misses chr17, step 06 left chr17 out of the sample's targets: $(grep '^targets of sample1' "$FAKE_TOOL_LOG")"
echo "an index older than the VCF does not drop a contig from the screen: PASS"

# The callset may be read-only even when the screen can write its output.
if [ "$(id -u)" -ne 0 ]; then
  vcf_dir="${GENOME_DIR}/sample1/vcf"
  chmod a-w "$vcf_dir"
  run_rc read-only-input "${SCRIPTS}/06-clinvar-screen.sh" sample1
  chmod u+w "$vcf_dir"
  expect_rc read-only-input 0
fi

# A normalised ClinVar newer than its source but older than the reference's
# .fai was made against another reference: it is rebuilt, not reused.
FAI="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
printf '##write=old\n' > "$NORM"
printf '##write=old\n' > "${NORM}.tbi"
touch -t 203001010000 "$NORM" "${NORM}.tbi"
touch -t 203101010000 "$FAI"
rm -rf "${GENOME_DIR}/sample1/clinvar"
run_rc norm-older-than-reference "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc norm-older-than-reference 0
[ "$(write_id "$NORM")" != '##write=old' ] || fail "a normalised ClinVar older than the reference's .fai was reused"
[ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "the rebuild after a newer .fai published a .tbi of another write"
touch -t 202001010000 "$FAI"

# --- A failed first stage of each nested pipeline fails the step ---------------------
# name|regex of the first stage's arguments
for stage in \
  "clinvar-view|^view --no-version -T .*/clinvar/clinvar_pathogenic_chr\.vcf\.gz$" \
  "sample-view|^view --no-version -f .*/sample1\.vcf\.gz$" \
  "hits-annotate|^annotate " \
  "pass-probe|^view -H -f PASS "; do
  name=${stage%%|*}
  rm -rf "${GENOME_DIR}/sample1/clinvar" "$NORM" "${NORM}.tbi"
  : > "$FAKE_TOOL_LOG"
  FAKE_FAIL=${stage#*|} run_rc "fail-${name}" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  grep -q 'failing on purpose' "${CASE_WORK}/fail-${name}.out" || fail "${name}: the planted failure never ran"
  [ "$RC" -ne 0 ] || fail "${name}: step 06 exited 0 after its first bcftools failed (a partial screen)"
  for f in sample1_clinvar_hits.vcf sample1_clinvar_hits.tsv; do
    [ ! -e "${GENOME_DIR}/sample1/clinvar/${f}" ] || fail "${name}: step 06 left ${f} after a failed bcftools"
  done
  [ ! -e "${C}/.norm.lock.d" ] || fail "${name}: a failed screen left the lock folder clinvar/.norm.lock.d behind"
  echo "${name}: a failed first bcftools fails the step and leaves no hits: PASS"
done

# --- Two samples at once against a normalised ClinVar older than its source ----------
printf '##write=old\n' > "$NORM"
printf '##write=old\n' > "${NORM}.tbi"
touch -t 202001010000 "$NORM" "${NORM}.tbi"
rm -rf "${GENOME_DIR}"/sample[12]/clinvar
: > "$FAKE_TOOL_LOG"
export FAKE_NORM_SLEEP=2
rc1=0 rc2=0
"${SCRIPTS}/06-clinvar-screen.sh" sample1 > "${CASE_WORK}/both-1.out" 2>&1 &
p1=$!
"${SCRIPTS}/06-clinvar-screen.sh" sample2 > "${CASE_WORK}/both-2.out" 2>&1 &
p2=$!
wait "$p1" || rc1=$?
wait "$p2" || rc2=$?
unset FAKE_NORM_SLEEP
cat "${CASE_WORK}/both-1.out" "${CASE_WORK}/both-2.out"
[ "$rc1" -eq 0 ] && [ "$rc2" -eq 0 ] || fail "two screens at once exited ${rc1} and ${rc2}, want 0 and 0"
builds=$(grep -c '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || true)
[ "$builds" -eq 1 ] || fail "two screens at once normalised ClinVar ${builds} times, want once"
vid=$(write_id "$NORM")
tid=$(write_id "${NORM}.tbi")
echo "published VCF ${vid}, .tbi ${tid}"
[ "$vid" != '##write=old' ] && [ "$vid" != none ] || fail "the normalised ClinVar was not rebuilt (${vid})"
[ "$vid" = "$tid" ] || fail "the published .tbi (${tid}) is from another write than the VCF (${vid})"
for s in sample1 sample2; do
  [ -f "${GENOME_DIR}/${s}/clinvar/${s}_clinvar_hits.vcf" ] || fail "${s}: no hits file after two screens at once"
done
[ -z "$(find "$C" -name '*.part*')" ] || fail "two screens at once left part files: $(find "$C" -name '*.part*')"
[ ! -e "${C}/.norm.lock.d" ] || fail "two screens at once left the lock folder clinvar/.norm.lock.d behind"
echo "two screens at once build the normalised ClinVar once, VCF and .tbi of one write: PASS"

# --- Without flock: lock_acquire's folder, taken and removed ---------------------------
# One run only: the folder lock is exclusive with a POSIX mkdir (macOS, GNU),
# but not with the uutils mkdir of Ubuntu 26.04, so two runs here would test
# the runner's mkdir, not the step.
touch -t 202001010000 "$NORM" "${NORM}.tbi"
rm -rf "${GENOME_DIR}/sample1/clinvar"
: > "$FAKE_TOOL_LOG"
(
  hide_commands flock
  run_rc no-flock "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc no-flock 0
)
grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "without flock the stale normalised ClinVar was not rebuilt"
[ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "without flock the published .tbi is from another write than the VCF"
[ ! -e "${C}/.norm.lock.d" ] || fail "without flock the lock folder clinvar/.norm.lock.d was left behind"
echo "without flock the step builds under lock_acquire's folder and removes it: PASS"

# --- A run with flock and a run without it, one after the other starts ----------------
# The second run starts once the first holds the folder lock, so the two never
# make the folder at the same moment (that would test the runner's mkdir).
# Either order must build once. Needs flock, as on the CI runner.
if ! command -v flock >/dev/null 2>&1; then
  echo "flock and no-flock runs together: not checked without flock"
else
  export FAKE_NORM_SLEEP=3
  for order in no-flock-first flock-first; do
    stale_norm
    rc1=0 rc2=0
    if [ "$order" = no-flock-first ]; then
      ( hide_commands flock; exec "${SCRIPTS}/06-clinvar-screen.sh" sample1 ) > "${CASE_WORK}/${order}-1.out" 2>&1 &
    else
      "${SCRIPTS}/06-clinvar-screen.sh" sample1 > "${CASE_WORK}/${order}-1.out" 2>&1 &
    fi
    p1=$!
    held=true
    wait_for "${C}/.norm.lock.d/pid" || held=false
    if [ "$order" = no-flock-first ]; then
      "${SCRIPTS}/06-clinvar-screen.sh" sample2 > "${CASE_WORK}/${order}-2.out" 2>&1 &
    else
      ( hide_commands flock; exec "${SCRIPTS}/06-clinvar-screen.sh" sample2 ) > "${CASE_WORK}/${order}-2.out" 2>&1 &
    fi
    p2=$!
    wait "$p1" || rc1=$?
    wait "$p2" || rc2=$?
    cat "${CASE_WORK}/${order}-1.out" "${CASE_WORK}/${order}-2.out"
    $held || fail "${order}: the first run never took the folder lock clinvar/.norm.lock.d"
    [ "$rc1" -eq 0 ] && [ "$rc2" -eq 0 ] || fail "${order}: the two screens exited ${rc1} and ${rc2}, want 0 and 0"
    builds=$(grep -c '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || true)
    [ "$builds" -eq 1 ] || fail "${order}: a run with flock and one without normalised ClinVar ${builds} times, want once"
    [ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "${order}: the published .tbi is from another write than the VCF"
    [ ! -e "${C}/.norm.lock.d" ] || fail "${order}: the lock folder clinvar/.norm.lock.d was left behind"
    echo "${order}: a run with flock and one without build the normalised ClinVar once: PASS"
  done
  unset FAKE_NORM_SLEEP
fi

# --- A build that stops between its two moves ----------------------------------------
# A VCF newer than its source but without its .tbi must be rebuilt. If the
# run stops after the new .tbi is in place and before the new VCF, the old
# VCF must not stay beside the new index looking current: the next run
# must rebuild and publish a VCF and .tbi of one write.
printf '##write=old\n' > "$NORM"
rm -f "${NORM}.tbi"
touch -t 203001010000 "$NORM"
rm -rf "${GENOME_DIR}/sample1/clinvar"
: > "$FAKE_TOOL_LOG"
mkdir -p "${CASE_WORK}/stop-mv"
cat > "${CASE_WORK}/stop-mv/mv" <<'TOOL'
#!/usr/bin/env bash
# Stops like a killed run on the move that publishes the normalised VCF.
case "${*: -1}" in *clinvar_pathogenic_chr.norm.vcf.gz) echo "fake mv: stopped before ${*: -1}" >&2; exit 1 ;; esac
PATH=${PATH#*:} exec mv "$@"
TOOL
chmod +x "${CASE_WORK}/stop-mv/mv"
PATH="${CASE_WORK}/stop-mv:${PATH}" run_rc stop-mv "${SCRIPTS}/06-clinvar-screen.sh" sample1
grep -q 'fake mv: stopped' "${CASE_WORK}/stop-mv.out" || fail "stop-mv: the planted stop never ran"
[ "$RC" -ne 0 ] || fail "stop-mv: step 06 exited 0 after its move failed"
rm -rf "${GENOME_DIR}/sample1/clinvar" "${C}/.norm.lock.d"
: > "$FAKE_TOOL_LOG"
run_rc after-stop "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc after-stop 0
grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "after a build stopped halfway the next run did not rebuild the normalised ClinVar"
[ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "after a build stopped halfway the next run used a .tbi ($(write_id "${NORM}.tbi")) of another write than the VCF ($(write_id "$NORM"))"
echo "a build that stops between its moves leaves a copy the next run rebuilds: PASS"

# --- A lock file the user cannot write, in a clinvar/ folder they can -----------------
# Another user of a shared genome folder made clinvar/.norm.lock with mode
# 0644. flock locks a read-only fd, so the step must still rebuild a stale
# copy, as it could before the lock existed. A file of the user's own with
# no write bit stands in for it; root opens any file, so this needs an
# ordinary user and flock, as on the CI runner.
if [ "$(id -u)" -eq 0 ] || ! command -v flock >/dev/null 2>&1; then
  echo "read-only .norm.lock: not checked as root or without flock"
else
  touch -t 202001010000 "$NORM" "${NORM}.tbi"
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  : > "$FAKE_TOOL_LOG"
  : >> "${C}/.norm.lock"
  chmod a-w "${C}/.norm.lock"
  run_rc readonly-lock timeout 60 "${SCRIPTS}/06-clinvar-screen.sh" sample1
  chmod u+w "${C}/.norm.lock"
  expect_rc readonly-lock 0
  grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "with a read-only .norm.lock the stale normalised ClinVar was not rebuilt"
  [ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "with a read-only .norm.lock the published .tbi is from another write than the VCF"
  echo "a read-only .norm.lock in a writable clinvar/ still lets the step rebuild: PASS"

  # The step makes the lock readable by everyone, though the library's umask is 077.
  rm -f "${C}/.norm.lock"
  touch -t 202001010000 "$NORM" "${NORM}.tbi"
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  run_rc new-lock "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc new-lock 0
  [ -n "$(find "${C}/.norm.lock" -perm -044)" ] || fail "step 06 made clinvar/.norm.lock without read access for others: $(ls -l "${C}/.norm.lock")"
  echo "step 06 makes clinvar/.norm.lock readable by every user: PASS"

  # A lock the user cannot read: an error that names it, not a bare shell error.
  touch -t 202001010000 "$NORM" "${NORM}.tbi"
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  chmod a-r "${C}/.norm.lock"
  run_rc unreadable-lock timeout 60 "${SCRIPTS}/06-clinvar-screen.sh" sample1
  chmod u+r "${C}/.norm.lock"
  [ "$RC" -ne 0 ] || fail "step 06 exited 0 with a stale copy and a lock it cannot read"
  output_has unreadable-lock 'cannot read its lock'
  output_has unreadable-lock 'chmod a\+r'
  echo "a .norm.lock the user cannot read stops the step with an error that names it: PASS"
fi

# --- A stale normalised ClinVar in a folder the user cannot write ----------------------
# Without flock the lock is a folder made in clinvar/, so the step must stop
# with an error there, not wait for a lock it can never take. root writes anywhere, so
# this part needs an ordinary user, as on the CI runner.
if [ "$(id -u)" -eq 0 ]; then
  echo "read-only clinvar/: not checked as root, which can write any folder"
else
  touch -t 202001010000 "$NORM" "${NORM}.tbi"
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  chmod a-w "$C"
  rc=0
  (
    hide_commands flock
    run_rc readonly-clinvar timeout 60 "${SCRIPTS}/06-clinvar-screen.sh" sample1
    exit "$RC"
  ) || rc=$?
  chmod u+w "$C"
  [ "$rc" -ne 124 ] || fail "step 06 was still waiting after 60 s for a lock in a clinvar/ folder it cannot write"
  [ "$rc" -ne 0 ] || fail "step 06 exited 0 with a stale normalised ClinVar it cannot rebuild"
  output_has readonly-clinvar 'clinvar is not writable'
  echo "a stale normalised ClinVar in a read-only folder stops the step with an error: PASS"
fi
