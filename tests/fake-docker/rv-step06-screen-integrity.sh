#!/usr/bin/env bash
# Step 06 (scripts/06-clinvar-screen.sh) never publishes a partial or
# mismatched ClinVar screen:
#   - a failed first bcftools of a nested pipeline (view | norm when ClinVar
#     is normalised, view | norm when the sample is filtered, annotate | view
#     when the hits are written) fails the step and leaves no hits file. The
#     container's sh has no pipefail, so each pipeline must run in bash with
#     pipefail;
#   - two samples screened at the same time against a normalised ClinVar
#     from an earlier write build it once, and the published VCF and its
#     .tbi come from that one write (with flock, which every Linux runner
#     has; a mkdir lock is not exclusive with the uutils mkdir of Ubuntu
#     26.04);
#   - every build holds lock_acquire's folder clinvar/.norm.lock.d, and flock
#     on clinvar/.norm.lock too where flock is installed, so a run with flock
#     and a run without it exclude each other; the folder is removed after;
#   - a build that stops before its seal leaves the old copy, its index and
#     their receipts as they were, and the next run sweeps its staging folder
#     and rebuilds a VCF and .tbi of one write;
#   - a .norm.lock the user can read but not write does not stop a rebuild,
#     and one they cannot read stops it with an error that names the file;
#   - a stale copy in a clinvar/ folder the user cannot write stops the step;
#   - the copy is keyed on ClinVar, the reference, their two indexes and the
#     image by content (og cache, docs/design/cache-keys.md): a second screen
#     reuses it, an older time on it changes nothing, a ClinVar file replaced
#     by another release with the same size and time has it rebuilt, and so
#     does a repaired ClinVar index or reference .fai;
#   - a .csi beside ClinVar's .tbi that appears or changes rebuilds the
#     copy (og cache keys every index beside an input);
#   - a reference .fai changed right after the sample's intake (which reads
#     it) stops the step with exit 2 and no hits: the key comes before it;
#   - a normalised copy replaced after its run found it current never
#     reaches a screen: before the screen binds it, it is not the sealed
#     copy; after, the screen finds it changed since its token; and
#   - ClinVar replaced after the step read its contigs stops the step with
#     exit 2, before it builds the copy (a stale copy) or writes a hit (a
#     current one), and leaves no hits; the next run builds the copy and
#     screens the sample on the new release's contigs.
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
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
seed_sample "$GENOME_DIR" sample2

TOOLS="${CASE_WORK}/tools"
mkdir -p "$TOOLS"
export FAKE_TOOL_LOG="${CASE_WORK}/tools.log"

# bcftools: writes a header and a write id to -o (or stdout), indexes by
# copying the data file's id into FILE.tbi, and fails like the real one on a
# missing input. index -s lists the contigs a file's ##contigs= line names
# (chr1 without one); after it lists ClinVar's, FAKE_SWAP_TO, when that file
# exists, replaces the ClinVar file and its index and is removed. A view -T
# logs the contigs of its targets file. FAKE_FAIL (a regex over the arguments) makes the matching
# call write a header and exit 1. FAKE_NORM_SLEEP slows the norm that
# writes the normalised ClinVar, to hold two runs in that window together.
# That norm also fails unless the run holds the build lock: the folder
# clinvar/.norm.lock.d with its pid file, and, when flock is on PATH, the
# flock on clinvar/.norm.lock (a second open of the file cannot take it).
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
# FAKE_NORM_SWAP_AT (a regex over the arguments): the first matching call
# copies FAKE_NORM_SWAP_FROM over the normalised copy FAKE_NORM_PATH, once.
if [ -n "${FAKE_NORM_SWAP_AT:-}" ] && [[ "$args" =~ $FAKE_NORM_SWAP_AT ]] && [ -f "${FAKE_NORM_SWAP_FROM:-}" ]; then
  cp "$FAKE_NORM_SWAP_FROM" "$FAKE_NORM_PATH"
  rm -f "$FAKE_NORM_SWAP_FROM"
fi
sub=$1
shift
out="" last="" targets="" h=false n=false s=false
while [ $# -gt 0 ]; do
  case "$1" in
    -o) out=$2; shift 2; continue ;;
    -T) targets=$2; shift 2; continue ;;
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
case "$sub" in
  index)
    if $s; then
      contigs=$(sed -n 's/^##contigs=//p' "$last" | head -1)
      printf '%s\n' "${contigs:-chr1}" | tr ',' '\n' | awk -v OFS='\t' '{ print $1, 248956422, 3 }'
      if [[ "$last" == *clinvar_pathogenic_chr.vcf.gz ]] && [ -n "${FAKE_SWAP_TO:-}" ] && [ -f "$FAKE_SWAP_TO" ]; then
        cp "$FAKE_SWAP_TO" "$last"
        printf 'swapped\n' > "${last}.tbi"
        rm -f "$FAKE_SWAP_TO"
      fi
    elif $n; then echo 3
    else grep -m1 '^##write=' "$last" > "${last}.tbi" || { echo "fake bcftools: ${last} has no write id" >&2; exit 1; }
    fi
    exit 0 ;;
  view)
    if $h; then printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'; exit 0; fi
    case " ${args} " in *" -H "*) printf 'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'; exit 0 ;; esac ;;
  query) [ -z "$out" ] || : > "$out"; exit 0 ;;
esac
[ -z "$targets" ] || printf 'targets %s\n' "$(cut -f1 "$targets" | paste -sd, -)" >> "$FAKE_TOOL_LOG"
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
  "clinvar deep-intronic")
    cat > /dev/null
    printf 'chrom\tpos\tref\talt\tgenotype\n' ;;
  "clinvar conflicting-hits")
    # Step 06 always writes this table: "not checked" with --skip, else the rows of stdin.
    case " $* " in *" --skip "*) printf "# not checked: %s\\n" "${*##*--skip }" ;; *) cat > /dev/null ;; esac
    printf 'chrom\tpos\tref\talt\tgenotype\n' ;;
  "cdna check"|"cdna scan")
    while [ $# -gt 0 ]; do
      if [ "$1" = --out ]; then printf 'header\n' > "$2"; fi
      shift
    done ;;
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
# FAKE_FAI_SWAP, when that file exists: after the validator normalises the
# sample VCF (the last read of the intake), the reference .fai gains a contig,
# and the file is removed.
if [ -n "${FAKE_FAI_SWAP:-}" ] && [ -f "$FAKE_FAI_SWAP" ] && [[ " ${cmd[*]} " == *' normalize '*' VCF '* ]]; then
  rc=0
  PATH="${FAKE_TOOLS}:${PATH}" "${cmd[@]}" || rc=$?
  printf 'chr2\t242193529\t253404903\t60\t61\n' >> "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
  rm -f "$FAKE_FAI_SWAP"
  exit "$rc"
fi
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
# old_norm: a normalised ClinVar from an earlier write, other bytes than its
# receipt records, so it must be rebuilt. Its old time alone would not make it
# stale: the copy is keyed by content (og cache, docs/design/cache-keys.md).
old_norm() {
  printf '##write=old\n' > "$NORM"
  printf '##write=old\n' > "${NORM}.tbi"
  touch -t 202001010000 "$NORM" "${NORM}.tbi"
}
# stale_norm: such a copy, and no screen yet.
stale_norm() {
  old_norm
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

# --- The copy is reused while ClinVar's content is the same, by content -----------
CV="${C}/clinvar_pathogenic_chr.vcf.gz"
: > "$FAKE_TOOL_LOG"
run_rc reuse "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc reuse 0
if grep -q '^bcftools norm .*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG"; then
  fail "a second screen rebuilt a normalised ClinVar made from the same files"
fi
# An older time on the same copy decides nothing.
touch -t 202001010000 "$NORM" "${NORM}.tbi"
: > "$FAKE_TOOL_LOG"
run_rc old-time "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc old-time 0
if grep -q '^bcftools norm .*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG"; then
  fail "a copy made from the same files was rebuilt because its time is older than ClinVar's"
fi
# Another release, the same size and the same modification time: only the
# content tells them apart.
touch -r "$CV" "${CASE_WORK}/clinvar.time"
printf 'placeholdeR\n' > "$CV"
touch -r "${CASE_WORK}/clinvar.time" "$CV"
: > "$FAKE_TOOL_LOG"
run_rc same-size-and-time "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc same-size-and-time 0
grep -q '^bcftools norm .*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" \
  || fail "ClinVar replaced with the same size and time kept the old release's normalised copy"
[ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "the rebuilt copy has a .tbi of another write"

# --- The two indexes are part of the copy's key ----------------------------------------
# rebuilt NAME: run step 06 and check that it built the copy again.
rebuilt() {
  : > "$FAKE_TOOL_LOG"
  run_rc "$1" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc "$1" 0
  grep -q '^bcftools norm .*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "$2"
}
# A ClinVar index repaired over the same data.
printf 'repaired\n' > "${CV}.tbi"
rebuilt repaired-clinvar-index "a repaired ClinVar index kept the copy whose contigs the old index named"
# A reference .fai repaired over the same FASTA, now with chr2.
FAI="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
printf 'chr1\t248956422\t6\t60\t61\nchr2\t242193529\t253105753\t60\t61\n' > "$FAI"
rebuilt repaired-fai "a repaired reference .fai kept the copy whose contigs the old .fai named"

# --- A sibling .csi that changes, data and .tbi unchanged -----------------------------
# bcftools may read a .csi beside the file before its .tbi, so og cache keys it.
printf 'csi of other contigs\n' > "${CV}.csi"
rebuilt new-clinvar-csi "a .csi that appeared beside ClinVar's .tbi kept the copy made without it"
printf 'csi repaired\n' > "${CV}.csi"
rebuilt repaired-clinvar-csi "a repaired .csi beside ClinVar's .tbi kept the copy made with the old one"

# --- A release that arrives after Step 0 read the contigs ------------------------------
# Step 0 reads chr1 from the release in place; the new one, on chr1 and chr2,
# replaces it right after. The sample has records on both. Whether the copy
# must be built (stale) or is current, the step stops with exit 2 before it
# builds the copy or writes a hit, and leaves no hits; the next run builds the
# copy and screens on the new release's contigs only.
S1V="${GENOME_DIR}/sample1/vcf/sample1.vcf.gz"
printf 'placeholder\n##contigs=chr1,chr2\n' > "$S1V"
printf 'placeholder\n' > "${S1V}.tbi"
# swap_stops NAME: a stopped screen, with the swap planted.
swap_stops() {
  printf 'placeholder\n##contigs=chr1,chr2\n' > "${CASE_WORK}/release2"
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  : > "$FAKE_TOOL_LOG"
  FAKE_SWAP_TO="${CASE_WORK}/release2" run_rc "$1" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  [ ! -e "${CASE_WORK}/release2" ] || fail "$1: the planted swap never ran"
  expect_rc "$1" 2
  grep -q 'changed while it ran' "${CASE_WORK}/$1.out" || fail "$1: the stop does not say an input changed"
  ! grep -q '^bcftools norm .*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" \
    || fail "$1: the copy was built from targets of the release before the one it read"
  local f
  for f in hits.vcf hits.tsv conflicting.tsv deep_intronic.tsv cdna_check.tsv cdna_scan.tsv; do
    [ ! -e "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_${f}" ] || fail "$1: a screen of two releases wrote sample1_clinvar_${f}"
  done
  [ ! -e "${C}/.norm.lock.d" ] || fail "$1: the stop left the lock folder clinvar/.norm.lock.d behind"
  echo "$1: ClinVar replaced after Step 0 stops the step before any hit: PASS"
}
# One release on chr1 only, with its copy current.
printf 'placeholder one\n' > "$CV"
printf 'placeholder\n' > "${CV}.tbi"
rm -f "${CV}.csi"
run_rc chr1-release "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc chr1-release 0
swap_stops swap-current-copy
# The same with a copy that must be built.
printf 'placeholder one\n' > "$CV"
printf 'placeholder\n' > "${CV}.tbi"
old_norm
swap_stops swap-stale-copy
# The run after it reads one release: every target list it builds is chr1,chr2.
: > "$FAKE_TOOL_LOG"
run_rc after-swap "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc after-swap 0
grep -q '^bcftools norm .*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "the run after the swap kept the copy of the release before"
targets=$(grep '^targets' "$FAKE_TOOL_LOG" | sort -u | paste -sd' ' -)
[ "$targets" = 'targets chr1,chr2' ] || fail "the run after the swap built targets of another release: ${targets}"
[ -f "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf" ] || fail "the run after the swap wrote no hits"
echo "the run after the swap copies and screens the new release on chr1 and chr2: PASS"
printf 'placeholder\n' > "$S1V"

# --- The normalised copy replaced after its run found it current ----------------------
# The copy is current, so the step reuses it. Replaced while Step 0 reads the
# contigs (before the screen binds it), the copy is not the one its run sealed
# and the step stops; replaced after the screen bound it (while the sample is
# filtered), the screen finds it changed since its token. Either way exit 2
# and no hits.
norm_swaps() {
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  printf '##write=planted\nplaceholder planted copy\n' > "${CASE_WORK}/norm-planted"
  FAKE_NORM_SWAP_AT=$2 FAKE_NORM_SWAP_FROM="${CASE_WORK}/norm-planted" FAKE_NORM_PATH="$NORM" \
    run_rc "$1" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  [ ! -e "${CASE_WORK}/norm-planted" ] || fail "$1: the planted copy never went in"
  expect_rc "$1" 2
  grep -q "$3" "${CASE_WORK}/$1.out" || fail "$1: the stop does not say: $3"
  local f
  for f in hits.vcf hits.tsv conflicting.tsv deep_intronic.tsv cdna_check.tsv cdna_scan.tsv; do
    [ ! -e "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_${f}" ] || fail "$1: a screen of a replaced copy wrote sample1_clinvar_${f}"
  done
  echo "$1: a normalised copy replaced after its run found it current reaches no screen: PASS"
  run_rc "after-$1" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc "after-$1" 0
}
run_rc norm-current "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc norm-current 0
norm_swaps swap-norm-before-screen '^index -s .*/clinvar/clinvar_pathogenic_chr\.vcf\.gz$' 'is not the copy made from this ClinVar'
norm_swaps swap-norm-during-screen '^view -f ' 'changed while it ran'

# --- A reference .fai that changes at the end of the sample's intake --------------------
# The key is taken before the intake, which reads the reference's .fai, so a .fai
# replaced right after the intake is a change since the key: the step stops with
# exit 2 and publishes no hit, with the copy current or not.
FAI="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
cp "$FAI" "${CASE_WORK}/fai.orig"
run_rc before-fai-swap "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc before-fai-swap 0
rm -rf "${GENOME_DIR}/sample1/clinvar"
: > "${CASE_WORK}/fai-swap"
FAKE_FAI_SWAP="${CASE_WORK}/fai-swap" run_rc fai-swap "${SCRIPTS}/06-clinvar-screen.sh" sample1
[ ! -e "${CASE_WORK}/fai-swap" ] || fail "fai-swap: the planted .fai change never ran"
expect_rc fai-swap 2
for f in hits.vcf hits.tsv conflicting.tsv deep_intronic.tsv cdna_check.tsv cdna_scan.tsv; do
  [ ! -e "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_${f}" ] || fail "fai-swap: a screen across two reference indexes wrote sample1_clinvar_${f}"
done
cp "${CASE_WORK}/fai.orig" "$FAI"
echo "a reference .fai changed at the end of the intake stops the step before any hit: PASS"

# The callset may be read-only even when the screen can write its output.
if [ "$(id -u)" -ne 0 ]; then
  vcf_dir="${GENOME_DIR}/sample1/vcf"
  chmod a-w "$vcf_dir"
  run_rc read-only-input "${SCRIPTS}/06-clinvar-screen.sh" sample1
  chmod u+w "$vcf_dir"
  expect_rc read-only-input 0
fi

# --- A failed first stage of each nested pipeline fails the step ---------------------
# name|regex of the first stage's arguments
for stage in \
  "clinvar-view|^view -T .*/clinvar/clinvar_pathogenic_chr\.vcf\.gz$" \
  "sample-view|^view -f .*/sample1\.vcf\.gz$" \
  "hits-annotate|^annotate "; do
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

# --- Two samples at once against a normalised ClinVar from an earlier write ----------
old_norm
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
old_norm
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

# --- A build that stops before its seal -----------------------------------------------
# The build writes into its own staging folder and cache_seal publishes it.
# A run that stops after the new VCF is written and before its index (as a
# killed run would) leaves the old copy, its index and their receipts as
# they were, never a new VCF beside an old .tbi; the next run sweeps the
# dead run's staging folder, rebuilds, and publishes a VCF and .tbi of one
# write.
run_rc before-stop "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc before-stop 0
kept=$(cat "$NORM" "${NORM}.tbi" "${NORM}.ogkey" "${NORM}.tbi.ogkey" | shasum)
printf 'placeholder, a newer release\n' > "$CV"
rm -rf "${GENOME_DIR}/sample1/clinvar"
: > "$FAKE_TOOL_LOG"
FAKE_FAIL='^index -t .*clinvar_pathogenic_chr\.norm\.vcf\.gz$' run_rc stop-index "${SCRIPTS}/06-clinvar-screen.sh" sample1
grep -q 'failing on purpose' "${CASE_WORK}/stop-index.out" || fail "stop-index: the planted stop never ran"
[ "$RC" -ne 0 ] || fail "stop-index: step 06 exited 0 after its index build failed"
grep -q '^bcftools norm .*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "stop-index: the copy was never built"
[ "$(cat "$NORM" "${NORM}.tbi" "${NORM}.ogkey" "${NORM}.tbi.ogkey" | shasum)" = "$kept" ] \
  || fail "stop-index: a build that stopped changed the published copy, its index or their receipts"
ls -d "${C}"/.owngenome-stage-06-norm-* > /dev/null 2>&1 || fail "stop-index: the dead run left no staging folder (nothing to sweep)"
rm -rf "${GENOME_DIR}/sample1/clinvar" "${C}/.norm.lock.d"
: > "$FAKE_TOOL_LOG"
run_rc after-stop "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc after-stop 0
grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "after a build stopped halfway the next run did not rebuild the normalised ClinVar"
[ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "after a build stopped halfway the next run used a .tbi ($(write_id "${NORM}.tbi")) of another write than the VCF ($(write_id "$NORM"))"
! ls -d "${C}"/.owngenome-stage-06-norm-* > /dev/null 2>&1 || fail "after-stop: a staging folder was left: $(ls -d "${C}"/.owngenome-stage-06-norm-*)"
echo "a build that stops before its seal keeps the old copy, and the next run rebuilds: PASS"

# --- A lock file the user cannot write, in a clinvar/ folder they can -----------------
# Another user of a shared genome folder made clinvar/.norm.lock with mode
# 0644. flock locks a read-only fd, so the step must still rebuild a stale
# copy, as it could before the lock existed. A file of the user's own with
# no write bit stands in for it; root opens any file, so this needs an
# ordinary user and flock, as on the CI runner.
if [ "$(id -u)" -eq 0 ] || ! command -v flock >/dev/null 2>&1; then
  echo "read-only .norm.lock: not checked as root or without flock"
else
  old_norm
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
  old_norm
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  run_rc new-lock "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc new-lock 0
  [ -n "$(find "${C}/.norm.lock" -perm -044)" ] || fail "step 06 made clinvar/.norm.lock without read access for others: $(ls -l "${C}/.norm.lock")"
  echo "step 06 makes clinvar/.norm.lock readable by every user: PASS"

  # A lock the user cannot read: an error that names it, not a bare shell error.
  old_norm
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
  old_norm
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  # An earlier interrupted build can leave a staging folder even without
  # flock. A cleanup error must not mask the rebuild diagnostic.
  mkdir -p "${C}/.owngenome-stage-06-norm-999999"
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
