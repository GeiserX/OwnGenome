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
#     from an earlier write build it once, and the published VCF and its
#     .tbi come from that one write (with flock, which every Linux runner
#     has; case family-folder-lock tests lock_acquire's folder alone);
#   - every build holds lock_acquire's folder clinvar/.norm.lock.d, and flock
#     on clinvar/.norm.lock too where flock is installed, so a run with flock
#     and a run without it exclude each other; the folder is removed after;
#   - a build that stops before its seal leaves the old copy, its index and
#     their receipts as they were, and the next run sweeps its staging folder
#     and rebuilds a VCF and .tbi of one write;
#   - a .norm.lock the user can read but not write does not stop a rebuild,
#     and one they cannot read stops it with an error that names the file;
#   - with a clinvar/ folder the user cannot write, the sample keeps its own copy
#     beside its results, the step says so, and the next run checks that copy;
#   - a copy of another release, newer than ClinVar and without a receipt, is
#     made again;
#   - a rerun that stops leaves no file of the earlier run, and never a cDNA
#     read check without its hits: the hits have their own check, or none;
#   - the sample's contigs come from its records, not its index, so an index
#     older than the VCF (one that misses chr17) does not drop chr17 from
#     the screen;
#   - the copy is keyed on both ClinVar files, the reference, their indexes and the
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
#     screens the sample on the new release's contigs;
#   - where og keeps no memo (a container, a network disk), a screen reads the
#     reference twice when it reuses the copy, first and right before it
#     publishes, and once more before the receipt when it builds the copy; and
#   - a screen killed right before it publishes leaves no result, one killed
#     right after leaves a whole one, and no later run trusts its notes.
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
# Step 06 reads the whole reference for its key; 3 GB each time would take minutes.
truncate -s 4096 "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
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
# missing input. index -s and query %CHROM list the contigs a file's ##contigs=
# line names (without one: chr1 and chr17 for ClinVar, chr1 for a sample);
# after the query of ClinVar's contigs, FAKE_SWAP_TO, when that file
# exists, replaces the ClinVar file and its index and is removed. FAKE_FAIL (a regex over the arguments) makes the matching
# call write a header and exit 1. FAKE_NORM_SLEEP slows the norm that
# writes the normalised ClinVar, to hold two runs in that window together.
# That norm also fails unless the run holds the build lock beside the copy: the
# folder .norm.lock.d with its pid file, and, when flock is on PATH, the
# flock on .norm.lock (a second open of the file cannot take it). It ends the
# copy with a ##complete line after the sleep, and a call that reads the
# published copy without that line is logged in half.log.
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
# FAKE_NORM_SWAP_AT (a regex over the arguments): the first matching call
# copies FAKE_NORM_SWAP_FROM over the normalised copy FAKE_NORM_PATH, once.
if [ -n "${FAKE_NORM_SWAP_AT:-}" ] && [[ "$args" =~ $FAKE_NORM_SWAP_AT ]] && [ -f "${FAKE_NORM_SWAP_FROM:-}" ]; then
  cp "$FAKE_NORM_SWAP_FROM" "$FAKE_NORM_PATH"
  rm -f "$FAKE_NORM_SWAP_FROM"
fi
for a in "$@"; do
  if [[ "$a" == */clinvar/clinvar_pathogenic_chr.norm.vcf.gz ]] && ! grep -q '^##complete' "$a"; then
    printf '%s\n' "$args" >> "${CASE_WORK}/half.log"
  fi
done
sub=$1
shift
out="" last="" h=false n=false s=false windex="" targets=""
while [ $# -gt 0 ]; do
  case "$1" in
    -o) out=$2; shift 2; continue ;;
    --write-index=*) windex=${1#--write-index=}; shift; continue ;;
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
if [ -n "$targets" ] && [ -f "$targets" ]; then
  printf 'targets of %s: %s\n' "${last##*/}" "$(cut -f1 "$targets" | tr '\n' ' ')" >> "$FAKE_TOOL_LOG"
fi
case "$sub" in
  index)
    if $s; then
      contigs=$(sed -n 's/^##contigs=//p' "$last" | head -1)
      if [ -z "$contigs" ]; then
        case "${last##*/}" in clinvar*) contigs=chr1,chr17 ;; *) contigs=${FAKE_SAMPLE_INDEX:-chr1} ;; esac
      fi
      printf '%s\n' "$contigs" | tr ' ' ',' | tr ',' '\n' | awk -v OFS='\t' '{ print $1, 248956422, 3 }'
    elif $n; then echo 3
    else grep -m1 '^##write=' "$last" > "${last}.tbi" || { echo "fake bcftools: ${last} has no write id" >&2; exit 1; }
    fi
    exit 0 ;;
  view)
    if $h; then printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'; exit 0; fi
    case " ${args} " in *" -H "*) printf 'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'; exit 0 ;; esac ;;
  query)
    case "$args" in *%CHROM*)
      contigs=$(sed -n 's/^##contigs=//p' "$last" | head -1 | tr ',' ' ')
      if [ -z "$contigs" ]; then
        case "${last##*/}" in clinvar*) contigs='chr1 chr17' ;; *) contigs=${FAKE_SAMPLE_CHROMS:-chr1} ;; esac
      fi
      for c in $contigs; do printf '%s\n' "$c"; done
      if [[ "$last" == *clinvar_pathogenic_chr.vcf.gz ]] && [ -n "${FAKE_SWAP_TO:-}" ] && [ -f "$FAKE_SWAP_TO" ]; then
        cp "$FAKE_SWAP_TO" "$last"
        printf 'swapped\n' > "${last}.tbi"
        rm -f "$FAKE_SWAP_TO"
      fi ;;
    esac
    [ -z "$out" ] || : > "$out"; exit 0 ;;
esac
if [ "$sub" = norm ] && [[ "$out" == *clinvar_pathogenic_chr.norm* ]]; then
  lock="${out%/.owngenome-stage-*}/.norm.lock"
  [ -f "${lock}.d/pid" ] || { echo "fake bcftools: building without the folder lock ${lock}.d" >&2; exit 1; }
  if command -v flock >/dev/null 2>&1 && flock -n "$lock" true; then
    echo "fake bcftools: building without the flock on ${lock}" >&2; exit 1
  fi
  norm_copy=true
fi
body=$(printf '##fileformat=VCFv4.2\n##write=%s.%s.%s\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' "$sub" "$$" "$RANDOM")
if [ -n "$out" ]; then printf '%s\n' "$body" > "$out"; else printf '%s\n' "$body"; fi
if [ -n "${norm_copy:-}" ]; then /bin/sleep "${FAKE_NORM_SLEEP:-0}"; echo '##complete' >> "$out"; fi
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
    if [ "$4" = tag ]; then cat "${@: -1}"; else cat; fi ;;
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
docker_log_has '--cpus 2 --memory 2g .*/pgp-bin/og clinvar hits --table' \
  "hits table generation did not cap docker at 2 CPUs and 2 GB"

# --- A copy of another release that is newer than ClinVar ------------------------------
# What a folder from before the receipts can hold: release 2's copy, with ClinVar
# put back to release 1 at its old time. By time the copy looks current. It was
# made from another release, so the step makes it once more.
printf '##write=release2\n' > "$NORM"
printf '##write=release2\n' > "${NORM}.tbi"
rm -f "${NORM}.ogkey" "${NORM}.tbi.ogkey"
touch -t 202001010000 "${C}/clinvar_pathogenic_chr.vcf.gz" "${C}/clinvar_pathogenic_chr.vcf.gz.tbi" "${GENOME_DIR}/reference/"*.fai
run_rc other-release "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc other-release 0
[ "$(write_id "$NORM")" != '##write=release2' ] ||
  fail "the sample was screened against another release's normalised ClinVar, because that copy is newer than the ClinVar file"
echo "a newer copy of another release, without a receipt, is made again: PASS"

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
  "built||none none none" \
  "hits-vcf-published|^mv sample1_clinvar_hits\.vcf\.part sample1_clinvar_hits\.vcf$|second none none" \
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
  case "$(write_id "${D}/sample1_clinvar_hits.vcf")" in none) vcf=none ;; "$first_id") vcf=first ;; *) vcf=second ;; esac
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

# --- The copy is reused while ClinVar's content is the same, by content -----------
CV="${C}/clinvar_pathogenic_chr.vcf.gz"
: > "$FAKE_TOOL_LOG"
run_rc reuse "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc reuse 0
if grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG"; then
  fail "a second screen rebuilt a normalised ClinVar made from the same files"
fi
# An older time on the same copy decides nothing.
touch -t 202001010000 "$NORM" "${NORM}.tbi"
: > "$FAKE_TOOL_LOG"
run_rc old-time "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc old-time 0
if grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG"; then
  fail "a copy made from the same files was rebuilt because its time is older than ClinVar's"
fi
# The same ClinVar bytes with a new date (a restored backup, a new download of
# the same release) decide nothing either.
touch "$CV" "${CV}.tbi"
: > "$FAKE_TOOL_LOG"
run_rc new-date "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc new-date 0
if grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG"; then
  fail "a copy made from the same files was rebuilt because ClinVar has a new date"
fi
# A copy edited after its receipt was written is not the one the step made.
printf '##write=edited\n' > "$NORM"
: > "$FAKE_TOOL_LOG"
run_rc edited-copy "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc edited-copy 0
[ "$(write_id "$NORM")" != '##write=edited' ] || fail "an edited normalised copy was used"
# So is one whose receipt was edited.
sed 's/[0-9a-f]\{8\}/00000000/' "${NORM}.ogkey" > "${CASE_WORK}/receipt"
! cmp -s "${CASE_WORK}/receipt" "${NORM}.ogkey" || fail "the planted receipt is the real one"
cat "${CASE_WORK}/receipt" > "${NORM}.ogkey"
: > "$FAKE_TOOL_LOG"
run_rc edited-receipt "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc edited-receipt 0
grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "a copy with an edited receipt was used"
# Another release, the same size and the same modification time: only the
# content tells them apart.
touch -r "$CV" "${CASE_WORK}/clinvar.time"
printf 'placeholdeR\n' > "$CV"
touch -r "${CASE_WORK}/clinvar.time" "$CV"
: > "$FAKE_TOOL_LOG"
run_rc same-size-and-time "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc same-size-and-time 0
grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" \
  || fail "ClinVar replaced with the same size and time kept the old release's normalised copy"
[ "$(write_id "$NORM")" = "$(write_id "${NORM}.tbi")" ] || fail "the rebuilt copy has a .tbi of another write"

# --- ClinVar's contigs come from its records ---------------------------------------------
# An index older than the file misses chr17. Its records are screened all the same.
rm -rf "${GENOME_DIR}/sample1/clinvar" "$NORM" "${NORM}.tbi"
cp "$CV" "${CASE_WORK}/cv.orig"
printf 'placeholder\n##contigs=chr1,chr17\n' > "$CV"
: > "$FAKE_TOOL_LOG"
run_rc clinvar-stale-index "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc clinvar-stale-index 0
! grep -q '^bcftools index -s .*/clinvar/clinvar_' "$FAKE_TOOL_LOG" || fail "step 06 read ClinVar's contigs from an index"
grep -q '^targets of clinvar_pathogenic_chr\.vcf\.gz: chr1 chr17 $' "$FAKE_TOOL_LOG" || fail "chr17 is missing from the normalised ClinVar's targets"
cat "${CASE_WORK}/cv.orig" > "$CV"
echo "ClinVar's contigs come from its records, not its index: PASS"

# --- The two indexes are part of the copy's key ----------------------------------------
# rebuilt NAME: run step 06 and check that it built the copy again.
rebuilt() {
  : > "$FAKE_TOOL_LOG"
  run_rc "$1" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc "$1" 0
  grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "$2"
}
# A ClinVar index repaired over the same data.
printf 'repaired\n' > "${CV}.tbi"
rebuilt repaired-clinvar-index "a repaired ClinVar index kept the copy made with the old index"
# A reference .fai repaired over the same FASTA, now with chr2.
FAI="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
printf 'chr1\t248956422\t6\t60\t61\nchr2\t242193529\t253105753\t60\t61\n' > "$FAI"
rebuilt repaired-fai "a repaired reference .fai kept the copy made on the old .fai's contigs"

# --- A sibling .csi that changes, data and .tbi unchanged -----------------------------
# bcftools may read a .csi beside the file before its .tbi, so og cache keys it.
printf 'csi of other contigs\n' > "${CV}.csi"
rebuilt new-clinvar-csi "a .csi that appeared beside ClinVar's .tbi kept the copy made without it"
printf 'csi repaired\n' > "${CV}.csi"
rebuilt repaired-clinvar-csi "a repaired .csi beside ClinVar's .tbi kept the copy made with the old one"

# --- The conflicting subset is part of the key -----------------------------------------
# The copy holds the contigs of both ClinVar files, so a subset that comes, or
# names another contig at the same size and time, rebuilds it.
CONF="${C}/clinvar_conflicting_plp_chr.vcf.gz"
[ ! -e "$CONF" ] || mv "$CONF" "${CASE_WORK}/conf.orig"
[ ! -e "${CONF}.tbi" ] || mv "${CONF}.tbi" "${CASE_WORK}/conf.orig.tbi"
run_rc no-conflicting "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc no-conflicting 0
printf 'placeholder\n##contigs=chr1\n' > "$CONF"
printf 'placeholder\n' > "${CONF}.tbi"
rebuilt new-conflicting "a conflicting subset that appeared kept the copy made without it"
touch -r "$CONF" "${CASE_WORK}/conf.time"
printf 'placeholder\n##contigs=chr2\n' > "$CONF"
touch -r "${CASE_WORK}/conf.time" "$CONF"
rebuilt other-conflicting "a conflicting subset on another contig, with the same size and time, kept the old copy"
grep -q '^targets of clinvar_pathogenic_chr\.vcf\.gz: .*chr2 ' "$FAKE_TOOL_LOG" ||
  fail "the rebuilt copy leaves out the contig only the conflicting subset has"
rm -f "$CONF" "${CONF}.tbi"
[ ! -e "${CASE_WORK}/conf.orig" ] || mv "${CASE_WORK}/conf.orig" "$CONF"
[ ! -e "${CASE_WORK}/conf.orig.tbi" ] || mv "${CASE_WORK}/conf.orig.tbi" "${CONF}.tbi"
echo "the normalised copy follows the conflicting subset: PASS"

# --- A release that arrives after Step 0 read the contigs ------------------------------
# Step 0 reads chr1 from the release in place; the new one, on chr1 and chr2,
# replaces it right after. The sample has records on both. Whether the copy
# must be built (stale) or is current, the step stops with exit 2 before it
# builds the copy or writes a hit, and leaves no hits; the next run builds the
# copy and screens on the new release's contigs only.
export FAKE_SAMPLE_CHROMS='chr1 chr2'
# swap_stops NAME: a stopped screen, with the swap planted.
swap_stops() {
  printf 'placeholder\n##contigs=chr1,chr2\n' > "${CASE_WORK}/release2"
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  : > "$FAKE_TOOL_LOG"
  FAKE_SWAP_TO="${CASE_WORK}/release2" run_rc "$1" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  [ ! -e "${CASE_WORK}/release2" ] || fail "$1: the planted swap never ran"
  expect_rc "$1" 2
  grep -q 'changed while it ran' "${CASE_WORK}/$1.out" || fail "$1: the stop does not say an input changed"
  ! grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" \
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
grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "the run after the swap kept the copy of the release before"
targets=$(sed -nE 's/^targets of (clinvar_pathogenic_chr|clinvar_conflicting_plp_chr|sample1)\.vcf\.gz: //p' "$FAKE_TOOL_LOG" | sort -u | paste -sd'|' -)
[ "$targets" = 'chr1 chr2 ' ] || fail "the run after the swap built targets of another release: $(grep '^targets of ' "$FAKE_TOOL_LOG" | paste -sd';' -)"
[ -f "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf" ] || fail "the run after the swap wrote no hits"
echo "the run after the swap copies and screens the new release on chr1 and chr2: PASS"
unset FAKE_SAMPLE_CHROMS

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
norm_swaps swap-norm-before-screen '^query -f .*/clinvar/clinvar_pathogenic_chr\.vcf\.gz$' 'is not the copy made from this ClinVar'
norm_swaps swap-norm-during-screen '^view --no-version -f ' 'changed while it ran'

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

# --- Two samples at once against a normalised ClinVar from an earlier write ----------
old_norm
rm -rf "${GENOME_DIR}"/sample[12]/clinvar
rm -f "${CASE_WORK}/half.log"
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
[ ! -e "${CASE_WORK}/half.log" ] || fail "a screen read the normalised ClinVar while the other wrote it: $(head -3 "${CASE_WORK}/half.log")"
echo "two screens at once build the normalised ClinVar once, VCF and .tbi of one write, and read it whole: PASS"

# --- Without flock: lock_acquire's folder, taken and removed ---------------------------
# One run only: that two runs never both get the folder is tested in case
# family-folder-lock.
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
# The second run starts once the first holds the folder lock, so it always has
# to wait for it.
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
grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "stop-index: the copy was never built"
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

# --- A clinvar/ folder the user cannot write --------------------------------------------
# A shared, read-only install: the sample keeps its own copy in its own clinvar
# folder, says so in one line, and the next run finds and checks that copy.
# root writes anywhere, so this part needs an ordinary user, as on the CI runner.
if [ "$(id -u)" -eq 0 ]; then
  echo "read-only clinvar/: not checked as root, which can write any folder"
else
  OWN="${GENOME_DIR}/sample1/clinvar/clinvar_pathogenic_chr.norm.vcf.gz"
  # readonly_run NAME BUILDS: a screen with clinvar/ read-only that builds the copy BUILDS times.
  readonly_run() {
    local rc=0 n
    : > "$FAKE_TOOL_LOG"
    chmod a-w "$C"
    run_rc "$1" timeout 60 "${SCRIPTS}/06-clinvar-screen.sh" sample1 || rc=$?
    chmod u+w "$C"
    expect_rc "$1" 0
    n=$(grep -c '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || true)
    [ "$n" -eq "$2" ] || fail "$1: the copy was built ${n} times, want $2"
    [ -f "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf" ] || fail "$1: no hits"
  }
  # says_own NAME: the one line that names the sample's own copy.
  says_own() {
    [ "$(grep -c "is read-only for you, so this sample keeps its own normalised ClinVar copy: ${OWN}\$" "${CASE_WORK}/$1.out")" -eq 1 ] ||
      fail "$1: the step does not say in one line where the copy is"
  }
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  run_rc shared-current "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc shared-current 0
  readonly_run readonly-current 0
  [ ! -e "$OWN" ] || fail "a current shared copy in a read-only folder was copied for the sample"
  old_norm
  # An earlier interrupted build can leave a staging folder there.
  mkdir -p "${C}/.owngenome-stage-06-norm-999999.0" "${C}/.owngenome-stage-06-norm-999999.0.run"
  echo 999999 > "${C}/.owngenome-stage-06-norm-999999.0.run/pid"
  rm -rf "${GENOME_DIR}/sample1/clinvar"
  readonly_run readonly-first 1
  says_own readonly-first
  [ -f "$OWN" ] && [ -f "${OWN}.ogkey" ] || fail "the sample's own copy or its receipt is missing"
  [ "$(write_id "$OWN")" = "$(write_id "${OWN}.tbi")" ] || fail "the sample's own copy has a .tbi of another write"
  [ "$(write_id "$NORM")" = '##write=old' ] || fail "the copy in the read-only folder changed"
  readonly_run readonly-again 0
  says_own readonly-again
  printf '##write=edited\n' > "$OWN"
  readonly_run readonly-edited 1
  printf 'placeholder, a release after it\n' > "$CV"
  readonly_run readonly-new-release 1
  # The folder is writable again: the shared copy is built, and the sample's own goes.
  : > "$FAKE_TOOL_LOG"
  run_rc writable-again "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc writable-again 0
  [ "$(write_id "$NORM")" != '##write=old' ] || fail "the shared copy was not rebuilt once its folder was writable"
  [ -z "$(find "${GENOME_DIR}/sample1/clinvar" -name 'clinvar_pathogenic_chr.norm*')" ] || fail "the sample's own copy stayed after the shared one was built"
  echo "a read-only clinvar/ gives the sample its own copy, checked on the next run: PASS"
fi

# --- How often a screen reads the reference -------------------------------------------
# og keeps no memo in a container or on a network disk, so there each look of
# the step would read the 3 GB again. The run's notes (og cache --notes) spare
# the looks between the first and the last. Linux counts the bytes a process and
# its children read, so the wrapper below tells how often each og call read the
# reference in full, with nothing in og to help it.
export TMPDIR="${CASE_WORK}/tmp"
mkdir -p "$TMPDIR"
REF="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
REF_BYTES=33554432
if [ ! -r /proc/self/io ]; then
  echo "how often a screen reads the reference: not checked without /proc/self/io"
else
  cat > "${CASE_WORK}/og-count" <<'COUNT'
#!/usr/bin/env bash
bytes_read() { while read -r k v; do [ "$k" != rchar: ] || n=$v; done < "/proc/$$/io"; }
bytes_read; before=$n
rc=0
"$REAL_OG" "$@" || rc=$?
bytes_read
echo "${1:-} ${2:-} $(((n - before) / REF_BYTES))" >> "$READS_LOG"
exit "$rc"
COUNT
  chmod +x "${CASE_WORK}/og-count"
  export REAL_OG=${OG:-${REPO_ROOT}/bin/og} REF_BYTES READS_LOG="${CASE_WORK}/reads.log"
  truncate -s "$REF_BYTES" "$REF"
  # A file changed less than 2 s ago is never noted.
  /bin/sleep 2.2
  # The control: one digest is one read, so the counter can count. With the
  # memo on, the second digest would not read the file.
  : > "$READS_LOG"
  OG_CACHE_MEMO=off "${CASE_WORK}/og-count" cache digest "$REF" "$REF" > /dev/null
  [ "$(cat "$READS_LOG")" = 'cache digest 2' ] || fail "the counter saw '$(cat "$READS_LOG")', not two reads of the reference"
  # reads NAME WANT: a screen of sample1 reads the reference WANT times.
  reads() {
    : > "$READS_LOG"
    rm -rf "${GENOME_DIR}/sample1/clinvar"
    OG="${CASE_WORK}/og-count" OG_CACHE_MEMO=off run_rc "$1" "${SCRIPTS}/06-clinvar-screen.sh" sample1
    expect_rc "$1" 0
    local n
    n=$(awk '$1 == "cache" { n += $3 } END { print n + 0 }' "$READS_LOG")
    [ "$n" -eq "$2" ] || fail "$1: the screen read the reference ${n} times, want $2: $(paste -sd';' - < "$READS_LOG")"
    [ "$(awk '$1 == "cache" { last = $0 } END { print last }' "$READS_LOG")" = 'cache token 1' ] ||
      fail "$1: the last look before the results did not read the reference: $(paste -sd';' - < "$READS_LOG")"
    echo "$1: the screen read the reference ${n} times: PASS"
  }
  rm -f "$NORM" "${NORM}.tbi"
  reads reads-build 3
  reads reads-reuse 2
fi
[ -z "$(ls -A "$TMPDIR")" ] || fail "a screen that ended left $(ls -A "$TMPDIR") in TMPDIR"

# --- A screen killed right before and right after it publishes --------------------------
# kill -9 gives the step no chance to clean up. The earlier run's results went at
# the start, so before the first mv there are none, and after the last one all are
# of this run.
KILLS="${CASE_WORK}/kills"
mkdir -p "$KILLS"
real=$(command -v mv)
# The wrapper stops with the step it kills, or its mv would still publish.
# shellcheck disable=SC2016 # the wrapper expands its own $@ and FAKE_KILL_*
printf '#!/usr/bin/env bash\nto="${*: -1}"; to=${to##*/}\n[ "$to" != "${FAKE_KILL_BEFORE:-}" ] || { kill -9 "$PPID"; exit 1; }\n"%s" "$@" || exit\n[ "$to" != "${FAKE_KILL_AFTER:-}" ] || kill -9 "$PPID"\n' "$real" > "${KILLS}/mv"
chmod +x "${KILLS}/mv"
RESULTS="hits.vcf hits.tsv conflicting.tsv deep_intronic.tsv cdna_check.tsv cdna_scan.tsv"
run_file=sample1_clinvar_run.tsv
/bin/sleep 2.2   # og notes no file changed less than 2 s ago
rm -rf "$D"
FAKE_RESULT=first run_rc kill-first "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc kill-first 0
[ -f "${D}/${run_file}" ] || fail "a screen left no ${run_file}"
for at in before after; do
  if [ "$at" = before ]; then plant="FAKE_KILL_BEFORE=sample1_clinvar_conflicting.tsv" want=none; else plant="FAKE_KILL_AFTER=${run_file}" want=second; fi
  FAKE_RESULT=second OG_CACHE_MEMO=off PATH="${KILLS}:${PATH}" run_rc "kill-${at}" env "$plant" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc "kill-${at}" 137
  for f in $RESULTS; do
    if [ "$want" = none ]; then
      [ ! -e "${D}/sample1_clinvar_${f}" ] || fail "kill-${at}: sample1_clinvar_${f} is there, from the earlier or the killed run"
    else
      [ -e "${D}/sample1_clinvar_${f}" ] || fail "kill-${at}: sample1_clinvar_${f} is missing after the last result was published"
    fi
  done
  [ "$(files_of "${D}/sample1_clinvar_hits.tsv") $(files_of "${D}/sample1_clinvar_cdna_check.tsv")" = "$want $want" ] ||
    fail "kill-${at}: the hits and their check are not both ${want}"
  # Its notes stay behind. Give each another digest with a right checksum: a run
  # that trusts one sees another input, and makes the copy again or stops.
  left=$(ls -A "$TMPDIR")
  [ -n "$left" ] || fail "kill-${at}: the killed run left no notes, so the case below proves nothing"
  forged=0
  for f in "${TMPDIR}"/owngenome-notes.*/*; do
    # The folder's owner stays as it is.
    grep -q '^og-note-1 ' "$f" 2> /dev/null || continue
    body=$(sed -E 's/ [0-9a-f]{64} [0-9a-f]{64}$//' "$f")
    body="${body} $(printf 0%.0s $(seq 64))"
    printf '%s %s\n' "$body" "$(printf '%s' "$body" | sha256sum | cut -d' ' -f1)" > "$f"
    forged=$((forged + 1))
  done
  [ "$forged" -ge 2 ] || fail "kill-${at}: only ${forged} notes to forge"
  : > "$FAKE_TOOL_LOG"
  FAKE_RESULT=third OG_CACHE_MEMO=off run_rc "after-kill-${at}" "${SCRIPTS}/06-clinvar-screen.sh" sample1
  expect_rc "after-kill-${at}" 0
  ! grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" || fail "after-kill-${at}: the next run trusted the killed run's notes"
  [ -z "$(ls -A "$TMPDIR")" ] || fail "after-kill-${at}: left in TMPDIR: $(ls -A "$TMPDIR")"
  [ -z "$(find "$D" -name '*.part')" ] || fail "after-kill-${at}: .part files stayed: $(find "$D" -name '*.part')"
  echo "a screen killed right ${at} it publishes: results of ${want}, and the next run is whole: PASS"
done
