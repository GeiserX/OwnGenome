#!/usr/bin/env bash
# A step run by hand does not read a result from before the BAM was replaced
# (older_than_input in scripts/lib/common.sh):
#   1. step 36 stops for an old result of step 08, 21 or 32 and for an old
#      depth check, and leaves no consensus of an earlier run;
#   2. step 07 stops for old outside calls of step 36, and leaves old chrM calls
#      of step 20 out with a warning;
#   3. step 27 stops for an old summary of step 32 and an old table of step 36;
#   4. step 20 leaves no chrM calls of an earlier run when it fails;
#   5. the normal orders go through: step by step, equal times, no BAM, step 07
#      without steps 20 and 36, a BAM that is a link to the user's own file, the
#      way out the message prints, also for a BAM restored from its CRAM,
#      a BAM made from the user's own CRAM, and run-all.sh;
#   6. step 34 --restore never makes the BAM look older than the results there:
#      they can come from a later alignment than the CRAM.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
S="${G}/sample1"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
BAM="${S}/aligned/sample1_sorted.bam"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
A="${CASE_WORK}/genome/sample1/aligned/sample1_sorted"
case "${*:2}" in
  *"/pgp-bin/og pgx origin "*) echo same; exit 0 ;;
  *Mutect2*) [ ! -e "${CASE_WORK}/mutect-fails" ] || exit 1 ;;
  *"samtools view "*".part.cram"*) printf 'cram\n' > "${A}.part.cram"; exit 0 ;;
  *"samtools view "*".part.bam"*) printf 'bam\n' > "${A}.part.bam"; exit 0 ;;
  *"samtools index "*".part.cram"*) : > "${A}.part.cram.crai"; exit 0 ;;
  *"samtools index "*".part.bam"*) : > "${A}.part.bam.bai"; exit 0 ;;
  *"samtools view -H"*) printf '@HD\tVN:1.6\n@PG\tID:samtools\tCL:samtools view -C --output-fmt-option store_md=1 --output-fmt-option store_nm=1\n'; exit 0 ;;
  *"samtools flagstat"*) echo '10 + 0 in total'; exit 0 ;;
  *"samtools checksum"*) printf '# header\nall 10 abc\n'; exit 0 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

HLA="${S}/hla_t1k/sample1_hla_genotype.tsv" OPT="${S}/hla_optitype/sample1_optitype_result.tsv"
CYR="${S}/cyrius/sample1_cyp2d6.tsv" PYP="${S}/pypgx/sample1_pypgx_summary.tsv"
DEPTH="${S}/pypgx/sample1_cyp2d6_depth_check.tsv" CYR_DEPTH="${S}/cyrius/sample1_cyp2d6_depth_check.tsv"
MITO="${S}/mito/sample1_chrM_filtered.vcf.gz"
CALLS="${S}/pgx_consensus/sample1_outside_calls.tsv" CONSENSUS="${S}/pgx_consensus/sample1_pgx_consensus.tsv"
REPORT="${S}/vcf/sample1.report.json"
# at DAY FILE...: give the files the time of that day
at() { local d=$1; shift; touch -t "202001${d}0000" "$@"; }
# fresh: every result there and in the order of the docs: calls, BAM (10), steps
# 08, 20, 21 and 32 (11), step 36 (12), step 07 (13)
fresh() {
  mkdir -p "${S}"/{hla_t1k,hla_optitype,cyrius,pypgx,mito,pgx_consensus,cpic}
  rm -f "${S}/cpic/"* "$OPT" "$CYR_DEPTH"
  printf 'x\n' | tee "$HLA" "$CYR" "$PYP" "$DEPTH" "$MITO" "${MITO}.tbi" "$CONSENSUS" > /dev/null
  printf 'CYP2D6\t*1/*4\n' > "$CALLS"
  printf '{}\n' > "$REPORT"
  [ -e "$BAM" ] || printf 'bam\n' > "$BAM"
  at 10 "$BAM" "${BAM}.bai" "${S}/vcf/sample1.vcf.gz" "${S}/vcf/sample1.vcf.gz.tbi"
  at 11 "$HLA" "$CYR" "$PYP" "$DEPTH" "$MITO" "${MITO}.tbi"
  at 12 "$CALLS" "$CONSENSUS"
  at 13 "$REPORT"
  : > "$FAKE_DOCKER_LOG"
}
WAY_OUT="If sample1_sorted\.bam holds the same data .*: touch -r '"
step36() { "${SCRIPTS}/36-pgx-consensus.sh" sample1; }
step07() { "${SCRIPTS}/07-pharmacogenomics.sh" sample1; }
step27() { "${SCRIPTS}/27-cpic-lookup.sh" sample1; }

# --- 1. step 36 ---------------------------------------------------------------------------
# old36 NAME STEP FILE: only FILE is from before the BAM
old36() {
  fresh
  [ -e "$3" ] || printf 'x\n' > "$3"
  [ "$3" != "$CYR_DEPTH" ] || rm -f "$DEPTH"
  at 09 "$3"
  run_expect 1 "$1" step36
  output_has "$1" "^ERROR: .* ${3} is older than its input ${BAM}\.$"
  output_has "$1" "^  Run step ${2} again, then steps 36, 07 and 27\.$"
  output_has "$1" "$WAY_OUT"
  [ ! -e "$CALLS" ] && [ ! -e "$CONSENSUS" ] || fail "$1: step 36 left the calls of an earlier run"
  if grep -q 'og pgx outside-calls' "$FAKE_DOCKER_LOG"; then fail "$1: step 36 read the old result"; fi
}
old36 old-hla 08 "$HLA"
old36 old-optitype 08 "$OPT"
old36 old-cyrius 21 "$CYR"
old36 old-pypgx 32 "$PYP"
old36 old-depth 32 "$DEPTH"
old36 old-cyrius-depth 21 "$CYR_DEPTH"

# --- 2. step 07 ---------------------------------------------------------------------------
fresh
at 09 "$CALLS"
run_expect 1 old-outside step07
output_has old-outside "^ERROR: .* ${CALLS} is older than its input ${BAM}\.$"
output_has old-outside '^  Run step 36 again, then steps 07 and 27\.$'
if grep -q 'pharmcat\.jar' "$FAKE_DOCKER_LOG"; then fail "old-outside: PharmCAT ran"; fi
[ ! -e "$REPORT" ] || fail "old-outside: step 07 left the report of an earlier run"
fresh
at 09 "$MITO"
run_expect 0 old-mito step07
output_has old-mito "^WARNING: .* ${MITO} is older than its input ${BAM}\.$"
output_has old-mito 'MT-RNR1 stays No Result\. Run step 20 again'
if grep -q 'og pgx mito-merge' "$FAKE_DOCKER_LOG"; then fail "old-mito: step 07 read the old chrM calls"; fi
docker_log_has ' -po /outside_calls\.tsv' "old-mito: step 07 did not pass step 36's calls"

# --- 3. step 27 ---------------------------------------------------------------------------
fresh
at 09 "$PYP"
run_expect 1 old-summary step27
output_has old-summary "^ERROR: the PyPGx summary ${PYP} is older than its input ${BAM}\.$"
fresh
rm -f "$PYP"
at 09 "$CONSENSUS"
run_expect 1 old-consensus step27
output_has old-consensus "^ERROR: .* ${CONSENSUS} is older than its input ${BAM}\.$"
output_has old-consensus '^  Run steps 36 and 07 again, then step 27\.$'
if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then fail "old-consensus: step 27 read the old table"; fi

# --- 4. a step 20 that fails --------------------------------------------------------------
fresh
: > "${CASE_WORK}/mutect-fails"
run_rc mito-fails "${SCRIPTS}/20-mtoolbox.sh" sample1
rm -f "${CASE_WORK}/mutect-fails"
docker_log_has ' Mutect2 ' "mito-fails: step 20 stopped before Mutect2, so this proves nothing"
[ ! -e "$MITO" ] && [ ! -e "${MITO}.tbi" ] || fail "mito-fails: step 20 left the chrM calls of an earlier run"

# --- 5. the normal orders -----------------------------------------------------------------
# passes NAME: steps 36, 07 and 27 go through and read every input
passes() {
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "$1-36" step36
  docker_log_has 'og pgx outside-calls .*--hla .*--pypgx .*--cyrius .*--depth-check ' "$1: step 36 left an input out"
  [ -e "$CALLS" ] || printf 'CYP2D6\t*1/*4\n' > "$CALLS"
  [ -e "$CONSENSUS" ] || printf 'x\n' > "$CONSENSUS"
  run_expect 0 "$1-07" step07
  docker_log_has 'og pgx mito-merge .*--mito ' "$1: step 07 left the chrM calls out"
  [ -e "$REPORT" ] || printf '{}\n' > "$REPORT"
  run_expect 0 "$1-27" step27
  docker_log_has 'og pgx cpic-report .*--pypgx .*--consensus ' "$1: step 27 left an input out"
  local s; for s in 36 07 27; do output_lacks "$1-$s" 'is older than its input'; done
}
fresh
passes by-step
fresh
at 11 "$BAM"
passes equal-times
fresh
at 09 "$HLA" "$CYR" "$DEPTH" "$MITO" "$CALLS" "$CONSENSUS"  # step 27 still holds PYP to the VCF
mv "$BAM" "${CASE_WORK}/away.bam"
passes no-bam
mv "${CASE_WORK}/away.bam" "$BAM"
fresh
rm -f "$MITO" "${MITO}.tbi" "$CALLS" "$CONSENSUS"
run_expect 0 alone-07 step07
output_lacks alone-07 'is older than its input'
# The user's own BAM, linked today: the time of the file counts, not of the link.
fresh
mv "$BAM" "${CASE_WORK}/own.bam"
ln -s "${CASE_WORK}/own.bam" "$BAM"
passes own-bam
rm -f "$BAM"; mv "${CASE_WORK}/own.bam" "$BAM"
# A copy of the same BAM with a new time: the command of the message is the way out.
fresh
touch "$BAM"
# take_way_out NAME: run the command that the message of step 36 prints
take_way_out() {
  run_expect 1 "$1" step36
  local way_out
  way_out=$(sed -n 's/.*set its time back instead: //p' "${CASE_WORK}/$1.out" | head -n 1)
  [ -n "$way_out" ] || fail "$1: the message has no command"
  bash -c "$way_out"
}
take_way_out copied
passes copied-back
# Archived, deleted and written back from the CRAM (step 34)
fresh
run_expect 0 archive "${SCRIPTS}/34-cram-archive.sh" sample1 --delete-bam
[ ! -e "$BAM" ] || fail "archive: the BAM is still there, so the restore would prove nothing"
run_expect 0 restore "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
[ -s "$BAM" ] || fail "restore: no BAM"
# Nothing tells whether the results came from these reads: each step refuses them.
for f in "$PYP" "$CONSENSUS" "$CALLS" "$HLA"; do
  [ "$BAM" -nt "$f" ] || fail "restore: the BAM is not newer than ${f}"
done
run_expect 1 restored-27 step27
output_has restored-27 "^ERROR: the PyPGx summary ${PYP} is older than its input ${BAM}\.$"
if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then fail "restored-27: step 27 read a result that may be of another alignment"; fi
run_expect 1 restored-07 step07
output_has restored-07 "^ERROR: .* ${CALLS} is older than its input ${BAM}\.$"
take_way_out restored
passes restored-back
# The user's own CRAM, older than every result: the BAM is made from it first, by
# hand as in docs/vendor-guide.md or with step 34 --restore, then the steps run.
CRAM="${S}/aligned/sample1_sorted.cram"
own_cram() { rm -f "$BAM" "$BAM".* "$CRAM" "$CRAM".*; printf 'own\n' | tee "$CRAM" > "${CRAM}.crai"; at 05 "$CRAM" "${CRAM}.crai"; }
own_cram
printf 'bam\n' > "$BAM"; printf 'bai\n' > "${BAM}.bai"
fresh
passes own-cram-converted
own_cram
run_expect 0 own-cram "${SCRIPTS}/34-cram-archive.sh" sample1 --restore
[ -s "$BAM" ] || fail "own-cram: no BAM"
fresh
passes own-cram-restored
# run-all.sh reads only the results of its own run: an old one does not stop it.
fresh
at 09 "$HLA" "$CYR" "$PYP" "$CALLS" "$CONSENSUS" "$MITO"
run_expect 0 run-all "${SCRIPTS}/run-all.sh" sample1 male
output_lacks run-all 'is older than its input'

echo "Steps 36, 07 and 27 read no result from before the BAM was replaced, step 20 leaves none behind, and the normal orders go through."
