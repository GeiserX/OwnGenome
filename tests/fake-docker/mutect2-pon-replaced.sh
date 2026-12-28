#!/usr/bin/env bash
# Step 29 reuses a finished result only while the panel of normals it was
# filtered with is the one on disk now, by content. A new panel saved at the
# same path, with the same size and modification time, calls again: the size
# and time of a file do not say what it holds. A repaired index of the panel,
# the panel unchanged, calls again too: GATK reads the panel through it.
# The panel and an interval BED are used as the token saw them: one that
# comes or goes right after the token writes no receipt, an interval BED the
# token did not see stops the step, and a panel absent throughout is in the
# receipt's lineage as absent.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
truncate -s 1000 "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"  # read whole for each receipt
seed_sample "$GENOME_DIR" sample1
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"
use_output_hook
# A VCF a tool writes with -O or -o is a finished BGZF file.
cat > "${CASE_WORK}/bgzf-hook" <<'HOOK'
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
bgzf() {
  mkdir -p "$(dirname "$1")"
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
}
"${CASE_WORK}/hook-outputs" "$@"
# Each VCF a tool writes with -O or -o is a finished BGZF file, so the checks
# from before receipts take it for one.
read -r -a args <<<"${*:2}"
for ((i = 0; i + 1 < ${#args[@]}; i++)); do
  case "${args[i]}:${args[i+1]}" in
    -O:*.vcf.gz|-o:*.vcf.gz) bgzf "$(host_path "${args[i+1]}")" ;;
  esac
done
HOOK
chmod +x "${CASE_WORK}/bgzf-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/bgzf-hook"

PON="${GENOME_DIR}/somatic/1000g_pon.hg38.vcf.gz"
mkdir -p "${GENOME_DIR}/somatic"
printf 'panel A\n' > "$PON"
printf 'placeholder\n' > "${PON}.tbi"

: > "$FAKE_DOCKER_LOG"
run_expect 0 pon-first "${SCRIPTS}/29-mutect2-somatic.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .*-pon /genome/somatic/1000g_pon\.hg38\.vcf\.gz' \
  "step 29 did not filter with the panel of normals"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pon-same "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_has pon-same 'Output already exists'
if grep -q ' Mutect2 ' "$FAKE_DOCKER_LOG"; then fail "step 29 called again with the same panel"; fi

# Another panel, same path, size and modification time.
touch -r "$PON" "${CASE_WORK}/pon-time"
printf 'panel B\n' > "$PON"
touch -r "${CASE_WORK}/pon-time" "$PON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pon-replaced "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_lacks pon-replaced 'Output already exists'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .* -pon ' \
  "step 29 reused a result filtered with the panel that was replaced"

# The panel's index repaired, the panel unchanged.
: > "$FAKE_DOCKER_LOG"
run_expect 0 pon-before-index "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_has pon-before-index 'Output already exists'
printf 'repaired\n' > "${PON}.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pon-index-repaired "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_lacks pon-index-repaired 'Output already exists'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .* -pon ' \
  "step 29 reused a result filtered through the panel's old index"

# What the run passes Mutect2 is what its token saw, never the disk after it.
# og itself changes the file right after it hands step 29 its token (the
# token hook), before any line of the step reads the disk again. A panel or
# an interval BED there at the token and gone right after, or not there at
# the token and planted right after, decides the arguments and the messages
# as the token saw it, and the seal refuses (exit 2, no receipt). An interval
# BED planted right after the token stops the step before Mutect2. A panel
# absent throughout is in the receipt's lineage as absent. A step that tests
# the disk again after its token fails each case in one direction.
FINAL="${GENOME_DIR}/sample1/somatic/sample1_somatic_filtered.vcf.gz"
BED="${GENOME_DIR}/sample1/regions.bed"
use_token_hook
# late NAME WANT ACTION [VAR=VALUE...]: step 29 with ACTION right after its
# token, from no result; it exits WANT.
late() {
  local name=$1 want=$2 act=$3 rc
  shift 3
  rm -f "$FINAL" "${FINAL}.tbi" "${FINAL}.ogkey"
  : > "$FAKE_DOCKER_LOG"
  echo 1 > "${CASE_WORK}/token-hook-at"
  env "$@" OG="${CASE_WORK}/og-token-hook" TOKEN_HOOK_STEP=29 TOKEN_HOOK_AT="${CASE_WORK}/token-hook-at" \
    TOKEN_HOOK_DO="$act" "${SCRIPTS}/29-mutect2-somatic.sh" sample1 > "${CASE_WORK}/${name}.out" 2>&1 && rc=0 || rc=$?
  cat "${CASE_WORK}/${name}.out"
  [ ! -e "${CASE_WORK}/token-hook-at" ] || fail "${name}: the token hook never ran"
  [ "$rc" -eq "$want" ] || fail "${name} exited ${rc}, expected ${want}"
  if [ "$want" -ne 0 ]; then
    [ ! -e "${FINAL}.ogkey" ] || fail "${name}: a receipt was written for a run whose inputs changed after its token"
  fi
}
# shellcheck disable=SC2016  # The token hook expands these paths.
late pon-gone-after-token 2 'mv "$PON" "$PON.away"; mv "$PON.tbi" "$PON.tbi.away"' PON="$PON" \
  TOKEN_HOOK_UNDO='mv "$PON.away" "$PON"; mv "$PON.tbi.away" "$PON.tbi"'
output_has pon-gone-after-token 'Using Panel of Normals'
output_has pon-gone-after-token 'changed while (it|the step) ran'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .* -pon /genome/somatic/1000g_pon\.hg38\.vcf\.gz' "step 29 did not filter with the panel its token saw"
# shellcheck disable=SC2016  # The token hook expands these paths.
late pon-new-after-token 2 'printf "panel C\n" > "$PON"; printf "placeholder\n" > "${PON}.tbi"' PON="$PON" TOKEN_HOOK_UNDO='rm -f "$PON" "$PON.tbi"'
output_has pon-new-after-token 'Panel of Normals not found'
output_has pon-new-after-token 'changed while (it|the step) ran'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 ' "step 29 did not call Mutect2 after a panel came after its token"
if grep -q ' Mutect2 .* -pon ' "$FAKE_DOCKER_LOG"; then fail "step 29 filtered with a panel its token did not see"; fi
rm -f "$PON" "${PON}.tbi"
late pon-absent 0 ':'
grep -Eq '"res/panel_of_normals": ?"-"' "${FINAL}.ogkey" \
  || fail "the receipt of a run without a panel does not record the panel as absent: $(cat "${FINAL}.ogkey")"
# shellcheck disable=SC2016  # The token hook expands these paths.
late intervals-new-after-token 1 'printf "chr1\t0\t100\n" > "$BED"' BED="$BED" INTERVALS=/genome/sample1/regions.bed
output_has intervals-new-after-token '^ERROR: File not found: .*/sample1/regions\.bed$'
if grep -q ' Mutect2 ' "$FAKE_DOCKER_LOG"; then fail "step 29 called with an interval BED its token did not see"; fi
printf 'chr1\t0\t100\n' > "$BED"
# shellcheck disable=SC2016  # The token hook expands these paths.
late intervals-gone-after-token 2 'mv "$BED" "$BED.away"' TOKEN_HOOK_UNDO='mv "$BED.away" "$BED"' BED="$BED" INTERVALS=/genome/sample1/regions.bed
output_has intervals-gone-after-token 'changed while (it|the step) ran'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .*--intervals /genome/sample1/regions\.bed' "step 29 did not call with the interval BED its token saw"
echo "step 29 uses the panel and intervals its token saw: PASS"
