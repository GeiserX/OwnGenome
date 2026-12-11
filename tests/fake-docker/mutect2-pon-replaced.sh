#!/usr/bin/env bash
# Step 29 reuses a finished result only while the panel of normals it was
# filtered with is the one on disk now, by content. A new panel saved at the
# same path, with the same size and modification time, calls again: the size
# and time of a file do not say what it holds. A repaired index of the panel,
# the panel unchanged, calls again too: GATK reads the panel through it.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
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
