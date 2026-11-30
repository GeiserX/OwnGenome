#!/usr/bin/env bash
# Three JVM steps run inside memory-capped containers:
# - chip-to-vcf.sh runs Picard LiftoverVcf inside --memory 8g; without -Xmx,
#   JVM ergonomics take 25% of host RAM instead of the container cap.
# - 04b-gridss.sh runs GRIDSS inside --memory 32g; a 28g heap (87.5%) leaves
#   too little native/page-cache headroom for BWA and samtools.
# - 51-mocha.sh runs Beagle inside --memory 16g; a 14g heap (87.5%) leaves
#   too little native/page-cache headroom for large chromosomes.
# Check the explicit heap caps, sort buffer and TMP_DIR for all three.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"
for ext in amb ann bwt pac sa; do
  : > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.${ext}"
done
printf 'chr1\t0\t1000\n' > "${GENOME_DIR}/reference/ENCFF356LFX.bed"

# --- 1. chip-to-vcf.sh: Picard LiftoverVcf inside --memory 8g ----------------
mkdir -p "${GENOME_DIR}/reference_hg19" "${GENOME_DIR}/liftover" "${GENOME_DIR}/chip1/raw"
printf 'placeholder\n' > "${GENOME_DIR}/reference_hg19/human_g1k_v37.fasta"
printf '1\t1000\t0\t50\t51\n' > "${GENOME_DIR}/reference_hg19/human_g1k_v37.fasta.fai"
mkdir -p "${GENOME_DIR}/chip1/raw/liftover_tmp"
: > "${GENOME_DIR}/chip1/raw/liftover_tmp/keep"
printf 'chain\n' | gzip -c > "${GENOME_DIR}/liftover/hg19ToHg38.over.chain.gz"
printf 'rs1\t1\t100\tAG\n' > "${GENOME_DIR}/chip1/raw/chip1_raw.txt"

cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "$*" in
  *"bcftools convert --tsv2vcf"*)
    printf 'Het RA:\t10\nHet AA:\t0\n' >&2
    exit 0 ;;
  *LiftoverVcf*)
    printf '%s\n' "$@" > "${CASE_WORK}/chip-liftover-args"
    for arg in "$@"; do
      case "$arg" in
        TMP_DIR=*) test -d "$(host_path "${arg#TMP_DIR=}")" || exit 2 ;;
      esac
    done
    exit 1 ;;
  *" gridss "*)
    printf '%s\n' "$@" > "${CASE_WORK}/gridss-args"
    exit 1 ;;
  *"chroms.txt"*)
    while [ "$1" != _ ]; do shift; done
    h=$(host_path "$3")
    mkdir -p "$h"
    printf 'chr20\n' > "${h}/chroms.txt"
    exit 0 ;;
  *"beagle "*)
    printf '%s\n' "$@" > "${CASE_WORK}/mocha-beagle-args"
    exit 1 ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

: > "$FAKE_DOCKER_LOG"
run_expect 1 chip-liftover "${SCRIPTS}/chip-to-vcf.sh" chip1
[ -s "${CASE_WORK}/chip-liftover-args" ] || fail "chip-to-vcf.sh did not invoke Picard LiftoverVcf"
docker_log_has 'run image=[^ ]*picard[^ ]* :: .* --cpus 2 --memory 8g .* LiftoverVcf ' \
  "chip-to-vcf.sh did not run Picard LiftoverVcf with --cpus 2 --memory 8g"
grep -qxF -- '-Xmx4g' "${CASE_WORK}/chip-liftover-args" \
  || fail "chip-to-vcf.sh Picard LiftoverVcf did not pass -Xmx4g (got: $(tr '\n' ' ' < "${CASE_WORK}/chip-liftover-args"))"
grep -qxF -- 'MAX_RECORDS_IN_RAM=50000' "${CASE_WORK}/chip-liftover-args" \
  || fail "chip-to-vcf.sh Picard LiftoverVcf did not pass MAX_RECORDS_IN_RAM=50000"
[ -f "${GENOME_DIR}/chip1/raw/liftover_tmp/keep" ] \
  || fail "chip-to-vcf.sh deleted an existing raw folder"
tmp=$(sed -n 's|^TMP_DIR=/genome/chip1/raw/||p' "${CASE_WORK}/chip-liftover-args")
[[ $tmp =~ ^\.liftover\.[[:alnum:]]{6}$ ]] \
  || fail "chip-to-vcf.sh Picard LiftoverVcf did not use a private temp folder"
[ ! -e "${GENOME_DIR}/chip1/raw/$tmp" ] \
  || fail "chip-to-vcf.sh left its temp folder after Picard failed"

# --- 2. 04b-gridss.sh: --jvmheap 24g + JAVA_TOOL_OPTIONS=-Xmx24g in 32g -----
: > "$FAKE_DOCKER_LOG"
GRIDSS_MIN_MEM_GB=8 run_expect 1 gridss "${SCRIPTS}/04b-gridss.sh" sample1
[ -s "${CASE_WORK}/gridss-args" ] || fail "04b-gridss.sh did not invoke gridss"
docker_log_has 'run image=[^ ]*gridss[^ ]* :: .* --memory 32g -e JAVA_TOOL_OPTIONS=-Xmx24g ' \
  "04b-gridss.sh did not run GRIDSS with --memory 32g and JAVA_TOOL_OPTIONS=-Xmx24g"
if grep -qE -- '-Xmx28g|--jvmheap 28g' "$FAKE_DOCKER_LOG"; then
  fail "04b-gridss.sh still passes 28g heap"
fi
awk 'prev == "--jvmheap" && $0 == "24g" { ok = 1 } { prev = $0 } END { exit !ok }' "${CASE_WORK}/gridss-args" \
  || fail "04b-gridss.sh did not pass --jvmheap 24g (got: $(tr '\n' ' ' < "${CASE_WORK}/gridss-args"))"

# --- 3. 51-mocha.sh: beagle -Xmx12g in --memory 16g -------------------------
MOCHA_V=$(sed -n 's/^MOCHA_PANEL_VERSION="\(.*\)"/\1/p' "${REPO_ROOT}/versions.env")
MOCHA_DIR="${GENOME_DIR}/reference/mocha-${MOCHA_V}"
mkdir -p "${MOCHA_DIR}/panel" "${MOCHA_DIR}/maps"
printf 'ok\n' > "${MOCHA_DIR}/DONE"
printf 'chr20\t0\t1000\n' > "${MOCHA_DIR}/cnps.bed"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${MOCHA_DIR}/panel/chr20.vcf.gz"
printf 'chr20 . 0 100\n' > "${MOCHA_DIR}/maps/chr20.map"
: > "$FAKE_DOCKER_LOG"
run_expect 1 mocha "${SCRIPTS}/51-mocha.sh" sample1
[ -s "${CASE_WORK}/mocha-beagle-args" ] || fail "51-mocha.sh did not invoke Beagle"
docker_log_has 'run image=[^ ]*beagle[^ ]* :: .* --memory 16g ' \
  "51-mocha.sh did not run Beagle with --memory 16g"
grep -qF -- 'beagle -Xmx12g ' "${CASE_WORK}/mocha-beagle-args" \
  || fail "51-mocha.sh did not pass beagle -Xmx12g (got: $(tr '\n' ' ' < "${CASE_WORK}/mocha-beagle-args"))"
if grep -qF -- 'beagle -Xmx14g ' "${CASE_WORK}/mocha-beagle-args"; then
  fail "51-mocha.sh still passes beagle -Xmx14g"
fi

echo "PASS jvm-heap-caps: chip-to-vcf (-Xmx4g in 8g), 04b-gridss (24g in 32g), 51-mocha (-Xmx12g in 16g)"
