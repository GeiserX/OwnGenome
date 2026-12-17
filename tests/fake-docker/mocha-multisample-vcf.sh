#!/usr/bin/env bash
# Step 51 reads the declared sample's column of a VCF with several samples
# (MOCHA_PHASED_VCF, a trio phased together), so MoChA, the sites table and
# og mocha report all see that person and not the first column:
#   two samples, one named sample1   step 1 gets sample1 and selects it (-s)
#   two samples, none named sample1  exit 1, the names listed, MoChA not run
#   one sample, any name             read as it is (no -s)
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/sample1/vcf"
: > "${GENOME_DIR}/sample1/vcf/trio.vcf.gz"
: > "${GENOME_DIR}/sample1/vcf/trio.vcf.gz.tbi"
# Step 51 needs the panel's common germline CNVs (cnps.bed); with a phased VCF
# that file alone is enough.
mkdir -p "${GENOME_DIR}/reference/mocha-panel"
printf 'chr20\t0\t1000\n' > "${GENOME_DIR}/reference/mocha-panel/cnps.bed"
export MOCHA_DATA=reference/mocha-panel

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
args=" $* "
# arg REGEX: the first argument that matches (the work folder, the output prefix).
arg() { printf '%s\n' "${ALL[@]}" | grep -E -m 1 -- "$1"; }
ALL=("$@")
case "$args" in
  " bcftools query -l "*)
    cat "${CASE_WORK}/names" ;;
  *"+mochatools"*)
    printf 'chr1\n' > "$(host_path "$(arg '/mosaic/work$')")/chroms.txt" ;;
  *"bcftools +mocha "*)
    w=$(host_path "$(arg '/mosaic/work$')")
    o=$(host_path "$(arg '/mosaic/sample1$')")
    printf 'mocha 1.22\n' > "${w}/mocha_version.txt"
    : > "${w}/mocha.log"
    : > "${o}_mocha_calls_raw.tsv"; : > "${o}_mocha_stats.tsv"; : > "${o}_mocha_sites.tsv" ;;
  *" mocha report "*)
    s=$(sed -n 's/.* --out-summary \([^ ]*\) .*/\1/p' <<<"$args")
    printf 'status\nassessed\n' > "$(host_path "$s")" ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

# Step 1's arguments end with the chromosomes, the sample to select and the
# FORMAT fields it keeps.
step1() { awk '/\+mochatools/' "$FAKE_DOCKER_LOG" | tail -n 1; }
export MOCHA_PHASED_VCF=sample1/vcf/trio.vcf.gz

# --- two samples, one of them sample1 ---------------------------------------------
printf 'mother\nsample1\n' > "${CASE_WORK}/names"
: > "$FAKE_DOCKER_LOG"
run_expect 0 trio "${SCRIPTS}/51-mocha.sh" sample1
L=$(step1)
grep -qE -- 'chr22 sample1 [^ ]+ *$' <<<"$L" || fail "step 1 was not given sample1 to select: ${L}"
grep -qF -- 'sel=(-s' <<<"$L" || fail "step 1 does not select a sample: ${L}"
output_has trio "reading sample1's column only"

# --- two samples, none named sample1 ----------------------------------------------
printf 'mother\nfather\n' > "${CASE_WORK}/names"
: > "$FAKE_DOCKER_LOG"
run_expect 1 trio-other "${SCRIPTS}/51-mocha.sh" sample1
output_has trio-other 'has 2 samples \(mother,father\) and none is named sample1'
[ -z "$(step1)" ] || fail "step 1 ran on a VCF without sample1: $(step1)"

# --- one sample, named otherwise: read as it is -----------------------------------
printf 'NA0001\n' > "${CASE_WORK}/names"
: > "$FAKE_DOCKER_LOG"
run_expect 0 single "${SCRIPTS}/51-mocha.sh" sample1
L=$(step1)
grep -qE -- "chr22 '' [^ ]+ *$" <<<"$L" || fail "a single-sample VCF got a sample to select: ${L}"
output_lacks single "column only"
