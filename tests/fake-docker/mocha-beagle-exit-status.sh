#!/usr/bin/env bash
# Step 51 exits with Beagle's own status when Beagle fails, so a caller can
# tell an out-of-memory kill or a usage error from any other failure. Both the
# inner handler (inside the container) and the outer one (on the host) keep
# that status; neither turns it into 1:
#   Beagle exits 3   step 51 exits 3, prints its log tail and the error, MoChA not run
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
MOCHA_DIR="${GENOME_DIR}/reference/mocha-${MOCHA_PANEL_VERSION}"
mkdir -p "${MOCHA_DIR}/panel" "${MOCHA_DIR}/maps"
printf 'ok\n' > "${MOCHA_DIR}/DONE"
printf 'chr1\t0\t1000\n' > "${MOCHA_DIR}/cnps.bed"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${MOCHA_DIR}/panel/chr1.vcf.gz"
printf 'chr1 . 0 100\n' > "${MOCHA_DIR}/maps/chr1.map"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
args=" $* "
ALL=("$@")
arg() { printf '%s\n' "${ALL[@]}" | grep -E -m 1 -- "$1"; }
case "$args" in
  " bcftools query -l "*)
    echo sample1 ;;
  *"+mochatools"*)
    printf 'chr1\n' > "$(host_path "$(arg '/mosaic/work$')")/chroms.txt" ;;
  *"-XX:+ExitOnOutOfMemoryError gt="*)
    # The inner bash's handler: Beagle's log tail, then Beagle's status.
    echo "beagle: planted failure"
    exit 3 ;;
  *"bcftools +mocha "*)
    : > "${CASE_WORK}/mocha-ran" ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

run_expect 3 beagle-fails "${SCRIPTS}/51-mocha.sh" sample1
output_has beagle-fails 'beagle: planted failure'
output_has beagle-fails 'ERROR: Beagle failed \(log above\)'
[ ! -e "${CASE_WORK}/mocha-ran" ] || fail "MoChA ran after Beagle failed"
