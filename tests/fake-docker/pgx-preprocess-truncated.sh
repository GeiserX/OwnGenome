#!/usr/bin/env bash
# Step 07 decompresses PharmCAT's preprocessed VCF and rewrites its header
# before PharmCAT reads it. A truncated .bgz must stop the step: gzip fails
# part way, and without pipefail the rewrite (awk) would still exit 0 and
# hand PharmCAT the part it read. The hook runs that decompress call for
# real on the host, on a .bgz cut short; the other containers are faked.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args="${*:2}"
case "$args" in
  *pharmcat_vcf_preprocessor*)
    # A preprocessed VCF with many records, cut off in the middle.
    out=$(host_path /data/sample1.preprocessed.vcf.bgz)
    {
      printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
      for i in $(seq 1 20000); do printf 'chr1\t%d\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' "$i"; done
    } | gzip -c > "${out}.full"
    head -c "$(($(wc -c < "${out}.full") / 2))" "${out}.full" > "$out"
    rm -f "${out}.full"
    exit 0 ;;
  *"gzip -dc"*)
    # Run the call itself: the shell, its script, then the container paths
    # mapped to the host.
    shift
    cmd=()
    for a in "$@"; do
      case "$a" in /data/*) cmd+=("$(host_path "$a")") ;; *) cmd+=("$a") ;; esac
    done
    exec "${cmd[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

run_expect 1 truncated "${SCRIPTS}/07-pharmacogenomics.sh" sample1
if grep -q 'pharmcat.jar' "$FAKE_DOCKER_LOG"; then
  fail "PharmCAT ran on a preprocessed VCF that did not decompress whole"
fi
echo "A truncated preprocessed VCF stops step 07 before PharmCAT."
