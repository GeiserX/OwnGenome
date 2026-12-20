#!/usr/bin/env bash
# DV_GPU=1 runs DeepVariant's GPU image, in step 03 and through run-all.sh:
#   03 gpu       nvidia-smi and TensorFlow's GPU count run in
#                DEEPVARIANT_GPU_IMAGE with --gpus all before any work;
#                run_deepvariant then runs in that image with --gpus all and the
#                call_variants writers capped at THREADS; CUDA_VISIBLE_DEVICES,
#                when set, reaches both
#   03 no TF GPU nvidia-smi lists a GPU but TensorFlow sees none (a
#                CUDA_VISIBLE_DEVICES that names no GPU): exit 2
#   03 cpu       without DV_GPU: DEEPVARIANT_IMAGE, no --gpus, no writer cap
#   03 no GPU    Docker has no NVIDIA runtime: exit 2 with the toolkit hint,
#                and DeepVariant never starts
#   03 podman    CONTAINER_ENGINE=podman: exit 2 before any container
#   03 bad value DV_GPU=yes: exit 2
#   run-all      DV_GPU=1 passes --deepvariant_gpu true to nextflow after the
#                same check, with CUDA_VISIBLE_DEVICES set to the GPU numbers
#                only (not the image pull's layer ids); without it the flag is
#                absent; with no GPU run-all.sh stops with exit 2 before
#                nextflow starts and leaves the last run's manifest as it was;
#                DV_GPU=yes stops with exit 2; a sample whose
#                BAM and VCF are reused needs no GPU and gets no check
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
export FAKE_DOCKER_MEM_BYTES=$(($(host_mem_gb) * 1073741824))
G=$GENOME_DIR
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
rm -f "${G}/sample1/vcf/sample1.vcf.gz" "${G}/sample1/vcf/sample1.vcf.gz.tbi"

use_output_hook
# FAKE_GPU=ok: nvidia-smi lists one GPU and TensorFlow sees it, after the
# pull progress Docker prints for an image it does not have yet. notf:
# nvidia-smi lists it, TensorFlow sees none. none: Docker has no NVIDIA
# runtime, as a host without the NVIDIA Container Toolkit answers --gpus all.
cat > "${CASE_WORK}/gpu-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" ${*:2} "
eq() { sed -n "s/.* --$1=\([^ ]*\) .*/\1/p" <<<"$args"; }
bgzf() {
  mkdir -p "$(dirname "$1")"
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
  printf 'TBI\001' > "${1}.tbi"
}
case "$args" in
  *" --query-gpu="*)
    if [ "${FAKE_GPU:-ok}" != none ]; then
      printf '%s\n' '4f4fb700ef54: Pull complete' '8572bc8fb8a3: Pull complete' >&2
      echo "0, NVIDIA GeForce RTX 4060 Laptop GPU, 560.94, 8188 MiB"
      echo "2026-12-09 15:50:42.418111: W tf2tensorrt py_utils.cc line 38] TF-TRT Warning" >&2
      if [ "${FAKE_GPU:-ok}" = ok ]; then echo "tensorflow-gpus 1"; else echo "tensorflow-gpus 0"; fi
    else
      echo 'docker: Error response from daemon: could not select device driver "" with capabilities: [[gpu]].' >&2
      exit 125
    fi ;;
  *"/opt/deepvariant/bin/run_deepvariant "*)
    bgzf "$(host_path "$(eq output_vcf)")"
    bgzf "$(host_path "$(eq output_gvcf)")" ;;
  *" samtools index "*)
    for a in "$@"; do last=$a; done
    : > "$(host_path "$last").bai" ;;
  *" bcftools stats "*)
    printf 'SN\t0\tnumber of records:\t1\n' ;;
  *) exec "${CASE_WORK}/hook-outputs" "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/gpu-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/gpu-hook"

# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
[ -n "${DEEPVARIANT_GPU_IMAGE:-}" ] && [ "$DEEPVARIANT_GPU_IMAGE" != "$DEEPVARIANT_IMAGE" ] \
  || fail "versions.env has no DEEPVARIANT_GPU_IMAGE of its own"
q() { printf '%q' "$1"; }
dv_line() { awk '/run_deepvariant/' "$FAKE_DOCKER_LOG" | tail -n 1; }
probe_line() { awk '/--query-gpu=/' "$FAKE_DOCKER_LOG" | tail -n 1; }

# --- 03 with DV_GPU=1 -------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 gpu env THREADS=6 DV_GPU=1 "${SCRIPTS}/03-deepvariant.sh" sample1 male
P=$(probe_line)
[ -n "$P" ] || fail "DV_GPU=1: no nvidia-smi check ran"
for want in '--gpus all ' "--entrypoint bash $(q "$DEEPVARIANT_GPU_IMAGE") " 'list_physical_devices'; do
  grep -qF -- "$want" <<<"$P" || fail "DV_GPU=1: the GPU check lacks '${want}': ${P}"
done
L=$(dv_line)
for want in '--cpus 6 ' '--gpus all ' " $(q "$DEEPVARIANT_GPU_IMAGE") /opt/deepvariant/bin/run_deepvariant " \
            '--call_variants_extra_args=writer_threads=6 '; do
  grep -qF -- "$want" <<<"$L" || fail "DV_GPU=1: DeepVariant call lacks '${want}': ${L}"
done
# The check runs before DeepVariant, not after.
[ "$(grep -n -- '--query-gpu=' "$FAKE_DOCKER_LOG" | head -1 | cut -d: -f1)" -lt "$(grep -n run_deepvariant "$FAKE_DOCKER_LOG" | head -1 | cut -d: -f1)" ] \
  || fail "DV_GPU=1: the GPU check ran after DeepVariant"
output_has gpu 'GPU 0, NVIDIA GeForce RTX 4060'
[ -f "${G}/sample1/vcf/sample1.g.vcf.gz" ] || fail "DV_GPU=1: no gVCF"
if grep -qF -- 'CUDA_VISIBLE_DEVICES' <<<"$L"; then fail "DV_GPU=1: CUDA_VISIBLE_DEVICES passed while unset: ${L}"; fi

# --- 03 with CUDA_VISIBLE_DEVICES: it reaches the check and DeepVariant ---------
: > "$FAKE_DOCKER_LOG"
run_expect 0 gpu-cvd env CUDA_VISIBLE_DEVICES=0 DV_GPU=1 "${SCRIPTS}/03-deepvariant.sh" sample1 male
for line in "$(probe_line)" "$(dv_line)"; do
  grep -qF -- '-e CUDA_VISIBLE_DEVICES=0 ' <<<"$line" || fail "CUDA_VISIBLE_DEVICES=0 not passed on: ${line}"
done

# --- 03 without DV_GPU: the CPU image as before ---------------------------------
for v in '' 0 false; do
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "cpu-${v:-unset}" env DV_GPU="$v" "${SCRIPTS}/03-deepvariant.sh" sample1 male
  L=$(dv_line)
  grep -qF -- " $(q "$DEEPVARIANT_IMAGE") /opt/deepvariant/bin/run_deepvariant " <<<"$L" || fail "DV_GPU='${v}': not the CPU image: ${L}"
  for no in '--gpus' 'writer_threads'; do
    if grep -qF -- "$no" <<<"$L"; then fail "DV_GPU='${v}': DeepVariant got ${no}: ${L}"; fi
  done
  [ -z "$(probe_line)" ] || fail "DV_GPU='${v}': the GPU check ran"
done

# --- 03 without a GPU, under Podman, with a bad value ---------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 2 nogpu env DV_GPU=1 FAKE_GPU=none "${SCRIPTS}/03-deepvariant.sh" sample1 male
output_has nogpu 'could not give DeepVariant.s GPU image an NVIDIA GPU'
output_has nogpu 'install the NVIDIA Container Toolkit'
[ -z "$(dv_line)" ] || fail "no GPU: DeepVariant ran anyway: $(dv_line)"
: > "$FAKE_DOCKER_LOG"
run_expect 2 notf env DV_GPU=1 FAKE_GPU=notf CUDA_VISIBLE_DEVICES=7 "${SCRIPTS}/03-deepvariant.sh" sample1 male
output_has notf 'TensorFlow in DeepVariant.s GPU image sees none'
output_has notf "CUDA_VISIBLE_DEVICES is '7'"
[ -z "$(dv_line)" ] || fail "no TensorFlow GPU: DeepVariant ran anyway: $(dv_line)"
: > "$FAKE_DOCKER_LOG"
run_expect 2 podman env DV_GPU=1 CONTAINER_ENGINE=podman "${SCRIPTS}/03-deepvariant.sh" sample1 male
output_has podman 'CONTAINER_ENGINE is podman'
[ -z "$(dv_line)" ] || fail "Podman: DeepVariant ran anyway"
run_expect 2 badvalue env DV_GPU=yes "${SCRIPTS}/03-deepvariant.sh" sample1 male
output_has badvalue "DV_GPU must be 1 or true"

# --- run-all.sh -------------------------------------------------------------------
# The runs above wrote sample1's VCF; without it run-all.sh calls again from the BAM.
rm -f "${G}/sample1/vcf/sample1.vcf.gz" "${G}/sample1/vcf/sample1.vcf.gz.tbi"
last() { grep '^nextflow :: ' "$FAKE_DOCKER_LOG" | tail -1; }
run_expect 0 ra-gpu env DV_GPU=1 TOOLS=pharmcat "${SCRIPTS}/run-all.sh" sample1 male
grep -qF -- ' --deepvariant_gpu true ' <<<"$(last) " || fail "DV_GPU=1: nextflow lacks --deepvariant_gpu true: $(last)"
output_has ra-gpu 'GPU 0, NVIDIA GeForce RTX 4060'
output_has ra-gpu '^  CUDA_VISIBLE_DEVICES=0$'
run_expect 0 ra-cpu env TOOLS=pharmcat "${SCRIPTS}/run-all.sh" sample1 male
if grep -qF -- '--deepvariant_gpu' <<<"$(last)"; then fail "--deepvariant_gpu passed without DV_GPU: $(last)"; fi
n=$(grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG")
# The last run's manifest stays: a run the GPU check stops must not record the releases it never used.
M="${G}/sample1/run_manifest.tsv"
[ -s "$M" ] || fail "the CPU run wrote no run manifest"
printf 'run\tlast_run\tplanted\n' >> "$M"
run_expect 2 ra-nogpu env DV_GPU=1 FAKE_GPU=none TOOLS=pharmcat "${SCRIPTS}/run-all.sh" sample1 male
output_has ra-nogpu 'install the NVIDIA Container Toolkit'
[ "$(grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG")" -eq "$n" ] || fail "no GPU: nextflow started anyway"
grep -qx $'run\tlast_run\tplanted' "$M" || fail "no GPU: run-all.sh replaced the last run's manifest before it stopped"
run_expect 2 ra-badvalue env DV_GPU=yes TOOLS=pharmcat "${SCRIPTS}/run-all.sh" sample1 male
output_has ra-badvalue "DV_GPU must be 1 or true"
[ "$(grep -c '^nextflow :: ' "$FAKE_DOCKER_LOG")" -eq "$n" ] || fail "DV_GPU=yes: nextflow started anyway"
# sample2 has its BAM and VCF, which run-all.sh reuses: DeepVariant does not run, so no GPU check and no flag.
seed_sample "$G" sample2
: > "$FAKE_DOCKER_LOG"
run_expect 0 ra-reuse env DV_GPU=1 FAKE_GPU=none TOOLS=pharmcat "${SCRIPTS}/run-all.sh" sample2 male
output_has ra-reuse 'DeepVariant does not run'
[ -z "$(probe_line)" ] || fail "DV_GPU=1 with a reused VCF: the GPU check ran: $(probe_line)"
if grep -qF -- '--deepvariant_gpu' <<<"$(last)"; then fail "DV_GPU=1 with a reused VCF: --deepvariant_gpu passed: $(last)"; fi
echo "DV_GPU=1 runs the GPU image after a GPU check, in step 03 and through run-all.sh."
