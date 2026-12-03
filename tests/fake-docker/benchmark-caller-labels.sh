#!/usr/bin/env bash
# Duplicate caller labels must fail before validation or any container call.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

write_vcf() {
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t%s\t.\tA\tC\t50\tPASS\t.\n' "$1" | gzip -c > "$2"
}

for spelling in exact folded; do
  label=DeepVariant
  [ "$spelling" != folded ] || label=deepvariant
  export GENOME_DIR="${CASE_WORK}/${spelling}"
  sample_dir="${GENOME_DIR}/synthetic"
  truth="${sample_dir}/vcf/synthetic.vcf.gz"
  mkdir -p "${sample_dir}/vcf" "${sample_dir}/vcf_${label}"
  write_vcf 100 "$truth"
  write_vcf 200 "${sample_dir}/vcf_${label}/synthetic.vcf.gz"

  run_expect 1 "${spelling}-pairwise" "${SCRIPTS}/benchmark-variants.sh" synthetic
  run_expect 1 "${spelling}-truth" "${SCRIPTS}/benchmark-variants.sh" synthetic --truth "$truth"
  for mode in pairwise truth; do
    output_has "${spelling}-${mode}" "^ERROR: Duplicate benchmark caller names .*DeepVariant .*vcf/synthetic\.vcf\.gz.*${label} .*vcf_${label}/synthetic\.vcf\.gz"
  done
  [ ! -e "${sample_dir}/benchmark" ] || fail "Duplicate labels created a benchmark directory"
  [ ! -s "$FAKE_DOCKER_LOG" ] || fail "Duplicate labels invoked Docker or a downloader"
done
