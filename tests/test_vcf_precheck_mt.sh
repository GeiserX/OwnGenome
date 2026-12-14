#!/usr/bin/env bash
# Run the alias cases against real htslib. Guard uses the pinned tools even
# when the runner also has a native bcftools installation.
set -euo pipefail
cd "$(dirname "$0")/.."
if [ "${GITHUB_ACTIONS:-}" != true ] && command -v bcftools >/dev/null && command -v bgzip >/dev/null && command -v tabix >/dev/null; then
  exec bash tests/test_vcf_precheck_samples.sh --real-mt
fi
# shellcheck source=../versions.env
. ./versions.env
tar -cf - tests/test_vcf_precheck_samples.sh tests/fixtures/vcf/one_sample.vcf \
  modules/local/{vcf_precheck,input_validation}/main.nf scripts/lib/input-validation.sh |
  docker run --rm --network none -i -w /check --entrypoint bash "$BCFTOOLS_IMAGE" \
    -ec 'tar xf -; bash tests/test_vcf_precheck_samples.sh --real-mt'
