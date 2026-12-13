#!/usr/bin/env bash
# Step 26b reads a gVCF through scripts/lib/gvcf-panel-sites.sh, in the Bash
# step and in the Nextflow module alike. The helper counts a reference block
# as 0/0 only with GQ >= 20 and MIN_DP >= 10 (tests/e2e/gvcf-pass-gate.sh
# runs it on real bcftools). DeepVariant writes 0/0 blocks even where no read
# covers a site, so an inline `bcftools convert --gvcf2vcf` with no such
# floor turns uncovered panel sites into confident reference calls.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FAILS=0
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

SCRIPT="${REPO}/scripts/26b-ancestry-fine.sh"
MODULE="${REPO}/modules/local/ancestry_fine/main.nf"

for f in "$SCRIPT" "$MODULE"; do
  name=${f#"${REPO}/"}
  if grep -n -- '--gvcf2vcf' "$f" | grep -v '^[0-9]*: *#' | grep -v '^[0-9]*: *//' | grep . > /dev/null; then
    bad "${name} expands gVCF blocks itself, without the helper's GQ and MIN_DP floor"
  fi
done

# shellcheck disable=SC2016 # the text grepped for holds a literal $ expansion
grep -qF 'bash /gvcf-panel-sites.sh "$1" "$2" "$3"' "$SCRIPT" \
  || bad "scripts/26b-ancestry-fine.sh does not read the gVCF through gvcf-panel-sites.sh"
# shellcheck disable=SC2016 # the text grepped for holds a literal $ expansion
grep -qF -- '-v "${PGP_ROOT}/scripts/lib/gvcf-panel-sites.sh:/gvcf-panel-sites.sh:ro"' "$SCRIPT" \
  || bad "scripts/26b-ancestry-fine.sh does not mount gvcf-panel-sites.sh into its bcftools container"
grep -qF 'scripts/lib/gvcf-panel-sites.sh", checkIfExists: true).text' "$MODULE" \
  || bad "modules/local/ancestry_fine/main.nf does not stage gvcf-panel-sites.sh"
# shellcheck disable=SC2016 # the text grepped for holds a literal $ expansion
grep -qF 'bash gvcf-panel-sites.sh ${reference} ${panel}/panel/positions.tsv ${vcf}' "$MODULE" \
  || bad "modules/local/ancestry_fine/main.nf does not read the gVCF through gvcf-panel-sites.sh"

# The helper keeps its floors on reference blocks.
HELPER="${REPO}/scripts/lib/gvcf-panel-sites.sh"
grep -qF 'gq < 20) next' "$HELPER" || bad "gvcf-panel-sites.sh lost its GQ >= 20 floor"
grep -qF 'min_dp < 10) next' "$HELPER" || bad "gvcf-panel-sites.sh lost its MIN_DP >= 10 floor"

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} failure(s)"
  exit 1
fi
echo "PASS step 26b reads gVCF reference blocks through the GQ and MIN_DP floor"
