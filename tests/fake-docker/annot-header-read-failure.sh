#!/usr/bin/env bash
# Steps 23 and 31 when `bcftools view -h` cannot read the annotated VCF's
# header: each step must stop with an error, not go on as if the VCF had no
# CADD, REVEL, AlphaMissense or SpliceAI fields (every score filter off, the
# step 31 predictor tier holding every rare MODERATE variant).
# The hook fails the header read, answers `bcftools +split-vep -l` with a CSQ
# field list, and creates the files the other calls write.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/sample1/vep"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${GENOME_DIR}/sample1/vep/sample1_annotated.vcf.gz"
: > "${GENOME_DIR}/sample1/vep/sample1_annotated.vcf.gz.tbi"
use_output_hook

cat > "${CASE_WORK}/header-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
case " $* " in
  *" bcftools view -h "*)
    echo "[E::hts_open_format] Failed to open file (fake)" >&2
    exit 1 ;;
  *" +split-vep -l "*) printf '0\tAllele\n1\tConsequence\n2\tIMPACT\n3\tSYMBOL\n4\tCLIN_SIG\n5\tMAX_AF\n' ;;
esac
exec "${CASE_WORK:?}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/header-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/header-hook"

run_rc clinical "${SCRIPTS}/23-clinical-filter.sh" sample1
output_lacks clinical 'unbound variable'
docker_log_has '^run image=[^ ]*bcftools.* bcftools view -h ' "step 23 never read the VCF header"
[ "$RC" -ne 0 ] || fail "step 23 exited 0 although the VCF header could not be read"
output_has clinical 'ERROR: cannot read the header of'

run_rc slivar "${SCRIPTS}/31-slivar.sh" sample1
output_lacks slivar 'unbound variable'
[ "$RC" -ne 0 ] || fail "step 31 exited 0 although the VCF header could not be read"
output_has slivar 'ERROR: cannot read the header of'
