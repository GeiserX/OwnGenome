#!/usr/bin/env bash
# Step 38 carries step 23's unfiltered-input note into the family report. A
# member whose clinical folder holds <id>_unfiltered.tsv (step 23 read FILTER
# '.' records as PASS) gets --unfiltered <id>=<reason> beside its
# --candidates, so the pairs drawn from those candidates carry the caveat. A
# member with candidates and no note gets none, and a member with no
# candidates gets neither. The hook answers the input checks with the
# fixture's, writes a joint VCF for the step's own output check, and records
# the arguments of og family report.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS GLNEXUS_MEM=12
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/reference/somalier" "${GENOME_DIR}/family"
printf 'sites\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
printf 'sample\tsex\tfather\tmother\nparent1\tfemale\t.\t.\nparent2\tmale\t.\t.\nchild\tfemale\tparent2\tparent1\n' \
  > "${GENOME_DIR}/family/pedigree.tsv"
for member in parent1 parent2 child; do
  seed_sample "$GENOME_DIR" "$member"
  seed_fixture_pair "$GENOME_DIR" "$member"
done
for member in parent1 child; do
  mkdir -p "${GENOME_DIR}/${member}/clinical"
  printf '##fileformat=VCFv4.2\n' | gzip -c > "${GENOME_DIR}/${member}/clinical/${member}_clinical.vcf.gz"
done
printf 'reason\nallow_unfiltered\n' > "${GENOME_DIR}/child/clinical/child_unfiltered.tsv"
use_output_hook
cat > "${CASE_WORK}/family-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
if [ "${2:-}" = bash ] && [ "${3:-}" = /pgp-input-validation.sh ]; then
  shift 3
  fake_input_check "$@"
  exit
fi
case " $* " in
  *" family report "*)
    printf '%s\n' "$@" > "${CASE_WORK}/report-args"
    exit 0 ;;
  *" bcftools view -Oz -o "*family.bcf*)
    # The joint VCF the step checks: a VCF header in a BGZF file with its EOF block.
    while [ "$1" != -o ]; do shift; done
    h=$(host_path "$2")
    { printf '##fileformat=VCFv4.2\n#CHROM\n' | gzip -c
      printf '\037\213\010\004\000\000\000\000\000\377\006\000\102\103\002\000\033\000\003\000\000\000\000\000\000\000\000\000'; } > "$h"
    exit 0 ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/family-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/family-hook"

run_rc family "${SCRIPTS}/38-family.sh" family "${GENOME_DIR}/family/pedigree.tsv"
[ -s "${CASE_WORK}/report-args" ] || fail "step 38 did not run og family report: $(tail -20 "${CASE_WORK}/family.out" 2>/dev/null)"
args=$(paste -sd' ' "${CASE_WORK}/report-args")
case " $args " in
  *" --candidates child=/genome/child/clinical/child_clinical.vcf.gz --unfiltered child=allow_unfiltered "*) ;;
  *) fail "step 38 did not pass the child's unfiltered reason beside its candidates: ${args}" ;;
esac
case " $args " in
  *" --candidates parent1=/genome/parent1/clinical/parent1_clinical.vcf.gz "*) ;;
  *) fail "step 38 did not pass parent1's candidates: ${args}" ;;
esac
case " $args " in
  *"--unfiltered parent1"* | *"parent2="*) fail "step 38 passed a reason or candidates a member does not have: ${args}" ;;
esac
