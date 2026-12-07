#!/usr/bin/env bash
# A VCF whose records at ClinVar's positions carry no called genotype (no GT,
# or GT ./. throughout) must not give a ClinVar screen of zero hits: every
# allele would read as not carried. Both mirrors stop with a message:
#   - scripts/06-clinvar-screen.sh, run through the fake docker, with the
#     container's answer to the called-genotype count set by CALLED_ANSWER;
#   - modules/local/clinvar_screen/main.nf, its check run as bash with a fake
#     bcftools that answers from small files.
# A VCF with a called genotype (0/0 counts) goes on in both.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

# The answers step 06 reads from bcftools: one contig with records on both
# sides, a PASS record, record counts, headers, and the called-genotype count.
cat > "${CASE_WORK}/hook-step06" <<'HOOK'
#!/usr/bin/env bash
"${CASE_WORK:?}/hook-outputs" "$@" || exit $?
shift
case "$*" in
  *'GT~'*'[0-9]'*) echo "${CALLED_ANSWER:?}" ;;
  *"index -s "*) printf 'chr1\t248956422\t3\n' ;;
  *"index -n "*) echo 3 ;;
  *"view -H -f PASS "*) echo 1 ;;
  *"view -h "*) printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-step06"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-step06"
HITS="${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf"
MSG="has no called genotype at ClinVar's positions"

# --- scripts/06: no called genotype --------------------------------------------
: > "$FAKE_DOCKER_LOG"
CALLED_ANSWER=0 run_rc step06-none "${SCRIPTS}/06-clinvar-screen.sh" sample1
output_has step06-none "$MSG"
expect_rc step06-none 1
[ ! -e "$HITS" ] || fail "step 06 wrote a hits file for a VCF with no called genotype"
if awk '/^run / && /bcftools annotate / && /pair-logic exact/ { f = 1 } END { exit !f }' "$FAKE_DOCKER_LOG"; then
  fail "step 06 matched ClinVar alleles after it found no called genotype"
fi

# --- scripts/06: a called genotype goes on ---------------------------------------
# The step stops later, at an output the fake docker does not write, so its
# exit code is not checked: the annotate call comes before it.
rm -rf "${GENOME_DIR}/sample1/clinvar"
: > "$FAKE_DOCKER_LOG"
CALLED_ANSWER=1 run_rc step06-called "${SCRIPTS}/06-clinvar-screen.sh" sample1
output_lacks step06-called "$MSG"
docker_log_has 'bcftools annotate .*pair-logic exact' "step 06 stopped although the VCF has a called genotype"

# --- the Nextflow module ----------------------------------------------------------
# Its check, from the pass_header.txt line to the fi after its exit 1, with the
# Groovy escapes and the two values it interpolates filled in.
MOD="${REPO_ROOT}/modules/local/clinvar_screen/main.nf"
BLOCK=$(awk '/^process CLINVAR_SCREEN \{/ { on = 1 }
  on && /> pass_header\.txt$/ { take = 1 }
  take { print }
  take && /exit 1$/ { stop = 1 }
  take && stop && /^    fi$/ { exit }' "$MOD")
[ -n "$BLOCK" ] || fail "the ClinVar screen module has no called-genotype check"
# shellcheck disable=SC2016  # the module's text, Groovy escapes included
BLOCK=$(sed -e 's/\\\$/$/g' -e 's/\${meta\.id}/S1/g' -e 's/\${vcf}/input.vcf.gz/g' <<<"$BLOCK")
GT_LINE='##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
# module_check HEADER SAMPLES CALLED_LINES: runs the check in a fresh folder;
# sets MRC and MOUT.
module_check() {
  local d
  d=$(mktemp -d "${CASE_WORK}/module.XXXXXX")
  printf '%s' "$1" > "${d}/header"
  printf '%s' "$2" > "${d}/samples"
  printf '%s' "$3" > "${d}/called"
  MRC=0
  # shellcheck disable=SC2016  # the fake bcftools' own variables
  MOUT=$(cd "$d" && bash -euo pipefail -c '
    bcftools() {
      case "$1 $2" in
        "view -h") cat header ;;
        "query -l") cat samples ;;
        "view -H") cat called ;;
        *) echo "fake bcftools: no answer for: $*" >&2; return 1 ;;
      esac
    }
    eval "$1"' _ "$BLOCK" 2>&1) || MRC=$?
}
module_check "${GT_LINE}"$'\n' $'S1\n' ''
if [ "$MRC" -ne 1 ] || ! grep -qF "$MSG" <<<"$MOUT"; then fail "the module goes on with GT ./. throughout (exit ${MRC}): ${MOUT}"; fi
module_check '##fileformat=VCFv4.2'$'\n' '' ''
if [ "$MRC" -ne 1 ] || ! grep -qF "$MSG" <<<"$MOUT"; then fail "the module goes on with a sites-only VCF (exit ${MRC}): ${MOUT}"; fi
module_check "${GT_LINE}"$'\n' $'S1\n' $'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\n'
[ "$MRC" -eq 0 ] || fail "the module stops on a VCF with a called 0/0 genotype (exit ${MRC}): ${MOUT}"
echo "both mirrors stop on a VCF with no called genotype: PASS"
