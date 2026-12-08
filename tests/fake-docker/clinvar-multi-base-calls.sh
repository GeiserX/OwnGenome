#!/usr/bin/env bash
# Step 06 counts the calls it can match only as whole alleles, in both mirrors.
# bcftools norm -m -any splits and left-aligns but does not atomise, and
# bcftools isec matches identical REF/ALT only, so a ClinVar single-base change
# inside a caller's MNP (FreeBayes' GCA>GTG) or complex record is not seen.
#   - scripts/06-clinvar-screen.sh counts the split PASS records whose
#     genotype carries the ALT allele and whose REF and ALT both span more than
#     one base, prints the count and a notice when there are any;
#   - modules/local/clinvar_screen/main.nf counts them the same way (its
#     count_multi_base runs here, Groovy escapes undone) and logs the same lines.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

# The split PASS records as bcftools query writes them (REF, ALT, GT): an MNP,
# a complex allele and a half call of an MNP count; a SNV, a deletion, an MNP
# the genotype does not carry and a symbolic ALT do not.
ROWS="${CASE_WORK}/pass-rows.tsv"
printf '%s\t%s\t%s\n' \
  GCA GTG 0/1 \
  ATG GC 0/1 \
  GC AT ./1 \
  C T 0/1 \
  CAT C 1/1 \
  GC AT 0/0 \
  GC AT ./. \
  AC '<DEL>' 0/1 > "$ROWS"

# The answers step 06 reads from bcftools, every call's outputs, the query rows
# above when ${CASE_WORK}/multi exists, and the two cDNA tables og writes
# relative to its -w directory, so the step runs to its summary.
cat > "${CASE_WORK}/hook-step06" <<'HOOK'
#!/usr/bin/env bash
"${CASE_WORK:?}/hook-outputs" "$@" || exit $?
shift
out="${CASE_WORK}/genome/sample1/clinvar"
case "$*" in
  *"index -s "*) printf 'chr1\t248956422\t3\n' ;;
  *"index -n "*) echo 3 ;;
  *"view -H -f PASS "*) echo 1 ;;
  *"view -h "*) printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  *'query -f %REF\t%ALT\t[%GT]\n '*)
    if [ -e "${CASE_WORK}/multi" ]; then cat "${CASE_WORK}/pass-rows.tsv"; fi ;;
  *"cdna check "*) : > "${out}/sample1_clinvar_cdna_check.tsv.part" ;;
  *"cdna scan "*) : > "${out}/sample1_clinvar_cdna_scan.tsv.part" ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-step06"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-step06"

COUNT_LINE='^Multi-base \(MNP or complex\) calls matched only as whole alleles: '
NOTICE='^NOTICE: [0-9]+ multi-base \(MNP/complex\) calls matched only as whole alleles: a pathogenic single-base change or small indel inside one is not seen'

# --- scripts/06: three multi-base calls -------------------------------------------
touch "${CASE_WORK}/multi"
: > "$FAKE_DOCKER_LOG"
run_rc step06-multi "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc step06-multi 0
output_has step06-multi "${COUNT_LINE}3$"
output_has step06-multi "${NOTICE}"

# --- scripts/06: none ---------------------------------------------------------------
rm -f "${CASE_WORK}/multi"
rm -rf "${GENOME_DIR}/sample1/clinvar"
: > "$FAKE_DOCKER_LOG"
run_rc step06-none "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc step06-none 0
output_has step06-none "${COUNT_LINE}0$"
output_lacks step06-none "${NOTICE}"

# --- the module counts the same rows the same way, and logs the same lines ---------
# fn_text FILE NAME: the shell function NAME of FILE, as text.
fn_text() { awk -v name="$2" '$0 ~ "^ *" name "\\(\\) \\{" { on = 1 } on { print } on && /^ *\}$/ { exit }' "$1"; }
MOD="${REPO_ROOT}/modules/local/clinvar_screen/main.nf"
MOD_FN=$(fn_text "$MOD" count_multi_base | sed -e 's/\\\$/$/g' -e 's/\\\\/\\/g')
[ -n "$MOD_FN" ] || fail "the ClinVar screen module has no count_multi_base function"
# shellcheck disable=SC2016  # the function's text runs in the inner shell
GOT=$(ROWS=$ROWS bash -c 'set -euo pipefail; bcftools() { cat "$ROWS"; }; eval "$1"; count_multi_base x.vcf.gz' _ "$MOD_FN")
[ "$GOT" = 3 ] || fail "the module counts '${GOT}' multi-base calls, want 3"
# shellcheck disable=SC2016  # the module's own text
grep -qF -- 'MULTI_BASE=\$(count_multi_base ${meta.id}_pass.vcf.gz)' "$MOD" \
  || fail "the module does not count the multi-base calls of its split PASS records"
# shellcheck disable=SC2016  # the module's own text
grep -qF -- 'echo "Multi-base (MNP or complex) calls matched only as whole alleles: \${MULTI_BASE}"' "$MOD" \
  || fail "the module's log has no multi-base count"
grep -qF -- 'multi-base (MNP/complex) calls matched only as whole alleles: a pathogenic single-base change or small indel inside one is not seen' "$MOD" \
  || fail "the module's log has no multi-base notice"
echo "both mirrors count the calls matched only as whole alleles: PASS"
