#!/usr/bin/env bash
# A VCF whose records at ClinVar's positions carry no called genotype (no GT,
# or GT ./. throughout) must not give a ClinVar screen of zero hits: every
# allele would read as not carried. Both mirrors write no hits, only the
# reason in a status file, and end with exit 0, so a Nextflow run goes on with
# the screen not assessed:
#   - scripts/06-clinvar-screen.sh, run through the fake docker, with the
#     container's answer to the called-genotype count set by CALLED_ANSWER;
#   - modules/local/clinvar_screen/main.nf, its check run as bash with a fake
#     bcftools that answers from small files.
# A VCF with a called genotype (0/0 counts) goes on in both. A sample list
# that cannot be read stops both, never a skip that reads as a sites-only VCF.
# A rerun that ends this way removes the hits an earlier screen left. With
# bin/og, as the Guard fake-docker job builds it, og summary collect and
# og live results must read the screen as not assessed, with the reason,
# and a screen of a 0/0 VCF (a hits file with no record) as an assessed zero.
# A Nextflow rerun publishes the new status but never removes the hits an
# earlier run published: the status decides, in both directions.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

# The answers step 06 reads from bcftools: one contig with records on both
# sides, a PASS record, record counts, headers (with GT), the sample list
# (QUERY_FAIL makes its read fail), and the called-genotype count.
cat > "${CASE_WORK}/hook-step06" <<'HOOK'
#!/usr/bin/env bash
"${CASE_WORK:?}/hook-outputs" "$@" || exit $?
shift
case "$*" in
  *'GT~'*'[0-9]'*) echo "${CALLED_ANSWER:?}" ;;
  *"index -s "*) printf 'chr1\t248956422\t3\n' ;;
  *"index -n "*) echo 3 ;;
  *"view -H -f PASS "*) echo 1 ;;
  *"query -l "*) [ -z "${QUERY_FAIL:-}" ] || exit 1; echo sample1 ;;
  *"view -h "*) printf '##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-step06"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-step06"
HITS="${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf"
MSG="has no called genotype on the contigs it shares with ClinVar"
REASON="not assessed: the VCF has no called genotype on the contigs it shares with ClinVar (no GT, or GT ./. throughout)"
STATUS="${GENOME_DIR}/sample1/clinvar/sample1_clinvar_screen_status.txt"
# json_field FILE KEY: the first string value of KEY in a JSON file.
json_field() {
  tr -d '\n' < "$1" | sed -n 's/.*"'"$2"'": *"\([^"]*\)".*/\1/p'
}
# og_reads NAME STATE SCREENED [REASON]: og summary collect of sample1's folder
# gives ClinVar STATE (and REASON as its note and under not_run), and og live
# results says screened STATE.
og_reads() {
  local name=$1 want=$2 screened=$3 reason=${4:-} sum="${CASE_WORK}/${1}-summary.json"
  "${REPO_ROOT}/bin/og" summary collect --sample sample1 --sample-dir "${GENOME_DIR}/sample1" \
    --out "$sum" > /dev/null 2>&1 || fail "${name}: og summary collect failed"
  tr -d '\n' < "$sum" | sed -n 's/.*"clinvar": *{\([^{}]*\)[{}].*/\1/p' > "${CASE_WORK}/${name}-clinvar.txt"
  grep -q '"state": *"'"$want"'"' "${CASE_WORK}/${name}-clinvar.txt" \
    || fail "${name}: the summary's ClinVar section is not ${want}: $(cat "${CASE_WORK}/${name}-clinvar.txt")"
  if [ -n "$reason" ]; then
    grep -qF "\"note\": \"${reason}\"" "${CASE_WORK}/${name}-clinvar.txt" \
      || grep -qF "\"note\":\"${reason}\"" "${CASE_WORK}/${name}-clinvar.txt" \
      || fail "${name}: the summary's ClinVar section does not give the reason"
    grep -qF "ClinVar screen (${reason})" "$sum" || fail "${name}: not_run does not give the reason"
  fi
  "${REPO_ROOT}/bin/og" live results "$sum" --overview > "${CASE_WORK}/${name}-live.json" 2>&1 \
    || fail "${name}: og live results failed: $(cat "${CASE_WORK}/${name}-live.json")"
  grep -q '"screened": *'"$screened" "${CASE_WORK}/${name}-live.json" \
    || fail "${name}: Live does not say screened ${screened}: $(cat "${CASE_WORK}/${name}-live.json")"
  if [ -n "$reason" ]; then
    "${REPO_ROOT}/bin/og" live results "$sum" > "${CASE_WORK}/${name}-live-full.json" 2>&1 \
      || fail "${name}: og live results failed"
    grep -qF "$reason" "${CASE_WORK}/${name}-live-full.json" || fail "${name}: Live does not give the reason"
  fi
}

# --- scripts/06: no called genotype, on a rerun --------------------------------
# What an earlier, complete screen of sample1 left: one pathogenic hit.
OUT="${GENOME_DIR}/sample1/clinvar"
mkdir -p "$OUT"
printf '##fileformat=VCFv4.2\n##INFO=<ID=CLNSIG,Number=.,Type=String,Description="sig">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchr1\t100\t.\tA\tG\t50\tPASS\tCLNSIG=Pathogenic\tGT\t0/1\n' > "$HITS"
for f in clinvar_hits.tsv clinvar_conflicting.tsv clinvar_cdna_check.tsv clinvar_deep_intronic.tsv clinvar_cdna_scan.tsv; do
  printf 'old\n' > "${OUT}/sample1_${f}"
done
: > "$FAKE_DOCKER_LOG"
CALLED_ANSWER=0 run_rc step06-none "${SCRIPTS}/06-clinvar-screen.sh" sample1
output_has step06-none "$MSG"
output_has step06-none "reports the screen as not assessed instead of zero hits"
expect_rc step06-none 0
[ ! -e "$HITS" ] || fail "step 06 left a hits file for a VCF with no called genotype"
for f in clinvar_hits.tsv clinvar_conflicting.tsv clinvar_cdna_check.tsv clinvar_deep_intronic.tsv clinvar_cdna_scan.tsv; do
  [ ! -e "${OUT}/sample1_${f}" ] || fail "step 06 left the earlier screen's ${f}"
done
[ "$(cat "$STATUS" 2>/dev/null)" = "$REASON" ] || fail "step 06 wrote no status file with the reason, or another reason"
HAVE_OG=false
if "${REPO_ROOT}/bin/og" version > /dev/null 2>&1; then
  HAVE_OG=true
  # The summary and Live: not assessed, with the reason, never zero hits.
  og_reads not-assessed missing false "$REASON"
else
  echo "og is not built here: the summary and Live checks are skipped (the Guard fake-docker job builds them)"
fi
if awk '/^run / && /bcftools annotate / && /pair-logic exact/ { f = 1 } END { exit !f }' "$FAKE_DOCKER_LOG"; then
  fail "step 06 matched ClinVar alleles after it found no called genotype"
fi

# --- scripts/06: a sample list that cannot be read stops the step ---------------
# Without its exit status the failed read would look like a sites-only VCF:
# the same exit 0 and "not assessed" status as above.
rm -f "$STATUS"
: > "$FAKE_DOCKER_LOG"
QUERY_FAIL=1 CALLED_ANSWER=0 run_rc step06-query-fails "${SCRIPTS}/06-clinvar-screen.sh" sample1
[ "$RC" -ne 0 ] || fail "step 06 ended with exit 0 although the VCF's sample list could not be read"
output_lacks step06-query-fails "$MSG"
[ ! -e "$STATUS" ] || fail "step 06 wrote a status although the VCF's sample list could not be read"

# --- scripts/06: a called genotype goes on ---------------------------------------
# The step stops later, at an output the fake docker does not write, so its
# exit code is not checked: the annotate call comes before it.
# The status of the run above goes once the screen can assess; the step writes
# "assessed" when it ends.
: > "$FAKE_DOCKER_LOG"
CALLED_ANSWER=1 run_rc step06-called "${SCRIPTS}/06-clinvar-screen.sh" sample1
output_lacks step06-called "$MSG"
docker_log_has 'bcftools annotate .*pair-logic exact' "step 06 stopped although the VCF has a called genotype"
[ "$(cat "$STATUS" 2>/dev/null)" != "$REASON" ] || fail "step 06 left the status of an earlier run that could not assess"
# shellcheck disable=SC2016  # the script's text
grep -q '^echo "assessed" > "\$SCREEN_STATUS"$' "${SCRIPTS}/06-clinvar-screen.sh" \
  || fail "step 06 does not write \"assessed\" when it ends"
if $HAVE_OG; then
  # What a screen of a 0/0 VCF leaves: a hits file with no record, an
  # assessed zero.
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' > "$HITS"
  og_reads called-zero ok true
  # A Nextflow rerun that could not assess: the new status beside the hits an
  # earlier run published. Not assessed, never the old hit.
  printf '##fileformat=VCFv4.2\n##INFO=<ID=CLNSIG,Number=.,Type=String,Description="sig">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchr1\t100\t.\tA\tG\t50\tPASS\tCLNSIG=Pathogenic\tGT\t0/1\n' > "$HITS"
  echo "$REASON" > "$STATUS"
  og_reads nf-stale-hits missing false "$REASON"
  # A later Nextflow screen that can assess, over the earlier reason: its
  # status replaces it and its hits count.
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' > "$HITS"
  echo assessed > "$STATUS"
  og_reads nf-assessed-again ok true
fi

# --- the Nextflow module ----------------------------------------------------------
# Its check, from the pass_header.txt line to the fi after its exit 0, with the
# Groovy escapes and the values it interpolates filled in.
MOD="${REPO_ROOT}/modules/local/clinvar_screen/main.nf"
BLOCK=$(awk '/^process CLINVAR_SCREEN \{/ { on = 1 }
  on && /> pass_header\.txt$/ { take = 1 }
  take { print }
  take && /exit 0$/ { stop = 1 }
  take && stop && /^    fi$/ { exit }' "$MOD")
[ -n "$BLOCK" ] || fail "the ClinVar screen module has no called-genotype check"
# shellcheck disable=SC2016  # the module's text, Groovy escapes included
BLOCK=$(sed -e 's/\\\\/\\/g' -e 's/\\\$/$/g' -e 's/\${meta\.id}/S1/g' -e 's/\${vcf}/input.vcf.gz/g' \
  -e 's/\${task\.process}/CLINVAR_SCREEN/g' -e 's/\${task\.container[^}]*}/1.24/g' <<<"$BLOCK")
GT_LINE='##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
# module_check HEADER SAMPLES CALLED_LINES [query-fails]: runs the check in a
# fresh folder, with a sample-list read that fails when asked; sets MRC and MOUT.
module_check() {
  local d
  d=$(mktemp -d "${CASE_WORK}/module.XXXXXX")
  MDIR=$d
  printf '%s' "$1" > "${d}/header"
  printf '%s' "$2" > "${d}/samples"
  printf '%s' "$3" > "${d}/called"
  [ -z "${4:-}" ] || : > "${d}/query_fails"
  MRC=0
  # shellcheck disable=SC2016  # the fake bcftools' own variables
  MOUT=$(cd "$d" && bash -euo pipefail -c '
    bcftools() {
      case "$1 $2" in
        "view -h") cat header ;;
        "query -l") [ ! -e query_fails ] || return 1; cat samples ;;
        "view -H") cat called ;;
        *) echo "fake bcftools: no answer for: $*" >&2; return 1 ;;
      esac
    }
    eval "$1"' _ "$BLOCK" 2>&1) || MRC=$?
}
# module_reads NAME: the last module_check ended with exit 0, wrote the
# reason in the status file and versions.yml, and said why.
module_reads() {
  [ "$MRC" -eq 0 ] || fail "$1: the module stops (exit ${MRC}) instead of writing the reason: ${MOUT}"
  grep -qF "$MSG" <<<"$MOUT" || fail "$1: the module gives no message: ${MOUT}"
  [ "$(cat "${MDIR}/S1_clinvar_screen_status.txt" 2>/dev/null)" = "$REASON" ] || fail "$1: the module wrote no status file with the reason, or another reason"
  grep -q '^    bcftools: 1.24$' "${MDIR}/versions.yml" 2>/dev/null || fail "$1: the module wrote no versions.yml"
}
module_check "${GT_LINE}"$'\n' $'S1\n' ''
module_reads "GT ./. throughout"
module_check '##fileformat=VCFv4.2'$'\n' '' ''
module_reads "a sites-only VCF"
module_check "${GT_LINE}"$'\n' $'S1\n' $'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\n'
[ "$MRC" -eq 0 ] || fail "the module stops on a VCF with a called 0/0 genotype (exit ${MRC}): ${MOUT}"
[ ! -e "${MDIR}/S1_clinvar_screen_status.txt" ] || fail "the module wrote a status before it screened a VCF with a called 0/0 genotype"
module_check "${GT_LINE}"$'\n' '' '' query-fails
[ "$MRC" -ne 0 ] || fail "the module ends with exit 0 although the VCF's sample list could not be read: ${MOUT}"
[ ! -e "${MDIR}/S1_clinvar_screen_status.txt" ] || fail "the module wrote a status although the VCF's sample list could not be read"
# Every run publishes its status, over an earlier one: the output is not
# optional, publishDir overwrites (its default under -resume does not), and
# the screen and the stub write "assessed".
# shellcheck disable=SC2016  # the module's text
grep -qF 'path("${meta.id}_clinvar_screen_status.txt"), emit: screen_status' "$MOD" \
  || fail "the module's status output is missing or optional"
awk '/^process CLINVAR_SCREEN \{/ { on = 1 } on && /publishDir/ { print; exit }' "$MOD" | grep -q 'overwrite: true' \
  || fail "the module's publishDir does not overwrite an earlier status"
# shellcheck disable=SC2016  # the module's text
[ "$(awk '/^process CLINVAR_SCREEN \{/ { on = 1 } on && /^}/ { exit } on' "$MOD" | grep -cF 'echo "assessed" > ${meta.id}_clinvar_screen_status.txt')" -eq 2 ] \
  || fail "the module's screen or stub does not write \"assessed\""
echo "both mirrors read a VCF with no called genotype as not assessed: PASS"
