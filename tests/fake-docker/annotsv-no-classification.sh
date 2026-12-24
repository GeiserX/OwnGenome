#!/usr/bin/env bash
# Step 05 (AnnotSV) writes <sample>_annotsv_status.tsv (bin/annotsv-status)
# and never reports an absent classification as a completed screen:
#   - AnnotSV given 3 SVs writes no table: the status is unavailable with 3
#     input SVs, the step says "AnnotSV gave a class to 0 of 3 SVs"
#     and not "AnnotSV complete", leaves the checked table empty and does not
#     run og sv postfilter (which would write a header-only table: a zero);
#   - AnnotSV writes a table that classifies all 3 SVs as class 3: classified,
#     a completed screen with no class 4 or 5 SV, og sv postfilter runs with
#     --status;
#   - AnnotSV annotates the one SV it was given but gives it no class
#     (ACMG_class NA, an unranked full row): unavailable, not a zero;
#   - of 3 SVs AnnotSV gives one class 3, annotates one without a class and
#     leaves one out: classified, and the step says 2 of the 3 have no class;
#   - an input with no SV: no_input, also a completed zero;
#   - on a rerun og sv postfilter, or AnnotSV itself, fails: no class 4-5
#     table and no status of the earlier run stay beside the new files.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
S="${GENOME_DIR}/sample1"
mkdir -p "${S}/manta/results/variants"
printf 'placeholder\n' > "${S}/manta/results/variants/diploidSV.vcf.gz"
ANN="${GENOME_DIR}/annotsv_annotations"
mkdir -p "${ANN}/Annotations_Human/Genes/GRCh38" "${ANN}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38"
printf 'NM_000001.1\n' > "${ANN}/mane_select_refseq.txt"
printf 'gnomAD-SV fixture\n' > "${ANN}/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/gnomad-sv.installed"

use_output_hook
cat > "${CASE_WORK}/annotsv-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" ${*:2} "
case "$args" in
  *"${FAKE_FAIL:-no failure asked} "*) echo "made-up failure" >&2; exit 1 ;;
  *"og sv svlen-fix "*)
    # AnnotSV's input: FAKE_SVS made-up deletions.
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
    i=0
    while [ "$i" -lt "${FAKE_SVS:-0}" ]; do
      i=$((i + 1))
      printf 'chr20\t%d\tDEL%d\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=%d\tGT\t0/1\n' $((i * 100000)) "$i" $((i * 100000 + 5000))
    done ;;
  *" -SVinputFile "*)
    # AnnotSV: no table; every SV in class 3 (FAKE_ANNOTSV=class3); every
    # SV annotated with ACMG_class NA (na); or the first SV class 3, the
    # second NA and the rest left out (mixed).
    if [ -n "${FAKE_ANNOTSV:-}" ]; then
      o=$(sed -n 's/.* -outputFile \([^ ]*\) .*/\1/p' <<<"$args")
      h=$(host_path "$o")
      {
        printf 'AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tAnnotation_mode\tACMG_class\n'
        i=0
        while [ "$i" -lt "${FAKE_SVS:-0}" ]; do
          i=$((i + 1))
          case "${FAKE_ANNOTSV}:${i}" in
            class3:*|mixed:1) class=3 ;;
            na:*|mixed:2) class=NA ;;
            *) continue ;;
          esac
          printf '20_%d_DEL_1\t20\t%d\t%d\tDEL\tfull\t%s\n' "$i" $((i * 100000)) $((i * 100000 + 5000)) "$class"
        done
      } > "$h"
    fi ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/annotsv-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/annotsv-hook"

STATUS="${S}/annotsv/sample1_annotsv_status.tsv"
CHECKED="${S}/annotsv/sample1_sv_class4_5_checked.tsv"
row() { sed -n 2p "$STATUS"; }

# --- 3 SVs in, no table out: unavailable -----------------------------------------------
: > "$FAKE_DOCKER_LOG"
FAKE_SVS=3 run_expect 0 annotsv-no-table "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-no-table 'AnnotSV gave a class to 0 of 3 SVs \(0 annotated without a class, 3 unannotated\)'
output_has annotsv-no-table 'AnnotSV gives a class only to deletions and duplications of 50 bp or more'
output_lacks annotsv-no-table 'AnnotSV complete'
output_lacks annotsv-no-table '(gave a class|ACMG|Status:).*sample1'
output_has annotsv-no-table '^Status: unavailable \(3 SVs in\)$'
[ "$(row)" = "$(printf 'unavailable\t3\t0\t3\t0')" ] || fail "status row: '$(row)', want unavailable with 3 input SVs"
[ -f "$CHECKED" ] && [ ! -s "$CHECKED" ] || fail "the checked table is not left empty when AnnotSV classified nothing"
if grep -q 'og sv postfilter' "$FAKE_DOCKER_LOG"; then
  fail "step 05 ran og sv postfilter without a classification (its header-only table reads as 0 SVs)"
fi

# --- 3 SVs in, all class 3: a completed zero --------------------------------------------
: > "$FAKE_DOCKER_LOG"
FAKE_SVS=3 FAKE_ANNOTSV=class3 run_expect 0 annotsv-class3 "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-class3 '=== AnnotSV complete ==='
output_has annotsv-class3 'Class 4-5 \(pathogenic or likely pathogenic\): 0 SVs'
output_lacks annotsv-class3 'gave a class to'
output_lacks annotsv-class3 'have no class'
[ "$(row)" = "$(printf 'classified\t3\t3\t0\t3')" ] || fail "status row: '$(row)', want classified 3 of 3"
docker_log_has '^run image=[^ ]*annotsv.*/og sv postfilter --class45 /genome/sample1/annotsv/sample1_sv_class4_5\.tsv --status /genome/sample1/annotsv/sample1_annotsv_status\.tsv ' \
  "step 05 did not pass AnnotSV's status to og sv postfilter"

# --- 1 SV in, annotated without a class: unavailable ------------------------------------
: > "$FAKE_DOCKER_LOG"
FAKE_SVS=1 FAKE_ANNOTSV=na run_expect 0 annotsv-unranked "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-unranked 'AnnotSV gave a class to 0 of 1 SV \(1 annotated without a class, 0 unannotated\)'
output_has annotsv-unranked '^Status: unavailable \(1 SV in\)$'
output_lacks annotsv-unranked 'AnnotSV complete'
output_lacks annotsv-unranked '(gave a class|ACMG|Status:).*sample1'
[ "$(row)" = "$(printf 'unavailable\t1\t1\t0\t0')" ] || fail "status row: '$(row)', want unavailable, 1 annotated, 0 classified"
[ -f "$CHECKED" ] && [ ! -s "$CHECKED" ] || fail "the checked table is not left empty when AnnotSV ranked nothing"

# --- 3 SVs in: one class 3, one without a class, one left out ----------------------------
: > "$FAKE_DOCKER_LOG"
FAKE_SVS=3 FAKE_ANNOTSV=mixed run_expect 0 annotsv-mixed "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-mixed '=== AnnotSV complete ==='
output_has annotsv-mixed 'NOTE: AnnotSV gave a class to 1 of 3 SVs; the other 2 have no class \(1 annotated without a class, 1 unannotated\)'
output_has annotsv-mixed '^Status: [a-z_]+ \(3 SVs in\)$'
output_lacks annotsv-mixed '(have no class|Status:).*sample1'
[ "$(row)" = "$(printf 'classified\t3\t2\t1\t1')" ] || fail "status row: '$(row)', want classified, 2 annotated, 1 classified"

# --- no SV in: nothing to classify ------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
FAKE_SVS=0 run_expect 0 annotsv-no-input "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-no-input "AnnotSV's input holds no SV"
output_has annotsv-no-input '=== AnnotSV complete ==='
[ "$(row)" = "$(printf 'no_input\t0\t0\t0\t0')" ] || fail "status row: '$(row)', want no_input"

# --- a rerun that fails leaves no result of the earlier run -----------------------------
CLASS45="${S}/annotsv/sample1_sv_class4_5.tsv"
earlier() {
  printf 'AnnotSV_ID\tACMG_class\nEARLIER\t5\n' | tee "$CHECKED" > "$CLASS45"
  printf 'status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs\nclassified\t9\t9\t0\t9\n' > "$STATUS"
}
earlier
FAKE_SVS=3 FAKE_ANNOTSV=class3 FAKE_FAIL='og sv postfilter' \
  run_expect 1 annotsv-postfilter-fails "${SCRIPTS}/05-annotsv.sh" sample1
output_has annotsv-postfilter-fails 'made-up failure'
[ "$(row)" = "$(printf 'classified\t3\t3\t0\t3')" ] || fail "status row: '$(row)', want this run's"
[ ! -e "$CHECKED" ] || fail "og sv postfilter failed and the earlier run's checked table stays beside the new status"
earlier
FAKE_SVS=3 FAKE_FAIL='-SVinputFile' \
  run_expect 1 annotsv-fails "${SCRIPTS}/05-annotsv.sh" sample1
for f in "$CHECKED" "$CLASS45" "$STATUS"; do
  [ ! -e "$f" ] || fail "AnnotSV failed and ${f##*/} of the earlier run stays"
done
echo "[OK] AnnotSV status"
