#!/usr/bin/env bash
# The Nextflow ANNOTSV module on SVs AnnotSV classifies only in part, with
# the real AnnotSV image on the made-up data of
# tests/fixtures/annotsv/class45.sh. AnnotSV ranks deletions and
# duplications; it gives an insertion no class (ACMG_class NA, or no row).
#   - UNRANKED, one insertion: the published status says unavailable, 1 SV,
#     none classified; the checked table is empty; the run log says AnnotSV
#     produced no classification of 1 SVs.
#   - MIXED, DEL2 (class 4) and an insertion: the status says classified,
#     1 of 2 SVs with a class; the checked table holds DEL2; the run log
#     says the other SV has no class and is not in the class 4-5 count.
#   - Control ALLCLASS, DEL2 alone: classified, 1 of 1, and the run log has
#     no line for it.
# The run-log lines come from annotsv_status_lines in the module, which
# workflows/sv.nf logs the same way.
. "$(dirname "$0")/lib.sh"
# shellcheck source=../fixtures/annotsv/class45.sh
. "${REPO}/tests/fixtures/annotsv/class45.sh"

A="${CASE_TMP}/annotsv_annotations"
D="${CASE_TMP}/calls"
rm -rf "$A" "$D"
class45_bundle "$A"
mkdir -p "$D"
DEL2=$'chr20\t2000001\tDEL2\tN\t<DEL>\t500\tPASS\tSVTYPE=DEL;END=2450000;SVLEN=-449999\tGT\t0/1\n'
INS=$'chr20\t30000000\tINS1\tN\t<INS>\t500\tPASS\tSVTYPE=INS;END=30000000;SVLEN=300\tGT\t0/1\n'
_class45_vcf UNRANKED "$INS" > "${D}/unranked.vcf"
_class45_vcf MIXED "${DEL2}${INS}" > "${D}/mixed.vcf"
_class45_vcf ALLCLASS "$DEL2" > "${D}/allclass.vcf"
# shellcheck disable=SC2016  # $f expands inside the container
docker run --rm --network none --user "$(id -u):$(id -g)" -v "${D}:/d" "$BCFTOOLS_IMAGE" bash -euo pipefail -c '
  for f in /d/unranked.vcf /d/mixed.vcf /d/allclass.vcf; do bcftools view -Oz -o "$f.gz" "$f"; done'
check "the three call sets are bgzipped" test -s "${D}/allclass.vcf.gz"

NP="${CASE_TMP}/project"
OUT="${CASE_TMP}/out"
rm -rf "$NP" "$OUT"
mkdir -p "$NP"
cp -R "${REPO}/bin" "${NP}/bin"
cat > "${NP}/nextflow.config" <<CFG
params.outdir = '${OUT}'
params.publish_dir_mode = 'copy'
docker.enabled = true
docker.runOptions = '--user $(id -u):$(id -g) --network none'
// AnnotSV sorts its annotation files into their folder on its first run.
process { withName: 'ANNOTSV' { maxForks = 1 } }
CFG
cat > "${NP}/main.nf" <<NF
include { ANNOTSV; annotsv_status_lines } from '${REPO}/modules/local/annotsv/main'

workflow {
    ANNOTSV(channel.of(
            [[id: 'UNRANKED', sex: 'female'], file('${D}/unranked.vcf.gz'), [], [], []],
            [[id: 'MIXED', sex: 'female'], file('${D}/mixed.vcf.gz'), [], [], []],
            [[id: 'ALLCLASS', sex: 'female'], file('${D}/allclass.vcf.gz'), [], [], []]),
        file('${A}'),
        file('${REPO}/assets/par_grch38.bed'), file('${REPO}/assets/sv_rule_regions.tsv'),
        file('${REPO}/bin/annotsv-deletions.tcl'))
    ANNOTSV.out.status.subscribe { meta, f -> annotsv_status_lines(meta, f).each { line -> log.warn line } }
}
NF
LOG="${CASE_TMP}/nextflow.log"
echo "+ nextflow run (ANNOTSV)"
(cd "$CASE_TMP" && nextflow run "${NP}/main.nf" -ansi-log false \
  -c "${REPO}/conf/containers.config" -work-dir "${CASE_TMP}/work") > "$LOG" 2>&1
rc=$?
check_eq "nextflow run exits 0" "$rc" 0
[ "$rc" = 0 ] || grep -E 'ERROR|Error executing process|Command error' -A 8 "$LOG" | head -40
RUN_LOG=$(cat "$LOG")

# status <id>: "<status> <input_svs> <classified_svs>" from the published status file
status() {
  awk -F'\t' 'NR == 2 { print $1, $2, $5 }' "${OUT}/$1/annotsv/$1_annotsv_status.tsv" 2>/dev/null
}
checked() { echo "${OUT}/$1/annotsv/$1_sv_class4_5_checked.tsv"; }
for id in UNRANKED MIXED ALLCLASS; do
  echo "${id} status: $(sed -n 2p "${OUT}/${id}/annotsv/${id}_annotsv_status.tsv" 2>/dev/null)"
done

check_eq "UNRANKED: unavailable, 1 SV, none classified" "$(status UNRANKED)" "unavailable 1 0"
check_eq "UNRANKED: the checked table is empty" "$(wc -c < "$(checked UNRANKED)" 2>/dev/null | tr -d ' ')" 0
check "UNRANKED: the run log says AnnotSV produced no classification" \
  has "AnnotSV produced no classification of 1 SVs of a sample" "$RUN_LOG"
check "UNRANKED: the run log says the screen is unavailable, not 0" \
  has "shows the class 4-5 screen as unavailable, not as 0 SVs" "$RUN_LOG"

check_eq "MIXED: classified, 1 of 2 SVs with a class" "$(status MIXED)" "classified 2 1"
check "MIXED: the checked table holds DEL2" grep -q DEL2 "$(checked MIXED)"
check "MIXED: the run log says the other SV has no class" \
  has "AnnotSV gave a class to 1 of 2 SVs of a sample; the other 1 have no class \\([01] annotated without a class, [01] unannotated\\) and are not in the class 4-5 count" "$RUN_LOG"

check_eq "control ALLCLASS: classified, 1 of 1" "$(status ALLCLASS)" "classified 1 1"
check_eq "control ALLCLASS: the run log has one line per other sample, none for it" \
  "$(grep -cE 'AnnotSV (produced no classification|gave a class to)' <<< "$RUN_LOG")" 2
check "no AnnotSV run-log line names a sample" lacks "AnnotSV (produced no classification|gave a class to).*(UNRANKED|MIXED|ALLCLASS)|(UNRANKED|MIXED|ALLCLASS).*AnnotSV (produced no classification|gave a class to)" "$RUN_LOG"
check "no task warning names the input file" lacks "SVs in [A-Z]+_annotsv_input.vcf" "$(cat "${CASE_TMP}"/work/*/*/.command.err 2>/dev/null)"
finish
