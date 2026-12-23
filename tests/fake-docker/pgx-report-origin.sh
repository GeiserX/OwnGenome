#!/usr/bin/env bash
# A PharmCAT report step 07 wrote to vcf/ stands only for the calls it was made
# from. Step 07 writes those calls down (vcf/<sample>.pharmcat_run.tsv), and
# step 27 leaves the report out when the VCF beside it is another one, whatever
# the file times say (mv keeps an old time).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook
cat > "${CASE_WORK}/origin-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
opt() { local n=$1; shift; while [ $# -gt 1 ]; do if [ "$1" = "$n" ]; then printf '%s' "$2"; return; fi; shift; done; }
case "${*:2}" in
  *pharmcat.jar*)
    printf '{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"variants":[{"chromosome":"chr10","position":94761900,"call":"C/T"}]}}}\n' \
      > "$(host_path /data/sample1.report.json)"; exit 0 ;;
  "/pgp-bin/og pgx origin "*)
    p=$(opt --pipeline "$@")
    exec "${OG:-${REPO_ROOT}/bin/og}" pgx origin --dir "$(host_path "$(opt --dir "$@")")" --sample "$(opt --sample "$@")" \
      --report "$(host_path "$(opt --report "$@")")" --pipeline "$([ -z "$p" ] || host_path "$p")" ;;
  "/pgp-bin/og pgx cpic-report "*)
    mkdir -p "${GENOME_DIR}/sample1/cpic"; printf 'Gene\tDiplotype\n%s\t*1\n' "$(opt --report "$@")" > "${GENOME_DIR}/sample1/cpic/sample1_phenotypes.tsv" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/origin-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/origin-hook"

V="${G}/sample1/vcf"
PHENO="${G}/sample1/cpic/sample1_phenotypes.tsv"
OTHER='made from other calls than the VCF there now'
swap() { cp "${CASE_WORK}/${1}" "${V}/new"; touch -t 202001010000 "${V}/new"; mv -f "${V}/new" "${V}/sample1.vcf.gz"; }
cp "${V}/sample1.vcf.gz" "${CASE_WORK}/A"
{ cat "${CASE_WORK}/A"; printf 'B'; } > "${CASE_WORK}/B"

run_expect 0 step07 "${SCRIPTS}/07-pharmacogenomics.sh" sample1
[ "$(cut -f1,2 "${V}/sample1.pharmcat_run.tsv" 2>/dev/null | tr '\t\n' ' ;')" = "vcf sample1.vcf.gz;report sample1.report.json;" ] \
  || fail "step 07 did not write down its calls: $(cat "${V}/sample1.pharmcat_run.tsv" 2>/dev/null)"
run_expect 0 same "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has same 'Input: .*vcf/sample1\.report\.json$'
output_lacks same 'NOTE: .*vcf/sample1\.report\.json'

mkdir -p "${PHENO%/*}"; echo earlier > "$PHENO"
swap B
run_expect 1 other "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has other "ERROR: The PharmCAT report in vcf/ was ${OTHER}\. Run steps 07 and 27 again\."
[ ! -e "$PHENO" ] || fail "step 27 left the other calls' table in place"

# The pipeline's own report is used instead, although it is older.
mkdir -p "${G}/sample1/pharmcat"
printf '{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"variants":[{"chromosome":"chr10","position":94761900,"call":"C/C"}]}}}\n' > "${G}/sample1/pharmcat/sample1.report.json"
touch -t 202101010000 "${G}/sample1/pharmcat/sample1.report.json"
run_expect 0 pipeline "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has pipeline 'Input: .*pharmcat/sample1\.report\.json$'
output_has pipeline "NOTE: .*vcf/sample1\.report\.json was ${OTHER}, and is left out"

# Step 27 writes down which report its table is from: the summary shows a table beside a report that is left out only then.
[ "$(cut -f2,4,5 "${G}/sample1/cpic/sample1_cpic.run" 2>/dev/null)" = "$(bash -c '. "$1"; shift; input_stamp "$@"' - "${SCRIPTS}/lib/common.sh" "${G}/sample1/pharmcat/sample1.report.json" "$PHENO" | cut -f2,4,5)" ] \
  || fail "step 27 did not write down its report: $(cat "${G}/sample1/cpic/sample1_cpic.run" 2>/dev/null)"

# Without a record the two reports' genotypes decide, also when the pipeline's report has its other name.
swap A
mv "${V}/sample1.pharmcat_run.tsv" "${CASE_WORK}/record"
run_expect 0 compared "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has compared 'Input: .*pharmcat/sample1\.report\.json$'
mv "${G}/sample1/pharmcat/sample1.report.json" "${G}/sample1/pharmcat/sample1_pharmcat.json"
run_expect 0 compared-alias "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has compared-alias 'Input: .*pharmcat/sample1_pharmcat\.json$'
rm -r "${G}/sample1/pharmcat"
run_expect 0 unknown "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has unknown 'NOTE: origin not recorded'
output_has unknown 'Input: .*vcf/sample1\.report\.json$'

# The first calls again, with the record: nothing to say.
mv "${CASE_WORK}/record" "${V}/sample1.pharmcat_run.tsv"
run_expect 0 again "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_lacks again 'origin not recorded|left out'

echo "PASS: step 27 reads only a PharmCAT report made from the calls in vcf/"
