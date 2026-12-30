#!/usr/bin/env bash
# run-all.sh on a sample whose earlier summary.json, reports and OwnHealth file
# hold a file path and the sample name of a relative: the next run writes each
# of these files again, and none of them holds the path or the name after it.
# The new run skips a step for data that is not at that path and a family step
# that waits for that relative, so its own run_status.tsv holds both words.
# og report render, og facts and og family run for real (bin/og, the host
# build), through a hook on the fake docker.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR S="${GENOME_DIR}/sample1"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
# og facts takes only GRCh38's own sequences, and the placeholder is not one: it reads a chr1 of 60 N here, with
# that sequence's refget identifier in a copy of assets/.
N60=SQ.XtzApmca57zGT8BQTEr6VU-81A9leW_6
cp -R "${REPO_ROOT}/assets" "${CASE_WORK}/assets"
printf '>chr1\n%060d\n' 0 | sed '2s/0/N/g' > "${CASE_WORK}/chr1.fa"
printf 'chr1\t60\t6\t60\t61\n' > "${CASE_WORK}/chr1.fa.fai"
awk -F '\t' -v OFS='\t' -v id="$N60" '$1 == "chr1" { $3 = 60; $4 = $6 = $7 = id } { print }' \
  "${REPO_ROOT}/assets/ownhealth/grch38_refget.tsv" > "${CASE_WORK}/assets/ownhealth/grch38_refget.tsv"
"${REPO_ROOT}/bin/og" version > /dev/null || fail "bin/og does not run: build og first (scripts/setup.sh --og)"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${*:2}" in
  "cat /usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json") echo '[{"LocusId": "HTT"}]'; exit 0 ;;
  "/pgp-bin/og family"* | "/pgp-bin/og report render"* | "/pgp-bin/og facts"*)
    # The real og, on the host paths of every /... argument.
    shift
    mapped=() last=""
    for a in "$@"; do
      case "$2 ${last}" in
        "facts --reference") a="${CASE_WORK}/chr1.fa" ;;
        "facts --assets") a="${CASE_WORK}/assets" ;;
      esac
      last=$a
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("$h"); else mapped+=("$a"); fi
    done
    exec "${mapped[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

SHOWN=(summary.json sample1_report.html sample1_report.txt sample1_search_index.json sample1_charts.json facts/sample1_genome_facts.json)
FOLDER=/srv/planted-folder RELATIVE=Planted-Aunt

# The earlier run makes every file; then the two words go into each of them.
run_expect 0 earlier "${SCRIPTS}/run-all.sh" sample1 male
for f in "${SHOWN[@]}"; do
  [ -s "${S}/${f}" ] || fail "the earlier run wrote no ${f}"
  case "$f" in
    *.json) sed "1s|{|{\"planted\": \"${FOLDER} ${RELATIVE}\", |" "${S}/${f}" > "${CASE_WORK}/planted" ;;
    *) { cat "${S}/${f}"; echo "${FOLDER} ${RELATIVE}"; } > "${CASE_WORK}/planted" ;;
  esac
  cat "${CASE_WORK}/planted" > "${S}/${f}"
  for word in "$FOLDER" "$RELATIVE"; do grep -qF "$word" "${S}/${f}" || fail "${f} does not hold ${word} before the run"; done
done

printf 'family\tsample\tsex\tfather\tmother\tpartner\nhome\tsample1\tmale\t.\t.\t%s\nhome\t%s\tfemale\t.\t.\tsample1\n' \
  "$RELATIVE" "$RELATIVE" > "${CASE_WORK}/families.tsv"
# An old result of step 26b, which the new run skips: the note beside it gives the reason.
mkdir -p "${S}/ancestry_fine"
printf 'level\tcode\tgroup\tfraction\tse\tlow\thigh\ncontinent\tEUR\tEurope\t1\t0\t1\t1\n' > "${S}/ancestry_fine/sample1_ancestry_fine.tsv"
touch -t 202001010000 "${S}/ancestry_fine/sample1_ancestry_fine.tsv"
run_expect 0 again env FAMILIES="${CASE_WORK}/families.tsv" ANCESTRY_FINE_DIR="$FOLDER" "${SCRIPTS}/run-all.sh" sample1 male
STATUS="${S}/logs/run_status.tsv"
grep -qF $'step\t26b\tskipped (data not installed: '"${FOLDER}/" "$STATUS" || fail "run_status.tsv does not keep the whole reason of step 26b: $(cat "$STATUS")"
grep -q $'^step\t39\tskipped (waiting: .*'"$RELATIVE" "$STATUS" || fail "run_status.tsv does not keep the whole reason of step 39: $(cat "$STATUS")"

for f in "${SHOWN[@]}"; do
  [ -s "${S}/${f}" ] || fail "the new run wrote no ${f}"
done
for f in summary.json sample1_report.html sample1_report.txt; do
  grep -qF 'step 26b was skipped (data not installed)' "${S}/${f}" || fail "${f} does not give the reason of step 26b in the fixed words"
done
# Every file of the sample folder, so that one this list does not name is found too. logs/ is for the user alone.
left=$(cd "$S" && grep -rlF -e "$FOLDER" -e "$RELATIVE" . | grep -v '^\./logs/' || true)
[ -z "$left" ] || fail "after the new run these files still hold the planted words: ${left}"
echo "A new run writes ${#SHOWN[@]} files again, and none holds the earlier run's path or relative; run_status.tsv keeps the whole reasons."
