#!/usr/bin/env bash
# generate-report.sh reuses ${SAMPLE}/summary.json only while the content of
# everything a collect reads is the content it was collected from (report_key
# in scripts/lib/cache.sh, recorded by step 24 in logs/summary.key;
# docs/design/cache-keys.md). Each case starts from the summary step 24 just
# wrote, as in a run-all.sh run:
#   1. nothing changed: the summary is reused;
#   2. no byte changed, but every file of the sample folder and
#      assets/caveats.tsv has a new time: the summary is reused;
#   3. only assets/caveats.tsv changed, its time kept: collected again;
#   4. a section's source changed, its time kept: collected again;
#   5. a file added to the sample folder: collected again;
#   6. a source summary.json lists is gone: collected again, and it says so;
#      it never counts as current;
#   7. an entry that cannot be digested (a dangling link) beside the listed
#      sources: step 24 records no key, and a source changed after it, its
#      time kept, is collected again: a partial list never makes a key.
# With the modification-time check this replaced, 2 collects again (a time
# alone), and 3 and 4 reuse the old summary (the times say nothing changed).
# The report renderer (og report render) runs with the host's bin/og, on the
# host side of the call's mounts, so it is the real code. The Guard
# fake-docker job builds og into bin/.og.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
S="${GENOME_DIR}/sample1"
mkdir -p "${S}/clinvar"
REV='criteria_provided,_multiple_submitters,_no_conflicts'
HITS="${S}/clinvar/sample1_clinvar_hits.vcf"
printf '%s\n' '##fileformat=VCFv4.2' \
  "$(printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1')" \
  "$(printf 'chr1\t1000\t.\tA\tG\t.\tPASS\tCLNSIG=Pathogenic;CLNREVSTAT=%s;GENEINFO=GENEA:1\tGT\t0/1' "$REV")" \
  "$(printf 'chr2\t2000\t.\tC\tT\t.\tPASS\tCLNSIG=Likely_pathogenic;CLNREVSTAT=%s;GENEINFO=GENEB:2\tGT\t0/1' "$REV")" \
  > "$HITS"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${*:2}" in
  "/pgp-bin/og "*)
    # The real tool, on the host paths of every /... argument.
    shift
    mapped=()
    for a in "$@"; do
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("$h"); else mapped+=("$a"); fi
    done
    exec "${mapped[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"

# assets/caveats.tsv as the checkout has it, or one made for this case (the
# caveat table lands with the caveat work); put back as it was on exit.
CAV="${REPO_ROOT}/assets/caveats.tsv"
if [ -e "$CAV" ]; then cp -p "$CAV" "${CASE_WORK}/caveats.saved"; else printf 'kind\tnote\n' > "$CAV"; fi
cp -p "$CAV" "${CASE_WORK}/caveats.case"
restore() { if [ -e "${CASE_WORK}/caveats.saved" ]; then cp -p "${CASE_WORK}/caveats.saved" "$CAV"; else rm -f "$CAV"; fi; }
trap restore EXIT

# fresh NAME: step 24 collects the summary and records its key, as run-all.sh
# runs it just before generate-report.sh; then a second passes, so any time
# set after it is newer.
fresh() {
  run_expect 0 "step24-$1" "${SCRIPTS}/24-html-report.sh" sample1
  [ -s "${S}/logs/summary.key" ] || fail "step 24 recorded no key for summary.json (logs/summary.key)"
  /bin/sleep 1
}
reused() { grep -q '^Rendering from summary.json' "${CASE_WORK}/$1.out"; }
# rewrite FILE TEXT: FILE's bytes become TEXT, in place (same inode, its
# folder untouched), and its time stays what it was.
rewrite() {
  touch -r "$1" "${CASE_WORK}/time.ref"
  printf '%s' "$2" > "$1"
  touch -r "${CASE_WORK}/time.ref" "$1"
}

# 1. nothing changed
fresh unchanged
run_expect 0 unchanged "${SCRIPTS}/generate-report.sh" sample1
reused unchanged || fail "generate-report.sh collected the summary again, but nothing changed after step 24 wrote it"

# 2. every time new, no byte changed
fresh touched
find "$S" -type f ! -name summary.json ! -path "${S}/logs/*" -exec touch {} +
touch "$CAV" "${REPO_ROOT}/assets"
run_expect 0 touched "${SCRIPTS}/generate-report.sh" sample1
reused touched || fail "generate-report.sh collected the summary again for new times alone; no byte changed"

# 3. only assets/caveats.tsv, its time kept
fresh caveats
rewrite "$CAV" "$(cat "$CAV")"$'\nfake-docker\tone more row\n'
run_expect 0 caveats "${SCRIPTS}/generate-report.sh" sample1
cp -p "${CASE_WORK}/caveats.case" "$CAV"
! reused caveats || fail "generate-report.sh reused the summary, but assets/caveats.tsv changed after it was collected"

# 4. a section's source, its time kept
fresh source
grep -q '"source": "clinvar/sample1_clinvar_hits.vcf"' "${S}/summary.json" \
  || fail "summary.json does not list the ClinVar hits as a source: $(grep -m3 '"source"' "${S}/summary.json")"
rewrite "$HITS" "$(sed 's/CLNSIG=Likely_pathogenic/CLNSIG=Pathogenic/' "$HITS")"$'\n'
run_expect 0 source "${SCRIPTS}/generate-report.sh" sample1
! reused source || fail "generate-report.sh reused the summary, but the ClinVar hits changed after it was collected"

# 5. a file added
fresh added
: > "${S}/clinvar/sample1_extra.txt"
run_expect 0 added "${SCRIPTS}/generate-report.sh" sample1
rm -f "${S}/clinvar/sample1_extra.txt"
! reused added || fail "generate-report.sh reused the summary, but a file was added to the sample folder after it was collected"

# 6. a listed source gone
fresh gone
mv "$HITS" "${CASE_WORK}/hits.away"
run_expect 0 gone "${SCRIPTS}/generate-report.sh" sample1
mv "${CASE_WORK}/hits.away" "$HITS"
! reused gone || fail "generate-report.sh reused the summary, but clinvar/sample1_clinvar_hits.vcf, a source it lists, is gone"
output_has gone 'summary\.json reads clinvar/sample1_clinvar_hits\.vcf, which is gone: collecting the summary again'

# 7. a dangling link in the sample folder
ln -s "${CASE_WORK}/nowhere" "${S}/clinvar/0-dangling"
run_expect 0 step24-dangling "${SCRIPTS}/24-html-report.sh" sample1
[ ! -e "${S}/logs/summary.key" ] || fail "step 24 recorded a key while a file of the sample folder could not be digested: $(cat "${S}/logs/summary.key")"
run_expect 0 dangling "${SCRIPTS}/generate-report.sh" sample1
! reused dangling || fail "generate-report.sh reused the summary, but a file of the sample folder could not be digested"
rewrite "$HITS" "$(sed 's/CLNSIG=Pathogenic/CLNSIG=Likely_pathogenic/' "$HITS")"$'\n'
run_expect 0 dangling-source "${SCRIPTS}/generate-report.sh" sample1
! reused dangling-source || fail "generate-report.sh reused the summary, but the ClinVar hits changed beside an entry it could not digest"
rm -f "${S}/clinvar/0-dangling"

echo "summary.json is reused when nothing changed and when only times did, and collected again when assets/caveats.tsv, a source's bytes or the file list changed, or a listed source is gone, and never keyed on a partial file list."
