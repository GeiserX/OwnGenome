#!/usr/bin/env bash
# Steps 06, 12, 17, 31 and 41 start from the VCF and take the reads as an
# extra. Nextflow writes over what they published before, so a run after the
# BAM is gone would replace the fuller results with poorer ones. run-all.sh
# moves the fuller files to previous/ in the step's folder first:
# - with the BAM nothing is moved;
# - without it the old files are in previous/, byte for byte, also after a
#   second and a third run without the BAM, also when Nextflow published them
#   by hard or symbolic link and its work folder is gone, and the run names
#   the steps and the folders;
# - step 12 does not keep its old haplocheck table beside a new haplogroup;
# - a new BAM and its loss replace the files in previous/ with the newer full
#   ones;
# - a step that writes nothing gets its files back;
# - step 42 needs the gVCF, which a run without the BAM does not read: it is
#   skipped, and its files stay where they are;
# - when neither the files nor the last run tell, the files move only while
#   previous/ has none, and the run says that it moved them without knowing.
# A fake nextflow publishes the files of these processes: with the reads or
# without them, as the samplesheet has a BAM or not. Their names come from
# assets/output_contract.tsv.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
S="${G}/sample1"
seed_reference "$G"
seed_clinvar "$G"
seed_sample "$G" sample1
printf 'placeholder\n' > "${S}/vcf/sample1.g.vcf.gz"
printf 'placeholder\n' > "${S}/vcf/sample1.g.vcf.gz.tbi"
printf 'placeholder\n' > "${S}/vcf/sample1.g.vcf.gz.pair.tsv"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
mkdir -p "${G}/pcgr_data/${PCGR_DATA_BUNDLE}/data"
for v in "$VEP_CACHE_RELEASE" "$PCGR_VEP_CACHE_RELEASE"; do
  mkdir -p "${G}/vep_cache/homo_sapiens/${v}_GRCh38"
  printf 'placeholder\n' > "${G}/vep_cache/homo_sapiens/${v}_GRCh38/info.txt"
done
printf 'placeholder\n' > "${G}/pcgr_data/${PCGR_DATA_BUNDLE}/data/README"
use_output_hook

STEPS=(06 12 17 31 41)
export TOOLS=clinvar,vep,slivar,cpsr,traits,bloodtype,mito_haplogroup,mosdepth
export CONTRACT="${REPO_ROOT}/assets/output_contract.tsv" PUBLISH=ln SILENT=""
FAKE_NF=$(command -v nextflow)
export FAKE_NF
mkdir -p "${CASE_WORK}/bin"
cat > "${CASE_WORK}/bin/nextflow" <<'NF'
#!/usr/bin/env bash
# publish STEP PROCESS TEXT: the files of that process, with TEXT in them.
set -euo pipefail
[[ " $* " == *" run "* ]] || exec "$FAKE_NF" "$@"
S="${GENOME_DIR}/sample1"
publish() {
  local f w
  [[ " ${SILENT} " != *" $1 "* ]] || return 0
  while IFS= read -r f; do
    f="${S}/${f}"; w="${S}/nextflow/work/$RANDOM$RANDOM"
    mkdir -p "${f%/*}" "$w"
    printf "$3" > "${w}/${f##*/}"
    rm -f "$f"
    case "$PUBLISH" in ln) ln "${w}/${f##*/}" "$f" ;; symlink) ln -s "${w}/${f##*/}" "$f" ;; esac
  done < <(awk -F'\t' -v s="$1" -v p="$2" '$1 == "file" && $3 == s && $4 == p && $2 !~ /[*]/ && $5 != "internal" {
    f = substr($2, 10); gsub(/[{]sample[}]/, "sample1", f); print f }' "$CONTRACT")
}
sheet=$(sed 's/.* --input \([^ ]*\) .*/\1/' <<< " $* ")
if awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["bam"] != "" { f = 1 } END { exit !f }' "$sheet"; then
  r="run ${RUN_NO}"
  publish 06 CLINVAR_CDNA_CHECK "h\nchr1\t1\tA\tC\t9\t0\t9\t0\tok\t${r}\t\n"
  publish 17 CLINVAR_CDNA_CHECK "h\nchr1\t1\tA\tC\t9\t0\t9\t0\tok\t${r}\t\n"
  publish 31 COMPHET_PHASE "h\nG\tchr1\t1\tA\tC\t9\tA\tC\t8\ttrans\t0\t12\t${r}\n"
  publish 12 MITO_EXTRACT_CHRM ">sample1_chrM\nN${r}\n"
  publish 12 MITO_HAPLOGROUP "haplogroup of Mutect2 ${r}\n"
  publish 12 HAPLOCHECK "not contaminated ${r}\n"
  publish 41 BLOODTYPE "blood ${r}\n"
  publish 41 BLOODTYPE_DEPTH "depth ${r}\n"
  publish 42 TRAITS "phased from the reads ${r}\n"
else
  publish 06 CLINVAR_CDNA_CHECK "h\nchr1\t1\tA\tC\t\t\t\t\tnot_checked\tno BAM\t\n"
  publish 17 CLINVAR_CDNA_CHECK "h\nchr1\t1\tA\tC\t\t\t\t\tnot_checked\tno BAM\t\n"
  publish 31 COMPHET_PHASE "h\nG\tchr1\t1\tA\tC\t9\tA\tC\t8\tunknown\t.\t.\tno BAM\n"
  publish 12 MITO_EXTRACT_CHRM ">sample1_chrM_reference_filled\nA\n"
  publish 12 MITO_HAPLOGROUP "haplogroup of DeepVariant\n"
  publish 41 BLOODTYPE "blood without depth\n"
  [[ ",$*," != *",traits,"* ]] || publish 42 TRAITS "no phasing ran (no BAM, or phasing failed)\n"
fi
# main.nf writes this as a run ends: the next one then looks for its input again.
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nMITO_HAPLOGROUP\t1\t0\t0\t0\t0\n' > "${S}/nextflow/process_status.tsv"
exec "$FAKE_NF" "$@"
NF
chmod +x "${CASE_WORK}/bin/nextflow"
export PATH="${CASE_WORK}/bin:${PATH}" RUN_NO=0

FOLDERS=(clinvar mito cpsr slivar bloodtype)
# sums DIR: the files of the five steps in DIR of each step's folder, by content.
sums() {
  local d
  for d in "${FOLDERS[@]}"; do
    [ ! -d "${S}/${d}/${1}" ] || (cd "${S}/${d}/${1}" && find . -maxdepth 1 -name 'sample1*' \( -type f -o -type l \) -exec sha256sum {} + | sed "s#\./#${d}/#")
  done | LC_ALL=C sort -k 2
}
same() { diff "$2" "$3" > "${CASE_WORK}/diff" || fail "$1: $(cat "${CASE_WORK}/diff")"; }
# run NAME: the next run of run-all.sh. The work folder goes afterwards, unless
# the published files are links to it that a later run still reads.
run() {
  RUN_NO=$((RUN_NO + 1))
  run_expect 0 "$1" "${SCRIPTS}/run-all.sh" sample1 male
  [ "$PUBLISH" = symlink ] || rm -rf "${S}/nextflow/work"
}
bam_goes() { mv "${S}/aligned" "${CASE_WORK}/aligned"; }
bam_comes() { mv "${CASE_WORK}/aligned" "${S}/aligned"; }

for PUBLISH in ln symlink; do
  rm -rf "${S}/logs" "${S}/nextflow"
  for d in "${FOLDERS[@]}" traits; do rm -rf "${S:?}/${d}"; done
  n=$PUBLISH
  run "${n}-bam"
  sums . > "${CASE_WORK}/full"
  [ "$(wc -l < "${CASE_WORK}/full")" -ge 10 ] || fail "the fake pipeline wrote only: $(cat "${CASE_WORK}/full")"
  [ -z "$(sums previous)" ] || fail "${n}: files were moved in a run with the BAM"
  output_lacks "${n}-bam" 'run without the reads|/previous/'

  bam_goes
  for i in 1 2 3; do
    run "${n}-gone-${i}"
    sums previous > "${CASE_WORK}/previous"
    output_lacks "${n}-gone-${i}" 'without knowing if'
    same "${n}-gone-${i}: previous/ does not hold the results made with the reads" "${CASE_WORK}/full" "${CASE_WORK}/previous"
    output_has "${n}-gone-${i}" '^NOTE: run without the reads, so their results hold less than those of a run with the BAM: '
    for s in "${STEPS[@]}"; do
      output_has "${n}-gone-${i}" "^NOTE: run without the reads.*[ :]${s}[ .]"
      output_has "${n}-gone-${i}" "^  step ${s}: the files of the earlier run are in ${S}/[a-z]*/previous/\$"
    done
  done
  for f in "${S}"/mito/*haplocheck*; do [ ! -e "$f" ] || fail "${n}: ${f##*/} of the old haplogroup is beside the new one"; done
  [ -s "${S}/mito/sample1_haplogroup.txt" ] || fail "${n}: step 12 has no new haplogroup"

  output_has "${n}-gone-1" '42 Traits panel .*skipped .*gVCF'
  for f in "${S}"/traits/sample1*; do grep -q 'phased from the reads' "$f" || fail "${n}: step 42's ${f##*/} is not the one made with the reads"; done
  [ ! -e "${S}/traits/previous" ] || fail "${n}: step 42 was skipped, and its files were moved"

  # The BAM comes back and goes again: the newer full files are kept.
  bam_comes
  run "${n}-back"
  output_lacks "${n}-back" 'run without the reads'
  sums . > "${CASE_WORK}/newer"
  bam_goes
  run "${n}-gone-again"
  sums previous > "${CASE_WORK}/previous"
  same "${n}-gone-again" "${CASE_WORK}/newer" "${CASE_WORK}/previous"
  rm -rf "${S}/nextflow/work"
  sums previous > "${CASE_WORK}/previous"
  same "${n}: previous/ needs the work folder" "${CASE_WORK}/newer" "${CASE_WORK}/previous"
  bam_comes
done

# A step that writes nothing gets its files back.
PUBLISH="ln"
run bam-2
sums . > "${CASE_WORK}/full"
bam_goes
SILENT="06 12 17 31 41"
run silent
sums . > "${CASE_WORK}/after"
same "silent: a step that wrote nothing lost its files" "${CASE_WORK}/full" "${CASE_WORK}/after"
output_has silent '^NOTE: step 12 wrote nothing, so its files of the earlier run are back in place\.$'
SILENT=""

# Nothing tells how a table was made: no row, and no record of the last run.
bam_comes
run bam-3
bam_goes
T31=$(awk -F'\t' '$3 == "31" && $4 == "COMPHET_PHASE" { sub(/[{]sample[}]/, "sample1", $2); gsub(/[{]sample[}]/, "sample1", $2); print $2 }' "$CONTRACT")
T31="${G}/${T31}"
rm -rf "${S}/slivar/previous" "${S}/logs/run_status.tsv"
printf 'first\n' > "$T31"
run unknown-1
grep -qx first "${S}/slivar/previous/${T31##*/}" || fail "unknown-1: the table is not in previous/"
output_has unknown-1 '^  moved there in this run without knowing if they were made with the reads, .*: step 31$'
rm -f "${S}/logs/run_status.tsv"
printf 'second\n' > "$T31"
run unknown-2
grep -qx first "${S}/slivar/previous/${T31##*/}" || fail "unknown-2: a table nobody can judge replaced the one in previous/"
output_lacks unknown-2 'without knowing if'

echo "Without the BAM, the fuller results of five steps are in previous/, unchanged by later runs."
