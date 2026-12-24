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
#   previous/ has none, and the run says that it moved them without knowing;
# - with --outdir the files are kept in the folder Nextflow writes to, and the
#   last run of the sample's own folder proves nothing about them;
# - when the files cannot be kept, Nextflow does not start, and every file is
#   where it was. A run that was cut while it kept them, wherever that was,
#   loses none: the next run finishes it.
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
S="${GENOME_DIR}/sample1" O=$GENOME_DIR
sed 's/ --outdir[ =]/\n&/g' <<< " $* " | sed -n 's/^ --outdir[ =]\([^ ]*\) .*/\1/p' > "${CASE_WORK}/outdirs"
O=$(tail -n 1 "${CASE_WORK}/outdirs"); O="${O%/}/sample1"
publish() {
  local f w
  [[ " ${SILENT} " != *" $1 "* ]] || return 0
  while IFS= read -r f; do
    f="${O}/${f}"; w="${S}/nextflow/work/$RANDOM$RANDOM"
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
  publish 31 CODON_PHASE "h\nG\tT\tMANE\t9\tv\tg\tCGT\tp\tTGA\tp\tstop_gained\tone\tcis\t12\t0\t${r}\n"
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
  publish 31 CODON_PHASE "h\nG\tT\tMANE\t9\tv\tg\tCGT\tp\tTGA\tp\tstop_gained\t.\tunknown\t.\t.\tno BAM\n"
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
    [ ! -d "${ROOT:-$S}/${d}/${1}" ] || (cd "${ROOT:-$S}/${d}/${1}" && find . -maxdepth 1 -name 'sample1*' \( -type f -o -type l \) -exec sha256sum {} + | sed "s#\./#${d}/#")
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
# The other table of step 31: its reads would tell.
C31="${T31%/*}/sample1_same_codon.tsv"
[ -s "$C31" ] || fail "bam-3: no ${C31##*/}"
rm -f "$C31"
rm -rf "${S}/slivar/previous" "${S}/logs/run_status.tsv"
printf 'first\n' > "$T31"
run unknown-1
grep -qx first "${S}/slivar/previous/${T31##*/}" || fail "unknown-1: the table is not in previous/"
output_has unknown-1 '^  moved there in this run without knowing if they were made with the reads, .*: step 31$'
rm -f "${S}/logs/run_status.tsv" "$C31"
printf 'second\n' > "$T31"
run unknown-2
grep -qx first "${S}/slivar/previous/${T31##*/}" || fail "unknown-2: a table nobody can judge replaced the one in previous/"
output_lacks unknown-2 'without knowing if'

# Step 31 has two tables from two processes. One that was read from the BAM is
# kept, also when the other says that there was none.
bam_comes
run bam-4
bam_goes
rm -rf "${S}/slivar/previous" "${S}/logs/run_status.tsv"
printf 'h\nG\tchr1\t1\tA\tC\t9\tA\tC\t8\tunknown\t.\t.\tno BAM\n' > "$T31"
cp "$C31" "${CASE_WORK}/codons"
run codons-only
cmp -s "${CASE_WORK}/codons" "${S}/slivar/previous/${C31##*/}" || fail "codons-only: the codons read from the BAM are not in previous/"
output_lacks codons-only 'without knowing if'

# --- --outdir: the files Nextflow writes over are there, not in the sample's folder
bam_comes
for d in "${FOLDERS[@]}"; do rm -rf "${S:?}/${d}/previous"; done
sums . > "${CASE_WORK}/own"
O2="${CASE_WORK}/other"
mkdir -p "$O2"
# run_in_other NAME [OPTION...]: a run with these options, such as --outdir "$O2"
run_in_other() {
  RUN_NO=$((RUN_NO + 1))
  run_expect 0 "$1" "${SCRIPTS}/run-all.sh" sample1 male "${@:2}"
  rm -rf "${S}/nextflow/work"
}
# other_sums DIR: as sums, in $O2
other_sums() { ROOT="${O2}/sample1" sums "$1"; }
run_in_other other-bam --outdir "$O2"
other_sums . > "${CASE_WORK}/other-full"
[ "$(wc -l < "${CASE_WORK}/other-full")" -ge 10 ] || fail "nothing was published in the other folder"
! cmp -s "${CASE_WORK}/own" "${CASE_WORK}/other-full" || fail "both folders hold the same files: this case tests nothing"
grep -q '^meta.command.* --outdir ' "${S}/logs/run_status.tsv" || fail "the run did not record its --outdir: $(cat "${S}/logs/run_status.tsv")"
bam_goes
run_in_other other-gone --outdir /nowhere "--outdir=${O2}/"
other_sums previous > "${CASE_WORK}/previous"
same "other-gone: the fuller results in --outdir were written over" "${CASE_WORK}/other-full" "${CASE_WORK}/previous"
output_has other-gone "^  step 12: the files of the earlier run are in ${O2}/sample1/mito/previous/\$"
output_lacks other-gone "earlier run are in ${S}/"
sums . > "${CASE_WORK}/after"
same "other-gone: a run with --outdir changed the sample's own folder" "${CASE_WORK}/own" "${CASE_WORK}/after"
[ -z "$(sums previous)" ] || fail "other-gone: files of the sample's own folder were moved"
cp -R "${O2}/sample1" "${CASE_WORK}/made-with-reads"
# A table that nobody can judge, and a better one kept before it. The last run had the BAM and did step 31, which says
# nothing when it, or this run, published in another folder: the one kept before stays.
for last in own other; do
  dir="${O2}/sample1/slivar" to=(--outdir "$O2") command="run-all.sh sample1 male"
  [ "$last" = own ] || { dir="${S}/slivar" to=() command+=" --outdir ${O2}"; }
  mkdir -p "${dir}/previous"
  rm -f "${dir}/${C31##*/}" "${dir}/previous/${C31##*/}"
  printf 'nobody can judge\n' > "${dir}/${T31##*/}"; printf 'kept\n' > "${dir}/previous/${T31##*/}"
  printf 'step\t16\tok\nstep\t31\tok\nmeta\tcommand\t%s\n' "$command" > "${S}/logs/run_status.tsv"
  run_in_other "judge-${last}" ${to[@]+"${to[@]}"}
  grep -qx kept "${dir}/previous/${T31##*/}" || fail "judge-${last}: the last run was taken as proof for another folder"
  [ "$last" = own ] || continue
  # For the other steps this is a second run without the BAM: it leaves what is in previous/ there.
  other_sums previous | grep -v ' slivar/' > "${CASE_WORK}/previous"
  grep -v ' slivar/' "${CASE_WORK}/other-full" | diff - "${CASE_WORK}/previous" > "${CASE_WORK}/diff" || fail "a second run with --outdir changed previous/ there: $(cat "${CASE_WORK}/diff")"
done

# --- the files cannot be kept: the results of a run with the BAM, and in previous/ those of one before it
for d in "${FOLDERS[@]}"; do
  rm -rf "${S:?}/${d}"; mkdir -p "${S}/${d}/previous"
  for f in "${CASE_WORK}/made-with-reads/${d}/previous/sample1"*; do
    cp "$f" "${S}/${d}/"
    { cat "$f"; echo 'of an older run'; } > "${S}/${d}/previous/${f##*/}"
  done
done
sums . > "${CASE_WORK}/second"
sums previous > "${CASE_WORK}/first"
starts() { grep -c '^nextflow :: .* run ' "$FAKE_DOCKER_LOG" || true; }
# whole NAME: every file is where it was, and Nextflow did not start
whole() {
  [ "$(starts)" = "$before" ] || fail "$1: Nextflow started although the fuller files were not kept"
  sums . > "${CASE_WORK}/after"; same "$1: the files of the last run changed" "${CASE_WORK}/second" "${CASE_WORK}/after"
  sums previous > "${CASE_WORK}/after"; same "$1: the older backup changed" "${CASE_WORK}/first" "${CASE_WORK}/after"
}
if [ "$(id -u)" -ne 0 ]; then
  before=$(starts)
  chmod 555 "${S}/bloodtype/previous"   # the last of the five steps: the others were kept before it
  run_rc unwritable "${SCRIPTS}/run-all.sh" sample1 male
  chmod 755 "${S}/bloodtype/previous"
  [ "$RC" -ne 0 ] || fail "unwritable: the run went on"
  whole unwritable
  output_has unwritable "^ERROR: step 41: the results made with the reads could not be kept in ${S}/bloodtype/previous/"
fi
# cp, mv and rm stop the run at their Nth call on the sample's folder, as when the machine goes down: before the
# command, and for cp also when half of the file is there.
mkdir -p "${CASE_WORK}/stops"
cat > "${CASE_WORK}/stops/cut" <<'CUT'
#!/usr/bin/env bash
me=${0##*/} real="REAL_${0##*/}"
real=${!real}
if [ -s "${CASE_WORK:?}/cut-at" ] && [[ "$*" == *"${GENOME_DIR}/sample1/"* ]]; then
  read -r at how < "${CASE_WORK}/cut-at"
  if [ "$at" -eq 1 ]; then
    : > "${CASE_WORK}/cut-at"; echo "$me $*" >> "${CASE_WORK}/cut-done"
    if [ "$me" = cp ] && [ "$how" = half ]; then head -c 3 "${@:$#-1:1}" > "${@:$#:1}"; fi
    kill -9 "$PPID"; exit 1
  fi
  echo "$((at - 1)) ${how}" > "${CASE_WORK}/cut-at"
fi
exec "$real" "$@"
CUT
chmod +x "${CASE_WORK}/stops/cut"
for c in cp mv rm; do ln -s cut "${CASE_WORK}/stops/${c}"; v="REAL_${c}"; printf -v "$v" '%s' "$(command -v "$c")"; export "${v?}"; done
# keep DO: the functions of run-all.sh on the folder as it is, in a shell that a stop ends: DO is aside (what a run
# without the BAM does before Nextflow starts) or back (what it does when a step wrote nothing).
cat > "${CASE_WORK}/keep.sh" <<'KEEP'
set -euo pipefail
PGP_ROOT=$REPO_ROOT SAMPLE=sample1
. "${REPO_ROOT}/scripts/lib/kept-result.sh"
finish_kept
if [ "$1" = aside ]; then set_aside_steps "" 12 41; else for n in 12 41; do put_back "$n" || true; done; fi
KEEP
keep() { bash "${CASE_WORK}/keep.sh" "$1" > "${CASE_WORK}/keep.out" 2>&1; }
# Step 12 has a table that is there only with the reads, and step 41 a file more than without them.
two() { sums "$1" | grep -E ' (mito|bloodtype)/' || true; }
# Only their folders: every stop starts from a new copy.
cp -R "$S" "${CASE_WORK}/whole"
for f in "$S"/*; do case "${f##*/}" in mito | bloodtype) ;; *) rm -rf "${f:?}" ;; esac; done
cp -R "$S" "${CASE_WORK}/start-aside"
keep aside || fail "keep.sh: $(cat "${CASE_WORK}/keep.out")"
two previous > "${CASE_WORK}/after"
grep -E ' (mito|bloodtype)/' "${CASE_WORK}/second" | diff - "${CASE_WORK}/after" || fail "keep.sh does not do what run-all.sh does"
[ -z "$(two .)" ] || fail "keep.sh left files in place: $(two .)"
cp -R "$S" "${CASE_WORK}/start-back"
# stop START N HOW: a run that stops at its Nth call, then the next run. After it previous/ is as after a run that was
# not stopped, and nothing half done is left. False when START has fewer calls.
stop() {
  local what="stop $2 ($1, $3)" d
  rm -rf "$S"; cp -R "${CASE_WORK}/start-$1" "$S"
  : > "${CASE_WORK}/cut-done"; echo "$2 $3" > "${CASE_WORK}/cut-at"
  PATH="${CASE_WORK}/stops:${PATH}" keep "$1" || true
  rm -f "${CASE_WORK}/cut-at"
  [ -s "${CASE_WORK}/cut-done" ] || return 1
  keep aside || fail "${what}: the next run failed: $(cat "${CASE_WORK}/cut-done" "${CASE_WORK}/keep.out")"
  for d in mito bloodtype; do
    diff -r "${CASE_WORK}/start-back/${d}/previous" "${S}/${d}/previous" > "${CASE_WORK}/diff" \
      || fail "${what}: the next run did not keep the results made with the reads: $(tr '\n' ' ' < "${CASE_WORK}/cut-done") $(cat "${CASE_WORK}/diff")"
    for f in "${S}/${d}"/.kept-*; do [ ! -e "$f" ] || fail "${what}: the next run left ${f}"; done
  done
  [ ! -e "${S}/mito/sample1_haplocheck.txt" ] || fail "${what}: the old haplocheck table would stand beside a new haplogroup"
  cut=$((cut + 1))
}
cut=0
for start in aside back; do
  n=1 copies=()
  while stop "$start" "$n" whole; do
    ! grep -q '^cp ' "${CASE_WORK}/cut-done" || copies+=("$n")
    n=$((n + 1))
    [ "$n" -lt 99 ] || fail "keep.sh never ended"
  done
  for n in "${copies[@]}"; do stop "$start" "$n" half || fail "stop ${n} is not there a second time"; done
done
[ "$cut" -ge 40 ] || fail "only ${cut} stops were tried"
# run-all.sh ends what a cut run began before it plans its steps.
rm -rf "$S"; cp -R "${CASE_WORK}/whole" "$S"
echo "9 whole" > "${CASE_WORK}/cut-at"; : > "${CASE_WORK}/cut-done"
PATH="${CASE_WORK}/stops:${PATH}" keep aside || true
rm -f "${CASE_WORK}/cut-at"
[ -n "$(find "$S" -name '.kept-*')" ] || fail "this stop left nothing to finish: $(cat "${CASE_WORK}/cut-done")"
run after-a-cut-run
sums previous > "${CASE_WORK}/previous"
same after-a-cut-run "${CASE_WORK}/second" "${CASE_WORK}/previous"
[ -z "$(find "$S" -name '.kept-*')" ] || fail "after-a-cut-run: $(find "$S" -name '.kept-*') is left"

echo "Without the BAM, the fuller results of five steps are in previous/, unchanged by later runs."
