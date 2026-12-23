#!/usr/bin/env bash
# Two parts of a run move files to previous/, and each has its own function for it:
# - a file OwnGenome is not known to have made goes to previous/<time>/ (run-all.sh, step 04b);
# - the fuller files of a step that runs without the BAM go to previous/ in that step's folder (lib/kept-result.sh).
# The scripts source both files, so a name defined twice would leave one of the two without its function. One sample goes
# through both here.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/keep-files.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/keep-files.sh"

# Without a BAM this nextflow also writes step 12's haplogroup, as the real one does from the VCF.
mkdir -p "${CASE_WORK}/mito"
NEXTFLOW_KEEP_FILES=$(command -v nextflow); export NEXTFLOW_KEEP_FILES
cat > "${CASE_WORK}/mito/nextflow" <<'NF'
#!/usr/bin/env bash
set -euo pipefail
"$NEXTFLOW_KEEP_FILES" "$@"
[[ " $* " == *" run "* ]] || exit 0
M="${GENOME_DIR}/b1/mito"
[ -e "${GENOME_DIR}/b1/aligned/b1_sorted.bam" ] || { mkdir -p "$M"; echo 'from the VCF' > "${M}/b1_haplogroup.txt"; }
NF
chmod +x "${CASE_WORK}/mito/nextflow"
export PATH="${CASE_WORK}/mito:${PATH}" TOOLS=mito_haplogroup

# The user's own VCF, moved because INPUT=bam makes a new one.
sample b1 bam bai vcf tbi
run_expect 0 own-file env INPUT=bam "${SCRIPTS}/run-all.sh" b1 male
moved own-file "$V" 'lab VCF' 1
OWN=$(aside "$V")
[[ "$OWN" == "${S1}"/vcf/previous/*/b1.vcf.gz ]] || fail "own-file: the VCF is in ${OWN}"

# The BAM goes. Step 12's files that were made with the reads are fuller than those of the next run.
M="${S1}/mito"
mkdir -p "$M" "${CASE_WORK}/bam"
echo 'from the reads' > "${M}/b1_haplogroup.txt"; echo 'not contaminated' > "${M}/b1_haplocheck.txt"
mv "$B" "${B}.bai" "${CASE_WORK}/bam/"
run_expect 0 no-bam "${SCRIPTS}/run-all.sh" b1 male
holds "${M}/previous/b1_haplogroup.txt" 'from the reads' || fail "no-bam: the haplogroup made with the reads is not in mito/previous/"
holds "${M}/previous/b1_haplocheck.txt" 'not contaminated' || fail "no-bam: the haplocheck table is not in mito/previous/"
[ ! -e "${M}/b1_haplocheck.txt" ] || fail "no-bam: the old haplocheck table is beside the new haplogroup"
holds "${M}/b1_haplogroup.txt" 'from the VCF' || fail "no-bam: step 12 has no new haplogroup"
output_has no-bam "^  step 12: the files of the earlier run are in ${M}/previous/\$"
[ "$(aside "$V")" = "$OWN" ] || fail "no-bam: the user's VCF in previous/ moved again"
holds "$OWN" 'lab VCF' || fail "no-bam: the user's VCF in previous/ changed"

# Step 04b sources both files too: a GRIDSS VCF with no record moves to previous/<time>/.
mv "${CASE_WORK}/bam/"* "${S1}/aligned/"
R="${S1}/sv_gridss/b1_gridss.vcf.gz"
mkdir -p "${R%/*}"; echo 'lab GRIDSS' > "$R"
for x in amb ann bwt pac sa; do : > "${G}/reference/GRCh38_no_alt_analysis_set.fasta.${x}"; done
run_expect 0 gridss "${SCRIPTS}/04b-gridss.sh" b1
[ ! -e "$R" ] || fail "gridss: a VCF with no record is still in place"
holds "$(aside "$R")" 'lab GRIDSS' || fail "gridss: the VCF is not in sv_gridss/previous/<time>/"

# Without a folder name nothing is moved: "/<file>" would be the root of the disk. mv and ln only write down their
# arguments here. With a folder both are called, so the check can fail.
echo own > "${CASE_WORK}/own.vcf.gz"; ln -sf own.vcf.gz "${CASE_WORK}/link.vcf.gz"
move() {  # move DIR FILE: the exit code of move_into, then what it called
  # shellcheck disable=SC2016  # expanded by the inner bash
  bash -c '. "$3"; mv() { echo "mv $*"; }; ln() { echo "ln $*"; return 1; }
    move_into "$1" "$2" && echo 0 || echo 1' _ "$1" "$2" "${SCRIPTS}/lib/common.sh" 2>&1
}
for f in own.vcf.gz link.vcf.gz; do
  out=$(move /x "${CASE_WORK}/${f}")
  grep -qE "^(mv|ln) .* /x/${f}\$" <<< "$out" || fail "move_into did not move ${f} into /x: ${out}"
  out=$(move "" "${CASE_WORK}/${f}")
  if grep -qE '^(mv|ln) ' <<< "$out" || [ "$(tail -1 <<< "$out")" != 1 ]; then fail "move_into without a folder: ${out}"; fi
done
echo "The user's own file and the fuller step files each went to their own previous/."
