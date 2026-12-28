#!/usr/bin/env bash
# Step 29 (Mutect2 tumor-only) calls the CHIP driver genes by default, with
# the read orientation model and, when the common-sites VCF is installed, the
# contamination estimate. INTERVALS=genome calls the whole genome. A finished
# result is skipped only for the BAM, the INTERVALS value and the optional
# resources it was called with.
# Step 20 (chrM) marks possible NuMTs with NuMTFilterTool at the median
# autosomal depth it reads from step 16b's mosdepth output. The Nextflow
# MITO_VARIANTS runs the same filter on the same mosdepth files: its script
# block, run here with a fake gatk, passes the same depth (30), and 0 when the
# workflow gives it no mosdepth files. At depth 0 the filter marks nothing:
# step 20 and the module warn, and the annotation table gets the '# numt'
# line (og mito annotate --numt-default). The workflow joins MOSDEPTH's output
# in, and the module stops when mosdepth ran and the join gave it nothing
# (the stub runs in nextflow.yml go through that check).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
truncate -s 1000 "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"  # read whole for each receipt
seed_sample "$GENOME_DIR" sample1
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"
use_output_hook

# --- step 29 ---------------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 somatic "${SCRIPTS}/29-mutect2-somatic.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .*--f1r2-tar-gz /genome/sample1/somatic/sample1_f1r2\.tar\.gz .*--intervals /genome/sample1/somatic/chip_genes_grch38\.bed' \
  "step 29 did not call the CHIP genes with --f1r2-tar-gz by default"
cmp -s "${REPO_ROOT}/assets/chip_genes_grch38.bed" "${GENOME_DIR}/sample1/somatic/chip_genes_grch38.bed" \
  || fail "step 29 did not use assets/chip_genes_grch38.bed"
docker_log_has '^run image=[^ ]*gatk.* LearnReadOrientationModel -I /genome/sample1/somatic/sample1_f1r2\.tar\.gz ' "step 29 did not learn the read orientation model"
docker_log_has '^run image=[^ ]*gatk.* FilterMutectCalls .*--ob-priors /genome/sample1/somatic/sample1_read-orientation-model\.tar\.gz ' \
  "FilterMutectCalls did not get the orientation priors"
output_has somatic 'Skipped: no common-sites VCF'
# The step's own advice names the CHIP hotspot exception to its low-AF rule.
output_has somatic 'Exception: at a known CHIP hotspot \(JAK2 V617F'
if grep -q 'GetPileupSummaries' "$FAKE_DOCKER_LOG"; then fail "step 29 ran GetPileupSummaries without a common-sites VCF"; fi

# Whole genome on request, with the contamination estimate once its VCF is there.
mkdir -p "${GENOME_DIR}/somatic"
printf 'placeholder\n' > "${GENOME_DIR}/somatic/small_exac_common_3.hg38.vcf.gz"
printf 'placeholder\n' > "${GENOME_DIR}/somatic/small_exac_common_3.hg38.vcf.gz.tbi"
rm -rf "${GENOME_DIR}/sample1/somatic"
: > "$FAKE_DOCKER_LOG"
INTERVALS=genome run_expect 0 somatic-genome "${SCRIPTS}/29-mutect2-somatic.sh" sample1
if awk '/ Mutect2 / && /--intervals/ { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG"; then
  fail "INTERVALS=genome still passed --intervals"
fi
docker_log_has '^run image=[^ ]*gatk.* GetPileupSummaries .*-V /genome/somatic/small_exac_common_3\.hg38\.vcf\.gz ' "step 29 did not summarise pileups at the common sites"
docker_log_has '^run image=[^ ]*gatk.* CalculateContamination ' "step 29 did not estimate contamination"
docker_log_has '^run image=[^ ]*gatk.* FilterMutectCalls .*--contamination-table /genome/sample1/somatic/sample1_contamination\.table ' \
  "FilterMutectCalls did not get the contamination table"

# A narrow call still estimates contamination from common sites across the BAM.
rm -rf "${GENOME_DIR}/sample1/somatic"
: > "$FAKE_DOCKER_LOG"
INTERVALS=chr1:100-110 run_expect 0 somatic-narrow "${SCRIPTS}/29-mutect2-somatic.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* Mutect2 .*--intervals chr1:100-110' \
  "Mutect2 did not get the narrow call interval"
PILEUPS=$(grep ' GetPileupSummaries ' "$FAKE_DOCKER_LOG")
[[ "$PILEUPS" == *' -L /genome/somatic/small_exac_common_3.hg38.vcf.gz -O '* && "$PILEUPS" != *'chr1:100-110'* ]] \
  || fail "GetPileupSummaries did not use common sites independently of the narrow call interval"

# The default CHIP call also uses the full set of common sites for pileups.
rm -rf "${GENOME_DIR}/sample1/somatic"
: > "$FAKE_DOCKER_LOG"
run_expect 0 somatic-chip-contamination "${SCRIPTS}/29-mutect2-somatic.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* GetPileupSummaries .*-L /genome/somatic/small_exac_common_3\.hg38\.vcf\.gz -O ' \
  "GetPileupSummaries intersected the common sites with the CHIP genes"

# A finished result is reused only while its receipt names this INTERVALS value,
# the BAM and each optional resource, there or not (scripts/lib/cache.sh).
SO="${GENOME_DIR}/sample1/somatic"
F="${SO}/sample1_somatic_filtered.vcf.gz" RUN_KEY="${SO}/sample1_somatic_filtered.run"
grep -q '^INTERVALS=chip .* common_sites=yes pileup_scope=common-sites$' "$RUN_KEY" 2>/dev/null \
  || fail "step 29 did not record INTERVALS=chip and the common sites beside its result"
: > "$FAKE_DOCKER_LOG"
run_expect 0 somatic-chip-again "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_has somatic-chip-again 'Output already exists'
if grep -q ' Mutect2 ' "$FAKE_DOCKER_LOG"; then fail "step 29 called again with the same inputs"; fi
: > "$FAKE_DOCKER_LOG"
INTERVALS=genome run_expect 0 somatic-genome-after-chip "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_lacks somatic-genome-after-chip 'Output already exists'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 ' "INTERVALS=genome returned the CHIP result instead of calling the genome"
grep -q '^INTERVALS=genome ' "$RUN_KEY" 2>/dev/null || fail "step 29 did not record INTERVALS=genome beside its result"
# A result filtered without the contamination estimate is redone once the
# common-sites VCF is there, and the other way round.
mv "${GENOME_DIR}/somatic/small_exac_common_3.hg38.vcf.gz.tbi" "${CASE_WORK}/common.tbi"
: > "$FAKE_DOCKER_LOG"
INTERVALS=genome run_expect 0 somatic-resources-changed "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_lacks somatic-resources-changed 'Output already exists'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 ' "step 29 reused a result filtered with the common sites after they were removed"
mv "${CASE_WORK}/common.tbi" "${GENOME_DIR}/somatic/small_exac_common_3.hg38.vcf.gz.tbi"
: > "$FAKE_DOCKER_LOG"
INTERVALS=genome run_expect 0 somatic-resources-back "${SCRIPTS}/29-mutect2-somatic.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* Mutect2 ' "step 29 reused a result filtered without the common sites after they came back"

# A result from before receipts stays only when its record fits this run.
# bgzf_vcf PATH: a finished VCF, ending with the BGZF end-of-file block.
bgzf_vcf() {
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
}
# before_receipts: the finished VCF as an older version left it.
before_receipts() {
  rm -rf "${GENOME_DIR}/.owngenome-upgrade" "${GENOME_DIR}/sample1/.owngenome-upgrade"
  rm -f "$SO"/*.ogkey
  bgzf_vcf "$F"
}
run_expect 0 somatic-chip-for-old "${SCRIPTS}/29-mutect2-somatic.sh" sample1
cp "$RUN_KEY" "${CASE_WORK}/chip-current.run"
before_receipts
: > "$FAKE_DOCKER_LOG"
run_expect 0 somatic-chip-kept "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_has somatic-chip-kept '^NOTE: kept, inputs unknown: step 29 '
if grep -q ' Mutect2 ' "$FAKE_DOCKER_LOG"; then fail "step 29 called again a result whose record fits this run"; fi
# Its record says that the contamination was estimated in the call intervals only.
before_receipts
sed 's/ pileup_scope=common-sites$//' "${CASE_WORK}/chip-current.run" > "$RUN_KEY"
: > "$FAKE_DOCKER_LOG"
run_expect 0 somatic-chip-old "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_lacks somatic-chip-old 'Output already exists'
cmp -s "${CASE_WORK}/chip-current.run" "$RUN_KEY" || fail "step 29 did not refresh the old CHIP run key"
# With no record (a still older version of this step) it is called again.
before_receipts
rm -f "$RUN_KEY"
: > "$FAKE_DOCKER_LOG"
run_expect 0 somatic-no-record "${SCRIPTS}/29-mutect2-somatic.sh" sample1
output_lacks somatic-no-record 'Output already exists'
docker_log_has '^run image=[^ ]*gatk.* Mutect2 ' "step 29 reused a result without knowing its intervals"

# --- step 20 ---------------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
mito="${GENOME_DIR}/sample1/mito"
mkdir -p "$mito"
printf 'old contamination status\n' > "$mito/sample1_haplocheck.txt"
printf 'old contamination report\n' > "$mito/sample1_haplocheck.html"
printf 'old lineages\n' > "$mito/sample1_haplocheck.raw.txt"
run_expect 0 mito-no-depth "${SCRIPTS}/20-mtoolbox.sh" sample1
[ ! -e "$mito/sample1_haplocheck.txt" ] && [ ! -e "$mito/sample1_haplocheck.html" ] \
  && [ ! -e "$mito/sample1_haplocheck.raw.txt" ] \
  || fail "step 20 kept Haplocheck evidence from the preceding callset"
output_has mito-no-depth 'Run step 12.*Haplocheck'
docker_log_has '^run image=[^ ]*gatk.* NuMTFilterTool .*--autosomal-coverage 0 ' "step 20 did not run NuMTFilterTool"
output_has mito-no-depth 'WARNING: no mosdepth output'
docker_log_has "^run image=${OG_IMAGE//./\\.} :: .* /pgp-bin/og mito annotate .*--numt-default --out " \
  "step 20 without a depth did not tell og mito annotate the NuMT filter used the default depth"
M="${GENOME_DIR}/sample1/mosdepth"
mkdir -p "$M"
printf 'chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t1000\t30000\t30.00\t0\t60\nchr2\t1000\t30000\t30.00\t0\t60\nchrM\t16569\t1\t1000.00\t0\t2000\ntotal\t2000\t60000\t30.00\t0\t60\n' \
  > "${M}/sample1.mosdepth.summary.txt"
: > "${M}/sample1.mosdepth.global.dist.txt"
for c in chr1 chr2; do
  for d in 31 30 20 10 0; do
    case $d in 31) p=0.40 ;; 30) p=0.60 ;; 20) p=0.90 ;; 10) p=0.99 ;; 0) p=1.00 ;; esac
    printf '%s\t%s\t%s\n' "$c" "$d" "$p" >> "${M}/sample1.mosdepth.global.dist.txt"
  done
done
printf 'chrM\t2000\t1.00\ntotal\t31\t0.40\n' >> "${M}/sample1.mosdepth.global.dist.txt"
: > "$FAKE_DOCKER_LOG"
run_expect 0 mito "${SCRIPTS}/20-mtoolbox.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* NuMTFilterTool .*--autosomal-coverage 30 ' "step 20 did not pass the median autosomal depth (30)"
docker_log_has '^run image=[^ ]*gatk.* NuMTFilterTool .*-O /genome/sample1/mito/sample1_chrM_filtered\.vcf\.gz' \
  "NuMTFilterTool does not write the file the reports read"
docker_log_has "^run image=${OG_IMAGE//./\\.} :: .* /pgp-bin/og mito annotate " "step 20 did not annotate its calls"
if grep -q -- '--numt-default' "$FAKE_DOCKER_LOG"; then fail "step 20 with a measured depth still said the NuMT filter used the default"; fi
: > "$FAKE_DOCKER_LOG"
AUTOSOMAL_COVERAGE=25 run_expect 0 mito-given-depth "${SCRIPTS}/20-mtoolbox.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* NuMTFilterTool .*--autosomal-coverage 25 ' "step 20 did not pass AUTOSOMAL_COVERAGE"
docker_log_has "^run image=${OG_IMAGE//./\\.} :: .* /pgp-bin/og mito annotate .*--numt-depth 25 --out " \
  "step 20 with AUTOSOMAL_COVERAGE did not pass --numt-depth 25 to og mito annotate"
if grep -q -- '--numt-default' "$FAKE_DOCKER_LOG"; then fail "step 20 with AUTOSOMAL_COVERAGE still said the NuMT filter used the default"; fi
# Exome mosdepth: median autosomal depth is 0 (reads only inside capture).
# Step 20 must pass --numt-depth 0 (not --numt-default) so og mito annotate writes # numt.
printf 'chr1\t1\t0.02\nchr1\t0\t1.00\nchr2\t1\t0.02\nchr2\t0\t1.00\nchrM\t2000\t1.00\ntotal\t1\t0.02\n' \
  > "${M}/sample1.mosdepth.global.dist.txt"
: > "$FAKE_DOCKER_LOG"
run_expect 0 mito-exome-zero "${SCRIPTS}/20-mtoolbox.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* NuMTFilterTool .*--autosomal-coverage 0 ' "step 20 on exome mosdepth did not run NuMTFilterTool at 0"
docker_log_has "^run image=${OG_IMAGE//./\\.} :: .* /pgp-bin/og mito annotate .*--numt-depth 0 --out " \
  "step 20 on exome mosdepth (median 0) did not pass --numt-depth 0 to og mito annotate"
if grep -q -- '--numt-default' "$FAKE_DOCKER_LOG"; then fail "step 20 with measured depth 0 should pass --numt-depth 0, not --numt-default"; fi
# Restore WGS mosdepth dist for MITO_VARIANTS below.
: > "${M}/sample1.mosdepth.global.dist.txt"
for c in chr1 chr2; do
  for d in 31 30 20 10 0; do
    case $d in 31) p=0.40 ;; 30) p=0.60 ;; 20) p=0.90 ;; 10) p=0.99 ;; 0) p=1.00 ;; esac
    printf '%s\t%s\t%s\n' "$c" "$d" "$p" >> "${M}/sample1.mosdepth.global.dist.txt"
  done
done
printf 'chrM\t2000\t1.00\ntotal\t31\t0.40\n' >> "${M}/sample1.mosdepth.global.dist.txt" 

# --- MITO_VARIANTS (Nextflow) ------------------------------------------------------------
# The shell of the module's script block, with its Groovy values filled in:
# prefix, bam, reference and the mosdepth files ('' without mosdepth), and xmx:
# the heap jvm_heap.nf gives in process_medium's 8 GB (tests/test_jvm_heap.sh
# renders the real one).
MOD="${REPO_ROOT}/modules/local/mito_variants/main.nf"
# shellcheck disable=SC2016  # the dollar signs are Groovy placeholders, matched literally
render_mito() {
  awk '/^    script:/ { on = 1; next } on && /^    """/ { n++; if (n == 2) exit; next } on && n == 1' "$MOD" \
    | sed -e 's/\${xmx}/-Xmx5888m/g' -e 's/\${prefix}/sample1/g' -e 's/\${bam}/in.bam/g' -e 's/\${reference}/ref.fa/g' \
          -e "s|\\\${depth_files}|$1|g" -e '/^ *cat <<-END_VERSIONS/,$d' \
          -e 's/\\\$/$/g' -e 's/\\\\/\\/g'
}
NFW="${CASE_WORK}/mito-nf"
mkdir -p "${NFW}/bin"
cat > "${NFW}/bin/gatk" <<'FAKE'
#!/usr/bin/env bash
printf 'gatk %s\n' "$*" >> "${NFW_LOG:?}"
printf '%s\n' "${JAVA_TOOL_OPTIONS:-none}" >> "${NFW_LOG}.heap"
FAKE
chmod +x "${NFW}/bin/gatk"
cp "${M}/sample1.mosdepth.summary.txt" "${M}/sample1.mosdepth.global.dist.txt" "$NFW/"
# run_mito_module DEPTH_FILES: run the rendered block in $NFW; sets NUMT to the NuMTFilterTool call
run_mito_module() {
  render_mito "$1" > "${NFW}/script.sh"
  : > "${NFW}/gatk.log"
  : > "${NFW}/gatk.log.heap"
  (cd "$NFW" && PATH="${NFW}/bin:${PATH}" NFW_LOG="${NFW}/gatk.log" bash -euo pipefail script.sh) > "${NFW}/out.txt" 2>&1 \
    || { cat "${NFW}/script.sh" "${NFW}/out.txt"; fail "MITO_VARIANTS' script block failed with DEPTH_FILES='$1'"; }
  cat "${NFW}/out.txt"
  NUMT=$(grep ' NuMTFilterTool ' "${NFW}/gatk.log" || true)
  # Every GATK JVM of the task inherits the heap the block exports.
  [ "$(sort -u "${NFW}/gatk.log.heap")" = -Xmx5888m ] \
    || fail "MITO_VARIANTS ran gatk without JAVA_TOOL_OPTIONS=-Xmx5888m: $(sort -u "${NFW}/gatk.log.heap" | tr '\n' ' ')"
}
run_mito_module "sample1.mosdepth.summary.txt sample1.mosdepth.global.dist.txt"
[ -n "$NUMT" ] || fail "MITO_VARIANTS does not run NuMTFilterTool"
grep -q -- '--autosomal-coverage 30 ' <<<"${NUMT} " || fail "MITO_VARIANTS did not pass the median autosomal depth (30), as step 20 does: ${NUMT}"
[ "$(cat "${NFW}/sample1_chrM_numt_depth.txt")" = "30" ] || fail "MITO_VARIANTS did not record depth 30 in sample1_chrM_numt_depth.txt"
grep -q -- '-V sample1_chrM_mutect2_filtered\.vcf\.gz ' <<<"${NUMT} " || fail "NuMTFilterTool does not read FilterMutectCalls' output: ${NUMT}"
grep -q -- '-O sample1_chrM_filtered\.vcf\.gz$' <<<"$NUMT" || fail "NuMTFilterTool does not write the file MITO_HAPLOGROUP and the report read: ${NUMT}"
grep -q ' FilterMutectCalls .*-O sample1_chrM_mutect2_fmc\.vcf\.gz' "${NFW}/gatk.log" \
  || fail "FilterMutectCalls does not write the intermediate file VariantFiltration reads"
# The artifact-prone sites are masked before the NuMT filter, as step 20 masks them.
grep -q ' VariantFiltration .*-V sample1_chrM_mutect2_fmc\.vcf\.gz .*--mask artifact_prone_sites\.bed --mask-name artifact_prone_site -O sample1_chrM_mutect2_filtered\.vcf\.gz' "${NFW}/gatk.log" \
  || fail "VariantFiltration does not mask the artifact-prone sites into the file NuMTFilterTool reads"
grep -q '^chrM	300	301$' "${NFW}/artifact_prone_sites.bed" || fail "the artifact-prone BED does not start at chrM:301"
printf 'chr1\t1\t0.02\nchr1\t0\t1.00\nchr2\t1\t0.02\nchr2\t0\t1.00\nchrM\t2000\t1.00\ntotal\t1\t0.02\n' \
  > "${NFW}/exome.mosdepth.global.dist.txt"
run_mito_module "sample1.mosdepth.summary.txt exome.mosdepth.global.dist.txt"
grep -q -- '--autosomal-coverage 0 ' <<<"${NUMT} " || fail "MITO_VARIANTS on exome mosdepth did not run NuMTFilterTool at 0: ${NUMT:-no call}"
[ "$(cat "${NFW}/sample1_chrM_numt_depth.txt")" = "0" ] || fail "MITO_VARIANTS on exome mosdepth did not record depth 0 in sample1_chrM_numt_depth.txt"
run_mito_module ""
grep -q -- '--autosomal-coverage 0 ' <<<"${NUMT} " || fail "MITO_VARIANTS without mosdepth files did not run the filter at depth 0: ${NUMT:-no call}"
grep -q 'WARNING: mosdepth is not in --tools' "${NFW}/out.txt" || fail "MITO_VARIANTS without mosdepth files does not warn why the depth is 0"
# MITO_VARIANTS_ANNOTATE passes --numt-default when mosdepth is not in --tools,
# and --numt-depth from MITO_VARIANTS's recorded depth file when mosdepth is in --tools.
# shellcheck disable=SC2016  # the dollar signs are Groovy placeholders, matched literally
grep -qF "contains('mosdepth') ? '' : '--numt-default'" "$MOD" \
  || fail "MITO_VARIANTS_ANNOTATE does not pass --numt-default without mosdepth in --tools"
# shellcheck disable=SC2016
grep -qF "NUMT_ARGS=\"--numt-depth \\\$(tr -d '[:space:]' < \"\${depth_file}\")\"" "$MOD" \
  || fail "MITO_VARIANTS_ANNOTATE does not pass --numt-depth from the recorded depth file"
# shellcheck disable=SC2016
grep -qF 'og mito annotate --vcf ${vcf} ${cv} ${gn} \${NUMT_ARGS} --out' "$MOD" \
  || fail "MITO_VARIANTS_ANNOTATE does not hand og mito annotate its NuMT depth flags"
# The workflow joins MOSDEPTH's summary and distribution in, failing on a BAM
# with no mosdepth row (a plain join drops that sample from MITO_VARIANTS), and
# the module refuses to go on without them when mosdepth ran.
grep -qF 'ch_bam.join(ch_mosdepth_depth, failOnMismatch: true)' "${REPO_ROOT}/workflows/bam_analysis.nf" \
  || fail "workflows/bam_analysis.nf does not join MOSDEPTH's output into MITO_VARIANTS with failOnMismatch"
# A task's stderr stays in its work directory when the task succeeds, so the
# workflow itself says on the console that the NuMT filter has no depth.
grep -q 'log.warn "mito_variants: mosdepth is not in --tools, so the NuMT filter runs at the default depth 0' \
  "${REPO_ROOT}/workflows/bam_analysis.nf" \
  || fail "workflows/bam_analysis.nf does not warn on the console when mito_variants runs without mosdepth"
[ "$(grep -c "contains('mosdepth') && !mosdepth_summary" "$MOD")" -eq 2 ] \
  || fail "MITO_VARIANTS' script and stub do not both stop when mosdepth ran and its output is missing"
echo "MITO_VARIANTS marks possible NuMTs at the depth step 20 uses."
