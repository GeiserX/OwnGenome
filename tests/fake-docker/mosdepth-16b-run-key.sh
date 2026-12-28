#!/usr/bin/env bash
# Step 16b reuses its coverage only when it was made the way this run would
# make it. scripts/16b-mosdepth.sh records the BAM (its path and input_stamp),
# the --by regions with the capture BED's stamp, and the image after the
# genome-wide pass, and the gene and exon tables with their stamps after the
# gene pass. So:
#   - a second run on the same BAM skips both passes;
#   - a run on another alignment (ALIGN_DIR) measures again, and its summary
#     and gene table are the new BAM's;
#   - a run with another gene table keeps the coverage and redoes the gene pass;
#   - a run with a capture BED measures again;
#   - a folder from before the records existed is measured again once.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "${GENOME_DIR}/sample1/aligned_bwamem2"
printf 'other alignment\n' > "${GENOME_DIR}/sample1/aligned_bwamem2/sample1_sorted.bam"
printf 'other index\n' > "${GENOME_DIR}/sample1/aligned_bwamem2/sample1_sorted.bam.bai"
use_output_hook

# The fake mosdepth writes, under its output prefix, the files step 16b reads:
# the summary, naming the BAM it read and the --by regions, and for the gene
# pass the thresholds table, with one row named after the BAM's folder.
cat > "${CASE_WORK}/hook-16b" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
[ "${1:-}" = mosdepth ] || exit 0
by= mapq=
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
  case "${args[i]}" in
    --by) by=${args[i + 1]} ;;
    --mapq) mapq=${args[i + 1]} ;;
  esac
done
n=${#args[@]}
prefix=$(host_path "${args[n - 2]}")
bam=${args[n - 1]}
folder=${bam%/*}
folder=${folder##*/}
mkdir -p "$(dirname "$prefix")"
if [ -n "$mapq" ]; then
  printf '#chrom\tstart\tend\tregion\t10X\nchr1\t0\t10\tfrom_%s\t10\n' "$folder" | gzip -nc > "${prefix}.thresholds.bed.gz"
else
  printf 'chrom\tlength\tbases\tmean\tmin\tmax\ntotal\t10\t300\t30\t0\t60\n# from %s by %s\n' "$bam" "$by" \
    > "${prefix}.mosdepth.summary.txt"
  for f in mosdepth.global.dist.txt mosdepth.region.dist.txt regions.bed.gz regions.bed.gz.csi thresholds.bed.gz thresholds.bed.gz.csi; do
    echo "of ${bam}" > "${prefix}.${f}"
  done
fi
HOOK
chmod +x "${CASE_WORK}/hook-16b"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-16b"

OUT="${GENOME_DIR}/sample1/mosdepth"
SUMMARY="${OUT}/sample1.mosdepth.summary.txt"
GENES="${OUT}/sample1_callability.bed.gz"
# passes NAME: the mosdepth runs of the last step 16b run, genome-wide then gene.
passes() {
  local wide gene
  wide=$(grep -c '^run .* mosdepth .*--fast-mode' "$FAKE_DOCKER_LOG" || true)
  gene=$(grep -c '^run .* mosdepth .*--mapq 20' "$FAKE_DOCKER_LOG" || true)
  echo "${wide} ${gene}"
}
step16b() {
  : > "$FAKE_DOCKER_LOG"
  run_rc "$1" "${SCRIPTS}/16b-mosdepth.sh" sample1
  expect_rc "$1" 0
}

# --- first run on aligned/ -----------------------------------------------------------
step16b first
[ "$(passes)" = "1 1" ] || fail "the first run made passes '$(passes)', want '1 1'"
grep -q '/genome/sample1/aligned/sample1_sorted.bam by 500$' "$SUMMARY" || fail "the summary is not aligned/'s"

# --- the same BAM again: both passes reused -----------------------------------------
step16b again
output_has again 'already exists .*skipping'
[ "$(passes)" = "0 0" ] || fail "an unchanged rerun made passes '$(passes)', want '0 0'"

# --- another alignment: measured again ------------------------------------------------
ALIGN_DIR=aligned_bwamem2 step16b bwamem2
output_lacks bwamem2 'skipping'
output_has bwamem2 '^Measuring again: '
[ "$(passes)" = "1 1" ] || fail "a run on another BAM made passes '$(passes)', want '1 1'"
grep -q '/genome/sample1/aligned_bwamem2/sample1_sorted.bam by 500$' "$SUMMARY" \
  || fail "the summary still holds the first BAM's coverage: $(tail -1 "$SUMMARY")"
gzip -dc "$GENES" | grep 'from_aligned_bwamem2' > /dev/null || fail "the gene table is not the second BAM's"
ALIGN_DIR=aligned_bwamem2 step16b bwamem2-again
[ "$(passes)" = "0 0" ] || fail "an unchanged rerun on the second BAM made passes '$(passes)'"

# --- another gene table: only the gene pass runs again --------------------------------
TABLE="${CASE_WORK}/genes.tsv"
awk 'NR != 30' "${REPO_ROOT}/assets/callability_genes.tsv" > "$TABLE"
ALIGN_DIR=aligned_bwamem2 CALLABILITY_GENES=$TABLE step16b genes
output_has genes 'skipping'
[ "$(passes)" = "0 1" ] || fail "a run with another gene table made passes '$(passes)', want '0 1'"
ALIGN_DIR=aligned_bwamem2 CALLABILITY_GENES=$TABLE step16b genes-again
[ "$(passes)" = "0 0" ] || fail "an unchanged rerun with that gene table made passes '$(passes)'"

# --- a capture BED: measured again -----------------------------------------------------
mkdir -p "${GENOME_DIR}/captures"
printf 'chr1\t100\t200\n' > "${GENOME_DIR}/captures/panel.bed"
ALIGN_DIR=aligned_bwamem2 CALLABILITY_GENES=$TABLE CAPTURE_BED="${GENOME_DIR}/captures/panel.bed" step16b capture
output_lacks capture 'skipping'
grep -Eq 'by /genome/sample1/mosdepth/sample1\.capture_merged\.[^[:space:]]+$' "$SUMMARY" || fail "the summary is not the merged capture BED's"

# --- capture coverage recorded before the regions were merged: measured again --------
# That release wrote no receipts.
no_receipts() { find "$OUT" -name '*.ogkey' -delete; }
capture() {
  ALIGN_DIR=aligned_bwamem2 CALLABILITY_GENES=$TABLE CAPTURE_BED="${GENOME_DIR}/captures/panel.bed" step16b "$1"
}
capture capture-again
[ "$(passes)" = "0 0" ] || fail "an unchanged capture rerun made passes '$(passes)', want '0 0'"
grep -q ' by=merged:' "${OUT}/sample1.mosdepth.run" || fail "the run record does not mark the merged capture regions"
sed -i.bak '1s/ by=merged:/ by=/' "${OUT}/sample1.mosdepth.run" && rm -f "${OUT}/sample1.mosdepth.run.bak"
no_receipts
capture premerge
output_lacks premerge 'skipping'
[ "$(passes)" = "1 1" ] || fail "coverage recorded before the capture regions were merged was reused: passes '$(passes)', want '1 1'"

# --- a folder from before the records: measured again once ----------------------------
rm -f "${OUT}/sample1.mosdepth.run" "${OUT}/sample1_callability.run"
no_receipts
step16b old-folder
output_lacks old-folder 'skipping'
[ "$(passes)" = "1 1" ] || fail "a folder without its record made passes '$(passes)', want '1 1'"
echo "step 16b reuses its coverage only for the same BAM, regions and tables: PASS"
