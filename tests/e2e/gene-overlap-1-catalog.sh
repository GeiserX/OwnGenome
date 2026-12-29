#!/usr/bin/env bash
# assets/gene_overlap_exons.tsv is what scripts/ci/build-gene-overlap.sh writes
# from its three pinned downloads, byte for byte. A hand edit, a pin that moved
# or a gene added to assets/acmg_sf.tsv or assets/carrier_genes.tsv without a
# rebuild, or a builder change that moves a row fails here. Control: --check on
# a copy of the committed file with one exon moved by a base must exit 1 and
# show that row. The downloads come from the e2e data cache when the runner
# filled it (entry catalogs, mirror first; scripts/ci/e2e-run.sh), else from
# their sources.
. "$(dirname "$0")/lib.sh"

COMMITTED="${REPO}/assets/gene_overlap_exons.tsv"
CACHE="${CASE_TMP}/downloads"
[ -z "${E2E_DATA_CACHE:-}" ] || CACHE="${E2E_DATA_CACHE}/catalogs/gene-overlap"

echo "+ scripts/ci/build-gene-overlap.sh --check assets/gene_overlap_exons.tsv"
GENE_OVERLAP_CACHE="$CACHE" bash "${REPO}/scripts/ci/build-gene-overlap.sh" --check "$COMMITTED" > "$STEP_LOG" 2>&1
rc=$?
cat "$STEP_LOG"
check_eq "--check on the committed table exits 0" "$rc" 0
check "and says it is what the pinned downloads give" grep -q "is what the pinned downloads give, byte for byte" "$STEP_LOG"
check "with the builder's counts" grep -q "Listed genes with another gene's coding exons in their span: 601, in 1397 rows with 13583 intervals" "$STEP_LOG"
echo "${CASE_NAME}: $(grep -c '^Downloading ' "$STEP_LOG") of 3 downloads not found in ${CACHE}" >> "$E2E_NOTES"

# --- control: one exon moved ----------------------------------------------------
EDITED="${CASE_TMP}/edited.tsv"
awk -F'\t' -v OFS='\t' '$1 == "MSH6" && $2 == "FBXO11" {sub(/^47808118-/, "47808119-", $4)} 1' "$COMMITTED" > "$EDITED"
check_eq "control: the copy differs from the committed table in one line" \
  "$(diff "$COMMITTED" "$EDITED" | grep -c '^>')" 1
echo "+ scripts/ci/build-gene-overlap.sh --check on a copy with the start of an FBXO11 exon moved by 1"
GENE_OVERLAP_CACHE="$CACHE" bash "${REPO}/scripts/ci/build-gene-overlap.sh" --check "$EDITED" > "${CASE_TMP}/edited.log" 2>&1
rc=$?
cat "${CASE_TMP}/edited.log"
check_eq "control: --check on the edited copy exits 1" "$rc" 1
check "control: and says to rebuild it" grep -q "is not what the pinned downloads give; rebuild it" "${CASE_TMP}/edited.log"
check "control: and shows the FBXO11 row that differs" grep -qP '^< MSH6\tFBXO11\tchr2\t47808119-' "${CASE_TMP}/edited.log"

finish
