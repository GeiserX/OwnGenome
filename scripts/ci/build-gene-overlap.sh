#!/usr/bin/env bash
# build-gene-overlap.sh: rebuild assets/gene_overlap_exons.tsv, the coding
# exons that tell which of two overlapping genes a ClinVar hit changes.
#
# Usage: scripts/ci/build-gene-overlap.sh [OUT]   (default: assets/gene_overlap_exons.tsv)
#        scripts/ci/build-gene-overlap.sh --check [FILE]   exit 1 when FILE
#            (default: assets/gene_overlap_exons.tsv) is not what the
#            downloads give, byte for byte, and show the first lines that
#            differ
#        scripts/ci/build-gene-overlap.sh --list   the downloads, one
#            "NAME URL SHA256" per line
#
# Downloads three pinned files (about 180 MB, each checked against its
# sha256) into GENE_OVERLAP_CACHE, where a file with the right sha256 is read
# as it is, or else into a temporary folder that is deleted:
#
#   MANE v1.5's Ensembl GTF on GRCh38: the MANE Select transcript of each gene
#   GENCODE 50's comprehensive annotation: every transcript of the listed genes
#   NCBI RefSeq's annotation RS_2025_08 of GRCh38.p14: the same
#
# The genes are those of assets/acmg_sf.tsv and assets/carrier_genes.tsv, so a
# change to either list needs a rebuild. The rules are in og dev build
# gene-overlap (rust/crates/og-dev/src/build/gene_overlap.rs). Needs curl, og
# (scripts/setup.sh --og) and sha256sum or shasum.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
CHECK=""
case "${1:-}" in
  --list) ;;
  --check) CHECK=${2:-${REPO}/assets/gene_overlap_exons.tsv} ;;
  *) OUT=${1:-${REPO}/assets/gene_overlap_exons.tsv} ;;
esac

MANE_URL=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz
MANE_SHA256=71d4b3c89c9d948683bf0db5d81b00d9ae9f3b943177b74cbd87e68f08e34d66
GENCODE_URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz
GENCODE_SHA256=83fba3e9b03f0b8c958f3595c6c350adc55f468abf8b0e47b6d5284cfe13a453
REFSEQ_URL=https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/annotation_releases/GCF_000001405.40-RS_2025_08/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz
REFSEQ_SHA256=fe9ce467cbdbc7885ca899e46e8bcafc37cfa5620da27649d05add2eb6d42937

if [ "${1:-}" = --list ]; then
  echo "mane.gtf.gz ${MANE_URL} ${MANE_SHA256}"
  echo "gencode.gtf.gz ${GENCODE_URL} ${GENCODE_SHA256}"
  echo "refseq.gtf.gz ${REFSEQ_URL} ${REFSEQ_SHA256}"
  exit 0
fi

# shellcheck source=scripts/ci/lib/fetch-pinned.sh
. "${REPO}/scripts/ci/lib/fetch-pinned.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
DIR=${GENE_OVERLAP_CACHE:-$WORK}
[ -z "$CHECK" ] || OUT="${WORK}/rebuilt.tsv"

fetch_pinned "$DIR" mane.gtf.gz "$MANE_URL" "$MANE_SHA256" || exit 1
fetch_pinned "$DIR" gencode.gtf.gz "$GENCODE_URL" "$GENCODE_SHA256" || exit 1
fetch_pinned "$DIR" refseq.gtf.gz "$REFSEQ_URL" "$REFSEQ_SHA256" || exit 1

"${REPO}/bin/og" dev build gene-overlap --mane "${DIR}/mane.gtf.gz" --gencode "${DIR}/gencode.gtf.gz" \
  --refseq "${DIR}/refseq.gtf.gz" --repo "$REPO" --out "$OUT"
if [ -n "$CHECK" ]; then
  if cmp -s "$OUT" "$CHECK"; then
    echo "${CHECK} is what the pinned downloads give, byte for byte" >&2
    exit 0
  fi
  echo "ERROR: ${CHECK} is not what the pinned downloads give; rebuild it with scripts/ci/build-gene-overlap.sh. The first differences (< the file, > the rebuild):" >&2
  diff "$CHECK" "$OUT" | cut -c1-200 | head -n 20 >&2 || true
  exit 1
fi
echo "Wrote ${OUT}" >&2
