#!/usr/bin/env bash
# Stranger — Annotate ExpansionHunter STR VCF with clinical pathogenicity status
# Adds STR_STATUS (normal/pre_mutation/full_mutation), disease name, OMIM number,
# inheritance mode, and normal/pathogenic repeat ranges to each locus.
# Input:  ExpansionHunter VCF produced by step 09 (and the sample's BAM, for RFC1)
# Output: Annotated VCF in $GENOME_DIR/<sample>/expansion_hunter/, and
#         <sample>_rfc1_motif.tsv when Stranger flags RFC1 (og str motif),
#         <sample>_str_motifs.tsv when it flags another locus whose motif the
#         catalog names (the FAME loci, SCA31, SCA37)
# Catalog: STRANGER_REPEATS=FILE, STRANGER_REPEATS=bundled for Stranger's
# bundled GRCh38 one; by default the catalog step 09 ran on
# (<sample>_eh_catalog.json, the STRchive one) when it carries Stranger's
# thresholds, else the bundled GRCh38 one.
#
# This step exits cleanly (exit 0) when the ExpansionHunter VCF does not exist
# so the pipeline can treat it as optional without failing run-all.sh.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT_DIR="${SAMPLE_DIR}/expansion_hunter"
EH_VCF="${OUTPUT_DIR}/${SAMPLE}_eh.vcf"
OUT_VCF="${OUTPUT_DIR}/${SAMPLE}_eh_stranger.vcf"
MOTIF_TSV="${OUTPUT_DIR}/${SAMPLE}_rfc1_motif.tsv"
OTHER_TSV="${OUTPUT_DIR}/${SAMPLE}_str_motifs.tsv"
EH_CAT="${OUTPUT_DIR}/${SAMPLE}_eh_catalog.json"
ALIGN_DIR=${ALIGN_DIR:-aligned}
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"

echo "=== Stranger STR Annotation: ${SAMPLE} ==="

# Exit cleanly if the ExpansionHunter VCF does not exist.
# Step 09 may have been skipped or run separately — this is not an error.
if [ ! -f "$EH_VCF" ]; then
  echo "INFO: ExpansionHunter VCF not found: ${EH_VCF}"
  echo "INFO: Run scripts/09-expansion-hunter.sh first, or skip this annotation step."
  exit 0
fi

# The catalog that may be used, by path: STRANGER_REPEATS, else the one step 09
# ran on (there or not), else none. The key below covers it, there or not,
# before any read of it chooses how it is used.
CAT_PATH=""
case "${STRANGER_REPEATS:-}" in
  bundled) ;;
  "") CAT_PATH=$EH_CAT ;;
  *) CAT_PATH=$STRANGER_REPEATS ;;
esac

stranger_run() {
  echo "Input:  ${EH_VCF}"
  # Stranger annotates each STR locus with clinical pathogenicity thresholds from a
  # repeat catalog. Its default is the GRCh37 catalog it bundles, while step 09
  # calls the GRCh38 loci, so the bundled GRCh38 catalog is passed explicitly
  # (found next to the installed package). A custom catalog (TSV or JSON) can be
  # supplied via STRANGER_REPEATS.
  if [ -n "$REPEATS" ]; then
    if ! cache_has "$CAT_ROLE"; then
      echo "ERROR: STRANGER_REPEATS catalog not found: ${REPEATS}" >&2
      exit 1
    fi
    REPEATS_C=$(cpath "$REPEATS") || exit 2
    if [ "$REPEATS" = "$EH_CAT" ]; then
      echo "Repeat catalog: the one step 09 ran on, ${EH_CAT} ($(grep -o '"SourceDisplay": "[^"]*"' "$EH_CAT" | head -n 1 | cut -d'"' -f4))"
    else
      echo "Repeat catalog: ${REPEATS} (custom)"
    fi
    atomic_out "$OUT_VCF" run_in \
      --cpus 1 --memory 1g \
      "${STRANGER_IMAGE}" \
      stranger \
        --repeats-file "$REPEATS_C" \
        "/genome/${SAMPLE}/expansion_hunter/${SAMPLE}_eh.vcf"
  else
    echo "Repeat catalog: bundled GRCh38 clinical catalog (variant_catalog_grch38.json)"
    # The catalog sits in the stranger package, under the lib directory of
    # the prefix the stranger command is installed in. Exactly one match, or
    # the step stops.
    # shellcheck disable=SC2016  # the dollar signs are for the container's sh
    atomic_out "$OUT_VCF" run_in \
      --cpus 1 --memory 1g \
      "${STRANGER_IMAGE}" \
      sh -c 'bin=$(command -v stranger) &&
        catalog=$(find "${bin%/bin/*}/lib" -path "*/site-packages/stranger/resources/variant_catalog_grch38.json") &&
        [ -f "$catalog" ] || { echo "ERROR: no GRCh38 catalog in the Stranger image (${catalog:-not found})" >&2; exit 1; }
        exec stranger --repeats-file "$catalog" "$1"' \
      stranger "/genome/${SAMPLE}/expansion_hunter/${SAMPLE}_eh.vcf"
  fi
}

# Each output is reused only while it was made from these inputs, by content
# (scripts/lib/cache.sh): the annotated VCF from this ExpansionHunter VCF,
# catalog and image, and each motif table from this annotated VCF, BAM,
# catalog and og. A table written without a BAM (not_checked) is redone once
# a BAM is there. Stranger's output and the motif tables were reused before by
# their presence and times alone, which kept an RFC1 verdict across a rebuilt
# VCF, so CACHE_RECIPE starts at 2: a file from before receipts is made again
# (docs/design/cache-keys.md, "Recorded instances").
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=2
# The catalog used, if any (assets/cache_inputs.tsv): step 09's copy is the
# person's (CAT_OWN), a STRANGER_REPEATS file a resource (CAT_RES). CAT_ROLE
# is its role, which cache_has answers for.
CAT_OWN=""
CAT_RES=""
CAT_ROLE=res/catalog
# shellcheck disable=SC2034  # read by cache_step (assets/cache_inputs.tsv)
if [ -n "$CAT_PATH" ] && [ "$CAT_PATH" = "$EH_CAT" ]; then CAT_OWN=$CAT_PATH; CAT_ROLE=catalog; else CAT_RES=$CAT_PATH; fi
# The token, before the catalog is read: a catalog changed from now on stops
# the step at the next check (docs/design/cache-keys.md, rule 2).
cache_step 09b stranger
cache_image "$STRANGER_IMAGE"
# The catalog Stranger grades with: STRANGER_REPEATS, else the one step 09
# ran on when the token saw it and it carries Stranger's thresholds
# (NormalMax), else none (the bundled GRCh38 one below).
REPEATS=""
case "${STRANGER_REPEATS:-}" in
  bundled) ;;
  "") if cache_has catalog && grep -q '"NormalMax"' "$EH_CAT"; then REPEATS=$EH_CAT; fi ;;
  *) REPEATS=$STRANGER_REPEATS ;;
esac
if cache_hit; then
  echo "Stranger output already exists: ${OUT_VCF}"
  cache_kept
  echo "Delete to re-run: rm ${OUT_VCF}"
else
  stranger_run
  cache_seal
fi
# The BAM, there or not: og str motif reads it when the token saw it with its
# .bai.
# shellcheck disable=SC2034  # read by cache_step (assets/cache_inputs.tsv)
MOTIF_BAM=$BAM
# motif_run OUT: declare a motif count into OUT and take its key, before
# Stranger's VCF or the catalog is read for it. It names the catalog the
# Stranger run named, used or not, so the two agree on the VCF's lineage.
motif_run() {
  # shellcheck disable=SC2034  # read by cache_step (assets/cache_inputs.tsv)
  MOTIF_OUT=$1
  cache_step 09b motif
  cache_image "$PYPGX_IMAGE"
  cache_og
  if cache_has alignment && cache_has 'alignment#.bai'; then
    MOTIF_ARGS=(--bam "$(cpath "$BAM")")
  else
    MOTIF_ARGS=(--skip "no BAM (${ALIGN_DIR}/${SAMPLE}_sorted.bam with its .bai)")
  fi
}
# motif_catalog: CAT_ARGS, the catalog og str motif reads its motifs and loci
# from: Stranger's, when this run's token saw it and it names them.
motif_catalog() {
  CAT_ARGS=()
  if [ -n "$REPEATS" ] && cache_has "$CAT_ROLE" && grep -q '"PathogenicMotifs"' "$REPEATS"; then
    CAT_ARGS=(--catalog "$(cpath "$REPEATS")")
  fi
}

# RFC1: Stranger's catalog sizes the degenerate AARRG unit and flags a low
# count as full_mutation, so the flag says nothing until the motif is known.
# When RFC1 is flagged, og str motif counts the pentamer motif of the
# reads at the locus (soft-clipped bases and mates mapped elsewhere
# included) and writes a benign, pathogenic or uncertain verdict. It runs
# again whenever Stranger's VCF changed, so its table is never another VCF's.
# og reads the BAM itself and writes a relative path from OUTPUT_DIR.
motif_run "$MOTIF_TSV"
RFC1_FLAG=$(awk -F'\t' '!/^#/ && $8 ~ /(^|;)REPID=RFC1(;|$)/ && $8 ~ /(^|;)STR_STATUS=[^;]*(pre|full)_mutation/ {print "yes"; exit}' "$OUT_VCF")
motif_catalog
if [ -z "$RFC1_FLAG" ]; then
  cache_unchanged
  rm -f "$MOTIF_TSV" "${MOTIF_TSV}.ogkey"
elif cache_hit; then
  echo "RFC1 motif count already exists: ${MOTIF_TSV}"
  cache_kept
  echo "Delete to re-run: rm ${MOTIF_TSV}"
else
  echo "RFC1 is flagged: counting the repeat motif of its reads (og str motif)"
  rm -f "${MOTIF_TSV}.part"
  run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
    /pgp-bin/og str motif --vcf "$(cpath "$OUT_VCF")" --out "${SAMPLE}_rfc1_motif.tsv.part" "${MOTIF_ARGS[@]}" ${CAT_ARGS[@]+"${CAT_ARGS[@]}"}
  mv "${MOTIF_TSV}.part" "$MOTIF_TSV"
  cache_seal
  echo "RFC1 motif: ${MOTIF_TSV}"
fi

# The other loci whose motif decides (catalog fields PathogenicMotifs): one
# row per locus Stranger flags, with the catalog's motifs. Only with a
# catalog that names motifs, and kept, as RFC1's is, while its inputs are the
# same; a run that writes no table leaves none and runs again next time.
motif_run "$OTHER_TSV"
motif_catalog
if [ "${#CAT_ARGS[@]}" -eq 0 ]; then
  cache_unchanged
  rm -f "$OTHER_TSV" "${OTHER_TSV}.ogkey"
elif ! cache_hit; then
  rm -f "${OTHER_TSV}.part"
  run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
    /pgp-bin/og str motif --vcf "$(cpath "$OUT_VCF")" "${CAT_ARGS[@]}" --flagged \
    --out "${SAMPLE}_str_motifs.tsv.part" "${MOTIF_ARGS[@]}"
  if [ -e "${OTHER_TSV}.part" ]; then
    mv "${OTHER_TSV}.part" "$OTHER_TSV"
    cache_seal
    echo "Motif count of the other flagged motif loci: ${OTHER_TSV}"
  else
    cache_unchanged
    rm -f "$OTHER_TSV" "${OTHER_TSV}.ogkey"
  fi
fi

echo "=== Stranger complete ==="
echo "Annotated VCF: ${OUT_VCF}"
echo ""
echo "Each locus now has:"
echo "  STR_STATUS: normal / pre_mutation / full_mutation"
echo "  Disease name, OMIM number, inheritance mode, and repeat size ranges"
echo "  See docs/09b-stranger.md for interpretation guidance."
