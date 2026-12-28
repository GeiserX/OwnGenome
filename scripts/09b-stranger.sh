#!/usr/bin/env bash
# Stranger — Annotate ExpansionHunter STR VCF with clinical pathogenicity status
# Adds STR_STATUS (normal/pre_mutation/full_mutation), disease name, OMIM number,
# inheritance mode, and normal/pathogenic repeat ranges to each locus.
# Input:  ExpansionHunter VCF produced by step 09 (and the sample's BAM, for RFC1)
# Output: Annotated VCF in $GENOME_DIR/<sample>/expansion_hunter/, and
#         <sample>_rfc1_motif.tsv when Stranger flags RFC1 (og str motif),
#         <sample>_str_motifs.tsv for other flagged motif loci and entries
#         marked MotifOnly (the FAME loci and SCA31)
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
# shellcheck source=lib/kept-result.sh
. "$(dirname "$0")/lib/kept-result.sh"
# cache_step sets these from what its token saw (scripts/lib/cache.sh).
declare CAT_OWN EH_VCF MOTIF_OUT OUT_VCF
validate_sample "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
OUTPUT_DIR="${SAMPLE_DIR}/expansion_hunter"
cache_at EH_VCF "${OUTPUT_DIR}/${SAMPLE}_eh.vcf"
cache_at OUT_VCF "${OUTPUT_DIR}/${SAMPLE}_eh_stranger.vcf"
MOTIF_TSV="${OUTPUT_DIR}/${SAMPLE}_rfc1_motif.tsv"
OTHER_TSV="${OUTPUT_DIR}/${SAMPLE}_str_motifs.tsv"
EH_CAT="${OUTPUT_DIR}/${SAMPLE}_eh_catalog.json"
ALIGN_DIR=${ALIGN_DIR:-aligned}
cache_at BAM "${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"

echo "=== Stranger STR Annotation: ${SAMPLE} ==="

# Step 09 skips a long-read BAM and says why: so does this step.
NOT_RUN="${OUTPUT_DIR}/${SAMPLE}_eh_not_run.txt"
if [ ! -f "$(cache_path EH_VCF)" ] && [ -s "$NOT_RUN" ]; then
  echo "Stranger $(cat "$NOT_RUN")"
  exit 0
fi

# Exit cleanly if the ExpansionHunter VCF does not exist.
# Step 09 may have been skipped or run separately — this is not an error.
if [ ! -f "$(cache_path EH_VCF)" ]; then
  echo "INFO: ExpansionHunter VCF not found: $(cache_path EH_VCF)"
  echo "INFO: Run scripts/09-expansion-hunter.sh first, or skip this annotation step."
  exit 0
fi

# The catalog Stranger grades with: STRANGER_REPEATS, else the one step 09
# ran on when it carries Stranger's thresholds (NormalMax), else none (the
# bundled GRCh38 one below).
cache_at CAT_OWN ""
cache_at CAT_RES ""
case "${STRANGER_REPEATS:-}" in
  bundled) ;;
  "") cache_at CAT_OWN "$EH_CAT" ;;
  *) cache_at CAT_RES "$STRANGER_REPEATS" ;;
esac
# pick_catalog: REPEATS from the catalogs the token saw, and CAT_ARGS: the motif
# count reads its motifs and loci from that catalog when it names them.
pick_catalog() {
  REPEATS=$(cache_path CAT_RES)
  CAT_ARGS=()
  if [ -n "$CAT_OWN" ] && [ -s "$CAT_OWN" ] && grep -q '"NormalMax"' "$CAT_OWN"; then REPEATS=$CAT_OWN; fi
  if [ -n "$REPEATS" ] && [ -f "$REPEATS" ] && grep -q '"PathogenicMotifs"' "$REPEATS"; then
    CAT_ARGS=(--catalog "$(cpath "$REPEATS")")
  fi
}

# Stranger 0.10.2 iterates a set of INFO keys. Drop the seed once upstream sorts them.
stranger_run() {
  echo "Input:  ${EH_VCF}"
  # Stranger annotates each STR locus with clinical pathogenicity thresholds from a
  # repeat catalog. Its default is the GRCh37 catalog it bundles, while step 09
  # calls the GRCh38 loci, so the bundled GRCh38 catalog is passed explicitly
  # (found next to the installed package). A custom catalog (TSV or JSON) can be
  # supplied via STRANGER_REPEATS.
  if [ -n "$REPEATS" ]; then
    if [ ! -f "$REPEATS" ]; then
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
      env PYTHONHASHSEED=0 stranger \
        --repeats-file "$REPEATS_C" \
        "$(cpath "$EH_VCF")"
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
        exec env PYTHONHASHSEED=0 stranger --repeats-file "$catalog" "$1"' \
      stranger "$(cpath "$EH_VCF")"
  fi
}

# Skip only a finished output that was made from the ExpansionHunter VCF and the
# catalog there are now, by content (scripts/lib/cache.sh). An output without a
# receipt (the pipeline's, or one of an earlier release) rests on
# <sample>_eh_stranger.run (record_made in lib/common.sh).
# shellcheck disable=SC2034  # cache_step reads it
CACHE_RECIPE=1
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}_eh_stranger.run"
KEPT_TIME="it takes a few minutes"
run_key() {
  printf 'image=%s catalog=%s\n' "$STRANGER_IMAGE" "${REPEATS:-bundled}"
  input_stamp "$EH_VCF" || return 1
  if [ -n "$REPEATS" ] && [ -f "$REPEATS" ]; then input_stamp "$REPEATS"; fi
}
old_grades() { have_output "$OUT_VCF" && made_from "$RUN_FILE" "$(run_key)" "$OUT_VCF"; }
# remove_table TABLE: remove a motif table with its record and receipt.
remove_table() { rm -f "$1" "${1%.tsv}.run" "${1}.ogkey"; }
cache_step 09b stranger
cache_need eh_vcf "$(cache_path EH_VCF)"
cache_image "$STRANGER_IMAGE"
pick_catalog
STRANGER_RAN=""
if cache_current old_grades; then
  echo "Stranger output already exists (the same ExpansionHunter VCF): ${OUT_VCF}"
  echo "Delete to re-run: rm ${OUT_VCF}"
  cache_kept kept_note 09b-stranger.sh "$OUT_VCF" "$RUN_FILE" ""
else
  [ ! -s "$(cache_path OUT_VCF)" ] || echo "NOTE: $(cache_path OUT_VCF) is not known to come from this ExpansionHunter VCF and catalog; made again."
  # The old grades and motif counts go first, so none stays if Stranger fails.
  rm -f "$(cache_path OUT_VCF)" "$(cache_path OUT_VCF).ogkey" "$RUN_FILE"
  remove_table "$MOTIF_TSV"
  remove_table "$OTHER_TSV"
  RUN_KEY=$(run_key)
  stranger_run
  cache_seal
  record_made "$RUN_FILE" "$RUN_KEY" "$OUT_VCF"
  STRANGER_RAN=1
fi
GRADES=$CACHE_KEPT

# The motif counts read the BAM, which the grades above do not: a sample aligned
# again keeps the ExpansionHunter VCF until step 09 runs. So each motif table has
# a receipt and a record of its own. The receipt decides where og keeps the
# digest of the BAM from run to run. Elsewhere (a network disk) the record does,
# with the BAM's size, time and first and last MiB: to read the whole BAM would
# take far longer than the count.
# With the BAM gone (step 34 --delete-bam), its counts stay. A BAM that has no
# index yet is there: og cannot count its reads, but a table of another BAM is not
# current beside it.
BAM_FILE=$(cache_path BAM)
BAM_KEY=""
if [ -f "$BAM_FILE" ]; then BAM_KEY="image=${PYPGX_IMAGE} $(input_stamp "$BAM_FILE")"; fi
BY_CONTENT=""
if [ -f "$BAM_FILE" ] && [ -f "${BAM_FILE}.bai" ] && "$(og_bin)" cache memo "$BAM_FILE"; then BY_CONTENT=1; fi
# old_table TABLE: what TABLE's record and time say. A not_checked table (no BAM
# last time) is redone, so a BAM that appeared since gets counted.
old_table() {
  [ -s "$1" ] && ! [ "$OUT_VCF" -nt "$1" ] && ! grep -q $'\tnot_checked\t' "$1" || return 1
  [ -z "$BAM_KEY" ] || made_from "${1%.tsv}.run" "$BAM_KEY" "$1"
}
# table_current TABLE: true when TABLE is of this VCF, catalog and BAM. Beside
# grades whose inputs are known, a table without a receipt does not count.
table_current() {
  if [ -z "$BY_CONTENT" ]; then
    [ -z "$STRANGER_RAN" ] && old_table "$1" || return 1
    [ -z "$BAM_KEY" ] || echo "BAM not read again: same size, time, first and last MiB as when ${1##*/} was made."
    return 0
  fi
  cache_at MOTIF_OUT "$1"
  cache_step 09b motif
  cache_need stranger_vcf "$(cache_path OUT_VCF)" alignment "$BAM_FILE" 'alignment#.bai' "${BAM_FILE}.bai"
  cache_image "$PYPGX_IMAGE"
  cache_og
  cache_param table "${1#"${OUTPUT_DIR}/${SAMPLE}_"}"
  pick_catalog
  case "$GRADES" in
    legacy | unknown) cache_current old_table "$1" ;;
    *) cache_hit ;;
  esac
}
# count_motifs TABLE [ARG...]: og str motif with these arguments, into TABLE. There
# is no TABLE after it when og writes none. og reads the BAM itself and writes a
# relative path from OUTPUT_DIR. Never call it in a condition: set -e would not
# stop the step there when the container fails.
count_motifs() {
  local table=$1 reads
  shift
  if [ -f "$BAM_FILE" ] && [ -f "${BAM_FILE}.bai" ]; then reads=(--bam "$(cpath "$BAM_FILE")")
  else reads=(--skip "no BAM (${ALIGN_DIR}/${SAMPLE}_sorted.bam with its .bai)"); fi
  rm -f "${table}.part"
  run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
    /pgp-bin/og str motif --vcf "$(cpath "$OUT_VCF")" "$@" --out "${table##*/}.part" "${reads[@]}"
  if [ ! -e "${table}.part" ]; then
    [ -z "$BY_CONTENT" ] || cache_drop
    remove_table "$table"
    return 0
  fi
  if [ -n "$BY_CONTENT" ]; then
    mv "${table}.part" "$MOTIF_OUT"
    cache_seal
  else
    rm -f "${table}.ogkey"
    mv "${table}.part" "$table"
  fi
  if [ -n "$BAM_KEY" ]; then record_made "${table%.tsv}.run" "$BAM_KEY" "$table"; else rm -f "${table%.tsv}.run"; fi
}

# RFC1: Stranger's catalog sizes the degenerate AARRG unit and flags a low
# count as full_mutation, so the flag says nothing until the motif is known.
# When RFC1 is flagged, og str motif counts the pentamer motif of the
# reads at the locus (soft-clipped bases and mates mapped elsewhere
# included) and writes a benign, pathogenic or uncertain verdict. It runs
# again whenever Stranger did, so its table is never older than the VCF.
RFC1_FLAG=$(awk -F'\t' '!/^#/ && $8 ~ /(^|;)REPID=RFC1(;|$)/ && $8 ~ /(^|;)STR_STATUS=[^;]*(pre|full)_mutation/ {print "yes"; exit}' "$OUT_VCF")
if [ -z "$RFC1_FLAG" ]; then
  remove_table "$MOTIF_TSV"
elif table_current "$MOTIF_TSV"; then
  echo "RFC1 motif count already exists: ${MOTIF_TSV}"
  echo "Delete to re-run: rm ${MOTIF_TSV}"
else
  echo "RFC1 is flagged: counting the repeat motif of its reads (og str motif)"
  count_motifs "$MOTIF_TSV" ${CAT_ARGS[@]+"${CAT_ARGS[@]}"}
  [ -e "$MOTIF_TSV" ] || { echo "ERROR: og str motif wrote no ${MOTIF_TSV}." >&2; exit 1; }
  echo "RFC1 motif: ${MOTIF_TSV}"
fi

# The other loci whose motif decides (catalog fields PathogenicMotifs): one
# row per flagged or MotifOnly locus present in the VCF. Only with a
# catalog that names motifs, and again whenever Stranger ran.
if [ "${#CAT_ARGS[@]}" -eq 0 ]; then
  remove_table "$OTHER_TSV"
elif ! table_current "$OTHER_TSV"; then
  count_motifs "$OTHER_TSV" "${CAT_ARGS[@]}" --flagged
  [ ! -e "$OTHER_TSV" ] || echo "Motif counts at other loci: ${OTHER_TSV}"
fi

echo "=== Stranger complete ==="
echo "Annotated VCF: ${OUT_VCF}"
echo ""
echo "Each locus now has:"
echo "  STR_STATUS: normal / pre_mutation / full_mutation"
echo "  Disease name, OMIM number, inheritance mode, and repeat size ranges"
echo "  See docs/09b-stranger.md for interpretation guidance."
