#!/usr/bin/env bash
# owngenome-lookup.sh — what is my genotype at an rsID, a position, or in a gene?
# Usage: ./scripts/owngenome-lookup.sh [--why] <sample_name> <rsID|chr:pos|GENE> [more queries...]
#
# With --why it answers another question: why do the reports have no finding
# for it? It names what was not read, what was held back, and what was read
# (og lookup why).
#
# Answers from the files the pipeline already wrote, without opening a VCF
# by hand (docs/lookup.md):
#   rs4988235        the genotype at that rsID
#   chr2:135851076   the genotype at that GRCh38 position
#   CFTR             every variant called in the gene
# A site gets its genotype from the gVCF of step 3: a position inside a
# reference block is ref/ref, a position no record covers is a no call. Then
# its depth and quality, and, when the annotated VCF of step 13 (or 30) holds
# a variant there, its gene, consequence, ClinVar significance and gnomAD
# frequency. A gene gets every variant called in it with the same columns,
# and how many of its bases, and of its coding exons, have a call. Both end with what the reports
# (summary.json, from generate-report.sh) say about the gene or rsID: PGx,
# ClinVar, carrier screen, traits.
#
# rsIDs are found in the consumer site table (setup.sh --consumer-sites,
# 613,971 chip rsIDs with dbSNP b157 GRCh38 positions), then in
# assets/traits.tsv and assets/bloodtype_markers.tsv, then in the annotated
# VCF (only the sample's own variants carry an rsID there). Genes are found in
# GENCODE's gene lines, which setup.sh installs.
#
# Nextflow output has the same per-sample folders: run it with
# GENOME_DIR=<outdir>. The rsID table and the gene lines live in the
# reference folder of the data directory; when it is elsewhere, point
# REF_DIR at it.
#
# One og process answers every query (og lookup query, rust/crates/og-lookup).
# It reads an indexed gVCF or annotated VCF through its .tbi or .csi, region
# by region, and streams one without an index whole, with a note. An rsID
# the tables do not place is looked for in the annotated VCF in one pass for
# all such rsIDs.
#
# The genotype file must hold one sample column named <sample_name>: the
# answer is printed under that name. A provider's VCF often names the sample
# with its own id; set LOOKUP_VCF_SAMPLE to that id to accept it too.
#
# Read-only: it prints the answer and writes nothing.
#
# Input:  vcf/<sample>.vcf.gz and, when verified, its companion gVCF,
#         vep/<sample>_annotated.vcf.gz or vep/<sample>_vep.vcf.gz (optional),
#         summary.json (optional)
set -euo pipefail

VERB=query
if [ "${1:-}" = --why ]; then VERB=why; shift; fi
SAMPLE=${1:?Usage: $0 [--why] <sample_name> <rsID|chr:pos|GENE> [more queries...]}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory (the Nextflow --outdir for Nextflow output)}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
trap cleanup_input_validation EXIT
validate_sample "$SAMPLE"
shift
if [ $# -eq 0 ]; then
  echo "Usage: $0 [--why] <sample_name> <rsID|chr:pos|GENE> [more queries...]" >&2
  exit 2
fi
require_image OG_IMAGE BCFTOOLS_IMAGE

S="${GENOME_DIR}/${SAMPLE}"
reference_override=${REF_DIR:-}
REF_DIR=${REF_DIR:-${GENOME_DIR}/reference}
REF_DIR=${REF_DIR%/}
# docker -v needs an absolute host path; a relative REF_DIR would be read as
# a volume name.
if [ -d "$REF_DIR" ]; then REF_DIR=$(cd "$REF_DIR" && pwd); fi

VCF="${S}/vcf/${SAMPLE}.vcf.gz"
[ -s "$VCF" ] || { echo "ERROR: missing $VCF (step 03 writes the call pair)." >&2; exit 1; }
reference_index="${REF_FASTA}.fai"
external_index="${REF_DIR}/${REF_FASTA##*/}.fai"
if [ -n "$reference_override" ] && { [ -f "$external_index" ] || [ ! -f "$reference_index" ]; }; then
  reference_index=$external_index
fi
prepare_variant_inputs "$VCF" "${S}/vcf/${SAMPLE}.g.vcf.gz" lookup "${TMPDIR:-/tmp}" "$reference_index"
# GVCF is the file og reads, often a private copy; SHOWN is the user's file,
# which every message names.
GVCF=$CHECKED_GVCF SHOWN="${S}/vcf/${SAMPLE}.g.vcf.gz"
if [ -z "$GVCF" ]; then
  GVCF=$CHECKED_VCF SHOWN=$VCF
  echo "NOTE: no validated gVCF for ${SAMPLE}; reading ${SHOWN}. Reference sites without variant calls read as no calls."
fi
# Step 30's enriched VCF, unless step 13 wrote a newer annotation after it
# (a Nextflow rerun of step 13 leaves step 30's file in place): then step
# 13's, as step 30 itself decides when to rebuild.
ANN=""
ANN30="${S}/vep/${SAMPLE}_annotated.vcf.gz"
ANN13="${S}/vep/${SAMPLE}_vep.vcf.gz"
if [ -s "$ANN30" ] && { [ ! -s "$ANN13" ] || [ ! "$ANN30" -ot "$ANN13" ]; }; then
  ANN=$ANN30
elif [ -s "$ANN13" ]; then
  ANN=$ANN13
  if [ -s "$ANN30" ]; then
    echo "NOTE: vep/${SAMPLE}_annotated.vcf.gz (step 30) is older than vep/${SAMPLE}_vep.vcf.gz (step 13); reading step 13's annotation. Rerun step 30 for its scores."
  fi
fi
# An annotation older than the callset can hold the genotypes of an earlier
# callset (vcf/<sample>.vcf.gz replaced without rerunning step 13). og marks
# each genotype it reads from it.
ANN_OLDER=""
if [ -n "$ANN" ] && [ "$ANN" -ot "$VCF" ]; then ANN_OLDER="vcf/${SAMPLE}.vcf.gz"; fi
SUMMARY="${S}/summary.json"
[ -s "$SUMMARY" ] || SUMMARY=""
SITES="${REF_DIR}/consumer/23andme_v5_sites_dbsnp${CONSUMER_DBSNP_BUILD}.tsv.gz"
[ -s "$SITES" ] || SITES=""
GENES="${REF_DIR}/gencode.v${GENCODE_RELEASE}.basic.genes.gtf"
[ -s "$GENES" ] || GENES=""

echo "=== Genome lookup: ${SAMPLE} ==="
echo "Genotypes:  ${SHOWN}"
echo "Annotation: ${ANN:-none (step 13 writes vep/${SAMPLE}_vep.vcf.gz)}"
echo "Reports:    ${SUMMARY:-none (generate-report.sh writes summary.json)}"
if [ -n "$ANN_OLDER" ]; then
  echo "WARNING: the annotation is older than ${ANN_OLDER}; its genotypes and ClinVar rows may come from an earlier callset. Rerun step 13 (and 30)."
fi
echo ""

# og runs in OG_IMAGE (it needs no tool of its own; any image would do),
# which sees GENOME_DIR at /genome and, when REF_DIR is elsewhere, REF_DIR
# read-only at /pgp-ref.
MOUNTS=(-v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets:/pgp-assets:ro")
ref_c() {
  case "$1" in
    "${GENOME_DIR}"/*) cpath "$1" ;;
    *) printf '/pgp-ref%s' "${1#"$REF_DIR"}" ;;
  esac
}
case "$REF_DIR/" in
  "${GENOME_DIR}"/*) ;;
  *) [ -d "$REF_DIR" ] && MOUNTS+=(-v "${REF_DIR}:/pgp-ref:ro") ;;
esac

if [[ -n $CHECKED_INPUT_DIR && $GVCF == "$CHECKED_INPUT_DIR/"* ]]; then
  check_abs=$(cd "$CHECKED_INPUT_DIR" && pwd)
  gvcf_c="${CHECKED_INPUT_CONTAINER}/${GVCF#"$CHECKED_INPUT_DIR"/}"
  # og reads the private copy region by region only through the index it
  # builds for it here; it reads no other index.
  own_vcf_index "$gvcf_c" -v "${check_abs}:${CHECKED_INPUT_CONTAINER}" \
    || echo "NOTE: could not index the private copy of ${SHOWN}; reading it whole."
  MOUNTS+=(-v "${check_abs}:${CHECKED_INPUT_CONTAINER}:ro")
else
  gvcf_c=$(cpath "$GVCF")
fi
# A gene answer also counts its coding exons (assets/callability_exons.tsv,
# the MANE Select coding exons step 16b checks).
ARGS=(--gvcf "$gvcf_c" --gvcf-name "$(cpath "$SHOWN")" --table /pgp-assets/traits.tsv --table /pgp-assets/bloodtype_markers.tsv
  --exons /pgp-assets/callability_exons.tsv)
[ -z "$ANN" ] || ARGS+=(--annotated "$(cpath "$ANN")")
[ -z "$ANN_OLDER" ] || ARGS+=(--annotated-older-than "$ANN_OLDER")
[ -z "$SUMMARY" ] || ARGS+=(--summary "$(cpath "$SUMMARY")")
[ -z "$SITES" ] || ARGS+=(--sites "$(ref_c "$SITES")")
[ -z "$GENES" ] || ARGS+=(--genes "$(ref_c "$GENES")")
ARGS+=(--sample "$SAMPLE")
[ -z "${LOOKUP_VCF_SAMPLE:-}" ] || ARGS+=(--sample-alias "$LOOKUP_VCF_SAMPLE")

# Each answer ends with a blank line. The exit code is the last failing
# query's: 3 for one found nowhere, 2 for one that is not a query.
rc=0
run_in "${MOUNTS[@]}" --cpus 2 --memory 1g "$OG_IMAGE" \
  /pgp-bin/og lookup "$VERB" "${ARGS[@]}" -- "$@" || rc=$?
exit "$rc"
