#!/usr/bin/env bash
# build-refget-table.sh: write assets/ownhealth/grch38_refget.tsv, the GA4GH refget identifier
# (sha512t24u of the upper-case sequence, "SQ.") and MD5 of each GRCh38 chromosome. og facts
# names the sequence of every VRS identifier it writes by these (rust/crates/og-facts/src/vrs.rs).
# The no-ALT analysis set the pipeline runs masks parts of chr5, chr14, chr19, chr21, chr22 and
# chrY, and setup.sh --masked-reference masks more, so the digest of the reference on disk is not
# GRCh38's for those; the RefSeq sequences are. The table also holds the identifiers of these two
# copies (refget_no_alt, refget_no_alt_masked): og facts refuses a reference with any other bases.
#
# Usage: scripts/ci/build-refget-table.sh [OUT]   (default assets/ownhealth/grch38_refget.tsv)
# CHROMS="21 MT" limits it to those chromosomes, to check a few rows against the table; it then
# needs an OUT other than the checked-in table, which it would otherwise cut to those rows.
# Downloads NCBI's GRCh38 (GCF_000001405.26) chromosome FASTA, about 950 MB, one at a time, and
# its no-ALT analysis set, about 870 MB (3 GB of temporary files). The masked regions are those of
# GRC_EXCLUSIONS_URL (versions.env), checked against GRC_EXCLUSIONS_SHA256.
# Needs curl, gzip, awk, dd, openssl, base64, sha256sum or shasum, and md5sum or md5.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd -P)"
TABLE=${REPO}/assets/ownhealth/grch38_refget.tsv
OUT=${1:-$TABLE}
# The physical path (pwd -P), so a symlinked folder cannot hide the table.
if [ -n "${CHROMS:-}" ] && { [ $# -eq 0 ] || [ "$(cd "$(dirname "$OUT")" 2>/dev/null && pwd -P)/$(basename "$OUT")" = "$TABLE" ]; }; then
  echo "ERROR: CHROMS writes only some chromosomes: give an OUT other than ${TABLE}" >&2
  exit 2
fi
[ ! -d "$OUT" ] || { echo "ERROR: ${OUT} is a folder; give the table's file name" >&2; exit 2; }
BASE=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.26_GRCh38
STRUCT=${BASE}/GCF_000001405.26_GRCh38_assembly_structure
NO_ALT=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
# shellcheck source=../../versions.env
. "${REPO}/versions.env"
WORK=$(mktemp -d)
PART=""
trap 'rm -rf "$WORK"; [ -z "$PART" ] || rm -f "$PART"' EXIT
# This run's own staging file beside OUT, so two runs never write one file.
PART=$(mktemp "${OUT}.XXXXXX")

md5_of() { if command -v md5sum >/dev/null; then md5sum | cut -d' ' -f1; else md5 -q; fi; }
sha256_of() { if command -v sha256sum >/dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1; }
get() { curl -sfL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 "$1" -o "$2"; }
# refget_of FILE: the refget identifier of the upper-case bases in FILE, or a stop. set -e does
# not hold inside $( ), so it checks each command itself.
refget_of() {
  local id
  openssl dgst -sha512 -binary < "$1" > "${WORK}/sha512" &&
    id=$(head -c 24 "${WORK}/sha512" | base64 | tr '+/' '-_') &&
    [[ $id =~ ^[A-Za-z0-9_-]{32}$ ]] || { echo "ERROR: no refget identifier for ${1##*/}" >&2; return 1; }
  printf 'SQ.%s' "$id"
}

get "${BASE}/GCF_000001405.26_GRCh38_assembly_report.txt" "${WORK}/report.txt"
get "$GRC_EXCLUSIONS_URL" "${WORK}/masked.bed"
[ "$(sha256_of "${WORK}/masked.bed")" = "$GRC_EXCLUSIONS_SHA256" ] || { echo "ERROR: ${GRC_EXCLUSIONS_URL} does not match GRC_EXCLUSIONS_SHA256" >&2; exit 1; }
# One file of upper-case bases per chromosome of the analysis set.
mkdir "${WORK}/no_alt"
get "$NO_ALT" "${WORK}/no_alt.fna.gz"
gzip -dc "${WORK}/no_alt.fna.gz" | LC_ALL=C awk -v dir="${WORK}/no_alt/" '
  /^>/ {if (out) close(out); out = $1 ~ /^>chr([0-9]+|X|Y|M)$/ ? dir substr($1, 2) : ""; next}
  out {printf "%s", toupper($0) > out}'
rm "${WORK}/no_alt.fna.gz"
{
  echo "# assets/ownhealth/grch38_refget.tsv: the GA4GH refget identifier and MD5 of each GRCh38 chromosome."
  echo "# og facts writes VRS identifiers on these sequences. Written by scripts/ci/build-refget-table.sh from"
  echo "# NCBI's RefSeq GRCh38 chromosome FASTA (GCF_000001405.26), upper-cased; refget is sha512t24u (the"
  echo "# first 24 bytes of SHA-512, base64url), md5 is the M5 tag a .dict gives. Lengths from the assembly report."
  echo "# refget_no_alt and refget_no_alt_masked are the identifiers of the same chromosome in NCBI's no-ALT"
  echo "# analysis set and in the copy setup.sh --masked-reference makes of it, which set some stretches to N."
  echo "# og facts refuses a reference with a chromosome that has none of the three."
  printf 'chrom\taccession\tlength\trefget\tmd5\trefget_no_alt\trefget_no_alt_masked\n'
  for c in ${CHROMS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y MT}; do
    if [ "$c" = MT ]; then url=${STRUCT}/non-nuclear/assembled_chromosomes/FASTA/chrMT.fna.gz; name=chrM
    else url=${STRUCT}/Primary_Assembly/assembled_chromosomes/FASTA/chr${c}.fna.gz; name=chr${c}; fi
    get "$url" "${WORK}/chr.fna.gz"
    gzip -dc "${WORK}/chr.fna.gz" | grep -v '^>' | tr -d '\n' | LC_ALL=C tr '[:lower:]' '[:upper:]' > "${WORK}/seq"
    acc=$(gzip -dc "${WORK}/chr.fna.gz" | sed -n '1s/^>\([^ ]*\).*/\1/p')
    len=$(awk -F'\t' -v a="$acc" '$7 == a {print $9}' "${WORK}/report.txt")
    [ "$len" = "$(wc -c < "${WORK}/seq" | tr -d ' ')" ] || { echo "ERROR: ${name}: length differs from the assembly report" >&2; exit 1; }
    refget=$(refget_of "${WORK}/seq")
    md5=$(md5_of < "${WORK}/seq")
    [ "${#md5}" -eq 32 ] || { echo "ERROR: ${name}: no MD5" >&2; exit 1; }
    copy=${WORK}/no_alt/${name}
    [ "$(wc -c 2>/dev/null < "$copy" | tr -d ' ')" = "$len" ] || { echo "ERROR: ${name}: the analysis set's copy has another length" >&2; exit 1; }
    no_alt=$(refget_of "$copy")
    # Through a file: a failure inside < <( ) would not stop the script.
    awk -v c="$name" '$1 == c {print $1, $2, $3}' "${WORK}/masked.bed" > "${WORK}/regions"
    while read -r _ start end; do
      head -c $((end - start)) /dev/zero | tr '\0' N | dd of="$copy" bs=1 seek="$start" conv=notrunc 2>/dev/null
    done < "${WORK}/regions"
    [ "$(wc -c < "$copy" | tr -d ' ')" = "$len" ] || { echo "ERROR: ${name}: a masked region ends past the chromosome" >&2; exit 1; }
    masked=$(refget_of "$copy")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$acc" "$len" "$refget" "$md5" "$no_alt" "$masked"
  done
} > "$PART"
chmod 644 "$PART"
mv "$PART" "$OUT"
echo "wrote ${OUT}"
