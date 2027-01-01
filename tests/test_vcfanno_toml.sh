#!/usr/bin/env bash
# Step 30 and Nextflow stage the files differently. Compare the track keys
# and all annotation options after normalizing the two file path templates.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

extract_annotations() {
  # Check the table bindings and the paths emitted by each runner.
  awk -v runner="$2" '
    BEGIN {
      basename["cadd_snv"] = "whole_genome_SNVs.tsv.gz"
      basename["cadd_indel"] = "gnomad.genomes.r4.0.indel.tsv.gz"
      basename["revel"] = "revel_grch38.tsv.gz"
      basename["alphamissense"] = "AlphaMissense_hg38.tsv.gz"
      quote = sprintf("%c", 39)
      for (key in basename) var[key] = toupper(key)
      var["spliceai_snv"] = "SPLICEAI_SNV"
      var["spliceai_indel"] = "SPLICEAI_INDEL"
      for (track in basename) path[track] = "/genome/annotations/" basename[track]
      path["spliceai_snv"] = "/genome/annotations/" quote "\"$(basename \"$SPLICEAI_SNV\")\"" quote
      path["spliceai_indel"] = "/genome/annotations/" quote "\"$(basename \"$SPLICEAI_INDEL\")\"" quote
      if (runner != "bash") for (key in var) path[key] = "${" key "}"
    }
    /^ANNOT_DIR="\$\{GENOME_DIR\}\/annotations"$/ { annotations = 1 }
    /^table [A-Z]/ {
      for (key in basename)
        if ($2 == var[key] && $3 == "\"${ANNOT_DIR}/" basename[key] "\"") bound[key]++
    }
    /^[[:space:]]*if \([a-z_]+\) \{$/ { track = $2; gsub(/[()]/, "", track) }
    /^[[:space:]]*[a-z_]+\)$/ { track = $1; sub(/\)$/, "", track) }
    /\[\[annotation\]\]$/ { print "[[annotation]]"; block = 1; count++; next }
    block && ($0 == "\"\"\"" || $0 == quote) { block = 0; next }
    block && /^file=/ {
      if (!(track in path) || $0 != "file=\"" path[track] "\"" || ++seen[track] != 1) {
        print "Unexpected " runner " path for " track ": " $0 > "/dev/stderr"
        exit 1
      }
      print "file=" track
      next
    }
    block && NF { print }
    END {
      if (!count || block) exit 1
      for (key in var) if (!seen[key]) exit 1
      if (runner == "bash")
        for (key in basename) if (!annotations || bound[key] != 1) {
          print "Missing or incorrect binding for " key > "/dev/stderr"
          exit 1
        }
    }
  ' "$1"
}

extract_annotations "${1:-$ROOT/scripts/30-vcfanno.sh}" bash > "$TMP/bash.toml"
extract_annotations "${2:-$ROOT/modules/local/vcfanno/main.nf}" nextflow > "$TMP/nextflow.toml"
diff -u "$TMP/bash.toml" "$TMP/nextflow.toml"
echo "Step 30 and Nextflow configure the same vcfanno tracks and operations."

# A headerless table is refused: vcfanno would match its rows by position
# only and give a variant another allele's score.
printf 'chr1\t303\tA\tG\t0.9\n' | gzip -c > "$TMP/headerless.tsv.gz"
if "$ROOT/bin/check_revel_header.sh" "$TMP/headerless.tsv.gz" 2> "$TMP/notice"; then
  echo "FAIL: a headerless REVEL table was accepted" >&2
  exit 1
fi
grep -q 'has no .*header line' "$TMP/notice"
grep -q 'Rebuild the table' "$TMP/notice"
