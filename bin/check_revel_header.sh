#!/usr/bin/env bash
# Check the REVEL table before vcfanno reads it in step 30 or Nextflow.
set -euo pipefail

revel=${1:?Usage: $0 <revel.tsv.gz>}
# vcfanno can also read a header that tabix skipped with -S. A numeric
# second column identifies the first data row in the indexed layout.
# Reading only the header can close the pipe while gzip is still writing.
header=$({ gzip -dc "$revel" 2>/dev/null || true; } | awk -F'\t' '
  /^#/ { header = $0; next }
  $2 !~ /^[0-9]+$/ { header = $0 }
  { exit }
  END { print header }
')
# Without a header naming ref and alt, vcfanno matches REVEL rows by position
# only, and "max" gives a variant the highest score of every substitution at
# its base: another allele's score.
if [ -z "$header" ]; then
  printf 'ERROR: %s has no '\''#'\'' header line, so vcfanno would match REVEL rows by position only, not by allele.\n' "$revel" >&2
  printf '%s\n' "  Rebuild the table as docs/00-reference-setup.md (REVEL v1.3) shows: header '#chr<TAB>pos<TAB>ref<TAB>alt<TAB>REVEL', then index it with tabix." >&2
  exit 1
fi
if printf '%s\n' "$header" | awk -F'\t' '{
  ref = tolower($3); alt = tolower($4)
  exit !((ref == "ref" || ref == "reference") && (alt == "alt" || alt == "alternate") && tolower($5) ~ /revel/)
}'; then
  exit 0
fi

printf 'ERROR: %s has the header line\n  %s\n' "$revel" "$header" >&2
printf '%s\n' '  vcfanno needs the allele columns in the same positions as the data: chr, pos, ref, alt, REVEL.' >&2
printf '%s\n' "  Rebuild the table as docs/00-reference-setup.md (REVEL v1.3) shows: header '#chr<TAB>pos<TAB>ref<TAB>alt<TAB>REVEL'." >&2
exit 1
