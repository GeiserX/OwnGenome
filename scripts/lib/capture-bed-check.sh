#!/usr/bin/env bash
# capture-bed-check.sh BED FAI [NAME]: does the capture BED of an exome fit the
# build of the reference whose .fai is FAI (GRCh38)?
#
# Contig names do not tell the build: UCSC's hg19 and hg38 both name the
# chromosomes chr1..chrX, so a kit's hg19 BED passes a check of names. Its
# coordinates are GRCh37's, and DeepVariant (main.nf) would call, and mosdepth
# (main.nf, step 16b) measure, regions that are not the kit's targets. This
# check stops such a BED in two ways:
#   - an interval that ends past the end of its contig in the reference.
#     Such an interval does not fit the reference: the BED may be from
#     another build (GRCh37's chromosomes 1, 9, 10, 19, 21 and 22, among
#     others, are longer than GRCh38's, and a whole-exome kit has targets
#     near their ends: COL6A1 on chr21, SHANK3 on chr22), or the interval is
#     wrong. Contigs the reference does not have are not checked (a kit BED
#     may list alt contigs).
#   - a track or browser line whose own db= attribute declares an older
#     build (`db=hg19`, hg18, GRCh37, b37, hs37d5). The line is read as UCSC
#     custom-track attributes (https://genome.ucsc.edu/goldenPath/help/customTrack.html#TRACK):
#     name=value pairs, a value in double or single quotes taken whole, so a
#     db= inside a quoted description is text, not a declaration. The
#     attribute wins over any other mention, so `db=hg19 description="convert
#     to hg38"` stops and `description="was db=hg19" db=hg38` passes.
#   - with no db= declaration, a track, browser or # header line that names
#     an older build while no header line names hg38 or GRCh38.
# A BED of the right build with no such line, or a small hg19 panel far from
# the contig ends, passes: the report then flags a low on-target depth.
#
# Exit 0 when the BED passes; 1 with the reason on stdout when it does not;
# 2 when it cannot be read. A missing FAI skips the length check. A BED that
# ends in .gz is read through gzip (bgzip is gzip). BED `-` reads the BED,
# uncompressed, from stdin: main.nf passes the text it already read, so a BED
# in object storage is checked too. NAME is how the messages name the BED
# (default BED).
set -euo pipefail

BED=${1:?Usage: $0 <capture.bed[.gz]> <reference.fasta.fai>}
FAI=${2:?Usage: $0 <capture.bed[.gz]> <reference.fasta.fai>}
NAME=${3:-$BED}

if [ "$BED" != - ] && [ ! -r "$BED" ]; then
  echo "cannot read the capture BED ${NAME}" >&2
  exit 2
fi
[ -r "$FAI" ] || FAI=/dev/null

read_bed() {
  case "$BED" in
    -) cat ;;
    *.gz) gzip -dc -- "$BED" ;;
    *) cat -- "$BED" ;;
  esac
}

LIFT="Get the kit's GRCh38 (hg38) BED from the vendor, or convert this one with UCSC liftOver or CrossMap and the hg19ToHg38 chain (docs/wes-guide.md)."

set +o pipefail
read_bed | awk -F'\t' -v fai="$FAI" -v bed="$NAME" -v lift="$LIFT" '
BEGIN {
  while ((getline line < fai) > 0) {
    split(line, f, "\t")
    if (f[2] ~ /^[0-9]+$/) len[f[1]] = f[2] + 0
  }
}
# The value of the db= attribute of a track or browser line, lowercased, or ""
# when it has none. The line is name=value pairs after the keyword; a value
# that starts with a double or single quote runs to the matching quote.
function topdb(s,    n, i, c, key, val, q) {
  sub(/^[ \t]*(track|browser)/, "", s)
  n = length(s); i = 1
  while (i <= n) {
    while (i <= n && substr(s, i, 1) ~ /[ \t]/) i++
    key = ""
    while (i <= n && substr(s, i, 1) !~ /[ \t=]/) { key = key substr(s, i, 1); i++ }
    if (i > n || substr(s, i, 1) != "=") continue
    i++
    val = ""; c = substr(s, i, 1)
    if (c == "\"" || c == "\047") {
      q = c; i++
      while (i <= n && substr(s, i, 1) != q) { val = val substr(s, i, 1); i++ }
      i++
    } else {
      while (i <= n && substr(s, i, 1) !~ /[ \t]/) { val = val substr(s, i, 1); i++ }
    }
    if (tolower(key) == "db") return tolower(val)
  }
  return ""
}
{ sub(/\r$/, "") }
/^(track|browser|#)/ {
  low = tolower($0)
  # The db= attribute of a track or browser line declares the build.
  db = low ~ /^(track|browser)/ ? topdb($0) : ""
  if (db ~ /^(hg19|hg18|grch37|b37|hs37d5)$/) { if (declared_old == "") declared_old = $0 }
  else if (db ~ /^(hg38|grch38)$/) declared_new = 1
  if (low ~ /(hg38|grch38)/) newer = 1
  if (old == "" && low ~ /(^|[^a-z0-9])(hg19|hg18|grch37|b37|hs37d5)([^a-z0-9]|$)/) old = $0
  next
}
NF >= 3 && ($1 in len) && $3 ~ /^[0-9]+$/ && $3 + 0 > len[$1] {
  past++
  if (first == "") first = $1 ":" $2 "-" $3 " (" $1 " is " len[$1] " bp in the reference)"
}
END {
  if (past) {
    printf "capture BED %s: %d interval(s) end past the end of their contig in the reference, the first %s. ", bed, past, first
    printf "Such an interval does not fit the reference (GRCh38). The BED may be from another build, such as GRCh37/hg19, whose chromosomes 1, 9, 10, 19, 21 and 22, among others, are longer, or the interval may be wrong. "
    printf "Either way DeepVariant would call, and mosdepth measure, regions that are not the kit targets in GRCh38. "
    printf "Check the build of the BED first. If it is not GRCh38: %s Renaming contigs does not convert a BED. If it is GRCh38, correct or remove the intervals past the contig ends.\n", lift
    exit 1
  }
  if (declared_old != "") {
    printf "capture BED %s: its header declares another build than the reference (GRCh38): \"%s\". ", bed, substr(declared_old, 1, 120)
    printf "Its coordinates would not be the kit targets in GRCh38: DeepVariant would call, and mosdepth measure, the wrong regions. "
    printf "%s If the BED is already GRCh38, set db=hg38 in that line.\n", lift
    exit 1
  }
  if (old != "" && !newer && !declared_new) {
    printf "capture BED %s: its header names another build than the reference (GRCh38): \"%s\". ", bed, substr(old, 1, 120)
    printf "Its coordinates would not be the kit targets in GRCh38: DeepVariant would call, and mosdepth measure, the wrong regions. "
    printf "%s If the BED is already GRCh38, delete that header line.\n", lift
    exit 1
  }
}'
status=("${PIPESTATUS[@]}")
if [ "${status[0]}" -ne 0 ]; then
  echo "cannot read the capture BED ${NAME}" >&2
  exit 2
fi
exit "${status[1]}"
