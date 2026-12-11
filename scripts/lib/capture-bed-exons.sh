#!/usr/bin/env bash
# capture-bed-exons.sh BED EXONS [NAME]: how much of an exome's capture BED lies
# on GENCODE's GRCh38 exons (setup.sh installs them as
# reference/gencode.v<release>.basic.exons.bed)?
#
# capture-bed-check.sh stops a BED with an interval past the end of its contig
# in GRCh38, or a header that names an older build. A GRCh37/hg19 BED with
# neither passes it: a header without a build, and intervals that all fit
# inside GRCh38's contigs. Its targets then sit where GRCh37 has the exons,
# which in GRCh38 is mostly intron and intergenic sequence: DeepVariant calls,
# and mosdepth measures, regions that are not the kit's targets, and the mean
# depth over them can still look normal when reads cover them. An exome kit
# targets exons, so most of the bases of a GRCh38 kit BED lie on GENCODE
# exons, and still about a third of them when the BED is padded by 100 bp on
# each side. Shifted to another build's coordinates, the same targets land on
# exons by chance only. This check warns when fewer than a quarter of the
# BED's bases do.
#
# It warns and does not stop: a panel of non-coding regions has few bases on
# exons by design. For such a panel, CAPTURE_BED_PANEL=1 (Nextflow:
# --capture_bed_panel) skips the check; the callers read that, not this script.
#
# Prints the warning on stdout, and nothing when the BED passes or has no base
# on a contig of the exon BED. Exit 0; 2 when a file cannot be read. BED `-`
# reads the BED, uncompressed, from stdin; a file ending in .gz is read through
# gzip (bgzip is gzip). NAME is how the warning names the BED (default BED).
set -euo pipefail

BED=${1:?Usage: $0 <capture.bed[.gz]|-> <exons.bed[.gz]> [name]}
EXONS=${2:?Usage: $0 <capture.bed[.gz]|-> <exons.bed[.gz]> [name]}
NAME=${3:-$BED}

for f in "$BED" "$EXONS"; do
  if [ "$f" != - ] && [ ! -r "$f" ]; then
    echo "cannot read ${f}" >&2
    exit 2
  fi
done

read_file() {
  case "$1" in
    -) cat ;;
    *.gz) gzip -dc -- "$1" ;;
    *) cat -- "$1" ;;
  esac
}

# Each interval becomes two events, its start (+1) and its end (-1), tagged c
# (capture) or e (exon). Sorted by contig and position, one pass then counts
# the bases inside some capture interval, and of those the bases inside some
# exon too: overlapping intervals of either file count each base once.
events() {
  awk -F'\t' -v OFS='\t' -v tag="$1" '
    { sub(/\r$/, "") }
    /^(track|browser|#)/ { next }
    NF >= 3 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 + 0 > $2 + 0 {
      print $1, $2, 1, tag
      print $1, $3, -1, tag
    }'
}

if ! counts=$(
  set -o pipefail
  { read_file "$BED" | events c && read_file "$EXONS" | events e; } |
    LC_ALL=C sort -t "$(printf '\t')" -k1,1 -k2,2n |
    awk -F'\t' '
      $1 != chrom { chrom = $1; c = 0; e = 0; prev = $2 }
      {
        if (c > 0) { cap[chrom] += $2 - prev; if (e > 0) on[chrom] += $2 - prev }
        prev = $2
        if ($4 == "c") c += $3; else { e += $3; has_exons[chrom] = 1 }
      }
      END {
        for (k in cap) if (k in has_exons) { total += cap[k]; hit += on[k] }
        printf "%d\t%d\n", total, hit
      }'
); then
  echo "cannot read the capture BED ${NAME} or the exon BED ${EXONS}" >&2
  exit 2
fi

awk -F'\t' -v bed="$NAME" '
  $1 > 0 && $2 * 4 < $1 {
    printf "capture BED %s: only %.1f%% of its bases (%d of %d bp on contigs with GENCODE exons) lie on GENCODE'"'"'s GRCh38 exons, where most of the bases of a GRCh38 exome kit BED do. ", bed, 100 * $2 / $1, $2, $1
    printf "Its coordinates may be from another build (GRCh37/hg19) whose intervals still fit inside GRCh38'"'"'s contigs: DeepVariant would then call, and mosdepth measure, regions that are not the kit'"'"'s targets, and the mean depth over them can still look normal. "
    printf "Check the build of the BED. If it is not GRCh38, get the kit'"'"'s GRCh38 (hg38) BED from the vendor, or convert this one with UCSC liftOver or CrossMap and the hg19ToHg38 chain (docs/wes-guide.md). "
    printf "If it is a GRCh38 panel of non-coding regions, set CAPTURE_BED_PANEL=1 (Nextflow: --capture_bed_panel) to skip this check.\n"
  }' <<<"$counts"
