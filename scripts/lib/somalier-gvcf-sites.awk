# somalier-gvcf-sites.awk: keep the gVCF records somalier extract may read
# without counting reads for the wrong allele.
#
#   awk -f somalier-gvcf-sites.awk SITES_VCF GVCF > FILTERED_VCF
#
# SITES_VCF is somalier's sites VCF, uncompressed (CHROM POS ID REF ALT);
# GVCF is one sample's gVCF, uncompressed ("-" for standard input).
#
# somalier 0.3.7 takes the record at a site whose REF and first ALT are the
# site's two alleles, else any record there with a symbolic ALT, and reads
# its first two AD values as the reference and the site's ALT. DeepVariant
# writes <*> on its variant records too, so a call of another ALT at a site
# (A>G,<*> at an A>C site) or a deletion over it was read as the site's ALT.
# somalier also looks one base past the site (POS to POS+1) and reads a
# reference block it finds there as reference reads of the site.
# Kept: the header; reference blocks (one ALT, <*>, <NON_REF> or "."), except
# one that starts one base after a site; and a record that starts at a site
# with the site's two alleles as REF and first ALT. Any other record is
# dropped, so somalier finds nothing there and the site is unknown for that
# sample. A block dropped that way leaves a site inside it unknown as well:
# the safe direction.
BEGIN { FS = OFS = "\t" }
FNR == NR {
  if ($0 !~ /^#/) { site[$1 SUBSEP $2] = $4 SUBSEP $5 }
  next
}
/^#/ { print; next }
$5 == "<*>" || $5 == "<NON_REF>" || $5 == "." {
  if (!(($1 SUBSEP ($2 - 1)) in site)) print
  next
}
($1 SUBSEP $2) in site {
  split(site[$1 SUBSEP $2], ab, SUBSEP)
  alt1 = $5
  sub(/,.*/, "", alt1)
  if (($4 == ab[1] && alt1 == ab[2]) || ($4 == ab[2] && alt1 == ab[1])) print
}
