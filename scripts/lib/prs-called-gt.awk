# Keep the VCF header and the records whose one sample has a fully called
# genotype (every allele a number: 0/1, 1|1, 0/0). A record with a missing
# allele (./., ./1) adds nothing to a score, but pgsc_calc matches on the
# variant table alone, so it would still count toward the score's overlap.
# The gVCF path drops these records in gvcf-panel-sites.sh by the same rule.
/^#/ { print; next }
{
  n = split($9, tags, ":")
  split($10, values, ":")
  gt = ""
  for (i = 1; i <= n; i++) if (tags[i] == "GT") gt = values[i]
  if (gt ~ /^[0-9]+([\/|][0-9]+)*$/) print
}
