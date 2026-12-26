# Keep the VCF header and the records whose one sample has a fully called
# genotype (every allele a number: 0/1, 1|1, 0/0). A record with a missing
# allele (./., ./1) adds nothing to a score, but pgsc_calc matches on the
# variant table alone, so it would still count toward the score's overlap.
# This filter is for VCF input. For gVCF input, og prs sites checks the genotype.
/^#/ { print; next }
{
  n = split($9, tags, ":")
  split($10, values, ":")
  gt = ""
  for (i = 1; i <= n; i++) if (tags[i] == "GT") gt = values[i]
  if (gt ~ /^[0-9]+([\/|][0-9]+)*$/) print
}
