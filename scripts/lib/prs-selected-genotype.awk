# Keep the VCF header and records with a usable value in the selected field.
# DS mode accepts dosage calls even when GT is missing or absent. GT mode keeps
# only records whose one sample has a fully called genotype.
/^#/ { print; next }
{
  n = split($9, tags, ":")
  split($10, values, ":")
  if (genotype_field == "DS") {
    ds = ""
    for (i = 1; i <= n; i++) if (tags[i] == "DS") ds = values[i]
    if (ds ~ /^[-+]?[0-9]+([.][0-9]*)?([eE][-+]?[0-9]+)?$/ ||
        ds ~ /^[-+]?[.][0-9]+([eE][-+]?[0-9]+)?$/) print
    next
  }
  gt = ""
  for (i = 1; i <= n; i++) if (tags[i] == "GT") gt = values[i]
  if (gt ~ /^[0-9]+([\/|][0-9]+)*$/) print
}
