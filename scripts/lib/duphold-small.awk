# Tag short DEL/DUP calls before the depth filter. Keep FILTER and FORMAT intact.
BEGIN { FS = OFS = "\t" }
/^##INFO=<ID=DH_SMALL,/ { next }
/^#CHROM/ {
    print "##INFO=<ID=DH_SMALL,Number=0,Type=Flag,Description=\"DEL or DUP up to 300 bp: duphold depth thresholds not applied\">"
}
/^#/ { print; next }
{
    len = end = 0
    type = ""
    n = split($8, fields, ";")
    info = ""
    for (i = 1; i <= n; i++) {
        f = fields[i]
        if (f == "DH_SMALL" || f == "." || f == "") continue
        if (f ~ /^SVTYPE=/) type = substr(f, 8)
        if (f ~ /^END=[0-9]+$/) end = substr(f, 5) + 0
        if (f ~ /^SVLEN=-?[0-9]+$/) len = substr(f, 7) + 0
        info = info (info == "" ? "" : ";") f
    }
    if (len < 0) len = -len
    if (!len && end > $2) len = end - $2
    if ((type == "DEL" || type == "DUP") && len > 0 && len <= 300) info = info ";DH_SMALL"
    $8 = info == "" ? "." : info
    print
}
