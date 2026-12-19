# The chrM positions too shallow to call, as a BED for bcftools consensus
# --mask (they become N in the mtDNA FASTA). Reads "POS<TAB>DP" lines, from
# bcftools mpileup -a FORMAT/DP | bcftools query -f '%POS\t[%DP]\n'; a
# position with no line has no read. Variables: len, the length of chrM;
# min, the depth a position needs (10); chrom, the name in the FASTA.
# A position listed twice (a SNV and an indel record) takes its larger depth.
BEGIN { FS = OFS = "\t"; if (!len || !min || chrom == "") { print "mito-depth-mask.awk: set len, min and chrom" > "/dev/stderr"; exit 2 } }
$1 ~ /^[0-9]+$/ && $2 ~ /^[0-9]+$/ { if ($2 + 0 > dp[$1 + 0]) dp[$1 + 0] = $2 + 0 }
END {
    start = 0
    for (p = 1; p <= len; p++) {
        low = (dp[p] + 0 < min)
        if (low && !start) start = p
        if (!low && start) { print chrom, start - 1, p - 1; start = 0 }
    }
    if (start) print chrom, start - 1, len
}
