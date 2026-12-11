#!/usr/bin/env bash
# Run both step 31 predictor awk programs on the same VCF. SpliceAI can
# carry other alleles from the score record even when the input ALT is split.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

cat > "${WORK}/scores.vcf" <<'VCF'
##fileformat=VCFv4.2
##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAI scores">
##INFO=<ID=SpliceAI_indel,Number=.,Type=String,Description="SpliceAI indel scores">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	split_c	A	C	.	PASS	SpliceAI=C|GENE1|0.01|0.00|0.00|0.00|1|2|3|4,G|GENE1|0.80|0.00|0.00|0.00|1|2|3|4
chr1	100	split_g	A	G	.	PASS	SpliceAI=C|GENE1|0.01|0.00|0.00|0.00|1|2|3|4,G|GENE1|0.80|0.00|0.00|0.00|1|2|3|4
chr1	200	multi_alt	A	C,G	.	PASS	SpliceAI=G|GENE1|0.00|0.20|0.00|0.00|1|2|3|4
chr1	300	indel_other	AT	A	.	PASS	SpliceAI_indel=ATT|GENE2|0.00|0.00|0.30|0.00|1|2|3|4
chr1	400	indel_own	AT	A	.	PASS	SpliceAI_indel=A|GENE2|0.00|0.00|0.19|0.00|1|2|3|4,A|GENE3|0.00|0.00|0.00|0.30|1|2|3|4
chr1	500	no_allele	A	T	.	PASS	SpliceAI=.|GENE1|0.80|0.00|0.00|0.00|1|2|3|4
VCF

shell_program=$(sed -n '/^ *SPLICEAI_AWK=/,/^ *}'"'"'$/p' "${REPO}/scripts/31-slivar.sh" \
    | sed -e "1s/^.*='//" -e "\$s/'\$//")
nextflow_program=$(sed -n '/^ *spliceai_mark()/,/^    }/p' "${REPO}/modules/local/slivar/main.nf" \
    | sed -n '/awk -F/,/^ *}'"'"'$/p' \
    | sed -e "1s/^.*'BEGIN/BEGIN/" -e "\$s/'\$//" \
          -e 's/\\\$/$/g' -e 's/\\\\/\\/g')

want="split_g,multi_alt,indel_own"
failed=0
check_marks() {
    local source=$1 program=$2 got
    got=$(awk -F'\t' "$program" "${WORK}/scores.vcf" \
        | awk -F'\t' '!/^#/ && $8 ~ /;PGP_SPLICEAI$/ { print $3 }' | paste -sd, -)
    if [ "$got" = "$want" ]; then
        echo "ok: $source marks $got"
    else
        echo "FAIL: $source marks '${got}', expected '${want}'"
        failed=1
    fi
}

check_marks scripts/31-slivar.sh "$shell_program"
check_marks modules/local/slivar/main.nf "$nextflow_program"
[ "$failed" -eq 0 ]
