#!/usr/bin/env bash
# Step 30 writes CADD's SNV score to INFO/CADD_PHRED and its indel score to
# INFO/CADD_PHRED_indel. The clinical summary TSV has one CADD_PHRED column,
# and it must show the indel's score, not '.', in both mirrors:
#   - scripts/23-clinical-filter.sh, run through the fake docker. The hook
#     answers the summary's bcftools +split-vep the way bcftools would: one
#     value per score tag the format asks for;
#   - modules/local/clinical_filter/main.nf, its awk run on the same rows.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/sample1/vep"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${GENOME_DIR}/sample1/vep/sample1_vep.vcf.gz"
: > "${GENOME_DIR}/sample1/vep/sample1_vep.vcf.gz.tbi"
use_output_hook

# Two clinical records: an SNV with CADD_PHRED 25 and an indel with
# CADD_PHRED_indel 26. A row: CHROM POS REF ALT GT PGP_IMPACT PGP_GENE PGP_CSQ
# MAX_AF, the score columns, then REVEL AM_CLASS PGP_TX IMPACT Consequence
# PGP_FREQ GQ DP AD PGP_CALL PGP_CALL_WHY.
cat > "${CASE_WORK}/cadd-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
case " $* " in
  # A FILTER check that reads the chip-to-vcf header: the VCF has PASS records.
  *OwnGenome-chip-to-vcf*) echo "1 0 0 0"; exit 0 ;;
  *" +split-vep -l "*) printf '0\tAllele\n1\tConsequence\n2\tIMPACT\n3\tSYMBOL\n4\tCLIN_SIG\n5\tMAX_AF\n'; exit 0 ;;
  *" view -h "*)
    printf '##fileformat=VCFv4.2\n'
    printf '##INFO=<ID=CADD_PHRED,Number=1,Type=Float,Description="CADD">\n'
    printf '##INFO=<ID=CADD_PHRED_indel,Number=1,Type=Float,Description="CADD indel">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
    exit 0 ;;
  *" -s worst -f "*)
    snv='25' indel='.'
    case " $* " in *CADD_PHRED_indel*) snv='25\t.' indel='.\t26' ;; esac
    row() { printf "chr1\t%s\t%s\t%s\t0/1\tLOW\tTESTGENE\t%s\t0.001\t$1\t.\t.\tMANE\tLOW\t%s\trare\t.\t.\t.\tunknown\t.\n" "${@:2}"; }
    row "$snv" 101 A C synonymous_variant synonymous_variant
    row "$indel" 202 A AT intron_variant intron_variant
    exit 0 ;;
esac
exec "${CASE_WORK:?}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/cadd-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/cadd-hook"

# cadd_of TSV: POS=CADD_PHRED of each row, and each row's column count.
cadd_of() {
  awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; h = NF; next}
    {printf "%s%s=%s", (NR > 2 ? "," : ""), $2, $c["CADD_PHRED"]; if (NF != h) bad = bad " " $2 ":" NF}
    END {print ""; if (bad != "") print "columns differ from the header:" bad}' "$1"
}

# --- scripts/23 ----------------------------------------------------------------
run_expect 0 step23 "${SCRIPTS}/23-clinical-filter.sh" sample1
SUMMARY="${GENOME_DIR}/sample1/clinical/sample1_clinical_summary.tsv"
GOT=$(cadd_of "$SUMMARY")
[ "$GOT" = "101=25,202=26" ] || fail "step 23's summary shows CADD_PHRED '${GOT}', want 101=25,202=26"

# --- the Nextflow module ----------------------------------------------------------
# Its awk after the summary's bcftools +split-vep, Groovy escapes undone, on the
# rows the format with both score tags gives.
MOD="${REPO_ROOT}/modules/local/clinical_filter/main.nf"
PROG=$(awk '/^process CLINICAL_FILTER \{/ { on = 1 }
  on && /\| awk -F/ && seen { take = 1 }
  on && /-s worst/ { seen = 1 }
  take { print }
  take && /\}.$/ { exit }' "$MOD")
[ -n "$PROG" ] || fail "cannot find the awk of the module's summary TSV"
# shellcheck disable=SC2016  # the module's text, Groovy escapes included
PROG=$(sed -e 's/^ *| awk -F.\\\\t. //' -e 's/\\\\t/\\t/g' -e 's/\\\$/$/g' <<<"$PROG")
PROG=${PROG#\'}
PROG=${PROG%\'}
{
  printf 'CHROM\tPOS\tREF\tALT\tGT\tIMPACT\tGENE\tConsequence\tMAX_AF\tCADD_PHRED\tREVEL\tAM_CLASS\tTRANSCRIPT\tWORST_IMPACT\tWORST_Consequence\tFREQ_TIER\tGQ\tDP\tAD\tCALL_CHECK\tCALL_WHY\n'
  "${CASE_WORK}/cadd-hook" image bcftools +split-vep x -s worst -f CADD_PHRED_indel | awk -F'\t' "$PROG"
} > "${CASE_WORK}/module.tsv"
GOT=$(cadd_of "${CASE_WORK}/module.tsv")
[ "$GOT" = "101=25,202=26" ] || fail "the module's summary shows CADD_PHRED '${GOT}', want 101=25,202=26"
echo "both mirrors show the indel's CADD score: PASS"
