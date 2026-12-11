#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# pgsc_calc's own score file (<set>_pgs.txt.gz) keeps a percentile and
# Z-scores for a score whose percentile og prs table withholds, such as the
# Alzheimer's score PGS000334 when an APOE site has no called genotype. Both
# runners put the hold beside that file as <set>_pgs_withheld.tsv:
#   - the PRS_SUMMARY process of modules/local/prs/main.nf: its og prs table
#     command, rendered and run here with og on a pgsc_calc folder that holds
#     PGS000334 (rs7412 not called) and PGS000018 (nothing required). The list
#     names PGS000334 only, and PRS_SUMMARY publishes it beside the score file;
#   - scripts/25-prs.sh passes the same --held-out path inside its pgsc_calc
#     folder (tests/fake-docker/prs-scores-and-run-options-rerun.sh).
# Needs og (scripts/setup.sh --og). Without it the test is skipped with a
# note; with OG_REQUIRED set, the skip is a failure.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
OG=${OG:-${REPO}/bin/og}
if [ ! -x "$OG" ]; then
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: no og at ${OG}"; exit 1; fi
  echo "SKIP: no og at ${OG} (scripts/setup.sh --og)"; exit 0
fi
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

MODULE="${REPO}/modules/local/prs/main.nf"
cd "$WORK"

# --- og prs format's folder: two scores, PGS000334 needing both APOE sites ----------
mkdir -p pgs
score() {
  printf '#pgs_id=%s\n#trait_reported=%s\n#genome_build=GRCh38\nchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\n' "$1" "$2"
  printf '19\t44908684\tC\tT\t1\n19\t44908822\tT\tC\t1\n'
}
score PGS000334 "Alzheimer disease" | gzip -c > pgs/PGS000334.txt.gz
score PGS000018 "Coronary artery disease" | gzip -c > pgs/PGS000018.txt.gz
printf 'pgs_id\tchrx_rows\tchrx\nPGS000334\t0\t\nPGS000018\t0\t\n' > pgs/chrx_rows.tsv
printf 'pgs_id\tapplies_to\tambiguous_rows\tambiguous\nPGS000334\t\t0\tdropped\nPGS000018\t\t0\tdropped\n' > pgs/score_notes.tsv
printf 'pgs_id\tppm_id\tancestry\teffect\n' > pgs/score_evaluations.tsv
printf 'pgs_id\tlocus\tchrom\tpos\nPGS000334\trs429358\t19\t44908684\nPGS000334\trs7412\t19\t44908822\n' > pgs/score_required.tsv

# --- pgsc_calc's folder with the panel: both scores matched, both with a percentile ----
R=results/sample
mkdir -p "${R}/match" "${R}/score"
printf 'dataset,accession,match_status,count\nsample,PGS000334,matched,2\nsample,PGS000018,matched,2\n' > "${R}/match/sample_summary.csv"
{
  echo 'row_nr,accession,chr_name,chr_position,effect_allele,other_allele,REF,ALT,match_status,dataset'
  for id in PGS000334 PGS000018; do
    echo "0,${id},19,44908684,C,T,T,C,matched,sample"
    echo "1,${id},19,44908822,T,C,C,T,matched,sample"
  done
} | gzip -c > "${R}/match/sample_log.csv.gz"
printf 'sampleset\tFID\tIID\tPGS\tSUM\tZ_MostSimilarPop\tpercentile_MostSimilarPop\tZ_norm1\tZ_norm2\nsample\tS\tS\tPGS000334\t1.0\t1.6\t94.4\t1.5\t1.4\nsample\tS\tS\tPGS000018\t0.5\t-0.2\t40.0\t-0.2\t-0.1\n' \
  | gzip -c > "${R}/score/sample_pgs.txt.gz"
printf 'sampleset\tFID\tIID\tPC1\tPC2\tRF_P_AFR\tRF_P_EUR\tMostSimilarPop\tMostSimilarPop_LowConfidence\tREFERENCE\nsample\tS\tS\t0.01\t-0.03\t0.05\t0.95\tEUR\tFalse\tFalse\n' \
  | gzip -c > "${R}/score/sample_popsimilarity.txt.gz"

# --- the genotypes pgsc_calc scored: rs429358 called, rs7412 not, and a reference call
# (a gVCF-expanded input, so only the APOE hold applies) -----------------------------------
mkdir -p target
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n19\t44908684\t.\tT\tC\t.\tPASS\t.\tGT:GQ\t0/1:30\n19\t44908822\t.\tC\tT\t.\tPASS\t.\tGT:GQ\t./.:30\n19\t44909000\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0/0:30\n' \
  | gzip -c > target/target.vcf.gz

# --- PRS_SUMMARY's og prs table command, rendered for sample S with the panel ---------
awk '/^process PRS_SUMMARY/ {p = 1} p && /FLAGS=\(\)/ {s = 1} s {print} s && /--held-out/ {exit}' "$MODULE" > cmd.nf
grep -q -- '--held-out sample_pgs_withheld.tsv' cmd.nf || fail "PRS_SUMMARY does not pass --held-out sample_pgs_withheld.tsv"
# The Groovy placeholders and escapes are literal text to replace.
# shellcheck disable=SC2016
sed -e 's/\${meta\.id}/S/g' -e 's/\${results}/results/g' -e 's/\${input_kind}/gvcf/g' \
    -e "s/'\${sex}'/''/g" -e 's#\${target}#target/target.vcf.gz#g' \
    -e "s/\${anc}/--panel 'p' --ancestry-out S_ancestry.tsv/g" \
    -e 's/\\\$/$/g' -e 's/\\\\$/\\/' -e 's/^\( *\)og prs table/\1"$OG" prs table/' cmd.nf > cmd.sh
OG="$OG" bash cmd.sh > stdout.txt 2> stderr.txt || fail "PRS_SUMMARY's og prs table failed: $(cat stderr.txt)"

pct() { awk -F'\t' -v id="$1" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $c["PGS_ID"] == id {print $c["Percentile"]}' S_prs_summary.tsv; }
if [ "$(pct PGS000334)" = NA ]; then pass "PGS000334 loses its percentile"; else fail "PGS000334 percentile: $(pct PGS000334)"; fi
if [ "$(pct PGS000018)" = 40.0 ]; then pass "PGS000018 keeps its percentile"; else fail "PGS000018 percentile: $(pct PGS000018)"; fi

if [ -f sample_pgs_withheld.tsv ]; then
  pass "the held list is written"
  if grep -q '^PGS000334	percentile and Z-scores' sample_pgs_withheld.tsv; then pass "it names PGS000334"
  else fail "PGS000334 is not listed: $(cat sample_pgs_withheld.tsv)"; fi
  if grep -q 'no called genotype that pgsc_calc matched at rs7412' sample_pgs_withheld.tsv; then pass "with the missing APOE site"
  else fail "the reason does not name rs7412: $(cat sample_pgs_withheld.tsv)"; fi
  if grep -q '^PGS000018' sample_pgs_withheld.tsv; then fail "PGS000018 is listed though its percentile stands"; else pass "PGS000018 is not listed"; fi
else
  fail "PRS_SUMMARY wrote no sample_pgs_withheld.tsv"
fi

# PRS_SUMMARY publishes the list beside pgsc_calc's score file.
# shellcheck disable=SC2016 # the Groovy closure is literal text
if grep -Fq "pattern: 'sample_pgs_withheld.tsv'" "$MODULE" && grep -Fq 'saveAs: { f -> "pgsc_calc/results/sample/score/${f}" }' "$MODULE"; then
  pass "PRS_SUMMARY publishes the list beside the score file"
else
  fail "PRS_SUMMARY does not publish the list beside the score file"
fi

echo ""
if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "All checks passed"
