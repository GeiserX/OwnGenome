#!/usr/bin/env bash
# Step 11 on a planted array VCF (scripts/chip-to-vcf.sh's source line, GT
# only, no PL). It writes each probe typed homozygous reference with no ALT
# (ALT '.', GT 0/0), and bcftools roh skips a record with no ALT. chr22 has
# 2000 probes 10 kb apart: a background of 0/1, 1/1 and 0/0 calls, and a
# 6 Mb run (probes 700 to 1300) of 0/0 calls with a 1/1 call at 3 of them,
# as an array sees a run at sites where the ALT is rare (panel AF 0.1). Two
# more 0/0 probes cannot be filled: one is not in the panel, the other's
# panel REF is not the probe's.
# With the panel every 0/0 probe it holds is given the panel's REF,ALT, so
# bcftools roh reads all 2000 probes and finds the whole run. Before, it
# read the 632 probes with an ALT and cut the run to about 5 Mb. Step 26's
# group file (EUR 0.9: the nfe column) fills the same way. Without the
# panel the 0/0 probes stay out, and the step says so.
. "$(dirname "$0")/lib.sh"

G="${CASE_TMP}/genome"
S=arraysample
PANEL_NAME="${ROH_AF_PANEL_URL##*/}"
rm -rf "$G"
mkdir -p "${G}/${S}/vcf" "${G}/roh_af"
{
  printf '##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n##contig=<ID=chr22,length=50818468>\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$S"
  awk -v OFS='\t' 'BEGIN {
    for (i = 1; i <= 2000; i++) {
      if (i >= 700 && i <= 1300) gt = (i % 200 == 0) ? "1/1" : "0/0"
      else { r = i % 20; gt = r < 6 ? "0/1" : (r < 9 ? "1/1" : "0/0") }
      print "chr22", 16000000 + i * 10000, "rs" i, "A", (gt == "0/0" ? "." : "G"), ".", ".", ".", "GT", gt
    }
    print "chr22", 40000000, "rs_off_panel", "A", ".", ".", ".", ".", "GT", "0/0"
    print "chr22", 40010000, "rs_other_ref", "A", ".", ".", ".", ".", "GT", "0/0"
  }'
} > "${G}/${S}/vcf/${S}.vcf"
{
  printf '# planted panel for the e2e case\n#CHROM\tPOS\tREF,ALT\tAF\tAF_afr\tAF_amr\tAF_eas\tAF_nfe\tAF_sas\n'
  for i in $(seq 1 2000); do printf 'chr22\t%d\tA,G\t0.1\t0.1\t0.1\t0.1\t0.1\t0.1\n' $((16000000 + i * 10000)); done
  printf 'chr22\t40010000\tC,T\t0.1\t0.1\t0.1\t0.1\t0.1\t0.1\n'
} > "${G}/roh_af/${PANEL_NAME%.gz}"
docker run --rm --user "$(id -u):$(id -g)" -v "${G}:/g" -w /g "$BCFTOOLS_IMAGE" bash -euo pipefail -c "
  bgzip -f ${S}/vcf/${S}.vcf; tabix -f -p vcf ${S}/vcf/${S}.vcf.gz
  bgzip -f 'roh_af/${PANEL_NAME%.gz}'; tabix -f -s1 -b2 -e2 'roh_af/${PANEL_NAME}'"
check "the planted VCF and panel are indexed" test -s "${G}/roh_af/${PANEL_NAME}.tbi" -a -s "${G}/${S}/vcf/${S}.vcf.gz.tbi"

ROH="${G}/${S}/vcf/${S}_roh.txt"
sites() { grep -c '^ST' "$ROH" || true; }
# The planted run is called whole: one RG row from probe 700 or before to
# probe 1299 or after (bcftools roh puts a run's ends at its first and last
# marker).
whole_run() {
  awk '$1 == "RG" && $3 == "chr22" && $4 <= 23000000 && $5 >= 28990000 {n++} END {print n+0}' "$ROH"
}
array_line() { grep '^# Array probes with no ALT:' "$ROH" || true; }

# 1. The panel, no step 26 table: the panel's global AF.
GENOME_DIR="$G" run_step 11-roh-analysis.sh "$S"
check_step_exit 11-roh-analysis.sh
LOG=$(cat "$STEP_LOG")
check_eq "with the panel: per-site lines at all 2000 panel probes" "$(sites)" 2000
check_eq "with the panel: the planted 6 Mb run is called whole" "$(whole_run)" 1
check "the table counts the no-ALT probes, the filled and the left out" \
  has "^# Array probes with no ALT: 1370, typed 0/0: 1370, given the panel's REF,ALT and used: 1368, left out: 2$" "$(array_line)"
check "the table's first line still names the AF used" has '^# AF used: global ' "$(head -n 1 "$ROH")"
check "the step logs the markers used" has 'Markers used by bcftools roh: 2000' "$LOG"
check "with the panel filling the no-ALT probes: the band is not withheld" lacks 'no relationship band or UPD flag' "$LOG"
check_eq "the filled input is removed after the run" "$(find "${G}/${S}/vcf" -name "${S}_roh_input.vcf*" | wc -l | tr -d ' ')" 0
check "the summary lists the run" has '^chr22' "$(tail -n +4 "${G}/${S}/vcf/${S}_roh_summary.txt")"

# 2. Step 26 puts the sample at EUR 0.9: the nfe group file fills the same way.
mkdir -p "${G}/${S}/ancestry"
printf 'key\tvalue\nsample\t%s\npopulation\tEUR\nprobability_AFR\t0.02\nprobability_AMR\t0.05\nprobability_EAS\t0.01\nprobability_EUR\t0.9\nprobability_SAS\t0.02\n' "$S" \
  > "${G}/${S}/ancestry/${S}_ancestry.tsv"
GENOME_DIR="$G" run_step 11-roh-analysis.sh "$S"
check_step_exit 11-roh-analysis.sh
check_eq "with the nfe group file: per-site lines at all 2000 panel probes" "$(sites)" 2000
check_eq "with the nfe group file: the planted run is called whole" "$(whole_run)" 1
check "with the nfe group file: the table names nfe" has '^# AF used: nfe ' "$(head -n 1 "$ROH")"
rm -rf "${G}/${S}/ancestry"

# 3. No panel: the no-ALT probes stay out (a flat AF of 0.4 would make
# runs at rare-ALT probes), and the step says how many.
mv "${G}/roh_af" "${G}/roh_af.off"
GENOME_DIR="$G" run_step 11-roh-analysis.sh "$S"
check_step_exit 11-roh-analysis.sh
LOG=$(cat "$STEP_LOG")
check_eq "no panel: per-site lines at the 632 probes with an ALT" "$(sites)" 632
check "no panel: the table says the no-ALT probes were left out" \
  has '^# Array probes with no ALT: 1370, left out \(no allele-frequency panel' "$(array_line)"
check "no panel: the step says a run can be missed and how to fix it" has 'were not used, so a run made' "$LOG"
check "no panel: the step says the reports give no relationship band" has 'no relationship band or UPD flag, and F_ROH is a lower bound' "$LOG"
mv "${G}/roh_af.off" "${G}/roh_af"

finish
