#!/usr/bin/env bash
# roh-array-fill.sh VCF AF_FILE OUT: step 11's input from an array VCF.
#
# scripts/chip-to-vcf.sh writes each probe typed homozygous for the
# reference allele as a record with no ALT allele (ALT '.', GT 0/0).
# bcftools roh skips a record with no ALT, and with --AF-file it also needs
# the record's REF,ALT to be the file's. So those probes, usually most of an
# array's calls, never reach the model. This writes OUT, the PASS (or no
# filter) records of VCF as plain VCF, with each such 0/0 probe given the
# REF,ALT of AF_FILE (the panel, or the group file of og roh af-file) where
# the file has one biallelic SNP at that position and its REF is the
# probe's. A no-ALT probe the file cannot fill is left out: bcftools roh
# would skip it anyway. prs-reference-alleles.awk (beside this script) does
# the filling, as it does for step 25.
#
# Prints three numbers on stdout: the records with no ALT, those typed 0/0,
# and those given the file's REF,ALT. Needs bcftools, tabix and awk (the
# BCFTOOLS_IMAGE has them). scripts/11-roh-analysis.sh and the Nextflow ROH
# module run it.
set -euo pipefail

vcf=${1:?usage: roh-array-fill.sh VCF AF_FILE OUT}
af=${2:?usage: roh-array-fill.sh VCF AF_FILE OUT}
out=${3:?usage: roh-array-fill.sh VCF AF_FILE OUT}
here=$(dirname "$0")

bcftools view -f PASS,. -Ov -o "${out}.in" "$vcf"
# Positions of the records with no ALT.
awk -F'\t' -v OFS='\t' '!/^#/ && $5 == "." {print $1, $2}' "${out}.in" > "${out}.sites"
# The file's row at each of them, as the helper reads panel pairs: CHROM,
# POS, REF, ALT and 0. Only a position with one row of single-base REF and
# ALT is kept.
: > "${out}.pairs"
if [ -s "${out}.sites" ]; then
  tabix -R "${out}.sites" "$af" | awk -F'\t' -v OFS='\t' '
    $3 ~ /^[ACGT],[ACGT]$/ {
      k = $1 OFS $2
      if (!(k in n)) order[++m] = k
      n[k]++
      row[k] = k OFS substr($3, 1, 1) OFS substr($3, 3, 1) OFS 0
    }
    END { for (i = 1; i <= m; i++) if (n[order[i]] == 1) print row[order[i]] }' > "${out}.pairs"
fi
awk -v pairs="${out}.pairs" -v with_panel=1 -f "${here}/prs-reference-alleles.awk" "${out}.in" > "$out"
awk -F'\t' '
  FNR == 1 { file++ }
  /^#/ { next }
  file == 1 && $5 == "." { noalt++; split($10, s, ":"); if (s[1] ~ /^0[\/|]0$/) homref++ }
  file == 1 && $5 != "." { kept++ }
  file == 2 { written++ }
  END { printf "%d %d %d\n", noalt, homref, written - kept }' "${out}.in" "$out"
rm -f "${out}.in" "${out}.sites" "${out}.pairs"
