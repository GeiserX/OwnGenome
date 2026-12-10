# shellcheck shell=sh
# T1K_IMAGE row: build the HLA index from IPD-IMGT/HLA's hla.dat as step 08
# does, then genotype the reads of the fixture's HLA slice (chr6:29.9-33.1
# Mb). hla.dat.zip is the file `t1k-build.pl --download IPD-IMGT/HLA` takes
# from EBI, checked against its sha256 in tests/fixtures/mirrors.tsv before
# this row starts, so an EBI outage cannot fail the row.
set -e
mkdir -p hlaidx
unzip -p /in/mirror/smoke/hla.dat.zip hla.dat > hlaidx/hla.dat
grep -q 'IPD-IMGT/HLA' hlaidx/hla.dat
t1k-build.pl -o hlaidx -d hlaidx/hla.dat
# t1k-build.pl names its output after the folder: hlaidx_dna_seq.fa.
SEQ=hlaidx/hlaidx_dna_seq.fa
[ -s "$SEQ" ]
echo "allele sequences: ${SEQ}"
run-t1k -1 /in/hla_R1.fq.gz -2 /in/hla_R2.fq.gz -f "$SEQ" --preset hla-wgs -t 4 --od t1k -o HG002_hla
cat t1k/HG002_hla_genotype.tsv
