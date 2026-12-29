# shellcheck shell=sh
# SAMTOOLS_IMAGE row for step 04d (PanGenie): verify samtools quickcheck accepts
# an intact BAM and refuses one cut at the BGZF EOF block, build a private BAI
# index with `samtools index -b -o` while the BAM's folder is read-only and has
# no index, then read through `samtools view -X` so the unplaced-read pool ("*")
# holds exactly the two non-duplicate unplaced reads and per-contig read checks
# filter -F 0xD04.
set -e
mkdir -p ro work
trap 'chmod 755 ro 2>/dev/null || true' EXIT
printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\nm1\t99\tchr1\t10\t60\t10M\t=\t50\t50\tACGTACGTAC\tIIIIIIIIII\nm2\t147\tchr1\t50\t60\t10M\t=\t10\t-50\tACGTACGTAC\tIIIIIIIIII\nsupp\t2048\tchr2\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\nu1\t4\t*\t0\t0\t*\t*\t0\t0\tGGGGGGGGGG\tIIIIIIIIII\nu2\t4\t*\t0\t0\t*\t*\t0\t0\tTTTTTTTTTT\tIIIIIIIIII\nu_dup\t1028\t*\t0\t0\t*\t*\t0\t0\tCCCCCCCCCC\tIIIIIIIIII\n' |
  samtools view -b -o ro/tiny.bam -
chmod 555 ro
samtools quickcheck ro/tiny.bam && echo ok > good_quickcheck.txt
sz=$(wc -c < ro/tiny.bam | tr -d ' ')
dd if=ro/tiny.bam of=work/cut.bam bs=1 count=$((sz - 28)) 2>/dev/null
if samtools quickcheck work/cut.bam 2>/dev/null; then
  echo accepted > cut_quickcheck.txt
else
  echo refused > cut_quickcheck.txt
fi
samtools index -b -o work/reads.bam.bai ro/tiny.bam
ls ro > ro_files.txt
samtools view -u -F 0xD00 -X ro/tiny.bam work/reads.bam.bai '*' | samtools fasta - > unmapped.fa
grep '^>' unmapped.fa | sed 's/^>//' | sort > unmapped_names.txt
samtools view -u -F 0xD00 -X ro/tiny.bam work/reads.bam.bai chr1 | samtools fasta - > chr1.fa
samtools view -c -F 0xD04 -X ro/tiny.bam work/reads.bam.bai chr1 > chr1_usable.txt
samtools view -c -F 0xD04 -X ro/tiny.bam work/reads.bam.bai chr2 > chr2_usable.txt
