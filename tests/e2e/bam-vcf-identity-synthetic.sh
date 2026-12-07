#!/usr/bin/env bash
# A samplesheet row with an alignment and a VCF must be one person:
# input-validation.sh identity reads the VCF's genotypes in the alignment.
# Synthetic data: one 200 kb contig, 300 SNP sites, two people A and B.
#   A's VCF, A's BAM         same (exit 0), every counted site agrees
#   A's VCF named 1, A's BAM same: the VCF's contig is named the Ensembl way
#   A's VCF, B's BAM         different (exit 1), the row is refused
#   30 of A's sites, A's BAM unverified (exit 0): too few sites to tell
# The BAMs are made in the pinned samtools image, the check runs in the
# pinned bcftools image, as BAM_VCF_IDENTITY runs it.
set -euo pipefail
lane=${1:-}
if [ -z "$lane" ]; then
  . "$(dirname "$0")/lib.sh"
  bundle="${CASE_TMP}/bundle"
  rm -rf "$bundle"
  mkdir -p "$bundle"
  cp "${REPO}/scripts/lib/input-validation.sh" "$bundle"
  cp "$0" "$bundle/run.sh"
  log="${CASE_TMP}/make.log"
  if tar -C "$bundle" -cf - . |
    docker run --rm -i --network none --entrypoint bash "$SAMTOOLS_IMAGE" \
      -euo pipefail -c 'mkdir /w; cd /w; tar -xf -; bash run.sh make >&2; tar -cf - .' \
      2> "$log" | tar -C "$bundle" -xf -; then
    pass "Synthetic BAMs made"
    log="${CASE_TMP}/check.log"
    if tar -C "$bundle" -cf - . |
      docker run --rm -i --network none --entrypoint bash "$BCFTOOLS_IMAGE" \
        -euo pipefail -c 'mkdir /w; cd /w; tar -xf -; bash run.sh check' > "$log" 2>&1; then
      pass "BAM and VCF identity checks"
    else
      cat "$log"
      fail "BAM and VCF identity checks"
    fi
  else
    cat "$log"
    fail "Synthetic BAMs made"
  fi
  finish
fi
here=$(cd "$(dirname "$0")" && pwd)
checker="$here/input-validation.sh"
cd "$here"

# site I: position, REF, ALT and the genotype of A and of B (ref, het, hom),
# from a fixed linear congruential sequence, so every run makes the same data.
sites() {
  awk 'BEGIN {
    s = 12345
    split("A C G T", b, " ")
    for (i = 0; i < 300; i++) {
      s = (s * 1103515245 + 12345) % 2147483648; r = 1 + int(s / 2147483648 * 4)
      s = (s * 1103515245 + 12345) % 2147483648; a = 1 + (r + int(s / 2147483648 * 3)) % 4
      s = (s * 1103515245 + 12345) % 2147483648; ga = (s / 2147483648 < 0.6) ? "het" : "hom"
      s = (s * 1103515245 + 12345) % 2147483648; x = s / 2147483648
      gb = x < 0.34 ? "ref" : (x < 0.67 ? "het" : "hom")
      print 500 + 600 * i, b[r], b[a], ga, gb
    }
  }'
}

if [ "$lane" = make ]; then
  sites > sites.txt
  # the reference: A at every base but the sites' REF
  awk 'NR == FNR { base[$1] = $2; next }
    END {
      print ">chr1"
      line = ""
      for (p = 1; p <= 200000; p++) {
        line = line ((p in base) ? base[p] : "A")
        if (length(line) == 60) { print line; line = "" }
      }
      if (line != "") print line
    }' sites.txt /dev/null > ref.fa
  samtools faidx ref.fa
  # 20 reads of 40 bases over each site; a het site gets ALT on every other read
  make_bam() {
    local who=$1 col=$2
    {
      printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200000\n'
      awk -v col="$col" -v who="$who" 'BEGIN { q = ""; for (i = 0; i < 40; i++) q = q "I" }
        {
          g = $col
          for (j = 0; j < 20; j++) {
            start = $1 - 39 + j
            seq = ""
            for (k = 0; k < 40; k++) seq = seq "A"
            alt = (g == "hom") || (g == "het" && j % 2 == 0)
            o = $1 - start + 1
            seq = substr(seq, 1, o - 1) (alt ? $3 : $2) substr(seq, o + 1)
            printf "%s_%d_%d\t0\tchr1\t%d\t60\t40M\t*\t0\t0\t%s\t%s\n", who, $1, j, start, seq, q
          }
        }' sites.txt
    } | samtools view -b -o "${who}.bam" -
    samtools index "${who}.bam"
  }
  make_bam A 4
  make_bam B 5
  exit 0
fi

[ "$lane" = check ] || { echo "unknown lane ${lane}" >&2; exit 2; }
vcf() {
  local name=$1 contig=$2 count=$3
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=%s,length=200000>\n' "$contig"
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n'
    head -n "$count" sites.txt \
      | awk -v OFS='\t' -v c="$contig" '{ print c, $1, ".", $2, $3, 50, "PASS", ".", "GT", ($4 == "het" ? "0/1" : "1/1") }'
  } | bcftools view --no-version -Oz -o "$name"
  bcftools index -t "$name"
}
vcf A.vcf.gz chr1 300
vcf A-ensembl.vcf.gz 1 300
vcf A-few.vcf.gz chr1 30

run() {
  local want=$1 out=$2
  shift 2
  local rc=0
  bash "$checker" identity "$@" ref.fa ref.fa.fai "$out" > "${out}.log" 2>&1 || rc=$?
  cat "${out}.log"
  [ "$rc" -eq "$want" ] || { echo "identity $* exited ${rc}, expected ${want}" >&2; exit 1; }
}
row() { tail -n 1 "$1"; }

run 0 same.tsv A.bam A.vcf.gz
[ "$(row same.tsv)" = "$(printf 'same\t300\t0')" ] || { echo "A against A: $(row same.tsv)" >&2; exit 1; }
run 0 ensembl.tsv A.bam A-ensembl.vcf.gz
[ "$(row ensembl.tsv)" = "$(printf 'same\t300\t0')" ] || { echo "A (named 1) against A: $(row ensembl.tsv)" >&2; exit 1; }
run 1 other.tsv B.bam A.vcf.gz
case "$(row other.tsv)" in different*) ;; *) echo "A against B: $(row other.tsv)" >&2; exit 1 ;; esac
grep -q 'fail the genotype concordance check' other.tsv.log || { echo "A against B: no error message" >&2; exit 1; }
run 0 few.tsv A.bam A-few.vcf.gz
[ "$(row few.tsv)" = "$(printf 'unverified\t30\t0')" ] || { echo "30 sites: $(row few.tsv)" >&2; exit 1; }
grep -q 'cannot tell' few.tsv.log || { echo "30 sites: no warning" >&2; exit 1; }
echo "identity checks passed"
