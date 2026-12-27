#!/usr/bin/env bash
# scripts/chip-to-vcf.sh on the two ten-row vendor fixtures in tests/fixtures/chip/,
# with the real bcftools and Picard images, on a made-up 3 kb "hg19" and
# "GRCh38" (the same sequence under both naming styles) and a one-to-one chain.
#
# Checks, for each fixture:
#   1. the script exits 0 and writes vcf/<sample>.vcf.gz;
#   2. ten records, the no-call row as a missing genotype (./. or .);
#   3. the records sit on chr1, chrX, chrY and chrM (AncestryDNA codes 23-26
#      mapped to X, Y, X and MT, then renamed for GRCh38);
#   4. AncestryDNA only: every genotype on chr1 and chrX is diploid (its two
#      allele columns are joined), and on chrY and chrM haploid or missing:
#      two equal letters there are one copy, two different ones a no-call.
#      The script before the column fix read the file as 23andMe, so it took
#      the column header as a row, the first allele as the genotype and the
#      numbers 23-26 as chromosome names. With the sex given as male
#      (ancestrydna-male), chrX outside the PARs is haploid too;
#   5. every called site has the alleles and genotype of its fixture row
#      (%TGT and %GT), hom-ALT rows included: a converter that writes a
#      homozygous ALT call as 0/0, the plink failure the script exists to
#      avoid, fails here;
#   6. the build check says these few calls are too few to check, and reads
#      the positions as GRCh37 because the header names build 37;
#   7. vcf/<sample>_chip_sites.vcf.gz (bgzipped, with its .tbi) lists every
#      probed position on GRCh38, called or not, and holds no genotype. Both
#      VCFs carry one and the same record: the conversion and its raw file.
# Then a cut AncestryDNA file: the script stops with the line number of the
# damaged row and writes no VCF.
# Then the genome build, which the script checks instead of trusting the
# vendor. Each refused file exits non-zero, names the reason and writes no VCF:
#   - the 23andMe fixture under a header that says build 36;
#   - the AncestryDNA fixture (GRCh37 positions) under a header that says
#     build 38;
#   - the MyHeritage fixture under a header that says GRCh38;
#   - 250 heterozygous rows under a build 37 header where neither allele is
#     the reference base, as positions from another build give.
#   Controls: the 23andMe fixture under a line that names GRCh38 and GRCh37
#   (a file already lifted) converts; the same 250 rows with one allele the
#   reference base, in a 6,000-row file, convert, and the log says the
#   positions fit GRCh37.
# Then a relative GENOME_DIR (./DIR, ../DIR and DIR) gives the records of the
# full path.
# Needs docker.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "${REPO}/versions.env"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

command -v docker >/dev/null 2>&1 || { echo "FAIL: docker is needed to run this test"; exit 1; }
# shellcheck source=pinned-bcftools.sh
. "${REPO}/tests/pinned-bcftools.sh"
image_bcftools "$WORK"

# write_fasta FILE NAME...: one contig of FASTA_LEN bases (3,000 unless set)
# per NAME, the same sequence for each NAME at the same index, plus the .fai.
write_fasta() {
  local out=$1
  shift
  awk -v names="$*" -v len="${FASTA_LEN:-3000}" -v fa="$out" -v fai="${out}.fai" 'BEGIN {
    n = split(names, name, " ")
    split("A C G T", base, " ")
    s = 7
    off = 0
    for (c = 1; c <= n; c++) {
      hdr = ">" name[c]
      print hdr > fa
      off += length(hdr) + 1
      seq = ""
      for (i = 1; i <= len; i++) { s = (s * 75 + 74) % 65537; seq = seq base[s % 4 + 1] }
      lines = 0
      for (i = 1; i <= len; i += 60) { print substr(seq, i, 60) > fa; lines++ }
      printf "%s\t%d\t%d\t60\t61\n", name[c], len, off > fai
      off += len + lines
    }
  }'
}

# setup_genome DIR [LENGTH]: the made-up references, dictionary and chain,
# each contig LENGTH bases (3,000 unless given).
setup_genome() {
  local g=$1 n=${2:-3000} c
  mkdir -p "${g}/reference_hg19" "${g}/reference" "${g}/liftover"
  FASTA_LEN=$n write_fasta "${g}/reference_hg19/human_g1k_v37.fasta" 1 X Y MT
  FASTA_LEN=$n write_fasta "${g}/reference/test38.fasta" chr1 chrX chrY chrM
  {
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    for c in chr1 chrX chrY chrM; do printf '@SQ\tSN:%s\tLN:%s\n' "$c" "$n"; done
  } > "${g}/reference/test38.dict"
  # After the rename the hg19 side is chr1, chrX, chrY, chrM too.
  for c in chr1 chrX chrY chrM; do
    printf 'chain %s %s %s + 0 %s %s %s + 0 %s 1\n%s\n\n' "$n" "$c" "$n" "$n" "$c" "$n" "$n" "$n"
  done | gzip -c > "${g}/liftover/hg19ToHg38.over.chain.gz"
}

# bcf GENOME ARGS...: the bcftools of the pinned image, with /g as the name of GENOME.
bcf() {
  local g=$1
  shift
  "${WORK}/pinned-bin/bcftools" "${@/#\/g\//${g}/}"
}

# check_sites NAME WANT: the chip site list of WORK/NAME holds the positions
# WANT (CHROM:POS lines) with their GRCh38 bases, every position of the calls
# VCF is on it, a region query through its index answers, and it has no
# genotype column.
check_sites() {
  local name=$1 want=$2 g="${WORK}/${1}" got missing first
  got=$(bcf "$g" query -f '%CHROM:%POS\n' /g/S1/vcf/S1_chip_sites.vcf.gz || true)
  if [ "$got" = "$want" ]; then pass "${name}: the site list holds every probed position once"
  else
    fail "${name}: the site list differs (want, then got)"
    printf '%s\n' "$want" "---" "$got" | sed 's/^/    /'
  fi
  missing=$(bcf "$g" query -f '%CHROM:%POS\n' /g/S1/vcf/S1.vcf.gz | grep -vxF -- "$got" || true)
  if [ -z "$missing" ]; then pass "${name}: every record of the VCF is on the site list"
  else fail "${name}: VCF records not on the site list: ${missing}"; fi
  first=${want%%$'\n'*}
  if [ "$(bcf "$g" query -r "$first" -f '%CHROM:%POS\n' /g/S1/vcf/S1_chip_sites.vcf.gz || true)" = "$first" ] \
    && [ -s "${g}/S1/vcf/S1_chip_sites.vcf.gz.tbi" ]; then pass "${name}: the site list answers a region query through its .tbi"
  else fail "${name}: no answer for ${first} through the site list's index"; fi
  # norm -c e stops at a REF that is not the base of the GRCh38 FASTA.
  if bcf "$g" norm -c e -f /g/reference/test38.fasta -o /dev/null /g/S1/vcf/S1_chip_sites.vcf.gz > /dev/null 2>&1 \
    && [ -z "$(bcf "$g" query -l /g/S1/vcf/S1_chip_sites.vcf.gz)" ]; then pass "${name}: the site list has the GRCh38 bases and no genotype"
  else fail "${name}: the site list has another REF than GRCh38, or a genotype column"; fi
  got=$(bcf "$g" view -h /g/S1/vcf/S1.vcf.gz | grep '^##OwnGenome_chip_conversion=' || true)
  if [[ "$got" =~ ^'##OwnGenome_chip_conversion='[A-Za-z0-9]{6}' raw/S1_raw.txt'$ ]] \
    && [ "$(bcf "$g" view -h /g/S1/vcf/S1_chip_sites.vcf.gz | grep '^##OwnGenome_chip_conversion=' || true)" = "$got" ]; then
    pass "${name}: the calls and the site list name the same conversion and its raw file"
  else fail "${name}: the calls and the site list do not name one conversion of raw/S1_raw.txt: ${got}"; fi
}

# run_fixture NAME FIXTURE FORMAT [SEX]
run_fixture() {
  local name=$1 fixture=$2 format=$3 sex=${4:-} g="${WORK}/${1}" rc=0 vcf
  setup_genome "$g"
  mkdir -p "${g}/S1/raw"
  cp "${REPO}/tests/fixtures/chip/${fixture}" "${g}/S1/raw/S1_raw.txt"
  echo "--- ${name}: chip-to-vcf.sh S1 ${format} ${sex}"
  GENOME_DIR="$g" REF_FASTA="${g}/reference/test38.fasta" \
    "${REPO}/scripts/chip-to-vcf.sh" S1 "$format" ${sex:+"$sex"} > "${WORK}/${name}.log" 2>&1 || rc=$?
  sed 's/^/    /' "${WORK}/${name}.log"
  if [ "$rc" -ne 0 ]; then fail "${name}: chip-to-vcf.sh exited ${rc}"; return; fi
  pass "${name}: chip-to-vcf.sh exited 0"
  vcf="${g}/S1/vcf/S1.vcf.gz"
  if [ ! -s "$vcf" ]; then fail "${name}: no ${vcf}"; return; fi
  bcf "$g" query -f '%CHROM\t%POS\t[%GT]\n' /g/S1/vcf/S1.vcf.gz > "${WORK}/${name}.tsv"
  sed 's/^/    /' "${WORK}/${name}.tsv"
  local n chroms
  n=$(grep -c . "${WORK}/${name}.tsv" || true)
  if [ "$n" -eq 10 ]; then pass "${name}: 10 records"; else fail "${name}: ${n} records, want 10"; fi
  local nocall
  nocall=$(awk -F'\t' '$1 == "chr1" && $2 == 404 {print $3}' "${WORK}/${name}.tsv")
  case "$nocall" in
    ./.|.) pass "${name}: the no-call row is a missing genotype (${nocall})" ;;
    *) fail "${name}: the no-call row at chr1:404 is '${nocall}', want a missing genotype" ;;
  esac
  chroms=$(cut -f1 "${WORK}/${name}.tsv" | sort -u | paste -sd' ' -)
  if [ "$chroms" = "chr1 chrM chrX chrY" ]; then pass "${name}: chromosomes ${chroms}"
  else fail "${name}: chromosomes '${chroms}', want 'chr1 chrM chrX chrY'"; fi
  if [ "$fixture" = ancestrydna.txt ]; then
    # Diploid where two copies are expected, one copy (or missing) on the
    # haploid chromosomes: chrY and chrM, and chrX for a male.
    local wrong hap='^chr[YM]$'
    [ "$sex" = male ] && hap='^chr[XYM]$'
    wrong=$(awk -F'\t' -v hap="$hap" '$3 !~ /^\.([\/|]\.)?$/ && ($1 ~ hap) != ($3 !~ /[\/|]/)' "${WORK}/${name}.tsv" | grep -c . || true)
    if [ "$wrong" -eq 0 ]; then pass "${name}: diploid genotypes off the haploid chromosomes, haploid or missing on them"
    else fail "${name}: ${wrong} genotype(s) with the wrong number of copies"; fi
  fi
  check_sites "$name" "$(cut -f1,2 "${WORK}/${name}.tsv" | tr '\t' ':')"
  # Per-site truth: the alleles and the genotype of every called fixture row.
  # 23andMe reports one allele on X, Y and MT for this (male) fixture.
  local want got
  # AncestryDNA writes two letters on Y and MT: G G on Y is one copy, and the
  # A G pair on MT is a no-call. For a male, X outside the PARs is one copy
  # too (the made-up 3 kb chrX lies outside both), so its C T pair is a
  # no-call.
  if [ "$name" = ancestrydna ]; then
    want="chr1:101 A/G 1/0
chr1:202 C/C 1/1
chr1:303 G/T 1/2
chr1:1010 T/T 1/1
chrX:505 A/A 0/0
chrX:606 C/T 1/2
chrX:808 T/T 1/1
chrY:707 G 1"
  elif [ "$name" = ancestrydna-male ]; then
    want="chr1:101 A/G 1/0
chr1:202 C/C 1/1
chr1:303 G/T 1/2
chr1:1010 T/T 1/1
chrX:505 A 0
chrX:808 T 1
chrY:707 G 1"
  else
    want="chr1:101 A/G 1/0
chr1:202 C/C 1/1
chr1:303 G/T 1/2
chr1:1010 T/T 1/1
chrX:505 A/A 0/0
chrX:606 C/T 1/2
chrX:808 T 1
chrY:707 G 1
chrM:909 A 0"
  fi
  got=$(bcf "$g" query -e 'GT="mis"' -f '%CHROM:%POS [%TGT] [%GT]\n' /g/S1/vcf/S1.vcf.gz)
  if [ "$got" = "$want" ]; then pass "${name}: every called site has its fixture alleles and genotype"
  else
    fail "${name}: the called sites differ from the fixture rows (want, then got)"
    printf '%s\n' "$want" "---" "$got" | sed 's/^/    /'
  fi
  # The 23andMe fixture has three heterozygous calls (chr1 twice, chrX:606).
  # So has AncestryDNA, whose MT A G pair is now a no-call; for a male its
  # chrX:606 pair is a no-call too.
  local hets=3
  [ "$name" = ancestrydna-male ] && hets=2
  if grep -q "Build check: ${hets} heterozygous call(s), fewer than 200" "${WORK}/${name}.log"; then
    pass "${name}: the build check says ${hets} heterozygous calls are too few"
  else fail "${name}: no 'too few to check the build' line for ${hets} heterozygous calls"; fi
  if grep -q "The header names build 37: the positions are read as GRCh37, unchecked" "${WORK}/${name}.log"; then
    pass "${name}: the few calls are read as GRCh37 because the header names build 37"
  else fail "${name}: no line saying the header's build 37 is taken unchecked"; fi
}

# side NAME COMMAND...: run COMMAND, a conversion in its own folder with its checks, beside at most two others. Its output
# waits in WORK/side/NAME.out, and its number of failed checks in NAME.failed, written after the last check.
SIDES=()
mkdir "${WORK}/side"
side() {
  local name=$1
  shift
  while [ "$(jobs -rp | wc -l)" -ge 3 ]; do wait -n || true; done
  SIDES+=("$name")
  # shellcheck disable=SC2030  # its own count, which sides_end adds
  (FAILS=0; "$@"; echo "$FAILS" > "${WORK}/side/${name}.failed") > "${WORK}/side/${name}.out" 2>&1 &
}
# sides_end: wait for all of them, print what each said in the order they started, and count their failed checks. One that
# ended before its last check is a failure too.
sides_end() {
  local name failed
  wait
  for name in "${SIDES[@]}"; do
    cat "${WORK}/side/${name}.out"
    failed=$(cat "${WORK}/side/${name}.failed" 2>/dev/null) || failed=""
    # shellcheck disable=SC2031
    if [ -n "$failed" ]; then FAILS=$((FAILS + failed)); else fail "${name}: stopped before its last check"; fi
  done
  SIDES=()
}

side ancestrydna run_fixture ancestrydna ancestrydna.txt auto
side ancestrydna-male run_fixture ancestrydna-male ancestrydna.txt auto male
side 23andme run_fixture 23andme 23andme.txt auto

# --- The pseudoautosomal regions and the sex given ----------------------------
# GRCh37 holds PAR1 on X:60,001-2,699,520 and on Y:10,001-2,649,520, so the
# made-up contigs here are 61,000 bases long. One file, run as male and as
# female: an X het just outside PAR1 (60000), the same X het on PAR1's first
# base (60001) and its Y row (10001, the same locus, the same call), a Y PAR
# het with no X row (10002, read at X:60002), a Y PAR row whose X row has
# another call (10003 against X:60003), a Y PAR no-call whose X row is a het
# (10004 against X:60004), an X PAR no-call whose Y row is a het (60005 against
# Y:10005), a Y PAR row and an X PAR row with one letter (10006, X:60007), an
# X PAR het whose Y row is a "." no-call (60008 against Y:10008), a Y PAR het
# whose X row is a "." no-call (10009 against X:60009; bcftools reads "." as
# missing too), an X PAR het beside a Y I/D indel probe at its locus (60010
# against Y:10010 "DI"), a Y PAR het beside an X I/D probe (10011 against
# X:60011 "II"), an X PAR het listed twice beside the same call on Y (60012
# twice and Y:10012: one record), two Y PAR probes of one locus with different
# calls and no X row (10013 twice: one record, a no-call), and a hom call on Y
# just outside PAR1 (10000), and two probes of one Y locus outside the PARs
# that disagree, one homozygous and one with two letters (9999): no call
# there, never the homozygous one alone. An I/D probe
# is never paired with a base call: both hets stay. The X PAR calls stay two copies
# for both sexes, and the locus is written once: a call beside a no-call is
# kept, two different calls are a no-call, and a one-letter PAR row is a
# no-call, never a one-copy call. For a male the X het outside the PAR is a no-call and the Y
# call one copy; for a female the X het stays and the Y call conflicts with
# the XX ploidy that female is read as: a no-call, with a warning that names
# the assumption (sex alone does not establish XX) and the route that keeps
# the call. That route, the same file with no sex given (par-none), keeps the
# X het and writes the Y call as one copy, with no warning.
setup_genome "${WORK}/par-male" 61000
setup_genome "${WORK}/par-female" 61000
setup_genome "${WORK}/par-none" 61000
par_rows=$(awk 'BEGIN { split("A C G T", base, " "); for (i = 1; i <= 4; i++) next_of[base[i]] = base[i % 4 + 1] }
  /^>/ { c = substr($1, 2); next } c == "X" { x = x $0 } c == "Y" { y = y $0 }
  END {
    for (p = 60000; p <= 60013; p++) { b[p] = substr(x, p, 1); n[p] = next_of[b[p]] }
    yb = substr(y, 10000, 1)
    yh = substr(y, 9999, 1)
    printf "# rsid\tchromosome\tposition\tgenotype\n"
    printf "rs9300001\tX\t60000\t%s%s\n", b[60000], n[60000]
    printf "rs9300002\tX\t60001\t%s%s\n", b[60001], n[60001]
    printf "rs9300003\tX\t60003\t%s%s\n", b[60003], b[60003]
    printf "rs9300008\tX\t60004\t%s%s\n", b[60004], n[60004]
    printf "rs9300009\tX\t60005\t--\n"
    printf "rs9300010\tX\t60007\t%s\n", n[60007]
    printf "rs9300014\tX\t60008\t%s%s\n", b[60008], n[60008]
    printf "rs9300015\tX\t60009\t.\n"
    printf "rs9300018\tX\t60010\t%s%s\n", b[60010], n[60010]
    printf "i9300019\tX\t60011\tII\n"
    printf "rs9300022\tX\t60012\t%s%s\n", b[60012], n[60012]
    printf "rs9300023\tX\t60012\t%s%s\n", b[60012], n[60012]
    printf "rs9300004\tY\t10000\t%s%s\n", yb, yb
    printf "rs9300030\tY\t9999\t%s%s\n", yh, yh
    printf "rs9300031\tY\t9999\t%s%s\n", yh, next_of[yh]
    printf "rs9300005\tY\t10001\t%s%s\n", n[60001], b[60001]
    printf "rs9300006\tY\t10002\t%s%s\n", b[60002], n[60002]
    printf "rs9300007\tY\t10003\t%s%s\n", b[60003], n[60003]
    printf "rs9300011\tY\t10004\t--\n"
    printf "rs9300012\tY\t10005\t%s%s\n", b[60005], n[60005]
    printf "rs9300013\tY\t10006\t%s\n", n[60006]
    printf "rs9300016\tY\t10008\t.\n"
    printf "rs9300017\tY\t10009\t%s%s\n", b[60009], n[60009]
    printf "i9300020\tY\t10010\tDI\n"
    printf "rs9300021\tY\t10011\t%s%s\n", b[60011], n[60011]
    printf "rs9300024\tY\t10012\t%s%s\n", n[60012], b[60012]
    printf "rs9300025\tY\t10013\t%s%s\n", b[60013], b[60013]
    printf "rs9300026\tY\t10013\t%s%s\n", b[60013], n[60013]
    printf "WANT male chrX:60001 %s/%s 0/1\n", b[60001], n[60001]
    printf "WANT male chrX:60002 %s/%s 0/1\n", b[60002], n[60002]
    printf "WANT male chrX:60004 %s/%s 0/1\n", b[60004], n[60004]
    printf "WANT male chrX:60005 %s/%s 0/1\n", b[60005], n[60005]
    printf "WANT male chrX:60008 %s/%s 0/1\n", b[60008], n[60008]
    printf "WANT male chrX:60009 %s/%s 0/1\n", b[60009], n[60009]
    printf "WANT male chrX:60010 %s/%s 0/1\n", b[60010], n[60010]
    printf "WANT male chrX:60011 %s/%s 0/1\n", b[60011], n[60011]
    printf "WANT male chrX:60012 %s/%s 0/1\n", b[60012], n[60012]
    printf "WANT male chrY:10000 %s 0\n", yb
    printf "WANT female chrX:60000 %s/%s 0/1\n", b[60000], n[60000]
    printf "WANT female chrX:60001 %s/%s 0/1\n", b[60001], n[60001]
    printf "WANT female chrX:60002 %s/%s 0/1\n", b[60002], n[60002]
    printf "WANT female chrX:60004 %s/%s 0/1\n", b[60004], n[60004]
    printf "WANT female chrX:60005 %s/%s 0/1\n", b[60005], n[60005]
    printf "WANT female chrX:60008 %s/%s 0/1\n", b[60008], n[60008]
    printf "WANT female chrX:60009 %s/%s 0/1\n", b[60009], n[60009]
    printf "WANT female chrX:60010 %s/%s 0/1\n", b[60010], n[60010]
    printf "WANT female chrX:60011 %s/%s 0/1\n", b[60011], n[60011]
    printf "WANT female chrX:60012 %s/%s 0/1\n", b[60012], n[60012]
    printf "WANT none chrX:60000 %s/%s 0/1\n", b[60000], n[60000]
    printf "WANT none chrX:60001 %s/%s 0/1\n", b[60001], n[60001]
    printf "WANT none chrX:60002 %s/%s 0/1\n", b[60002], n[60002]
    printf "WANT none chrX:60004 %s/%s 0/1\n", b[60004], n[60004]
    printf "WANT none chrX:60005 %s/%s 0/1\n", b[60005], n[60005]
    printf "WANT none chrX:60008 %s/%s 0/1\n", b[60008], n[60008]
    printf "WANT none chrX:60009 %s/%s 0/1\n", b[60009], n[60009]
    printf "WANT none chrX:60010 %s/%s 0/1\n", b[60010], n[60010]
    printf "WANT none chrX:60011 %s/%s 0/1\n", b[60011], n[60011]
    printf "WANT none chrX:60012 %s/%s 0/1\n", b[60012], n[60012]
    printf "WANT none chrY:10000 %s 0\n", yb
  }' "${WORK}/par-male/reference_hg19/human_g1k_v37.fasta")
# par_case SEX: the PAR file, read as SEX
par_case() {
  local par_sex=$1 par_g="${WORK}/par-${1}" par_arg=$1 rc want got n_x60001 n_par par_pos
  [ "$par_sex" = none ] && par_arg=
  mkdir -p "${par_g}/S1/raw"
  grep -v '^WANT' <<<"$par_rows" > "${par_g}/S1/raw/S1_raw.txt"
  echo "--- par-${par_sex}: chip-to-vcf.sh S1 23andme ${par_arg}"
  rc=0
  # Too few rows for the build check on the data, and no build in the header.
  GENOME_DIR="$par_g" REF_FASTA="${par_g}/reference/test38.fasta" CHIP_BUILD=GRCh37 \
    "${REPO}/scripts/chip-to-vcf.sh" S1 23andme ${par_arg:+"$par_arg"} > "${WORK}/par-${par_sex}.log" 2>&1 || rc=$?
  sed 's/^/    /' "${WORK}/par-${par_sex}.log"
  if [ "$rc" -eq 0 ]; then pass "par-${par_sex}: chip-to-vcf.sh exited 0"
  else fail "par-${par_sex}: chip-to-vcf.sh exited ${rc}"; fi
  want=$(sed -n "s/^WANT ${par_sex} //p" <<<"$par_rows")
  got=$(bcf "$par_g" query -e 'GT="mis"' -f '%CHROM:%POS [%TGT] [%GT]\n' /g/S1/vcf/S1.vcf.gz 2>/dev/null || true)
  if [ "$got" = "$want" ]; then pass "par-${par_sex}: the PAR calls are two copies, written once at their X position; X and Y outside the PARs follow the sex"
  else
    fail "par-${par_sex}: the called sites differ (want, then got)"
    printf '%s\n' "$want" "---" "$got" | sed 's/^/    /'
  fi
  # The Y PAR rows, the I/D probe there included, are listed at their X
  # position; Y:9999 and Y:10000 lie outside the PAR.
  check_sites "par-${par_sex}" "$(seq 60000 60013 | sed 's/^/chrX:/'; printf 'chrY:9999\nchrY:10000')"
  n_x60001=$(bcf "$par_g" query -r chrX:60001 -f '%POS\n' /g/S1/vcf/S1.vcf.gz 2>/dev/null | grep -c . || true)
  if [ "$n_x60001" -eq 1 ]; then pass "par-${par_sex}: X:60001 and its Y row make one record"
  else fail "par-${par_sex}: ${n_x60001} record(s) at chrX:60001, want 1"; fi
  for par_pos in 60012 60013; do
    n_par=$(bcf "$par_g" query -r "chrX:${par_pos}" -f '%POS\n' /g/S1/vcf/S1.vcf.gz 2>/dev/null | grep -c . || true)
    if [ "$n_par" -eq 1 ]; then pass "par-${par_sex}: every base row of the PAR locus X:${par_pos} makes one record"
    else fail "par-${par_sex}: ${n_par} record(s) at chrX:${par_pos}, want 1"; fi
  done
  if grep -q 'Y pseudoautosomal rows: 12 read at their X positions. Pseudoautosomal loci on more than one row: 8: 2 with the same call kept once, 4 with one call beside no-calls kept the call, 2 with different calls made a no-call' "${WORK}/par-${par_sex}.log"; then
    pass "par-${par_sex}: the log counts the Y PAR rows"
  else fail "par-${par_sex}: no count of the Y PAR rows"; fi
  if grep -q 'Pseudoautosomal rows with one letter: 2 made no-calls' "${WORK}/par-${par_sex}.log"; then
    pass "par-${par_sex}: the log counts the one-letter PAR rows made no-calls"
  else fail "par-${par_sex}: no count of the one-letter PAR rows"; fi
}
for par_sex in male female none; do side "par-${par_sex}" par_case "$par_sex"; done
sides_end
# Three Y calls outside the PARs: Y:10000, and both probes of Y:9999.
if grep -q '^WARNING: 3 call(s) on Y outside the pseudoautosomal regions in a sample given as female' "${WORK}/par-female.log"; then
  pass "par-female: a Y call outside the PARs warns that it conflicts with the sex given"
else fail "par-female: no warning for a Y call outside the PARs"; fi
# The warning names the XX assumption, says that sex alone does not establish
# it, and names the route that keeps the calls. It makes no categorical claim
# that a female has no Y.
if grep -q '^Sex: female (read as XX, an assumption' "${WORK}/par-female.log"; then
  pass "par-female: the log says female is read as an XX assumption"
else fail "par-female: no line saying female is read as an XX assumption"; fi
if grep -q 'female is read as an XX ploidy assumption, and these calls conflict with it. Sex alone does not' "${WORK}/par-female.log" \
  && grep -q 'establish XX: a female can have a Y chromosome (46,XY)' "${WORK}/par-female.log"; then
  pass "par-female: the warning names the XX ploidy assumption and says sex alone does not establish it"
else fail "par-female: the warning does not name the XX ploidy assumption"; fi
if grep -q 'To keep them, run again without the sex argument' "${WORK}/par-female.log"; then
  pass "par-female: the warning names the run without a sex as the route that keeps the Y calls"
else fail "par-female: the warning does not say how to keep the Y calls"; fi
if grep -qi 'female has no copy of Y\|if the sample is male' "${WORK}/par-female.log"; then
  fail "par-female: the log says a female has no Y, or that only a male keeps the calls"
else pass "par-female: no categorical claim that a female has no Y"; fi
for par_sex in male none; do
  if grep -q 'WARNING: .* on Y outside the pseudoautosomal regions' "${WORK}/par-${par_sex}.log"; then
    fail "par-${par_sex}: the Y call warns"
  else pass "par-${par_sex}: no warning for the Y call"; fi
done

# A cut AncestryDNA file (its last row lost the second allele) stops with the
# line number and writes no VCF. The script before this check skipped the row
# and converted the rest.
cut_g="${WORK}/ancestrydna-cut"
setup_genome "$cut_g"
mkdir -p "${cut_g}/S1/raw"
{ cat "${REPO}/tests/fixtures/chip/ancestrydna.txt"; printf 'rs999\t1\t500\tA\n'; } > "${cut_g}/S1/raw/S1_raw.txt"
cut_line=$(wc -l < "${cut_g}/S1/raw/S1_raw.txt" | tr -d ' ')
echo "--- ancestrydna-cut: chip-to-vcf.sh S1 ancestrydna (line ${cut_line} has four columns)"
cut_rc=0
GENOME_DIR="$cut_g" REF_FASTA="${cut_g}/reference/test38.fasta" \
  "${REPO}/scripts/chip-to-vcf.sh" S1 ancestrydna > "${WORK}/ancestrydna-cut.log" 2>&1 || cut_rc=$?
sed 's/^/    /' "${WORK}/ancestrydna-cut.log"
if [ "$cut_rc" -ne 0 ]; then pass "ancestrydna-cut: chip-to-vcf.sh exited ${cut_rc}"
else fail "ancestrydna-cut: chip-to-vcf.sh exited 0 on a row with four columns"; fi
if grep -q "line ${cut_line}: want five tab-separated columns" "${WORK}/ancestrydna-cut.log"; then
  pass "ancestrydna-cut: the error names line ${cut_line}"
else fail "ancestrydna-cut: no error naming line ${cut_line}"; fi
if [ ! -e "${cut_g}/S1/vcf/S1.vcf.gz" ]; then pass "ancestrydna-cut: no VCF"
else fail "ancestrydna-cut: wrote a VCF from a cut file"; fi

# --- The genome build ---------------------------------------------------------

# convert NAME RAWFILE FORMAT: the raw file (on stdin, by redirection so rc
# stays in this shell) through chip-to-vcf.sh as sample S1; sets rc and leaves the log in WORK/NAME.log and the genome in
# WORK/NAME.
convert() {
  local name=$1 g="${WORK}/${1}"
  setup_genome "$g"
  mkdir -p "${g}/S1/raw"
  cat > "${g}/S1/raw/${2}"
  echo "--- ${name}: chip-to-vcf.sh S1 ${3}"
  rc=0
  GENOME_DIR="$g" REF_FASTA="${g}/reference/test38.fasta" \
    "${REPO}/scripts/chip-to-vcf.sh" S1 "$3" > "${WORK}/${name}.log" 2>&1 || rc=$?
  sed 's/^/    /' "${WORK}/${name}.log"
}

# refused NAME WHY PATTERN: the last convert exited non-zero, its log matches
# PATTERN (grep -E) and it wrote no VCF.
refused() {
  local name=$1 g="${WORK}/${1}"
  if [ "$rc" -ne 0 ]; then pass "${name}: chip-to-vcf.sh exited ${rc} on ${2}"
  else fail "${name}: chip-to-vcf.sh exited 0 on ${2}"; fi
  if grep -qE "$3" "${WORK}/${name}.log"; then pass "${name}: the error says why"
  else fail "${name}: no line matching '${3}'"; fi
  if [ ! -e "${g}/S1/vcf/S1.vcf.gz" ]; then pass "${name}: no VCF"
  else fail "${name}: wrote a VCF"; fi
}

# The fixtures with a header line added after their first line that names
# another build: refused before anything is converted.
labelled() { awk -v l="$1" '{ print } NR == 1 { print l }' "${REPO}/tests/fixtures/chip/${2}"; }

convert 23andme-build36 S1_raw.txt auto \
  < <(labelled '# We are using reference human assembly build 36 (also known as NCBI36).' 23andme.txt)
refused 23andme-build36 "a header naming build 36" 'line 2 names genome build 36: # We are using reference human assembly build 36'

convert ancestrydna-build38 S1_raw.txt auto \
  < <(labelled '#Columns two and three contain the chromosome and basepair position of the SNP using human reference build 38 coordinates.' ancestrydna.txt)
refused ancestrydna-build38 "GRCh37 positions under a header naming build 38" 'line 2 names genome build 38: '

convert myheritage-grch38 MyHeritage_raw_dna_data.csv auto < <(labelled '# Positions are on GRCh38.' myheritage.csv)
refused myheritage-grch38 "a header naming GRCh38" 'line 2 names genome build 38: # Positions are on GRCh38'

# A file already lifted to GRCh37, as the error tells the user to do, may name
# its old build and GRCh37 on one line: it converts.
lifted_case() {
  convert 23andme-lifted S1_raw.txt auto \
    < <(labelled '# Genotypes lifted from GRCh38 to GRCh37 by a liftover tool.' 23andme.txt)
  if [ "$rc" -eq 0 ] && [ -s "${WORK}/23andme-lifted/S1/vcf/S1.vcf.gz" ]; then
    pass "23andme-lifted: a header naming GRCh38 and GRCh37 on one line converts"
  else fail "23andme-lifted: chip-to-vcf.sh exited ${rc} on a header naming GRCh38 and GRCh37 on one line"; fi
}

# het_rows MODE: a 23andMe file whose header names build 37, with 250
# heterozygous rows on chr 1 (positions 1001-1250) of the made-up reference.
# MODE miss: neither allele is the reference base, as positions from another
# build give. MODE hit: one allele is the reference base, and every other
# position of chr 1 and chr X is a hom-REF row: 6,000 rows, about 130 KB, more
# than a pipe buffer holds, so a header read that stops early cannot kill the
# script with SIGPIPE on a full-size download.
het_rows() {
  local fa="${WORK}/het-ref/reference_hg19/human_g1k_v37.fasta"
  [ -s "$fa" ] || setup_genome "${WORK}/het-ref"
  printf '# This data file generated by 23andMe at: synthetic test fixture\n'
  printf '# We are using reference human assembly build 37 (also known as Annotation Release 104).\n'
  printf '# rsid\tchromosome\tposition\tgenotype\n'
  awk -v mode="$1" '/^>/ { c = substr($1, 2); next } c == "1" || c == "X" { s[c] = s[c] $0 }
    END {
      for (p = 1001; p <= 1250; p++) {
        r = substr(s["1"], p, 1)
        o = (r == "A" ? "CG" : (r == "C" ? "AT" : (r == "G" ? "AT" : "CG")))
        printf "rs%d\t1\t%d\t%s\n", 8000000 + p, p, (mode == "miss" ? o : r substr(o, 1, 1))
      }
      if (mode == "miss") exit
      for (p = 1; p <= 3000; p++) {
        if (p < 1001 || p > 1250) printf "rs%d\t1\t%d\t%s\n", 8000000 + p, p, substr(s["1"], p, 1) substr(s["1"], p, 1)
        printf "rs%d\tX\t%d\t%s\n", 8100000 + p, p, substr(s["X"], p, 1) substr(s["X"], p, 1)
      }
    }' "$fa"
}

het_cases() {
  convert het-miss S1_raw.txt 23andme < <(het_rows miss)
  refused het-miss "250 heterozygous calls that miss the reference base under a build 37 header" \
    '250 of 250 heterozygous calls have neither allele equal to the GRCh37'

  convert het-hit S1_raw.txt 23andme < <(het_rows hit)
  if [ "$rc" -eq 0 ]; then pass "het-hit: chip-to-vcf.sh exited 0 on 250 heterozygous calls that carry the reference base"
  else fail "het-hit: chip-to-vcf.sh exited ${rc} on 250 heterozygous calls that carry the reference base"; fi
  if grep -q 'Build check: 250 of 250 heterozygous calls carry the GRCh37 base' "${WORK}/het-hit.log"; then
    pass "het-hit: the build check says the positions fit GRCh37"
  else fail "het-hit: no build check line for 250 of 250"; fi
  if [ -s "${WORK}/het-hit/S1/vcf/S1.vcf.gz" ]; then pass "het-hit: wrote the VCF"
  else fail "het-hit: no VCF"; fi
  if grep -q 'Input: 6000 genotyped positions' "${WORK}/het-hit.log"; then pass "het-hit: read all 6000 rows"
  else fail "het-hit: did not read all 6000 rows"; fi
}

# --- A reference base that changed between the builds ------------------------
# GRCh38 carries another base than GRCh37 at chr1 2001-2006 and chrX 2001
# (each GRCh37 base b becomes the next one of A C G T, call it n; t is the one
# after n). A 23andMe file with, at those sites: the GRCh37 base twice (hom-ref
# on GRCh37), b and n, n twice, b with a third base t, a no-call (--), n with
# t (a multiallelic record that carries the GRCh38 base), and on chrX one
# GRCh37 base (a haploid reference call). Picard lifts the second and third
# only with RECOVER_SWAPPED_REF_ALT. The hom-ref and the haploid reference call
# have no ALT to swap: the second pass keeps them as 1/1 and 1 on GRCh38. The
# no-call has no genotype to keep and stays out. The third-base het and the
# multiallelic record are not biallelic SNPs with the GRCh38 base as ALT, so
# Picard cannot recover them: they stay out as reference mismatches. Each kind
# has its own count. Control sites at chr1 2101 and chrX 2101 are unchanged.
# The chrX control lifts in the first pass, so the lifted file ends with chrX
# while the rescued file starts again at chr1: the merge must accept a
# chromosome that comes back in a later file. An I/D probe (chr1 2201) is in no
# VCF record. The site list still holds it, and the three sites left out above:
# the chip probes them.
refchange_case() {
  local refchange_g refchange_rows want got
  refchange_g="${WORK}/refchange"
  setup_genome "$refchange_g"
  awk 'BEGIN { split("A C G T", base, " "); for (i = 1; i <= 4; i++) next_of[base[i]] = base[i % 4 + 1] }
    /^>/ { c = substr($1, 2); off = 0; print; next }
    {
      line = $0
      last = c == "chr1" ? 2006 : c == "chrX" ? 2001 : 0
      for (p = 2001; p <= last; p++) if (p > off && p <= off + length(line)) {
        k = p - off
        line = substr(line, 1, k - 1) next_of[substr(line, k, 1)] substr(line, k + 1)
      }
      off += length($0)
      print line
    }' "${refchange_g}/reference/test38.fasta" > "${refchange_g}/reference/test38.fasta.new"
  mv "${refchange_g}/reference/test38.fasta.new" "${refchange_g}/reference/test38.fasta"
  mkdir -p "${refchange_g}/S1/raw"
  refchange_rows=$(awk 'BEGIN { split("A C G T", base, " "); for (i = 1; i <= 4; i++) next_of[base[i]] = base[i % 4 + 1] }
    /^>/ { c = substr($1, 2); next } c == "1" { s = s $0 } c == "X" { x = x $0 }
    END {
      for (p = 2001; p <= 2006; p++) { b[p] = substr(s, p, 1); n[p] = next_of[b[p]]; t[p] = next_of[n[p]] }
      printf "# rsid\tchromosome\tposition\tgenotype\n"
      printf "rs9200001\t1\t2001\t%s%s\n", b[2001], b[2001]
      printf "rs9200002\t1\t2002\t%s%s\n", b[2002], n[2002]
      printf "rs9200003\t1\t2003\t%s%s\n", n[2003], n[2003]
      printf "rs9200004\t1\t2004\t%s%s\n", b[2004], t[2004]
      printf "rs9200005\t1\t2101\t%s%s\n", substr(s, 2101, 1), substr(s, 2101, 1)
      printf "rs9200006\t1\t2005\t--\n"
      printf "rs9200007\t1\t2006\t%s%s\n", n[2006], t[2006]
      xb = substr(x, 2001, 1)
      printf "rs9200008\tX\t2001\t%s\n", xb
      xc = substr(x, 2101, 1)
      printf "rs9200009\tX\t2101\t%s\n", xc
      printf "i9200010\t1\t2201\tDI\n"
      # what each should be on GRCh38: the GRCh38 base, then GT with its alleles
      printf "WANT chr1:2001 %s %s/%s 1/1\n", n[2001], b[2001], b[2001]
      printf "WANT chr1:2002 %s %s/%s 1/0\n", n[2002], b[2002], n[2002]
      printf "WANT chr1:2003 %s %s/%s 0/0\n", n[2003], n[2003], n[2003]
      printf "WANT chr1:2101 %s %s/%s 0/0\n", substr(s, 2101, 1), substr(s, 2101, 1), substr(s, 2101, 1)
      printf "WANT chrX:2001 %s %s 1\n", next_of[xb], xb
      printf "WANT chrX:2101 %s %s 0\n", xc, xc
    }' "${refchange_g}/reference_hg19/human_g1k_v37.fasta")
  grep -v '^WANT' <<<"$refchange_rows" > "${refchange_g}/S1/raw/S1_raw.txt"
  echo "--- refchange: chip-to-vcf.sh S1 23andme"
  rc=0
  # Ten rows with no build in the header are too few for the build check: say GRCh37.
  GENOME_DIR="$refchange_g" REF_FASTA="${refchange_g}/reference/test38.fasta" CHIP_BUILD=GRCh37 \
    "${REPO}/scripts/chip-to-vcf.sh" S1 23andme > "${WORK}/refchange.log" 2>&1 || rc=$?
  sed 's/^/    /' "${WORK}/refchange.log"
  if [ "$rc" -eq 0 ]; then pass "refchange: chip-to-vcf.sh exited 0"
  else fail "refchange: chip-to-vcf.sh exited ${rc}"; fi
  want=$(sed -n 's/^WANT //p' <<<"$refchange_rows")
  got=$(bcf "$refchange_g" query -f '%CHROM:%POS %REF [%TGT] [%GT]\n' /g/S1/vcf/S1.vcf.gz 2>/dev/null || true)
  if [ "$got" = "$want" ]; then
    pass "refchange: the GRCh37 hom-ref, haploid ref, het and hom-alt calls at changed bases have their GRCh38 REF and genotype; the no-call, third-base het and multiallelic record are left out"
  else
    fail "refchange: the records differ (want, then got)"
    printf '%s\n' "$want" "---" "$got" | sed 's/^/    /'
  fi
  if grep -q '  2 biallelic SNP call(s) kept with REF and ALT swapped$' "${WORK}/refchange.log" \
    && grep -q '  1 diploid homozygous GRCh37-reference call(s) kept as GRCh38 non-reference (1/1)$' "${WORK}/refchange.log" \
    && grep -q '  1 haploid GRCh37-reference call(s) kept as GRCh38 non-reference (1)$' "${WORK}/refchange.log" \
    && grep -q '  1 no-call(s) left out (no genotype to keep)$' "${WORK}/refchange.log" \
    && grep -q '  2 reference mismatch(es) not recovered and left out' "${WORK}/refchange.log"; then
    pass "refchange: the summary counts 2 swapped, 1 diploid and 1 haploid rescued, 1 no-call and 2 not recovered"
  else fail "refchange: the summary does not count 2 swapped, 1 diploid and 1 haploid rescued, 1 no-call and 2 not recovered"; fi

  check_sites refchange "$(printf 'chr1:%s\n' 2001 2002 2003 2004 2005 2006 2101 2201; printf 'chrX:2001\nchrX:2101')"
  if grep -q '^    10 GRCh38 position(s) from 10 probed position(s) in the file, called or not$' "${WORK}/refchange.log"; then
    pass "refchange: the summary counts the 10 probed positions"
  else fail "refchange: the summary does not count 10 probed positions"; fi
}
# --- A relative GENOME_DIR ----------------------------------------------------
# The 23andMe fixture again, with the folder given as ./DIR, ../DIR and DIR,
# and REF_FASTA left out (the default reference name) or relative to the
# folder: the same records as the run with the full path, and no docker volume
# of that name, which is what docker makes of a bare one.
relative_case() {
  local rel rel_g rel_rc full f from dir ref what
  rel="rel-$(basename "$WORK")"
  rel_g="${WORK}/${rel}"
  setup_genome "$rel_g"
  for f in fasta fasta.fai dict; do cp "${rel_g}/reference/test38.${f}" "${rel_g}/reference/GRCh38_no_alt_analysis_set.${f}"; done
  mkdir -p "${rel_g}/S1/raw" "${WORK}/beside"
  cp "${REPO}/tests/fixtures/chip/23andme.txt" "${rel_g}/S1/raw/S1_raw.txt"
  full=$(bcf "${WORK}/23andme" view -H /g/S1/vcf/S1.vcf.gz)
  [ -n "$full" ] || fail "relative: the run with the full path has no record to compare with"
  while IFS='|' read -r from dir ref; do
    rm -rf "${rel_g:?}/S1/vcf"
    rel_rc=0
    (cd "$from" && env GENOME_DIR="$dir" ${ref:+REF_FASTA="$ref"} "${REPO}/scripts/chip-to-vcf.sh" S1 auto) > "${WORK}/relative.log" 2>&1 || rel_rc=$?
    what="relative: GENOME_DIR=${dir} REF_FASTA=${ref:-(not set)}"
    if [ "$rel_rc" -eq 0 ] && [ "$(bcf "$rel_g" view -H /g/S1/vcf/S1.vcf.gz)" = "$full" ]; then pass "${what} gives the records of the full path"
    else
      fail "${what} exited ${rel_rc} or gave other records"
      sed 's/^/    /' "${WORK}/relative.log"
    fi
  done <<EOF
${WORK}|./${rel}|
${WORK}/beside|../${rel}|
${WORK}|${rel}|
${WORK}|${rel}|reference/test38.fasta
EOF
  if docker volume inspect "$rel" > /dev/null 2>&1; then
    fail "relative: docker made a volume named after the folder"
    docker volume rm "$rel" > /dev/null || true
  else pass "relative: no docker volume named after the folder"; fi
}

# The longest first.
side relative relative_case
side refchange refchange_case
side het het_cases
side 23andme-lifted lifted_case
sides_end

if [ "$FAILS" -gt 0 ]; then
  echo "test_chip_to_vcf: ${FAILS} check(s) failed"
  exit 1
fi
echo "test_chip_to_vcf: all checks passed"
