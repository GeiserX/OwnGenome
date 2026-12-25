#!/usr/bin/env bash
# Chip-to-VCF Converter — converts consumer genotyping array data to GRCh38 VCF
# Supports 23andMe, AncestryDNA, and MyHeritage raw data formats
#
# This script uses bcftools convert --tsv2vcf (NOT plink): plink's single-sample
# import sees one allele at a homozygous site and leaves the second allele
# missing, and --ref-from-fa does not fill it in, so every homozygous ALT
# genotype silently becomes homozygous REF. tsv2vcf reads REF from the FASTA.
#
# The positions must be on GRCh37. The script does not take that from the
# vendor: it stops when the header names another build, and when the
# heterozygous calls do not carry the GRCh37 base at their positions.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name> [format] [male|female]}
FORMAT=${2:-auto}  # auto, 23andme, myheritage, ancestrydna
SEX=${3:-}         # male, female, or empty when not known
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/keep-user-files.sh
. "$(dirname "$0")/lib/keep-user-files.sh"
validate_sample "$SAMPLE"
case "$SEX" in
  ""|male|female) ;;
  *) echo "ERROR: sex must be male or female (or left out), not '${SEX}'" >&2; exit 1 ;;
esac

# CHIP_BUILD=GRCh37 says the positions are on GRCh37. Only a file too small
# for the build check on the data, whose header names no build, needs it.
CHIP_BUILD=${CHIP_BUILD:-}
case "$CHIP_BUILD" in
  "" | GRCh37 | 37) ;;
  *)
    echo "ERROR: CHIP_BUILD=${CHIP_BUILD}: chip-to-vcf.sh reads GRCh37 (build 37) positions only." >&2
    echo "  Set CHIP_BUILD=GRCh37 or leave it unset. Nothing was converted." >&2
    exit 1 ;;
esac

RAW_DIR="${GENOME_DIR}/${SAMPLE}/raw"
VCF_DIR="${GENOME_DIR}/${SAMPLE}/vcf"
REF_HG19="${GENOME_DIR}/reference_hg19/human_g1k_v37.fasta"
REF_HG38="$REF_FASTA"
CHAIN="${GENOME_DIR}/liftover/hg19ToHg38.over.chain.gz"

echo "=== Chip-to-VCF Converter: ${SAMPLE} ==="
echo "Format: ${FORMAT}"
case "$SEX" in
  male) echo "Sex: male (read as XY, an assumption: one copy of X outside the pseudoautosomal regions, one copy of Y)" ;;
  female) echo "Sex: female (read as XX, an assumption: two copies of X, and a call on Y outside the pseudoautosomal regions conflicts with it)" ;;
  *) echo "Sex: not given" ;;
esac
echo "UCSC allows free non-commercial use of its hg19ToHg38 chain by independent researchers and nonprofit organisations. Other uses require a commercial licence. See docs/chip-data-guide.md."

# --- Validate prerequisites ---
# Picard LiftoverVcf reads the GRCh38 sequence dictionary (setup.sh creates it);
# the chrM records take their contig lines from the GRCh38 .fai.
for f in "$REF_HG19" "${REF_HG19}.fai" "$REF_HG38" "${REF_HG38}.fai" "$REF_DICT" "$CHAIN"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: Required file not found: ${f}" >&2
    echo "  Run the chip data prerequisite downloads first." >&2
    echo "  See docs/chip-data-guide.md for instructions." >&2
    exit 1
  fi
done

FINAL_VCF="${VCF_DIR}/${SAMPLE}.vcf.gz"
# Every GRCh38 position the chip probes, called or not (og facts, role chip_sites).
FINAL_SITES="${VCF_DIR}/${SAMPLE}_chip_sites.vcf.gz"
refuse_unknown "Give the chip data a sample name of its own, for example ${SAMPLE}_chip, with its raw file in ${GENOME_DIR}/${SAMPLE}_chip/raw/. Or move the files away." \
  "$FINAL_VCF" "${FINAL_VCF}.tbi" "${FINAL_VCF}.csi" "$FINAL_SITES" "${FINAL_SITES}.tbi" || exit 1

mkdir -p "$RAW_DIR" "$VCF_DIR"
# The working files in raw/ are written in place. One that is a link would send
# the output to the file behind it, so it moves away first.
for f in tsv2vcf.tsv{,.snv,.rcrs,.ploidy,.sorted,.dedup} tsv2vcf.log unsupported_indels.tsv indel_sites.tsv{,.rcrs} chrM_blocks.tsv \
  sites_{hg19,lifted,grch38}.tsv sites.log sites_{hg19,lifted,rejected}.vcf.gz {hg19,hg19_chr,hg19_nuclear,chrM_unlifted,chrM,merged}.vcf.gz \
  {lifted,liftover_rejected,homref_copies,homref_rescued,homref_unrescued}.vcf.gz {hg19_chr,chrM,lifted,homref_rescued,sites_lifted}.vcf.gz.tbi; do
  [ ! -L "${RAW_DIR}/${SAMPLE}_${f}" ] || set_previous_aside "${RAW_DIR}/${SAMPLE}_${f}"
done

# --- Step 0: Detect and normalize input format ---
# All formats become one TSV with the columns bcftools reads (-c ID,CHROM,POS,AA):
# rsid, chromosome, position, genotype as two letters.
RAW_TSV="${RAW_DIR}/${SAMPLE}_raw.txt"
CHIP_TSV="${RAW_DIR}/${SAMPLE}_tsv2vcf.tsv"

if [ "$FORMAT" = "auto" ]; then
  # Auto-detect based on available files
  if [ -f "${RAW_DIR}/MyHeritage_raw_dna_data.csv" ]; then
    FORMAT="myheritage"
  elif [ -f "${RAW_TSV}" ]; then
    # AncestryDNA names itself in its comment header and has a column header
    # with allele1 and allele2; 23andMe has neither.
    if head -n 40 "$RAW_TSV" | grep -iE 'ancestrydna|^rsid[[:space:]]+chromosome[[:space:]]+position[[:space:]]+allele1' > /dev/null; then
      FORMAT="ancestrydna"
    else
      FORMAT="23andme"
    fi
  else
    echo "ERROR: No raw data file found in ${RAW_DIR}/" >&2
    echo "  Expected one of:" >&2
    echo "    ${RAW_DIR}/MyHeritage_raw_dna_data.csv" >&2
    echo "    ${RAW_DIR}/${SAMPLE}_raw.txt" >&2
    exit 1
  fi
  echo "Auto-detected format: ${FORMAT}"
fi

# --- Genome build named in the header ---
# The vendors name the build of their positions in the comment header:
# 23andMe "reference human assembly build 37", AncestryDNA "human reference
# build 37.1 coordinates", MyHeritage "human reference build 37". A header line
# that names another build (build 36 or 38, NCBI36, GRCh38, hg18, hg38) and not
# build 37 too stops the conversion here: GRCh37 is the only build this
# script reads. A header that names no build goes on to the check on the data
# after stage 1.
case "$FORMAT" in
  myheritage) BUILD_FILE="${RAW_DIR}/MyHeritage_raw_dna_data.csv" ;;
  *) BUILD_FILE="$RAW_TSV" ;;
esac
HEADER_37=0
if [ -f "$BUILD_FILE" ]; then
  # awk reads the file itself: it stops at the first data row, and a writer
  # in front of it (tr, sed) would then die of SIGPIPE on a full-size file
  # and stop the script under pipefail.
  HEADER_BUILD=$(LC_ALL=C awk -v bom=$'\xEF\xBB\xBF' '
    NR == 1 && index($0, bom) == 1 { $0 = substr($0, 4) }
    { sub(/\r$/, "") }
    NR > 200 || (!/^#/ && NF > 0) { exit }
    # nums(l, re): every two-digit number after a match of re in l that is
    # not followed by a third digit (a dbSNP "build 151" is not a genome
    # build), each with a space in front.
    function nums(l, re,   r, c) {
      r = ""
      while (match(l, re)) {
        c = substr(l, RSTART + RLENGTH, 1)
        if (c !~ /[0-9]/) r = r " " substr(l, RSTART + RLENGTH - 2, 2)
        l = substr(l, RSTART + RLENGTH)
      }
      return r
    }
    {
      l = tolower($0)
      n = split(nums(l, "build[ \t:=]*[0-9][0-9]") nums(l, "grch[ \t]*[0-9][0-9]") \
        nums(l, "ncbi[ \t]*[0-9][0-9]") (l ~ /hg18/ ? " 36" : "") (l ~ /hg19/ ? " 37" : "") \
        (l ~ /hg38/ ? " 38" : ""), b, " ")
      # A line that also names build 37 ("lifted from GRCh38 to GRCh37") does
      # not stop the conversion: the data check after stage 1 still catches a
      # file whose positions are not on GRCh37.
      has37 = 0; other = 0
      for (i = 1; i <= n; i++) {
        if (b[i] + 0 == 37) has37 = 1
        else if (b[i] + 0 && !other) other = b[i] + 0
      }
      if (other && !has37) { printf "%d\t%d\t%s\n", NR, other, $0; stop = 1; exit }
      if (has37) seen37 = 1
    }
    # A header that names build 37 and no other build prints 37: the data
    # check below leans on it when the file is too small to check.
    END { if (!stop && seen37) print "37" }' "$BUILD_FILE")
  if [ "$HEADER_BUILD" = 37 ]; then
    HEADER_37=1
  elif [ -n "$HEADER_BUILD" ]; then
    IFS=$'\t' read -r hb_line hb_build hb_text <<< "$HEADER_BUILD"
    echo "ERROR: ${BUILD_FILE} line ${hb_line} names genome build ${hb_build}: ${hb_text}" >&2
    echo "  chip-to-vcf.sh reads GRCh37 (build 37) positions only, so it would put every" >&2
    echo "  genotype at the wrong place. Download the file again from the vendor (current" >&2
    echo "  23andMe, AncestryDNA and MyHeritage downloads are on build 37) or lift it to" >&2
    echo "  GRCh37 first. Nothing was converted." >&2
    exit 1
  fi
fi

# Insertion and deletion probes. 23andMe and AncestryDNA write a called indel
# as I and D letters (II, DI, DD), not as bases. bcftools' two-letter (AA)
# genotype reader skips such a row and only counts it in "Rows skipped", and
# the letters do not say which bases were inserted or deleted, nor whether I or
# D is the reference state of that probe. So the converter cannot place them:
# each one goes to ${SAMPLE}_unsupported_indels.tsv with the vendor's own
# chromosome, position and call, and the summary counts it as not assessed.
# The rows leave right after the vendor file is read, before any position is
# changed (the 23andMe MT remap would move an MT probe, or drop it in a chain
# gap). Some of these probes are clinically important (the BRCA1 and BRCA2
# founder deletions, CFTR p.Phe508del), so a clean screen of the VCF says
# nothing about them.
INDEL_TSV="${RAW_DIR}/${SAMPLE}_unsupported_indels.tsv"
INDEL_SITES="${RAW_DIR}/${SAMPLE}_indel_sites.tsv"
printf 'rsid\tchrom\tpos\tcall\n' > "$INDEL_TSV"
split_indel_probes() {
  awk -F'\t' -v OFS='\t' -v indels="$INDEL_TSV" '
    $4 ~ /[ID]/ { print $1, $2, $3, $4 >> indels; next }
    { print }' "$CHIP_TSV" > "${CHIP_TSV}.snv"
  mv -f "${CHIP_TSV}.snv" "$CHIP_TSV"
  # The same rows for the site list, where an MT position moves to the rCRS.
  tail -n +2 "$INDEL_TSV" > "$INDEL_SITES"
}

case "$FORMAT" in
  myheritage)
    INPUT="${RAW_DIR}/MyHeritage_raw_dna_data.csv"
    if [ ! -f "$INPUT" ]; then
      echo "ERROR: MyHeritage file not found: ${INPUT}" >&2
      exit 1
    fi
    # MyHeritage: a comment header, a column header row (RSID, CHROMOSOME,
    # POSITION, RESULT), then quoted comma-separated rows, often with
    # Windows (CRLF) line endings. The carriage return is dropped before
    # anything else, or it would stay on the genotype column.
    echo "Converting MyHeritage CSV to TSV..."
    tr -d '\r' < "$INPUT" | sed 's/"//g' | awk -F',' -v OFS='\t' '
      /^#/ || NF == 0 || tolower($1) == "rsid" { next }
      { print $1, $2, $3, $4 }' > "$CHIP_TSV"
    split_indel_probes
    ;;
  23andme)
    if [ ! -f "$RAW_TSV" ]; then
      echo "ERROR: Raw data file not found: ${RAW_TSV}" >&2
      echo "  Place your 23andMe file at this path." >&2
      exit 1
    fi
    # rsid, chromosome, position, genotype already; drop the comment header.
    # A file saved again by an editor that adds a UTF-8 byte order mark keeps
    # its first line a comment: the mark is dropped before both reads.
    BOM=$'\xEF\xBB\xBF'
    LC_ALL=C sed "1s/^${BOM}//" "$RAW_TSV" | grep -v '^#' | tr -d '\r' > "$CHIP_TSV"
    split_indel_probes
    # 23andMe numbers its MT sites on hg19's chrM (the Yoruba sequence,
    # 16,571 bases), not on the rCRS that stage 1 reads REF from: its v5 site
    # list puts m.3243 at 3244. Each MT position moves to the rCRS through the
    # chrM chain of the hg19ToHg38 chain file (hg38's chrM is the rCRS). A
    # site inside one of that chain's gaps has no rCRS position and is
    # dropped, with its count printed. A file step 40 wrote
    # (og consumer export; its first line starts "# This data file was
    # generated by OwnGenome") already has dbSNP's rCRS MT positions, so its
    # MT sites stay where they are: moving them would put each one or two
    # bases off. A vendor file has no such line and moves as above.
    RCRS=0
    if head -n 1 "$RAW_TSV" | LC_ALL=C sed "s/^${BOM}//" | grep '^# This data file was generated by OwnGenome' > /dev/null; then
      RCRS=1
    fi
    MT_BLOCKS="${RAW_DIR}/${SAMPLE}_chrM_blocks.tsv"
    gzip -dc "$CHAIN" | awk -v OFS='\t' '
      $1 == "chain" { inm = ($3 == "chrM" && $8 == "chrM" && $5 == "+" && $10 == "+"); t = $6; q = $11; next }
      inm && $1 ~ /^[0-9]+$/ { print t, q, $1; t += $1 + $2; q += $1 + $3 }' > "$MT_BLOCKS"
    # mt_to_rcrs FILE: moves the MT rows of FILE and prints the counts.
    mt_to_rcrs() {
      awk -F'\t' -v OFS='\t' -v blocks="$MT_BLOCKS" -v rcrs="$RCRS" '
      BEGIN { while ((getline l < blocks) > 0) { split(l, b, "\t"); n++; T[n] = b[1]; Q[n] = b[2]; S[n] = b[3] } }
      $2 == "MT" && rcrs { kept++ }
      $2 == "MT" && !rcrs {
        mt++
        p = $3 + 0; to = 0
        for (i = 1; i <= n; i++) if (p > T[i] && p <= T[i] + S[i]) { to = Q[i] + p - T[i]; break }
        if (!to) { gap++; next }
        $3 = to
      }
      { print }
      END {
        if (kept) printf "  23andMe MT: written by OwnGenome step 40, %d site(s) already on rCRS positions, kept\n", kept > "/dev/stderr"
        if (mt && !n) printf "  23andMe MT: no chrM chain in the chain file; %d MT site(s) dropped\n", mt > "/dev/stderr"
        else if (mt) printf "  23andMe MT: %d site(s) moved from hg19 chrM to rCRS positions, %d in a chain gap dropped\n", mt - gap, gap > "/dev/stderr"
      }' "$1" > "${1}.rcrs"
      mv -f "${1}.rcrs" "$1"
    }
    mt_to_rcrs "$CHIP_TSV"
    mt_to_rcrs "$INDEL_SITES" 2> /dev/null   # the counts above are of the base probes
    ;;
  ancestrydna)
    if [ ! -f "$RAW_TSV" ]; then
      echo "ERROR: Raw data file not found: ${RAW_TSV}" >&2
      echo "  Place your AncestryDNA file at this path." >&2
      exit 1
    fi
    # AncestryDNA: a comment header, a column header row, then five columns
    # (rsid, chromosome, position, allele1, allele2). Chromosomes are numbers:
    # 23 is X, 24 is Y, 25 the X pseudoautosomal regions (X positions) and 26
    # the mitochondrion. A no-call is allele 0. The two alleles are joined into
    # the two-letter genotype bcftools reads; a no-call becomes "--", which
    # bcftools writes as a missing genotype (./.), as it does for 23andMe.
    # A data row without exactly five columns or with an empty allele (a cut
    # or damaged file) stops the conversion with its line number: skipping it
    # would drop a genotype, and one allele would become a haploid call.
    echo "Converting AncestryDNA (five columns, numeric chromosomes) to TSV..."
    tr -d '\r' < "$RAW_TSV" | awk -F'\t' -v OFS='\t' -v file="$RAW_TSV" '
      /^#/ || NF == 0 || tolower($1) == "rsid" { next }
      NF != 5 || $4 == "" || $5 == "" {
        printf "ERROR: %s line %d: want five tab-separated columns (rsid, chromosome, position, allele1, allele2) with both alleles, found %d column(s): %s\n", file, NR, NF, $0 > "/dev/stderr"
        exit 1
      }
      {
        c = $2
        if (c == "23" || c == "25") c = "X"
        else if (c == "24") c = "Y"
        else if (c == "26") c = "MT"
        a = $4; b = $5
        if (a == "0" || b == "0") { a = "-"; b = "-" }
        print $1, c, $3, a b
      }' > "$CHIP_TSV"
    split_indel_probes
    ;;
  *)
    echo "ERROR: Unknown format '${FORMAT}'. Use: auto, 23andme, myheritage, ancestrydna" >&2
    exit 1
    ;;
esac

# --- Haploid chromosomes ---
# A vendor column layout is not a copy number. AncestryDNA and MyHeritage write
# two allele letters on X, Y and MT even where a person has one copy, and step
# 40's own AncestryDNA layout repeats a one-copy call in both columns. So two
# equal letters on MT, on Y, and (for a male) on X outside the pseudoautosomal
# regions become one letter, which bcftools writes as a haploid call; two
# different letters there are a no-call, as step 40 writes them. Without a sex
# X outside the PARs stays as the file gives it, and the log says so (the PAR
# rules below still apply). Only base letters are rewritten: an I/D indel
# probe row is left as it is.
# The pseudoautosomal regions (PARs) are two copies in typical XX and XY
# samples, and GRCh37 holds their sequence on both X and Y: PAR1 is
# X:60,001-2,699,520 and Y:10,001-2,649,520, PAR2 X:154,931,044-155,260,560
# and Y:59,034,050-59,363,566. A row on a Y PAR is read at its X position, as
# AncestryDNA writes its PAR rows. A PAR row with one letter (a vendor that writes a male's X or
# Y as one copy) cannot say which two bases the person has there, so it is a
# no-call (not assessed), never a one-copy call. Every base row of one PAR
# locus, on X or on Y and however many the file has, is joined at its X
# position into one row: the call when the other rows are no-calls ("--", "-"
# or ".", which bcftools also reads as missing), the call once when all agree,
# and a no-call when any two calls differ. The kept row is the locus's first X
# row, or its first Y row when it has none. An I/D indel probe row is not a
# base call: it is never joined, moved or counted, and a base call at its
# locus stays as it is.
# The sex given is read as a ploidy assumption: male as XY, female as XX.
# Sex does not establish the chromosomes: a female can be 46,XY (10 of 29
# females with complete gonadal dysgenesis in Rocha et al. 2011, PMID
# 21982289), and the sex given or the sample can be wrong. Under the XX
# assumption Y outside the PARs has no copy, so a call there conflicts with
# it: it becomes a no-call (not assessed), and a warning says so and names
# the route that keeps these calls (run again without a sex, which writes Y
# outside the PARs as one copy and leaves X as the file gives it).
awk -F'\t' -v OFS='\t' -v sex="$SEX" '
  function ypar_to_x(p) {
    if (p >= 10001 && p <= 2649520) return p + 50000
    if (p >= 59034050 && p <= 59363566) return p + 95896994
    return 0
  }
  function xpar(p) { return (p >= 60001 && p <= 2699520) || (p >= 154931044 && p <= 155260560) }
  function bases(g,   a, b) { a = substr(g, 1, 1); b = substr(g, 2, 1); if (b == "") b = a; return a < b ? a b : b a }
  # A PAR genotype: one letter is unresolved, so a no-call.
  function par_gt(g) { return g ~ /^[ACGT]$/ ? "--" : g }
  function called(g) { return g != "" && g != "." && g !~ /-/ }
  # A base genotype or a no-call; an I/D indel probe is neither and is left
  # as it is, never paired with a base call at its locus.
  function base_probe(g) { return g ~ /^[ACGT]+$/ || !called(g) }
  # The X position of a PAR row, or 0 outside the PARs.
  function par_x(c, p) { return c == "Y" ? ypar_to_x(p) : (c == "X" && xpar(p) ? p : 0) }
  # A haploid site (MT, Y, or X outside the PARs for a male) with a probe
  # whose two letters differ: the probes there disagree, so every row of the
  # locus becomes a no-call, never only the one with the mixed letters.
  function hap_site(c, p) { return !par_x(c, p) && (c == "MT" || c == "Y" || (c == "X" && sex == "male" && !xpar(p))) }
  NR == FNR {
    if ($4 ~ /^[ACGT][ACGT]$/ && substr($4, 1, 1) != substr($4, 2, 1) && hap_site($2, $3 + 0)) mixed_at[$2 FS ($3 + 0)] = 1
    if (!base_probe($4) || !(to = par_x($2, $3 + 0))) next
    rows[to]++
    if ($2 == "X") has_x[to] = 1
    g = par_gt($4)
    if (!called(g)) next
    calls[to]++
    if (!(to in call)) call[to] = g
    else if (bases(call[to]) != bases(g)) differs[to] = 1
    next
  }
  !base_probe($4) { print; next }
  {
    p = $3 + 0
    if ((to = par_x($2, p))) {
      if ($2 == "Y") moved++
      if ($4 ~ /^[ACGT]$/) one_letter_par++
      if ((to in kept) || ($2 == "Y" && (to in has_x))) next
      kept[to] = 1
      $2 = "X"; $3 = to; p = to
      $4 = (to in differs) ? "--" : ((to in call) ? call[to] : par_gt($4))
      if (rows[to] > 1) {
        joined++
        if (to in differs) differ++
        else if (calls[to] > 1) same++
        else if (calls[to] == 1) one_called++
      }
    }
    if ($2 == "Y" && sex == "female" && $4 ~ /^[ACGT]+$/) { $4 = "--"; female_y++ }
    hap = ($2 == "MT" || $2 == "Y" || ($2 == "X" && sex == "male" && !xpar(p)))
    if (hap && $4 ~ /^[ACGT][ACGT]?$/ && (($2 FS p) in mixed_at) && !($4 ~ /^[ACGT][ACGT]$/ && substr($4, 1, 1) != substr($4, 2, 1))) { $4 = "--"; beside_mixed++ }
    if (hap && $4 ~ /^[ACGT][ACGT]$/) {
      a = substr($4, 1, 1); b = substr($4, 2, 1)
      if (a == b) { $4 = a; one++ } else { $4 = "--"; mixed++ }
    }
    print
  }
  END {
    printf "  Haploid sites (MT, Y%s): %d two-letter call(s) written as one copy, %d with two different letters made no-calls\n", (sex == "male" ? ", X outside the PARs" : ""), one, mixed > "/dev/stderr"
    if (beside_mixed) printf "  Haploid sites with a probe of two different letters: %d other call(s) there made no-calls (the probes disagree)\n", beside_mixed > "/dev/stderr"
    if (moved) printf "  Y pseudoautosomal rows: %d read at their X positions.", moved > "/dev/stderr"
    if (joined) printf "%sPseudoautosomal loci on more than one row: %d: %d with the same call kept once, %d with one call beside no-calls kept the call, %d with different calls made a no-call", (moved ? " " : "  "), joined, same, one_called, differ > "/dev/stderr"
    if (moved || joined) print "" > "/dev/stderr"
    if (one_letter_par) printf "  Pseudoautosomal rows with one letter: %d made no-calls (two copies there, and one letter does not say which two)\n", one_letter_par > "/dev/stderr"
    if (sex == "") print "  Sex not given: X calls outside the PARs are kept as the file gives them (pass male or female as the third argument); X PAR calls can still change (joined with their Y rows, or a no-call)" > "/dev/stderr"
    if (female_y) {
      printf "WARNING: %d call(s) on Y outside the pseudoautosomal regions in a sample given as female.\n", female_y > "/dev/stderr"
      print "  female is read as an XX ploidy assumption, and these calls conflict with it. Sex alone does not" > "/dev/stderr"
      print "  establish XX: a female can have a Y chromosome (46,XY), or the sex given or the sample may be wrong." > "/dev/stderr"
      print "  Under the XX assumption these calls are written as no-calls (not assessed)." > "/dev/stderr"
      print "  To keep them, run again without the sex argument: Y outside the pseudoautosomal regions is then" > "/dev/stderr"
      print "  written as one-copy calls, and X as the file gives it." > "/dev/stderr"
    }
  }' "$CHIP_TSV" "$CHIP_TSV" > "${CHIP_TSV}.ploidy"
mv -f "${CHIP_TSV}.ploidy" "$CHIP_TSV"

# Sorted by chromosome, then position: bcftools writes rows in input order and
# the index needs each chromosome in one block. AncestryDNA lists its X
# pseudoautosomal rows (25) after Y (24).
LC_ALL=C sort -t "$(printf '\t')" -k2,2 -k3,3n "$CHIP_TSV" > "${CHIP_TSV}.sorted"
mv -f "${CHIP_TSV}.sorted" "$CHIP_TSV"

# --- Probed positions ---
# The site list says which positions the chip tests, so a reader can tell "not
# on the array" from "on the array, not called". The VCF cannot say that: it
# has no I/D probe and no no-call at a base that GRCh38 changed. So the list
# comes from the vendor's rows, before any of them is left out for its
# genotype. An I/D row on a Y PAR is listed at its X position, as the base rows
# above. MT rows are on the rCRS already and are not lifted.
SITES_TSV="${RAW_DIR}/${SAMPLE}_sites_hg19.tsv"
awk -F'\t' -v OFS='\t' '
  $3 !~ /^[0-9]+$/ || $3 + 0 == 0 { next }
  {
    c = $2; p = $3 + 0
    if (c == "Y" && p >= 10001 && p <= 2649520) { c = "X"; p += 50000 }
    else if (c == "Y" && p >= 59034050 && p <= 59363566) { c = "X"; p += 95896994 }
    print ".", c, p, "--"
  }' "$CHIP_TSV" "$INDEL_SITES" | LC_ALL=C sort -t "$(printf '\t')" -k2,2 -k3,3n -u > "$SITES_TSV"

INDEL_COUNT=$(($(wc -l < "$INDEL_TSV") - 1))
if [ "$INDEL_COUNT" -gt 0 ]; then
  echo "WARNING: ${INDEL_COUNT} indel probe(s) with I/D genotypes cannot be converted and are NOT assessed." >&2
  echo "  The I/D letters do not give the inserted or deleted bases, so these calls are" >&2
  echo "  not in the VCF and no later step sees them. They are listed in ${INDEL_TSV}." >&2
fi
# Duplicate probes: a chip can test one base with two or more probes (the
# 23andMe v5 list has about 2,400 such positions), and bcftools would write
# each row as its own record. Rows at one position with a single-base call
# (one or two of A, C, G, T, or a no-call) become one row:
#   - the called probes agree (allele order and a haploid call against its
#     homozygous form do not count): their genotype, with their IDs joined
#     by ";";
#   - they disagree: no genotype ("--"). A pair where one probe says the
#     reference and the other an ALT shows a probe failed, and the report
#     must not show the ALT call alone. A pair on opposite strands counts
#     as disagreeing too: the vendors report the + strand;
#   - no probe is called: no genotype, all IDs joined.
# Other rows (indel probes, D and I) pass through as they are; bcftools
# skips them.
LC_ALL=C awk -F'\t' -v OFS='\t' '
  function norm(g,   a, b) {
    g = toupper(g)
    if (g !~ /^[ACGT][ACGT]?$/) return ""
    a = substr(g, 1, 1); b = (length(g) == 2 ? substr(g, 2, 1) : a)
    return (a < b ? a b : b a)
  }
  function flush(   i, ids, cids, gt, same) {
    if (n == 1) print row[1]
    else if (n > 1) {
      dup++; ids = ""; cids = ""; gt = ""; same = 1
      for (i = 1; i <= n; i++) {
        ids = ids (ids == "" ? "" : ";") id[i]
        if (g[i] == "") continue
        cids = cids (cids == "" ? "" : ";") id[i]
        if (gt == "") { gt = geno[i]; first = g[i] } else if (g[i] != first) same = 0
      }
      if (gt == "") print ids, chr, pos, "--"
      else if (same) { agree++; print cids, chr, pos, gt }
      else { disagree++; print cids, chr, pos, "--" }
    }
    n = 0
  }
  $2 != chr || $3 != pos { flush(); chr = $2; pos = $3 }
  {
    if ($4 ~ /^-+$/) { n++; row[n] = $0; id[n] = $1; g[n] = ""; geno[n] = $4; next }
    if (norm($4) == "") { print; next }
    n++; row[n] = $0; id[n] = $1; g[n] = norm($4); geno[n] = $4
  }
  END {
    flush()
    if (dup) printf "  Duplicate probes: %d position(s) with more than one probe: %d agree (one record, IDs joined), %d disagree (no genotype), %d not called.\n", dup, agree, disagree, dup - agree - disagree > "/dev/stderr"
  }' "$CHIP_TSV" > "${CHIP_TSV}.dedup"
mv -f "${CHIP_TSV}.dedup" "$CHIP_TSV"

VARIANT_COUNT=$(grep -c . "$CHIP_TSV" || true)
echo "Input: ${VARIANT_COUNT} genotyped positions"

# --- Step 1: Convert to hg19 VCF with proper REF/ALT ---
echo ""
echo "--- Stage 1: Converting to hg19 VCF (bcftools convert --tsv2vcf) ---"
echo "  This looks up the reference allele at each position from the FASTA."
echo "  Homozygous ALT genotypes will be correctly encoded as GT 1/1."

# bcftools writes the hg19 FASTA's .fai next to it when it is missing, so that
# directory is writable here.
# Its counts (Hom RR, Het RA, Hom AA, Het AA) go to stderr; they are kept for
# the build check below and printed as before.
CONVERT_LOG="${RAW_DIR}/${SAMPLE}_tsv2vcf.log"
convert_rc=0
run_in --rw "$(dirname "$REF_HG19")" --cpus 2 --memory 4g \
  "${BCFTOOLS_IMAGE}" \
  bcftools convert --tsv2vcf "/genome/${SAMPLE}/raw/${SAMPLE}_tsv2vcf.tsv" \
    -f /genome/reference_hg19/human_g1k_v37.fasta \
    -s "${SAMPLE}" \
    -c ID,CHROM,POS,AA \
    -Oz -o "/genome/${SAMPLE}/raw/${SAMPLE}_hg19.vcf.gz" 2> "$CONVERT_LOG" || convert_rc=$?
cat "$CONVERT_LOG" >&2
[ "$convert_rc" -eq 0 ] || exit "$convert_rc"

# --- Build check on the data ---
# On GRCh37 a heterozygous call nearly always carries the reference base at
# its position: bcftools counts it as "Het RA". A call where neither allele is
# the reference base ("Het AA") is rare, a site with three alleles. Positions
# from another build (GRCh38, build 36) land on unrelated bases, so about half
# of their heterozygous calls miss the base. More than 10% of at least 200
# heterozygous calls missing it stops the conversion, whatever the header
# says.
# With fewer than 200 heterozygous calls the homozygous calls decide: at chip
# sites most people carry the reference allele, so on GRCh37 most homozygous
# calls are the reference base ("Hom RR"). On another build a call matches an
# unrelated base, about one time in four. At least half of at least 200
# homozygous calls on the reference base fit GRCh37; under a third stops the
# conversion. Anything else leaves the build unchecked: the conversion goes on
# only when the header names build 37 or CHIP_BUILD=GRCh37 is set.
BUILD_COUNTS=$(awk -F'\t' '
  /^Hom RR:/ { rr = $2 + 0 }
  /^Het RA:/ { ra = $2 + 0; r = 1 }
  /^Hom AA:/ { hh = $2 + 0 }
  /^Het AA:/ { aa = $2 + 0; a = 1 }
  END { if (r && a) print ra, aa, rr + 0, hh + 0 }' "$CONVERT_LOG")
if [ -z "$BUILD_COUNTS" ]; then
  echo "ERROR: bcftools convert printed no Het RA and Het AA counts, so the genome build" >&2
  echo "  of the positions cannot be checked. Nothing was written." >&2
  rm -f "${RAW_DIR}/${SAMPLE}_hg19.vcf.gz"
  exit 1
fi
read -r HET_RA HET_AA HOM_RR HOM_AA <<< "$BUILD_COUNTS"
HET_ALL=$((HET_RA + HET_AA))
HOM_ALL=$((HOM_RR + HOM_AA))
if [ "$HET_ALL" -lt 200 ]; then
  if [ "$HOM_ALL" -ge 200 ] && [ $((HOM_RR * 2)) -ge "$HOM_ALL" ]; then
    echo "  Build check: ${HET_ALL} heterozygous call(s), fewer than 200; ${HOM_RR} of ${HOM_ALL} homozygous calls"
    echo "  carry the GRCh37 base ($((HOM_RR * 100 / HOM_ALL))%): the positions fit GRCh37."
  elif [ "$HOM_ALL" -ge 200 ] && [ $((HOM_RR * 3)) -lt "$HOM_ALL" ]; then
    echo "ERROR: ${HOM_RR} of ${HOM_ALL} homozygous calls carry the GRCh37 base at their position" >&2
    echo "  ($((HOM_RR * 100 / HOM_ALL))%; on GRCh37 most do, on another build about one in four). The" >&2
    echo "  positions do not look like GRCh37 (GRCh38 or build 36?), whatever the file says." >&2
    echo "  Lift the file to GRCh37 or download it again from the vendor. Nothing was written." >&2
    rm -f "${RAW_DIR}/${SAMPLE}_hg19.vcf.gz"
    exit 1
  else
    echo "  Build check: ${HET_ALL} heterozygous call(s), fewer than 200, and ${HOM_RR} of ${HOM_ALL} homozygous"
    echo "  call(s) on the GRCh37 base: the data cannot settle the build."
    if [ "$HEADER_37" = 1 ]; then
      echo "  The header names build 37: the positions are read as GRCh37, unchecked."
    elif [ -n "$CHIP_BUILD" ]; then
      echo "  CHIP_BUILD=${CHIP_BUILD} is set: the positions are read as GRCh37, unchecked."
    else
      echo "ERROR: the header names no genome build and the calls are too few to settle it." >&2
      echo "  Positions from another build would put every genotype at the" >&2
      echo "  wrong place. If you know the positions are on GRCh37 (build 37, hg19), run again" >&2
      echo "  with CHIP_BUILD=GRCh37. Nothing was written." >&2
      rm -f "${RAW_DIR}/${SAMPLE}_hg19.vcf.gz"
      exit 1
    fi
  fi
elif [ $((HET_AA * 10)) -gt "$HET_ALL" ]; then
  echo "ERROR: ${HET_AA} of ${HET_ALL} heterozygous calls have neither allele equal to the GRCh37" >&2
  echo "  base at their position ($((HET_AA * 100 / HET_ALL))%; on GRCh37 almost none do). The positions are" >&2
  echo "  not on GRCh37 (GRCh38 or build 36?), whatever the file says. Lift the file to" >&2
  echo "  GRCh37 or download it again from the vendor. Nothing was written." >&2
  rm -f "${RAW_DIR}/${SAMPLE}_hg19.vcf.gz"
  exit 1
else
  echo "  Build check: ${HET_RA} of ${HET_ALL} heterozygous calls carry the GRCh37 base: the positions fit GRCh37."
fi

# --- Step 2: Add chr prefix for liftover chain compatibility ---
echo ""
echo "--- Adding chr prefix to chromosome names ---"

# Build chr-prefix rename map. GRCh38 uses chrM (not chrMT) for mitochondria.
CHR_RENAME="${GENOME_DIR}/reference_hg19/chr_rename.txt"
{
  seq 1 22 | awk '{print $1" chr"$1}'
  echo "X chrX"
  echo "Y chrY"
  echo "MT chrM"
} > "$CHR_RENAME"

run_in --cpus 2 --memory 2g \
  "${BCFTOOLS_IMAGE}" \
  bcftools annotate \
    --rename-chrs /genome/reference_hg19/chr_rename.txt \
    "/genome/${SAMPLE}/raw/${SAMPLE}_hg19.vcf.gz" \
    -Oz -o "/genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz"

run_in "${BCFTOOLS_IMAGE}" \
  bcftools index -f -t "/genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz"

# The mitochondrion is not lifted. GRCh37's MT (the human_g1k_v37 FASTA that
# stage 1 read REF from) and GRCh38's chrM are the same sequence, the rCRS,
# so its positions stay as they are. The UCSC chain maps hg19's chrM instead
# (the Yoruba sequence, 16,571 bases): it would move rCRS positions one or two
# bases (m.1555 to 1553) and keep the record where the base happens to match.
# So chrM goes around Picard and is merged back below, with GRCh38's contigs.
run_in "${BCFTOOLS_IMAGE}" \
  bcftools view -t ^chrM "/genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz" \
    -Oz -o "/genome/${SAMPLE}/raw/${SAMPLE}_hg19_nuclear.vcf.gz"
run_in "${BCFTOOLS_IMAGE}" \
  bcftools view -t chrM "/genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz" \
    -Oz -o "/genome/${SAMPLE}/raw/${SAMPLE}_chrM_unlifted.vcf.gz"
run_in "${BCFTOOLS_IMAGE}" \
  bcftools reheader --fai "${REF_FASTA_C}.fai" \
    -o "/genome/${SAMPLE}/raw/${SAMPLE}_chrM.vcf.gz" \
    "/genome/${SAMPLE}/raw/${SAMPLE}_chrM_unlifted.vcf.gz"

# --- Step 3: Liftover to GRCh38 ---
echo ""
echo "--- Stage 2: Liftover to GRCh38 (Picard LiftoverVcf, chrM kept in place) ---"

# A 4 GiB Java heap in the 8 GiB container, under the 5.75 GiB
# scripts/lib/jvm-heap.sh allows there: Picard fills whatever heap it is
# given, and the container's limit also counts the page cache. A 4 GiB heap
# was measured with byte-identical output. Spill Picard's sort buffer after
# 50,000 records.
#
# Where GRCh38 has another reference base than GRCh37, Picard rejects the
# record (MismatchedRefAllele) unless RECOVER_SWAPPED_REF_ALT is on. With it,
# a biallelic SNP whose ALT is the GRCh38 base is kept with REF and ALT
# swapped and its genotype recoded (GRCh37 0/1 stays 0/1, GRCh37 1/1 becomes
# 0/0). Picard recovers biallelic SNPs only. The chip VCF holds GT only, so
# there is nothing else to recode.
# A reference call has no ALT (ALT "."), so Picard cannot swap it: a person
# homozygous for the GRCh37 base there (0/0), or a haploid call of it (0), is
# non-reference on GRCh38. Each such rejected record goes through Picard a
# second time as three copies, one per other base as ALT. Only the copy whose
# ALT is the GRCh38 base lifts (Picard checks the position, the strand and the
# base); it comes out as 1/1, or 1 for a haploid call. The other copies are
# rejected again. A no-call also has ALT ".", but it has no genotype to keep,
# so it gets no copies and stays rejected. Every other reference mismatch (a
# multiallelic record, or a call without the GRCh38 base among its alleles)
# stays rejected too. The summary counts each kind.
liftover() {
  (
    liftover_tmp=$(mktemp -d "${RAW_DIR}/.liftover.XXXXXX")
    trap 'rm -rf "$liftover_tmp"' EXIT
    run_in --cpus 2 --memory 8g \
      "${PICARD_IMAGE}" \
      java -Xmx4g -XX:+ExitOnOutOfMemoryError -jar /usr/picard/picard.jar LiftoverVcf \
        I="/genome/${SAMPLE}/raw/${SAMPLE}_${1}.vcf.gz" \
        O="/genome/${SAMPLE}/raw/${SAMPLE}_${2}.vcf.gz" \
        CHAIN=/genome/liftover/hg19ToHg38.over.chain.gz \
        R="${REF_FASTA_C}" \
        REJECT="/genome/${SAMPLE}/raw/${SAMPLE}_${3}.vcf.gz" \
        WARN_ON_MISSING_CONTIG=true \
        RECOVER_SWAPPED_REF_ALT=true \
        MAX_RECORDS_IN_RAM=50000 \
        TMP_DIR="$(cpath "$liftover_tmp")"
  )
}
liftover hg19_nuclear lifted liftover_rejected
# The copies: a rejected reference call (ALT ".", FILTER MismatchedRefAllele,
# GT 0/0, 0|0 or 0) with a one-base REF, once per other base as ALT, FILTER
# and INFO cleared. The chip VCF has GT as its only FORMAT field.
# shellcheck disable=SC2016 # awk reads its own fields.
HOMREF_COPIES='
  /^#/ { print; next }
  $5 == "." && $7 ~ /(^|;)MismatchedRefAllele(;|$)/ && $4 ~ /^[ACGT]$/ \
    && $9 == "GT" && ($10 == "0/0" || $10 == "0|0" || $10 == "0") {
    n = split("A C G T", b, " ")
    for (i = 1; i <= n; i++) if (b[i] != $4) { $5 = b[i]; $7 = "."; $8 = "."; print }
  }'
# shellcheck disable=SC2016 # The container shell expands the three arguments.
run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" \
  bash -o pipefail -c 'bcftools view "$1" | awk -F "\t" -v OFS="\t" "$3" | bcftools view -Oz -o "$2"' \
  _ "/genome/${SAMPLE}/raw/${SAMPLE}_liftover_rejected.vcf.gz" \
  "/genome/${SAMPLE}/raw/${SAMPLE}_homref_copies.vcf.gz" "$HOMREF_COPIES"
liftover homref_copies homref_rescued homref_unrescued

# The lifted records and chrM in one file, sorted in the GRCh38 contig order.
# The rescued calls start again at chr1 after the lifted file has reached
# chrX, and a plain concat stops on a chromosome that comes back in a later
# file. concat -a merges the indexed files by position instead.
# Picard can serialize unfiltered nuclear records as PASS. Restore FILTER '.'
# for every probe so the mixed output does not hide chrM from PASS-only screens.
# shellcheck disable=SC2016 # The container shell expands the four paths.
run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" \
  bash -eo pipefail -c '
    for f in "$1" "$2" "$3"; do bcftools index -f -t "$f"; done
    bcftools concat -a "$1" "$2" "$3" -Oz -o "$4"
  ' _ "/genome/${SAMPLE}/raw/${SAMPLE}_lifted.vcf.gz" \
  "/genome/${SAMPLE}/raw/${SAMPLE}_homref_rescued.vcf.gz" \
  "/genome/${SAMPLE}/raw/${SAMPLE}_chrM.vcf.gz" \
  "/genome/${SAMPLE}/raw/${SAMPLE}_merged.vcf.gz"

# --- The site list on GRCh38 ---
# Every probed position goes through the same liftover as a no-call. Where
# GRCh38 has another base than GRCh37, Picard rejects the record but names the
# GRCh38 position it reached (INFO/AttemptedLocus, chrom:start-end), and a
# probed position is all the list needs. A position with no place on GRCh38
# is not listed. bcftools then reads each REF from the GRCh38 FASTA.
echo ""
echo "--- Listing every probed position on GRCh38 ---"
SITES_LOG="${RAW_DIR}/${SAMPLE}_sites.log"
# sites_run ARGS...: a run_in call whose messages are shown only when it fails.
# bash -e: a command that fails ends the script, so a part of the list is never
# taken for all of it.
sites_run() {
  local rc=0
  run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" bash -eo pipefail -c "$@" 2> "$SITES_LOG" || rc=$?
  [ "$rc" -eq 0 ] || cat "$SITES_LOG" >&2
  return "$rc"
}
# shellcheck disable=SC2016 # The container shell expands the arguments.
sites_run '
    awk -F "\t" "\$2 != \"MT\"" "$1" > /tmp/nuclear.tsv
    bcftools convert --tsv2vcf /tmp/nuclear.tsv -f /genome/reference_hg19/human_g1k_v37.fasta \
      -s "$2" -c ID,CHROM,POS,AA -Ou \
      | bcftools annotate --rename-chrs /genome/reference_hg19/chr_rename.txt -Oz -o "$3"
  ' _ "/genome/${SAMPLE}/raw/${SAMPLE}_sites_hg19.tsv" "$SAMPLE" "/genome/${SAMPLE}/raw/${SAMPLE}_sites_hg19.vcf.gz"
liftover sites_hg19 sites_lifted sites_rejected
# shellcheck disable=SC2016 # The container shell expands the arguments.
sites_run '
    bcftools query -f "%CHROM\t%POS\n" "$1"
    bcftools query -i "FILTER~\"MismatchedRefAllele\"" -f "%INFO/AttemptedLocus\n" "$2" \
      | sed -E "s/:([0-9]+)-[0-9]+\$/\t\1/"
  ' _ "/genome/${SAMPLE}/raw/${SAMPLE}_sites_lifted.vcf.gz" "/genome/${SAMPLE}/raw/${SAMPLE}_sites_rejected.vcf.gz" \
  > "${RAW_DIR}/${SAMPLE}_sites_lifted.tsv"
{
  awk -F'\t' -v OFS='\t' '{ print ".", $1, $2, "--" }' "${RAW_DIR}/${SAMPLE}_sites_lifted.tsv"
  awk -F'\t' -v OFS='\t' '$2 == "MT" { $2 = "chrM"; print }' "$SITES_TSV"
} | LC_ALL=C sort -t "$(printf '\t')" -k2,2 -k3,3n -u > "${RAW_DIR}/${SAMPLE}_sites_grch38.tsv"

NEW_DIR=$(mktemp -d "${VCF_DIR}/.chip-to-vcf.XXXXXX")
trap 'rm -rf "$NEW_DIR"' EXIT
NEW_VCF="${NEW_DIR}/${SAMPLE}.vcf.gz"
# The calls and the site list carry the same line: an id of this conversion and
# the vendor file it read. og facts names the raw file from it, and lists the
# site list only beside calls with the same line.
RECORD="##OwnGenome_chip_conversion=${NEW_DIR##*.} raw/${BUILD_FILE##*/}"
# shellcheck disable=SC2016 # The container shell expands the arguments.
run_in --cpus 2 --memory 2g "${BCFTOOLS_IMAGE}" \
  bash -o pipefail -c '
    bcftools annotate -x FILTER --header-line "##source=OwnGenome-chip-to-vcf" --header-line "$2" -Ou "$1" \
      | bcftools sort -Oz -o "$3" -
  ' _ "/genome/${SAMPLE}/raw/${SAMPLE}_merged.vcf.gz" "$RECORD" "$(cpath "$NEW_VCF")"
# The list holds positions only: no genotype column.
NEW_SITES="${NEW_DIR}/${SAMPLE}_chip_sites.vcf.gz"
# shellcheck disable=SC2016 # The container shell expands the arguments.
sites_run '
    bcftools convert --tsv2vcf "$1" -f "$2" -s "$3" -c ID,CHROM,POS,AA -Ou \
      | bcftools view -G -Ou \
      | bcftools annotate --header-line "##source=OwnGenome-chip-sites" --header-line "$4" -Ou \
      | bcftools sort -Oz -o "$5" -
    bcftools index -t -f "$5"
  ' _ "/genome/${SAMPLE}/raw/${SAMPLE}_sites_grch38.tsv" "$REF_FASTA_C" "$SAMPLE" "$RECORD" "$(cpath "$NEW_SITES")"
MT_COUNT=$(run_in "${BCFTOOLS_IMAGE}" \
  bcftools view -H "/genome/${SAMPLE}/raw/${SAMPLE}_chrM.vcf.gz" | wc -l | tr -d ' ')

# --- Step 4: Index the final VCF, then put it and the site list in place ---
run_in "${BCFTOOLS_IMAGE}" \
  bcftools index -t -f "$(cpath "$NEW_VCF")"
# No index until its own file is in place: og facts lists no file without one,
# so a run killed here never pairs new calls with an older site list.
rm -f "${FINAL_VCF}.tbi" "${FINAL_SITES}.tbi"
put_new "$NEW_VCF" "$FINAL_VCF" "${NEW_VCF}.tbi" "${FINAL_VCF}.tbi" \
  "$NEW_SITES" "$FINAL_SITES" "${NEW_SITES}.tbi" "${FINAL_SITES}.tbi"

# --- Summary ---
echo ""
echo "=== Conversion complete ==="
echo "  Output VCF: ${VCF_DIR}/${SAMPLE}.vcf.gz"
echo "  Chip site list: ${FINAL_SITES}"
echo "    $(($(wc -l < "${RAW_DIR}/${SAMPLE}_sites_grch38.tsv"))) GRCh38 position(s) from $(($(wc -l < "$SITES_TSV"))) probed position(s) in the file, called or not"

run_in "${BCFTOOLS_IMAGE}" \
  bcftools stats "/genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" 2>/dev/null | \
  grep "^SN" | sed 's/^SN\t0\t/  /'

# count_records NAME [bcftools view options]: records of raw/<sample>_NAME.vcf.gz.
count_records() {
  local f=$1
  shift
  run_in "${BCFTOOLS_IMAGE}" \
    bcftools view -H "$@" "/genome/${SAMPLE}/raw/${SAMPLE}_${f}.vcf.gz" 2>/dev/null | wc -l | tr -d ' '
}
REJECTED_COUNT=$(count_records liftover_rejected)
SWAPPED_COUNT=$(count_records lifted -i 'INFO/SwappedAlleles=1')
REFCHANGE_COUNT=$(count_records liftover_rejected -i 'FILTER~"MismatchedRefAllele"')
NOCALL_COUNT=$(count_records liftover_rejected -i 'FILTER~"MismatchedRefAllele" && GT="mis"')
RESCUED_COUNT=$(count_records homref_rescued)
RESCUED_DIPLOID=$(count_records homref_rescued -i 'GT="AA"')
RESCUED_HAPLOID=$(count_records homref_rescued -i 'GT="A"')
echo "  GRCh38 reference base differs from GRCh37:"
echo "    ${SWAPPED_COUNT} biallelic SNP call(s) kept with REF and ALT swapped"
echo "    ${RESCUED_DIPLOID} diploid homozygous GRCh37-reference call(s) kept as GRCh38 non-reference (1/1)"
echo "    ${RESCUED_HAPLOID} haploid GRCh37-reference call(s) kept as GRCh38 non-reference (1)"
echo "    ${NOCALL_COUNT} no-call(s) left out (no genotype to keep)"
echo "    $((REFCHANGE_COUNT - RESCUED_COUNT - NOCALL_COUNT)) reference mismatch(es) not recovered and left out (a multiallelic record, or no allele equal to the GRCh38 base)"
echo "  Liftover rejected and left out: $((REJECTED_COUNT - RESCUED_COUNT)) variants (in ${SAMPLE}_liftover_rejected.vcf.gz, less the rescued ones)"
echo "  chrM: ${MT_COUNT} variants kept at their rCRS positions (not lifted)"
echo "  Indel probes (I/D genotypes): ${INDEL_COUNT} not assessed, listed in ${INDEL_TSV}"
echo ""
echo "You can now run pipeline steps 6, 7, 11, 25, and 27 on this VCF."
echo "See docs/chip-data-guide.md for which steps work and their limitations."
