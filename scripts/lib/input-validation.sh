#!/usr/bin/env bash
# Shared input checks for Nextflow tasks and the standalone Bash steps.
set -euo pipefail

fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

# Alias only primary chromosomes. Leave non-primary names as supplied.
canonical_contig_awk='
function canonical(id) {
  if (id ~ /^([1-9]|1[0-9]|2[0-2]|X|Y)$/) return "chr" id
  if (id ~ /^(M|MT|chrMT)$/) return "chrM"
  return id
}'

# Use both the header and the actual indexed contigs, even when the index
# cannot report per-contig counts. Never merge two names into one.
contig_map() {
  local input=$1 fai=$2 kind=$3 output=$4 schema=${5:-}
  bcftools view --no-version -h "$input" > "$work/header"
  local index_error="$work/index-error" missing_counts
  missing_counts="index of $input does not contain any count metadata. Please re-index with a newer version of bcftools or tabix."
  if bcftools index -s "$input" > "$work/index" 2> "$index_error"; then
    cat "$index_error" >&2
  else
    if [ "$(cat "$index_error")" != "$missing_counts" ]; then
      cat "$index_error" >&2
      return 1
    fi
    # With --all, bcftools also prints indexed names whose counts are unknown.
    if ! bcftools index -a -s "$input" > "$work/index" 2> "$index_error"; then
      if [ "$(cat "$index_error")" != "$missing_counts" ] || [ ! -s "$work/index" ]; then
        cat "$index_error" >&2
        return 1
      fi
    fi
  fi
  awk -F '\t' -v file="$input" -v kind="$kind" -v schema="$schema" "$canonical_contig_awk"'
    function error(message) {
      print "ERROR: " file ": " message > "/dev/stderr"
      bad = 1
    }
    function register(id, key) {
      key = canonical(id)
      if ((key in name) && name[key] != id)
        error("contig alias collision: " name[key] " and " id " both name " key)
      name[key] = id
      return key
    }
    FILENAME == ARGV[1] { reference[$1] = $2; next }
    FILENAME == ARGV[2] {
      if (kind == "gVCF" &&
          (/^##(reference|assembly)=/ || /^##contig=</) &&
          tolower($0) ~ /(grch37|hg19)([^0-9]|$)/)
        error("gVCF declares GRCh37/hg19; a GRCh38 companion is required")
      if ($0 !~ /^##contig=</ || !match($0, /[<,]ID=[^,>]+/)) next
      id = substr($0, RSTART + 4, RLENGTH - 4)
      key = register(id)
      declared[id] = 1
      if (match($0, /[<,]length=[0-9]+[,>]/)) {
        length_bp = substr($0, RSTART + 8, RLENGTH - 9)
        if ((key in reference) && length_bp + 0 != reference[key] + 0)
          error(id " length " length_bp " differs from reference " key " length " reference[key] " (wrong build or reference)")
        lengths[id] = length_bp
      } else if (schema != "") {
        hint = (key in reference) ? "declare ##contig=<ID=" id ",length=" reference[key] "> in its header" : "check the contig name and reference build"
        error(id " lacks the declared contig length needed to validate the companion pair. Recreate the " kind " with the matching reference and " hint)
      }
      next
    }
    $3 == "0" { next }
    {
      id = $1
      # PLINK and AncestryDNA write chrX, chrY, the X PAR and chrM as 23, 24,
      # 25 (XY) and 26. Left as they are, no step reads their records.
      if (id ~ /^(chr)?(2[3-6]|XY)$/)
        error("records on " id ", a PLINK-style numeric code (23 = chrX, 24 = chrY, 25 or XY = the X PAR, 26 = chrM) that no step reads: rename 23 to chrX, 24 to chrY and 26 to chrM with bcftools (annotate --rename-chrs), and merge 25/XY into chrX by hand after checking its positions are GRCh38 chrX positions")
      # PLINK 1.9 --output-chr 0M writes chr1 to chr9 as 01 to 09 and chrX,
      # chrY and chrM as 0X, 0Y and 0M (the X PAR stays XY, caught above).
      # Chromosomes 10 to 22 still match, so these records would leave quietly.
      if (id ~ /^0([1-9]|X|Y|M)$/)
        error("records on " id ", a PLINK --output-chr 0M code (01 to 09 = chr1 to chr9, 0X = chrX, 0Y = chrY, 0M = chrM) that no step reads: export the file again with plink --output-chr chrM, or rename 01 to 09 to chr1 to chr9, 0X to chrX, 0Y to chrY and 0M to chrM with bcftools (annotate --rename-chrs)")
      key = register(id)
      if (key != id && !(id in declared))
        error("indexed alias " id " has no ##contig declaration")
      if (kind == "gVCF" && (!(key in reference) || !(id in lengths)))
        error("indexed contig " id " lacks a matching reference contig and declared length")
      if (key in reference) matched++
      seen++
    }
    END {
      if (seen && !matched) error("no indexed contig matches the reference")
      if (kind == "gVCF" && !seen) error("gVCF index has no contigs with records")
      if (schema != "") {
        for (id in declared) print canonical(id), lengths[id] > schema
      }
      if (bad) exit 1
      for (key in name)
        if (key != name[key]) printf "%s\t%s\n", name[key], key
    }' "$fai" "$work/header" "$work/index" > "$output"
}

# PGP_ names are OwnGenome's own: its steps write INFO keys and header lines
# with that prefix and later steps trust them. In a user's VCF they come from
# elsewhere, for example from one of our result files given back as input, so
# they leave here, before any step adds its own. The whole prefix goes, not a
# list of names: a key a later version writes is covered too. The one line a
# user's file may bring is the mark of a genotyping array, with a known value.
own_filter() {
  awk -F '\t' -v OFS='\t' '
    /^##PGP_/ { if ($0 == "##PGP_SOURCE=genotyping_array") print; next }
    /^##INFO=</ {
      line = $0
      gsub(/"([^"\\]|\\.)*"/, "", line)
      if (line ~ /[<,]ID=PGP_/) next
    }
    /^#/ || $8 !~ /(^|;)PGP_/ { print; next }
    {
      n = split($8, item, ";")
      info = ""
      for (i = 1; i <= n; i++)
        if (item[i] !~ /^PGP_/) info = info (info == "" ? "" : ";") item[i]
      $8 = (info == "" ? "." : info)
      print
    }'
}

# Whether own_filter could change the file. A key the header does not define
# shows in the records alone, so this reads them all: about 3 s for the 5
# million records of a genome. A match elsewhere on a line costs a copy, no more.
has_own_names() {
  local found
  found=$(gzip -cdf "$1" | { LC_ALL=C grep -cF PGP_ || true; }) || fail "could not read $1 to the end; it may be truncated or corrupt"
  [ "$found" != 0 ]
}

# own_names INPUT OUTPUT INDEX_TYPE: write OUTPUT only when INPUT has such names.
own_names() {
  local input=$1 output=$2 index_type=$3
  has_own_names "$input" || return 0
  bcftools view --no-version -Ov "$input" | own_filter | bcftools view --no-version -Oz -o "$output"
  # Records out of position order have no index. Such a file came without one,
  # and its reader goes through the copy whole, as it would the file given.
  if ! bcftools index "--$index_type" "$output"; then
    if [ -e "$input.tbi" ] || [ -e "$input.csi" ]; then fail "could not index the private copy of $input"; fi
    rm -f "$output.tbi" "$output.csi"
    printf 'NOTE: the records of %s are not in position order, so its private copy has no index and is read whole\n' "$input" >&2
  fi
  printf 'Left out the INFO keys and header lines of %s that start with PGP_ (OwnGenome sets its own)\n' "$input" >&2
}

normalize_variant() {
  local input=$1 fai=$2 kind=$3 output=$4 index_type=$5
  contig_map "$input" "$fai" "$kind" "$work/rename"
  # A companion gVCF keeps its INFO: no step takes a PGP_ key from it, and
  # it is many times larger.
  if [ "$kind" = VCF ] && [ ! -s "$work/rename" ]; then
    own_names "$input" "$output" "$index_type"
    return
  fi
  if [ -s "$work/rename" ]; then
    local own=false
    if [ "$kind" = VCF ] && has_own_names "$input"; then own=true; fi
    # bcftools renames CHROM and its declaration, but leaves breakend mates alone.
    # It stops on a key the header does not define, so the names go first.
    if $own; then
      bcftools view --no-version -Ov "$input" | own_filter |
        bcftools annotate --no-version --rename-chrs "$work/rename" -Ov -
    else
      bcftools annotate --no-version --rename-chrs "$work/rename" -Ov "$input"
    fi |
      awk -F '\t' -v OFS='\t' "$canonical_contig_awk"'
        /^#/ || $5 !~ /[][]/ { print; next }
        {
          n = split($5, alt, ",")
          for (i = 1; i <= n; i++) {
            if (!match(alt[i], /[][][^][]+:[0-9]+[][]/)) continue
            opening = RSTART
            closing = RSTART + RLENGTH - 1
            if (substr(alt[i], opening, 1) != substr(alt[i], closing, 1)) continue
            chrom = substr(alt[i], opening + 1, closing - opening - 1)
            sub(/:[0-9]+$/, "", chrom)
            alt[i] = substr(alt[i], 1, opening) canonical(chrom) substr(alt[i], opening + 1 + length(chrom))
          }
          $5 = alt[1]
          for (i = 2; i <= n; i++) $5 = $5 "," alt[i]
          print
        }' |
      bcftools view --no-version -Oz -o "$output"
    bcftools index "--$index_type" "$output"
    printf 'Normalized chromosome aliases in %s\n' "$input" >&2
  fi
}

one_sample() {
  local input=$1 sample
  sample=$(bcftools query -l "$input") || return
  if [[ -z "$sample" || "$sample" == *$'\n'* ]]; then
    fail "$input must hold exactly one sample to use a companion gVCF"
  fi
  printf '%s\n' "$sample"
}

caller_from_header() {
  bcftools view --no-version -h "$1" | awk '
    { line = tolower($0) }
    line ~ /^##deepvariant_version=/ || line ~ /^##source="?deepvariant([^a-z]|$)/ { print "DeepVariant" }
    line ~ /^##clair3_version=/ || line ~ /^##source="?clair3([^a-z]|$)/ { print "Clair3" }
    line ~ /^##gatkcommandline=<id=haplotypecaller,/ || line ~ /^##source="?haplotypecaller([^a-z]|$)/ {
      print "HaplotypeCaller"
    }' | LC_ALL=C sort -u
}

compatible_pair() {
  local vcf=$1 gvcf=$2 fai=$3 vcf_sample gvcf_sample vcf_caller gvcf_caller
  vcf_sample=$(one_sample "$vcf")
  gvcf_sample=$(one_sample "$gvcf")
  [ "$vcf_sample" = "$gvcf_sample" ] || fail "VCF and companion gVCF sample names differ: '$vcf_sample' and '$gvcf_sample'"
  vcf_caller=$(caller_from_header "$vcf")
  gvcf_caller=$(caller_from_header "$gvcf")
  if [ -n "$vcf_caller" ] && [ -n "$gvcf_caller" ] && [ "$vcf_caller" != "$gvcf_caller" ]; then
    fail "VCF and companion gVCF identify different callers: '$vcf_caller' and '$gvcf_caller'"
  fi
  contig_map "$vcf" "$fai" VCF "$work/vcf-rename" "$work/vcf-contigs"
  contig_map "$gvcf" "$fai" gVCF "$work/gvcf-rename" "$work/gvcf-contigs"
  [ -s "$work/vcf-contigs" ] && [ -s "$work/gvcf-contigs" ] ||
    fail "both companion files must declare a reference contig dictionary"
  LC_ALL=C sort -o "$work/vcf-contigs" "$work/vcf-contigs"
  LC_ALL=C sort -o "$work/gvcf-contigs" "$work/gvcf-contigs"
  cmp -s "$work/vcf-contigs" "$work/gvcf-contigs" ||
    fail "VCF and companion gVCF declare different contig names or lengths"
}

digest() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum < "$1" | cut -d ' ' -f1
  else
    shasum -a 256 < "$1" | cut -d ' ' -f1
  fi
}

# The record binds both inputs and their indexes to a single caller run.
# Deliberately exclude timestamps, paths and sample names as proof of lineage.
pair_record() {
  local caller=$1 run=$2 evidence=$3 file hash
  shift 3
  for file in "$caller" "$run" "$evidence"; do
    if [[ "$file" != *[![:space:]]* || "$file" == *$'\n'* || "$file" == *$'\r'* || "$file" == *$'\t'* ]]; then
      fail "pair provenance needs a caller, a run identifier and a one-line evidence description"
    fi
  done
  printf 'OwnGenome-call-pair-v1\n%s\n%s\n%s\n' "$caller" "$run" "$evidence"
  for file in "$@"; do
    hash=$(digest "$file") || return
    printf '%s\n' "$hash"
  done
}

verify_pair_record() {
  local record=$1 caller run evidence
  shift
  [ -s "$record" ] || fail "missing companion provenance: $record (see docs/nextflow.md)"
  caller=$(sed -n '2p' "$record")
  run=$(sed -n '3p' "$record")
  evidence=$(sed -n '4p' "$record")
  pair_record "$caller" "$run" "$evidence" "$@" > "$work/expected"
  if ! cmp -s "$record" "$work/expected"; then
    fail "companion provenance does not bind these exact VCF, gVCF and index files: $record"
  fi
}

# A fifth argument names the DeepVariant model that will call this file. Those
# models (WGS, WES) are trained on short reads, so a read group marked as
# PacBio or Oxford Nanopore is refused: its calls would come from the wrong model.
check_alignment() {
  local input=$1 reference=$2 fai=$3 dict=$4 call_model=${5:-}
  samtools view -H --no-PG "$input" > "$work/alignment"
  if [ -n "$call_model" ]; then
    local long_read
    long_read=$(awk -F '\t' '$1 == "@RG" {
        for (i = 2; i <= NF; i++)
          if ($i ~ /^PL:/ && toupper(substr($i, 4)) ~ /^(PACBIO|ONT)$/) { print toupper(substr($i, 4)); exit }
      }' "$work/alignment")
    if [ -n "$long_read" ]; then
      fail "$input: a read group says PL:${long_read}, long reads, but this row has no VCF, so DeepVariant's ${call_model} model would call it. That model is trained on short reads. Give the row a VCF from a long-read caller (Clair3, or DeepVariant with its PACBIO or ONT model) beside the BAM, for example from scripts/03e-clair3.sh (docs/long-read-guide.md)."
    fi
  fi
  if grep -Eq $'^@SQ(\t[^\t]*)*\tM5:' "$work/alignment"; then
    # A dictionary older than the FASTA may hold the M5s of bases the FASTA
    # no longer has, so it is made again from the FASTA.
    if [ -n "$dict" ] && ! [ "$dict" -ot "$reference" ]; then
      cat "$dict" > "$work/dict"
    else
      samtools dict "$reference" > "$work/dict"
    fi
  else
    : > "$work/dict"
  fi
  # The masked and the default GRCh38 share every contig name and length, and
  # minimap2 and BWA write no M5, so only the aligner's @PG command line shows
  # which one a BAM was aligned to (as og-setup's check_bam_masked_reference).
  awk -F '\t' -v file="$input" -v reference="${reference##*/}" -v q="'" \
    -v long_takes='seed max-chain-skip max-chain-iter min-dp-len end-bonus end-seed-pen max-clip-ratio min-occ-floor lj-min-ratio score-N split-prefix cap-sw-mem cap-kalloc max-qlen junc-bed junc-bonus chain-gap-scale chain-skip-scale alt alt-drop mask-len q-occ-frac bucket-bits mb-size' '
    function error(message) {
      print "ERROR: " file ": " message > "/dev/stderr"
      bad = 1
    }
    function tag(t,   i, v) {
      v = ""
      for (i = 2; i <= NF; i++) if (index($i, t ":") == 1) v = substr($i, length(t) + 2)
      return v
    }
    FILENAME == ARGV[1] { length_bp[$1] = $2; order[$1] = FNR; next }
    FILENAME == ARGV[3] && $1 == "@PG" {
      id = tag("ID"); pn = tag("PN"); cl = tag("CL")
      # samtools merge writes ID:minimap2.1, a second merge minimap2.1.1.
      while (id ~ /\.[0-9]+$/) sub(/\.[0-9]+$/, "", id)
      if (id !~ /^(minimap2|bwa-mem2|bwa)$/ && pn !~ /^(minimap2|bwa-mem2|bwa)$/) next
      if (cl == "") next
      # The reference (or its index) is the first operand of the command
      # line: the options before it, the values they take (-o, -t, -R ...)
      # and the bwa subcommand are skipped, so an output or read group name
      # never counts as the reference. The letters are those that take a
      # value in the getopt string of each aligner.
      bwa = id ~ /^bwa/ || pn ~ /^bwa/
      takes = bwa ? "kcvsrtRABOEUwLdTQDmINofWxGhyKXHFzZ" : "wkKtrfvgGIdTsxpMnzABbOEmNuRFCoeUJj"
      nw = split(cl, w, " ")
      ref = ""; subcommand = 0
      for (i = 2; i <= nw && ref == ""; i++) {
        x = w[i]
        gsub("^[\"" q "]+|[\"" q "]+$", "", x)
        if (x == "") continue
        if (x ~ /^--/) {
          if (x !~ /=/ && index(" " long_takes " ", " " substr(x, 3) " ")) i++
          continue
        }
        if (x ~ /^-./) {
          for (j = 2; j <= length(x); j++)
            if (index(takes, substr(x, j, 1))) { if (j == length(x)) i++; break }
          continue
        }
        if (bwa && !subcommand && x ~ /^(mem|bwasw|aln|samse|sampe)$/) { subcommand = 1; continue }
        ref = x
      }
      sub(/.*\//, "", ref)
      if (index(ref, "_maskedGRC")) pg_masked = 1
      else pg_default = 1
      next
    }
    $1 != "@SQ" { next }
    {
      name = len = md5 = ""
      for (i = 2; i <= NF; i++) {
        if ($i ~ /^SN:/) name = substr($i, 4)
        if ($i ~ /^LN:/) len = substr($i, 4)
        if ($i ~ /^M5:/) md5 = tolower(substr($i, 4))
      }
      if (FILENAME == ARGV[2]) {
        reference_md5[name] = md5
        next
      }
      n++
      if (!(name in length_bp) || len !~ /^[0-9]+$/ || len + 0 != length_bp[name] + 0)
        error("sequence " name " length " len " is incompatible with the reference (expected " length_bp[name] ")")
      else if (order[name] <= last)
        error("sequence " name " is duplicated or out of reference order")
      else
        last = order[name]
      if (md5 != "" && md5 != reference_md5[name])
        error("sequence " name " has M5 " md5 " but the reference has " reference_md5[name])
      if (md5 == "" || md5 != reference_md5[name]) unproven = 1
    }
    END {
      if (!n) error("no @SQ sequences in the alignment header")
      want = index(reference, "_maskedGRC.") > 0
      if (pg_default && pg_masked)
        error("its aligner @PG lines name both the masked and the default reference (reads merged from the two): realign it to one (docs/realignment.md#the-masked-reference)")
      else if (!unproven) {
        # Every @SQ M5 matches the reference: the bases are proven.
      } else if (want && pg_default)
        error("the reference " reference " is the masked one, but this BAM was aligned to the default one (its aligner @PG line names no _maskedGRC file): realign it (docs/realignment.md#the-masked-reference)")
      else if (!want && pg_masked)
        error("this BAM was aligned to the masked reference (its aligner @PG line names a _maskedGRC file), but the reference is " reference ": use the masked reference (docs/realignment.md#the-masked-reference)")
      else if (want && !pg_masked)
        print "WARNING: " file ": no minimap2 or BWA @PG line with a command line, so the header cannot show it was aligned to the masked reference " reference ". If it was aligned to the default reference, realign it (docs/realignment.md#the-masked-reference)." > "/dev/stderr"
      exit bad
    }' \
    "$fai" "$work/dict" "$work/alignment"
  # The caller reads every read of the file and writes them under one output
  # name, so the read groups (SAM @RG SM) must name one sample at most.
  # Several read groups of one sample, or none with SM, are fine.
  awk -F '\t' -v file="$input" '
    $1 == "@RG" {
      for (i = 2; i <= NF; i++)
        if ($i ~ /^SM:./ && !(substr($i, 4) in seen)) {
          seen[substr($i, 4)] = 1
          list = list (n++ ? ", " : "") substr($i, 4)
        }
    }
    END {
      if (n > 1) {
        print "ERROR: " file ": read groups name " n " samples (" list "); OwnGenome calls one person per BAM or CRAM, so give it one file per sample (samtools split writes one file per read group)" > "/dev/stderr"
        exit 1
      }
      if (n) print "Alignment " file ": its read groups name sample " list
    }' "$work/alignment"
  duplicate_advisory "$input" "$reference"
}

# DeepVariant, like the other callers and the depth steps, skips only the
# reads already flagged as duplicates (0x400); it does not find them. A
# supplied short-read BAM or CRAM that no duplicate marker touched would count
# each PCR copy as another read. Advisory only: a note, no stop and no
# marking. Silent when an @PG line names a duplicate marker, when one of the
# first DUP_SAMPLE_READS reads carries the flag, or for long reads (PacBio,
# ONT), which are usually not duplicate-marked.
DUP_SAMPLE_READS=${DUP_SAMPLE_READS:-100000}
duplicate_advisory() {
  local input=$1 reference=$2 flagged
  if grep -Eiq $'^@RG\t(.*\t)?PL:(PACBIO|ONT|NANOPORE)(\t|$)' "$work/alignment" ||
    grep -Eq '^@PG.*(pbmm2|dorado|guppy|map-hifi|map-ont|map-pb|lr:hq)' "$work/alignment"; then
    return 0
  fi
  if grep -Eiq '^@PG.*(markdup|markduplicates|bammarkduplicates|dedup)' "$work/alignment"; then
    return 0
  fi
  flagged=$(samtools head -h 0 -n "$DUP_SAMPLE_READS" --reference "$reference" "$input" 2> /dev/null |
    awk -F '\t' 'int($2 / 1024) % 2 == 1 {n++} END {print n + 0}') || return 0
  [ "$flagged" = 0 ] || return 0
  printf 'NOTE: %s: %s\n' "$input" \
    "no duplicate marking found: no @PG line names samtools markdup, Picard or GATK MarkDuplicates, sambamba markdup or another marker, and none of the first ${DUP_SAMPLE_READS} reads has the duplicate flag (0x400). DeepVariant and the other callers skip only reads flagged as duplicates, so each PCR copy of a short-read library counts as another read. Mark duplicates first (samtools markdup or Picard MarkDuplicates; docs/02-alignment.md). A PCR-free library has few duplicates, but they should still be marked." >&2
}

# record-pair is for a producer that received both outputs from one execution.
# bind-pair is for a verified external run whose evidence the operator records.
command=${1:?Expected normalize, alignment, check-pair, bind-pair or record-pair}
shift
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
case "$command" in
  normalize) normalize_variant "$@" ;;
  own-names) own_names "$@" ;;
  own-filter) own_filter ;;
  alignment) check_alignment "$@" ;;
  check-pair)
    # FASTA index, proof, variant VCF, variant index, gVCF, gVCF index
    compatible_pair "$3" "$5" "$1"
    verify_pair_record "$2" "$3" "$4" "$5" "$6"
    ;;
  bind-pair)
    # FASTA index, caller, run ID, evidence, variant VCF/index, gVCF/index
    compatible_pair "$5" "$7" "$1"
    shift
    pair_record "$@"
    ;;
  record-pair) pair_record "$@" ;;
  *) fail "unknown input check: $command" ;;
esac
