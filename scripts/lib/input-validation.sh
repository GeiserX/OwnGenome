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

# Where GRCh37 and GRCh38 give a base the same position (Ensembl's GRCh37 to
# GRCh38 chain, the runs over 20 kb), and chrM: a REF base there says nothing
# about the build. So do the PARs of chrY, which the reference has as N.
same_position_awk='
function same_position(id, pos) {
  if (id == "chr1") return pos <= 177417
  if (id == "chr2") return pos <= 776114
  if (id == "chr4") return pos <= 36443
  if (id == "chr5") return pos <= 26899
  if (id == "chr6") return pos <= 904746
  if (id == "chr7") return pos <= 232484
  if (id == "chr9") return pos <= 12712751
  if (id == "chr11") return pos <= 1076496
  if (id == "chr18") return pos <= 764213 || (pos > 2156047 && pos <= 2271120) || (pos > 3644294 && pos <= 4738360)
  if (id == "chr19") return pos <= 993376
  if (id == "chrY") return pos <= 2781479 || pos > 56887902
  return id == "chrM"
}'

# telling_records MOST: of the VCF records on stdin, the contig as FASTA names
# it, position and REF of those that can tell GRCh38 from another build (see
# ref_anchors, which has fai), each once. MOST: a number, or "window" for the
# first of each 5 Mb. How many it read goes to $work/scanned.
telling_records() {
  awk -F '\t' -v OFS='\t' -v most="$1" -v scanned="$work/scanned" "$canonical_contig_awk$same_position_awk"'
    NR == FNR { bp[$1] = $2; next }
    {
      records++
      if (most != "window" && n >= most) next
      id = canonical($1)
      if (!(id in bp) || $2 + 0 < 1 || $2 + length($4) - 1 > bp[id] + 0 || $4 !~ /^[ACGTacgt]+$/) next
      if (same_position(id, $2 + 0)) next
      # One base is one piece of evidence, however many records repeat it.
      if ((id, $2 + 0, toupper($4)) in told) next
      if (most == "window" && ((id, int($2 / 5000000)) in seen)) next
      told[id, $2 + 0, toupper($4)] = 1; seen[id, int($2 / 5000000)] = 1; n++
      print id, $2, $4
    }
    END { print records + 0 > scanned }' "$fai" -
}

# ref_anchors VCF FASTA FAI prints "COMPARED DIFFERENT": how many records of
# VCF were compared with FASTA, and how many of those have another REF base.
# The ##contig lines are only what the file says about itself; the bases at
# its own positions are evidence. On GRCh38 none or almost none differ, on
# another build about three in four do. Only records that can tell the builds
# apart are compared. Left out: a contig or position FASTA lacks, a REF with a
# letter other than A, C, G or T (a gVCF block may start on N), and
# same_position. Of the others it takes the first 1000, a repeated one counted
# once, and one from each window of 100 kb every 5 Mb of chr1-22, X and Y,
# found with the index (without a usable index the first 1000 alone). A file can
# start with many records that are left out (chrM, the first bases of chr1), or
# that repeat one, so it reads on for those 1000, up to record 1,000,000. The
# caller gives the verdict, also on too few of them.
ref_anchors() {
  local vcf=$1 fasta=$2 fai=$3 compared kept scan
  # Both names of a contig, as VCF may not have been normalized.
  awk -F '\t' -v OFS='\t' '$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {
    for (s = 2500000; s < $2; s += 5000000) { print $1, s, s + 100000; print substr($1, 4), s, s + 100000 }
  }' "$fai" > "$work/windows.bed"
  # Most files have their 1000 in the first few thousand records; only then is more read, again from the start.
  for scan in 1000 30000 1000000; do
    bcftools head -h 0 -n "$scan" "$vcf" | telling_records 1000 > "$work/anchors"
    [ "$(wc -l < "$work/anchors")" -lt 1000 ] && [ "$(cat "$work/scanned")" -eq "$scan" ] || break
  done
  if bcftools view --no-version -H -R "$work/windows.bed" "$vcf" 2> "$work/windows.log" | telling_records window > "$work/spread"; then
    cat "$work/spread" >> "$work/anchors"
  else
    head -n 5 "$work/windows.log" >&2
  fi
  # Only what the comparison reads: no FILTER, INFO or genotype that the short
  # header would have to define. bcftools norm needs the contigs to write.
  awk -F '\t' -v OFS='\t' '
    BEGIN { print "##fileformat=VCFv4.2" }
    NR == FNR { print "##contig=<ID=" $1 ",length=" $2 ">"; next }
    FNR == 1 { print "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO" }
    !(($1, $2, $3) in seen) { seen[$1, $2, $3] = 1; print $1, $2, ".", $3, ".", ".", ".", "." }' \
    "$fai" "$work/anchors" > "$work/anchors.vcf"
  compared=$(grep -vc '^#' "$work/anchors.vcf" || true)
  if [ "$compared" -eq 0 ]; then
    echo "0 0"
    return 0
  fi
  if ! bcftools norm --no-version -c x -f "$fasta" -o "$work/anchors-kept.vcf" "$work/anchors.vcf" 2> "$work/norm.log"; then
    head -n 5 "$work/norm.log" >&2
    return 1
  fi
  kept=$(grep -vc '^#' "$work/anchors-kept.vcf" || true)
  echo "$compared $((compared - kept))"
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
# env sets the locale, not bash: see process_table_whole in common.sh.
has_own_names() {
  local found
  found=$(gzip -cdf "$1" | { env LC_ALL=C grep -cF PGP_ || true; }) || fail "could not read $1 to the end; it may be truncated or corrupt"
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

# long_read_signs < HEADER: each sign that a SAM header is of long reads, as
# "PLATFORM<tab>who says it<tab>the sign", PLATFORM being ONT or PACBIO:
#   @RG PL   ONT or PACBIO, or a name archives write for them (NANOPORE,
#            OXFORD_NANOPORE, PACBIO_SMRT)
#   @RG DS   basecall_model= (nanopore basecallers), READTYPE= (PacBio)
#   @PG      dorado, guppy or pbmm2 by its PN, its ID or its command, or
#            minimap2 or Winnowmap, by the same three, with a long-read
#            preset as the value of its -x option (-x V, -ax V, -axV). A file
#            with a preset's name is no sign, nor is the -x of another program.
# A BAM with no PL, or one relabelled PL:ILLUMINA, still names its aligner.
# og longread platform (rust/crates/og-steps/src/read_platform.rs) reads the
# same signs, and tests/fixtures/read_platform_cases.tsv holds both to it.
long_read_signs() {
  awk -F '\t' '
    function sign(platform, who, what) { print platform "\t" who "\t" what }
    function program(name) {
      name = tolower(name); sub(/^.*\//, "", name); sub(/[.].*$/, "", name)
      return name == "dorado" || name ~ /^guppy/ ? "ONT" : (name == "pbmm2" ? "PACBIO" : "")
    }
    # Also with a version or the suffix of a repeated ID: minimap2-2.28, minimap2.1.
    function minimap2(name) {
      name = tolower(name); sub(/^.*\//, "", name)
      return name ~ /^(minimap2|winnowmap)([-_.].*)?$/
    }
    { sub(/\r$/, "") }
    $1 == "@RG" {
      for (i = 2; i <= NF; i++) {
        if ($i ~ /^PL:/) {
          pl = toupper(substr($i, 4)); key = pl; gsub(/[^A-Z0-9]/, "", key)
          if (key ~ /^(ONT|NANOPORE|OXFORDNANOPORE)$/) sign("ONT", "a read group", "PL:" pl)
          if (key ~ /^(PACBIO|PACBIOSMRT)$/) sign("PACBIO", "a read group", "PL:" pl)
        } else if ($i ~ /^DS:/) {
          n = split(substr($i, 4), word, /[ ;]/)
          for (k = 1; k <= n; k++) {
            if (word[k] ~ /^basecall_model=./) sign("ONT", "a read group", word[k])
            if (word[k] ~ /^READTYPE=./) sign("PACBIO", "a read group", word[k])
          }
        }
      }
    }
    $1 == "@PG" {
      # minimap2 writes its own name as PN and ID, whatever its file is called.
      named = 0
      for (i = 2; i <= NF; i++) if ($i ~ /^(PN|ID):/ && minimap2(substr($i, 4))) named = 1
      for (i = 2; i <= NF; i++) {
        value = substr($i, 4)
        if ($i ~ /^(PN|ID):/ && program(value) != "") sign(program(value), "an @PG line", value)
        if ($i !~ /^CL:/) continue
        n = split(value, word, " ")
        if (n && program(word[1]) != "") sign(program(word[1]), "an @PG line", word[1])
        if (!named && !minimap2(word[1])) continue
        for (k = 2; k <= n; k++) {
          if (word[k] !~ /^-[^-]/) continue
          # The letters that take a value in the getopt string of minimap2, and
          # the W of Winnowmap: the value of another option than -x is passed over.
          for (j = 2; j <= length(word[k]); j++)
            if (index("wkKtrfvgGIdTsxpMnzABbOEmNuRFCoeUJjW", substr(word[k], j, 1))) break
          if (j > length(word[k])) continue
          option = substr(word[k], j, 1)
          preset = j < length(word[k]) ? substr(word[k], j + 1) : word[++k]
          if (option != "x") continue
          if (preset ~ /^(map-ont|lr:hq|lr:hqae)$/) sign("ONT", "an @PG line", preset)
          if (preset ~ /^(map-pb|map-pb-clr|map-hifi)$/) sign("PACBIO", "an @PG line", preset)
        }
      }
    }'
}

# A fifth argument names the DeepVariant model that will call this file, when
# that model is one for short reads (WGS, WES). A header that shows PacBio or
# Oxford Nanopore reads is then refused: the calls would come from the wrong model.
check_alignment() {
  local input=$1 reference=$2 fai=$3 dict=$4 call_model=${5:-}
  # The header of a file cut short is whole, so every check below would pass
  # and the callers would read what is left of the reads.
  local requested=${6:-} failed=0 verdict
  export REF_PATH="$work/%s" REF_CACHE="$work/%s"
  samtools quickcheck "$input" >&2 || { echo "ERROR: fails samtools quickcheck. Check for a cut copy." >&2; failed=1; }
  if ! samtools view -H --no-PG "$input" > "$work/alignment" || [ ! -s "$work/alignment" ]; then
    fail "samtools could not read the alignment header"
  fi
  [ "$failed" = 0 ] || exit 1
  if [ "$command" = classify ]; then
    # Rebuild privately. A valid-looking but stale FAI must never trigger recovery.
    samtools faidx --fai-idx "$work/installed.fai" "$reference"
    cmp -s "$work/installed.fai" "$fai" || fail "The installed reference and its FAI disagree. Rebuild the FAI."
  fi
  long_read_signs < "$work/alignment" > "$work/long-reads"
  if [[ $call_model =~ ^(WGS|WES)$ && -s $work/long-reads ]]; then
    local platform who what
    IFS=$'\t' read -r platform who what < "$work/long-reads"
    fail "$input: ${who} says ${what}, ${platform} long reads, and DeepVariant's ${call_model} model would call them. That model is trained on short reads. In a samplesheet, give the row a VCF from a long-read caller (Clair3, or DeepVariant with its PACBIO or ONT model) beside the BAM, for example from scripts/03e-clair3.sh. For scripts/03-deepvariant.sh, set MODEL_TYPE=PACBIO or MODEL_TYPE=ONT_R104 (docs/long-read-guide.md)."
  fi
  if grep -Eq $'^@SQ(\t[^\t]*)*\tM5:' "$work/alignment"; then
    # A dictionary older than the FASTA may hold the M5s of bases the FASTA
    # no longer has, so it is made again from the FASTA.
    if [ "$command" = alignment ] && [ -s "$dict" ] && ! [ "$dict" -ot "$reference" ]; then
      cat "$dict" > "$work/dict"
    else
      samtools dict "$reference" > "$work/dict"
    fi
    [ -s "$work/dict" ] || fail "empty target dictionary"
  else
    : > "$work/dict"
  fi
  # The masked and the default GRCh38 share every contig name and length, and
  # minimap2 and BWA write no M5, so only the aligner's @PG command line shows
  # which one a BAM was aligned to (as og-setup's check_bam_masked_reference).
  awk -F '\t' -v need_dict="$(wc -c < "$work/dict")" -v file="$input" -v reference="${reference##*/}" -v q="'" \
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
    function different(message) { if (!difference) difference = "First difference: " message }
    function valid(name, len) {
      return name ~ /^[!-~]+$/ && name !~ /^[*=]/ && len ~ /^[1-9][0-9]*$/ && len+0 <= 2147483647
    }
    FILENAME == ARGV[1] {
      if (!valid($1, $2) || ($1 in length_bp)) error("malformed or duplicate FAI entry")
      length_bp[$1] = $2; target[++count] = $1; next
    }
    FILENAME == ARGV[3] && $1 == "@HD" {
      if (++hd > 1) error("duplicate @HD")
      for (i = 2; i <= NF; i++) if ($i ~ /^SO:/ && ++so > 1) error("duplicate @HD SO")
      sorted = tag("SO") == "coordinate"
    }
    FILENAME == ARGV[3] && $1 == "@RG" {
      id = tag("ID")
      if (!length(id) || id in rg) error("missing or duplicate read group ID")
      rg[id] = 1
      for (i = 2; i <= NF; i++) if (++fields[id,substr($i,1,2)] > 1) error("conflicting read group fields")
    }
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
      sn = ln = m = 0
      for (i = 2; i <= NF; i++) {
        if ($i ~ /^SN:/) { name = substr($i, 4); sn++ }
        if ($i ~ /^LN:/) { len = substr($i, 4); ln++ }
        if ($i ~ /^M5:/) { md5 = tolower(substr($i, 4)); m++ }
      }
      if (sn != 1 || ln != 1 || m > 1 || !valid(name, len) ||
          (m && (length(md5) != 32 || md5 ~ /[^a-f0-9]/))) error("malformed @SQ")
      if (FILENAME == ARGV[2]) {
        if (!m || name != target[++d] || len != length_bp[name]) error("invalid target dictionary")
        reference_md5[name] = md5
        next
      }
      if (seen[name]++) error("duplicate @SQ SN")
      n++
      expected = n > count ? "absent" : target[n] " (" length_bp[target[n]] " bp)"
      if (n > count || ("x" name) != ("x" target[n]) || len != length_bp[name])
        different("sequence " n " is " name " (" len " bp) in the alignment and " expected " in the reference.")
      if (md5 != "" && md5 != reference_md5[name])
        different("sequence " name " has M5 " md5 " but the reference has " reference_md5[name])
      if (md5 == "" || md5 != reference_md5[name]) unproven = 1
    }
    END {
      if (!count || !n) error("no @SQ sequences in the alignment header or target")
      if (need_dict && d != count) error("incomplete target dictionary")
      if (n < count) different("sequence " (n+1) " is absent in the alignment and " target[n+1] " (" length_bp[target[n+1]] " bp) in the reference.")
      want = index(reference, "_maskedGRC.") > 0
      if (pg_default && pg_masked)
        error("its aligner @PG lines name both the masked and the default reference (reads merged from the two): realign it to one (docs/realignment.md#the-masked-reference)")
      else if (!unproven) {
        # Every @SQ M5 matches the reference: the bases are proven.
      } else if (want && pg_default)
        different("the reference " reference " is the masked one, but this BAM was aligned to the default one (its aligner @PG line names no _maskedGRC file): realign it (docs/realignment.md#the-masked-reference)")
      else if (!want && pg_masked)
        different("this BAM was aligned to the masked reference (its aligner @PG line names a _maskedGRC file), but the reference is " reference ": use the masked reference (docs/realignment.md#the-masked-reference)")
      else if (want && !pg_masked)
        print "WARNING: " file ": no minimap2 or BWA @PG line with a command line, so the header cannot show it was aligned to the masked reference " reference ". If it was aligned to the default reference, realign it (docs/realignment.md#the-masked-reference)." > "/dev/stderr"
      if (!difference && !sorted) error("missing @HD SO:coordinate")
      if (bad) exit 1
      if (difference) print "recover\t" difference
      else print "match"
    }' \
    "$fai" "$work/dict" "$work/alignment" > "$work/verdict"
  verdict=$(cat "$work/verdict")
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
    }' "$work/alignment" > "$work/sample"
  if [ "$verdict" != match ]; then
    [ "$command" = classify ] || fail "alignment is incompatible with the reference. ${verdict#*$'\t'}"
    if [ -s "$work/long-reads" ] || [[ $requested =~ ^(PACBIO|ONT_R104)$ || $call_model =~ ^(PACBIO|ONT_R104)$ ]]; then
      fail "Cannot recover long reads. Supply a matching alignment."
    fi
  else
    # Never follow a CRAM UR. The private decoded BAM receives the advisory.
    case "$input" in *.cram) ;; *) duplicate_advisory "$input" "$reference" ;; esac
  fi
  if [ "$command" = classify ]; then printf '%s\n' "$verdict"; else cat "$work/sample"; fi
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
  [ ! -s "$work/long-reads" ] || return 0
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
command=${1:?Expected normalize, ref-anchors, classify, alignment, check-pair, bind-pair or record-pair}
shift
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
case "$command" in
  normalize) normalize_variant "$@" ;;
  ref-anchors) ref_anchors "$@" ;;
  own-names) own_names "$@" ;;
  own-filter) own_filter ;;
  classify|alignment) check_alignment "$@" ;;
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
