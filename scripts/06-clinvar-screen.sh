#!/usr/bin/env bash
# ClinVar Pathogenic Screen — intersect sample VCF with ClinVar pathogenic/LP variants
# Finds known disease-causing variants the person carries
#
# Output: clinvar/${SAMPLE}_clinvar_hits.vcf — the sample's records that match a
# ClinVar Pathogenic/Likely_pathogenic allele and whose genotype carries it,
# annotated with ClinVar's ID, GENEINFO, CLNSIG and CLNREVSTAT, and with the
# condition ClinVar names for the allele (CLNDN, and its database ids in
# CLNDISDB) when the ClinVar file defines them. Both reports
# (steps 24 and generate-report.sh) read this file and group the hits by ClinVar
# review stars. clinvar/${SAMPLE}_clinvar_hits.tsv holds the same hits, one row each.
# Two neighbouring records that can be one allele are also matched as their
# combined allele (og clinvar join-adjacent): a matched combined record is
# a hit of its own (INFO/PGP_JOINED_FROM) and its parts are marked PGP_PART_OF.
# clinvar/${SAMPLE}_clinvar_cdna_check.tsv says, for each hit, whether its alt
# reads look like spliced cDNA (og cdna check; needs the sample's BAM and
# the GENCODE exons setup.sh installs, and says "not checked" without them).
# A hit at a site of assets/construct_variants.tsv (alleles lab constructs and
# transgenic models carry) is named in its construct_site column and always
# printed with its read counts. clinvar/${SAMPLE}_clinvar_cdna_scan.tsv lists
# the loci where reads jump from one exon to another across the whole genome
# (og cdna scan, same inputs; CDNA_SCAN=false skips it).
# clinvar/${SAMPLE}_clinvar_deep_intronic.tsv gives the sample's call at every
# site of assets/deep_intronic_sites.tsv (known pathogenic deep intronic
# alleles), carrier or not: a genotype, "ref" with the GQ of the record or the
# gVCF block ("ref (low confidence)" for a filtered call or one below the GQ
# floor or without a GQ, "ref (shallow)" below the depth floor), or why there
# is no call (CLINVAR_ALWAYS_REPORT names another list).
# A multiallelic record is split with the other alt allele written as missing
# (1/2 gives 1/. and ./1), so a hit from it never reads as het.
# A hit whose call has a genotype quality below CLINVAR_MIN_GQ (default 30) or
# a depth below CLINVAR_MIN_DP (default 10) is a low-confidence call: it stays
# in the hits, marked, and the reports count it apart from the others. A floor
# other than the default is written into the hits VCF as
# ##PGP_CALL_FLOOR=GQ=..,DP=.., so og clinvar hits and both reports read
# the floor this run used; without the line they use the default.
# clinvar/${SAMPLE}_clinvar_conflicting.tsv lists, apart from the hits, the
# sample's records that match a ClinVar record labelled conflicting where at least
# one lab submitted Pathogenic or Likely_pathogenic (clinvar_conflicting_plp_chr.vcf.gz,
# which setup.sh builds): the submitter split, the stars and the condition, for a
# clinician to review. They are never hits: no count, report section or later
# step that reads the hits sees them. Without that file the table says
# "# not checked: run setup.sh --refresh clinvar", never zero rows.
# The summary counts the sample records whose REF differs from the reference
# (bcftools norm -c w warns REF_MISMATCH and keeps them as written).
# clinvar/${SAMPLE}_clinvar_ledger.tsv says, for SNVs, indels and other
# variants, how many records the VCF holds and how many of them the screen read
# or left out: another FILTER, FILTER '.' beside PASS records, a contig ClinVar
# lacks, a REF that is not the reference's (bin/filter-ledger). A type whose
# records all have FILTER '.' while another has PASS ones is a WARNING: the
# hits say nothing about it.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
trap cleanup_input_validation EXIT
# cache_step assigns these names after taking the token.
declare CLINVAR CLINVAR_NORM CONFLICTING REF
validate_sample "$SAMPLE"
VCF_DIR=${VCF_DIR:-vcf}
VCF="${GENOME_DIR}/${SAMPLE}/${VCF_DIR}/${SAMPLE}.vcf.gz"
# The files assets/cache_inputs.tsv names; each variable is set by
# cache_step from what its token saw (scripts/lib/cache.sh). Source file
# built by setup.sh; the normalised copy beside it is built from it.
cache_at REF "$REF_FASTA"
cache_at CLINVAR "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz"
cache_at CLINVAR_NORM "${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.norm.vcf.gz"
cache_at CONFLICTING "${GENOME_DIR}/clinvar/clinvar_conflicting_plp_chr.vcf.gz"
# Raise it when this step's command or the meaning of what it writes changes
# (docs/design/cache-keys.md); og dev reuse check fails a change without it.
# shellcheck disable=SC2034  # read by cache_step (scripts/lib/cache.sh)
CACHE_RECIPE=3
OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/clinvar"
HITS="${OUTPUT_DIR}/${SAMPLE}_clinvar_hits.vcf"
HITS_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_hits.tsv"
CONFLICTING_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_conflicting.tsv"
CDNA_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_cdna_check.tsv"
BAM="${GENOME_DIR}/${SAMPLE}/${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam"
EXONS_BED=$(data_file gencode_exons) || true
GENES_GTF=$(data_file gencode_genes) && GENES_ARG="--genes '$(cpath "$GENES_GTF")'" || GENES_ARG=""
GVCF="${GENOME_DIR}/${SAMPLE}/${VCF_DIR}/${SAMPLE}.g.vcf.gz"
SITES=${CLINVAR_ALWAYS_REPORT:-${PGP_ROOT}/assets/deep_intronic_sites.tsv}
DEEP_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_deep_intronic.tsv"
SCAN_TSV="${OUTPUT_DIR}/${SAMPLE}_clinvar_cdna_scan.tsv"
LEDGER="${OUTPUT_DIR}/${SAMPLE}_clinvar_ledger.tsv"
MIN_GQ=${CLINVAR_MIN_GQ:-30}
MIN_DP=${CLINVAR_MIN_DP:-10}
for v in "CLINVAR_MIN_GQ=${MIN_GQ}" "CLINVAR_MIN_DP=${MIN_DP}"; do
  [[ "${v#*=}" =~ ^[0-9]+$ ]] || { echo "ERROR: ${v%%=*} must be a whole number, got '${v#*=}'" >&2; exit 1; }
done

echo "=== ClinVar Pathogenic Screen: ${SAMPLE} ==="

# The screen holds the ClinVar refresh lock shared on fd 7 until it ends.
clinvar_read_lock "$GENOME_DIR"
PASS_VCF="${OUTPUT_DIR}/${SAMPLE}_pass.vcf.gz"
# <sample>_clinvar_run.tsv: the calls these hits are made from, for the steps
# that read the hits (hits_of_other_calls).
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}_clinvar_run.tsv"
withdraw_results "$HITS" "$HITS_TSV" "$CONFLICTING_TSV" "$CDNA_TSV" "$SCAN_TSV" "$DEEP_TSV" "$LEDGER" "$PASS_VCF" "$RUN_FILE"

require_clinvar_ready "$GENOME_DIR" || exit 1

for f in "$VCF" "${VCF}.tbi" "$SITES"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "$OUTPUT_DIR"

# bcftools_run [--rw DIR] ARGS...: bcftools in its container.
bcftools_run() {
  local -a opt=()
  if [ "$1" = "--rw" ]; then opt=(--rw "$2"); shift 2; fi
  run_in ${opt[@]+"${opt[@]}"} --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" "$@"
}

# The normalised ClinVar's run (Step 1): assets/cache_inputs.tsv declares
# what it reads and writes, and cache_step takes its token before this step
# reads anything from ClinVar or the reference, the sample's intake below
# included (it reads the reference's .fai): every later check compares the
# files with it, so the intake, the contigs below, the normalised copy and
# the screen all come from one release and one reference
# (docs/design/cache-keys.md, "Operating assumptions", rule 2). og cache also
# keys every index beside them (a .csi bcftools may read before the .tbi, a
# .gzi).
# norm_settings: what the normalised copy's run is keyed on besides its files.
norm_settings() { cache_image "$BCFTOOLS_IMAGE"; }
# has_conflicting: the conflicting subset was there, with its index, when the
# run took its token. Its contigs count in the normalised copy too, so both runs
# declare it.
has_conflicting() { cache_has res/conflicting && cache_has res/conflicting_index; }
cache_step 06 norm
norm_settings
# The files the token saw: ClinVar, the reference and their indexes.
for role in clinvar clinvar_index reference reference_index; do
  if ! cache_has "res/${role}"; then
    echo "ERROR: File not found: ${role} (run scripts/setup.sh, or check GENOME_DIR)" >&2
    exit 1
  fi
done
NORM_CURRENT=yes
cache_hit || NORM_CURRENT=no
# A clinvar/ folder this user cannot write (a shared, read-only install) takes no
# new copy: this person's own clinvar folder holds it, with its receipt, and the
# next run of this step finds it there and checks it the same way.
OWN_NORM="${OUTPUT_DIR}/clinvar_pathogenic_chr.norm.vcf.gz"
if [ "$NORM_CURRENT" = no ] && [ ! -w "${GENOME_DIR}/clinvar" ]; then
  echo "NOTICE: ${GENOME_DIR}/clinvar is read-only for you, so this sample keeps its own normalised ClinVar copy: ${OWN_NORM}"
  cache_at CLINVAR_NORM "$OWN_NORM"
  cache_step 06 norm
  norm_settings
  NORM_CURRENT=yes
  cache_hit || NORM_CURRENT=no
else
  # The shared copy serves this sample again.
  rm -f "$OWN_NORM" "${OWN_NORM}.tbi" "${OWN_NORM}.ogkey" "${OWN_NORM}.tbi.ogkey"
fi
NORM_AT=$(cache_path CLINVAR_NORM)
# screen_unchanged: before the first result is published, read ClinVar, the
# reference and the indexes beside them again. When one changed since the key
# above, stop with exit 2 and remove every file of this screen, so no screen
# mixes two releases.
screen_unchanged() {
  (cache_unchanged) && return 0
  # Every file this step names after the sample, half-written ones too.
  withdraw_results "${OUTPUT_DIR}/${SAMPLE}"_clinvar_* "$PASS_VCF" || true
  exit 2
}

INPUT_VCF=$VCF
MADE_FROM=$(calls_row vcf "$VCF" "${VCF_DIR}/${VCF##*/}")
prepare_variant_inputs "$VCF" "$GVCF" optional "$OUTPUT_DIR"
if [ -n "$CHECKED_GVCF" ]; then MADE_FROM+=$'\n'$(calls_row gvcf "$GVCF" "${VCF_DIR}/${GVCF##*/}"); fi
VCF=$CHECKED_VCF
GVCF=$CHECKED_GVCF

# One person per screen, with or without a companion gVCF. The hit filter
# keeps a site where any sample column carries an ALT, and the summary reads
# the first column's genotype, so another sample's allele would be counted
# for this one. The Nextflow precheck refuses such a file the same way.
N_SAMPLES=$(bcftools_run bcftools view --no-version -h "$(cpath "$VCF")" | awk -F'\t' '/^#CHROM/ { print (NF > 9 ? NF - 9 : 0) }')
if [ "${N_SAMPLES:-0}" != 1 ]; then
  {
    echo "ERROR: ${INPUT_VCF} holds ${N_SAMPLES:-0} samples; step 06 screens one person's VCF."
    echo "  The screen would count an allele any sample carries for ${SAMPLE}. Keep one sample's"
    echo "  column and index the new file, for example:"
    echo "    bcftools view --no-version -s <sample> -a -c 1 -Oz -o ${SAMPLE}.one.vcf.gz ${INPUT_VCF}"
    echo "    bcftools index -t ${SAMPLE}.one.vcf.gz"
    echo "  then put it in place of ${INPUT_VCF} (with its .tbi) and run step 06 again."
  } >&2
  exit 1
fi

# Step 0: the contigs the sample and a ClinVar file both hold records on, that
# the reference has too. bcftools norm stops at the first record whose contig
# the reference lacks (a vendor scaffold, ClinVar's NT_ contigs), and a record
# on a contig neither ClinVar file has cannot match anyway. No contig in common
# with the P/LP file would give zero hits that look clean, so the step stops and
# says which file is named the other way.
# All three files' contigs come from their records, not their indexes: an index
# older than its file can leave a contig out, and the screen would skip it unseen.
# record_contigs FILE: the contigs FILE holds records on, one a line.
record_contigs() {
  bcftools_run bash -o pipefail -c "bcftools query -f '%CHROM\n' '$(cpath "$1")' | uniq" | sort -u
}
REF_CONTIGS=$(cut -f1 "${REF}.fai" | sort -u)
SAMPLE_CONTIGS=$(record_contigs "$VCF")
CLINVAR_CONTIGS=$(record_contigs "$CLINVAR")
# ClinVar's side depends on the reference and the ClinVar files only, so the
# normalised copy below stays valid for every sample.
PLP_KEEP=$(comm -12 <(printf '%s\n' "$CLINVAR_CONTIGS") <(printf '%s\n' "$REF_CONTIGS") | grep . || true)
SAMPLE_PLP=$(comm -12 <(printf '%s\n' "$SAMPLE_CONTIGS") <(printf '%s\n' "$PLP_KEEP") | grep . || true)
# The conflicting subset (step 3c) is screened on its own contigs too: a contig
# the P/LP file holds no record on can still hold a conflicting record that a
# lab calls pathogenic. The extra contigs hold no P/LP record, so the hits stay
# the same.
CONF_KEEP=''
if has_conflicting; then
  CONF_CONTIGS=$(record_contigs "$CONFLICTING")
  CONF_KEEP=$(comm -12 <(printf '%s\n' "$CONF_CONTIGS") <(printf '%s\n' "$REF_CONTIGS") | grep . || true)
fi
CLINVAR_KEEP=$(printf '%s\n' "$PLP_KEEP" "$CONF_KEEP" | grep . | sort -u || true)
SAMPLE_KEEP=$(comm -12 <(printf '%s\n' "$SAMPLE_CONTIGS") <(printf '%s\n' "$CLINVAR_KEEP") | grep . || true)
if [ -z "$SAMPLE_PLP" ]; then
  echo "ERROR: ${VCF} and ${CLINVAR} have no contig name in common." >&2
  echo "  Sample contigs:  $(printf '%s\n' "$SAMPLE_CONTIGS" | head -3 | tr '\n' ' ')..." >&2
  echo "  ClinVar contigs: $(printf '%s\n' "$CLINVAR_CONTIGS" | head -3 | tr '\n' ' ')..." >&2
  if ! grep -q '^chr' <<< "$SAMPLE_CONTIGS"; then
    echo "  The sample VCF is not chr-named: rename its contigs (docs/vcf-first.md)." >&2
  elif ! grep -q '^chr' <<< "$CLINVAR_CONTIGS"; then
    echo "  Rebuild the ClinVar file with chr-prefixed names (scripts/setup.sh does this)." >&2
  fi
  exit 1
fi
# Targets with a constant end: a header without contig lengths cannot shorten them.
CLINVAR_TARGETS="${OUTPUT_DIR}/${SAMPLE}_clinvar_targets.tsv"
SAMPLE_TARGETS="${OUTPUT_DIR}/${SAMPLE}_sample_targets.tsv"
printf '%s\n' "$CLINVAR_KEEP" | awk -v OFS='\t' '{print $1, 1, 2147483647}' > "$CLINVAR_TARGETS"
printf '%s\n' "$SAMPLE_KEEP" | awk -v OFS='\t' '{print $1, 1, 2147483647}' > "$SAMPLE_TARGETS"
SAMPLE_DROPPED=$(comm -23 <(printf '%s\n' "$SAMPLE_CONTIGS") <(printf '%s\n' "$SAMPLE_KEEP") | grep . || true)

# Step 1: normalise ClinVar once (split multiallelics, left-align). isec matches on
# identical REF/ALT, so both sides must be split and left-aligned the same way.
# The copy is current only when its receipt says it was made from this ClinVar
# file and its index, this reference and its .fai, and this bcftools image, by
# content (og cache, docs/design/cache-keys.md): a copy newer than its source can
# still be an older release's, so its time decides nothing.
# Every sample shares the normalised copy, so one run builds it while the others
# wait, then test it again and find it built. Every run that builds takes the same
# lock, lock_acquire's folder clinvar/.norm.lock.d, whether flock is on its PATH or
# not. Where flock is installed, a run first takes flock on clinvar/.norm.lock: in
# earlier versions the folder alone did not keep two runs apart on Ubuntu 26.04,
# where mkdir can succeed for both. lock_acquire's folder now does (make_new_dir).
# The build goes to this run's own staging folder, and cache_seal puts the index
# and then the copy in place by a rename and writes the receipts, so no run reads
# half a file, and a run that stops halfway leaves the old copy as it was.
# Each pipeline below runs in bash with pipefail: under sh a failed first
# bcftools would go unnoticed when the second one exits 0.
norm_stale() { ! cache_hit; }
if [ "$NORM_CURRENT" = no ]; then
  NORM_LOCK="${NORM_AT%/*}/.norm.lock"
  if command -v flock >/dev/null 2>&1; then
    # Made readable by everyone (the library's umask is 077) and opened read-only, as
    # the refresh lock above: flock locks a read-only fd, so a .norm.lock another
    # user made does not stop a rebuild, even one made between the test and the append.
    [ -e "$NORM_LOCK" ] || (umask 022; : >> "$NORM_LOCK") 2>/dev/null || true
    if [ ! -r "$NORM_LOCK" ]; then
      echo "ERROR: ${NORM_AT} must be rebuilt, but you cannot read its lock ${NORM_LOCK}." >&2
      echo "  Its owner can let every user take it: chmod a+r ${NORM_LOCK}" >&2
      exit 1
    fi
    exec 8<"$NORM_LOCK"
    flock -n 8 || { echo "Waiting for the run that builds ${NORM_AT} ..."; flock 8; }
  fi
  lock_acquire "${NORM_LOCK}.d"
  trap 'lock_release "${NORM_LOCK}.d"; cleanup_input_validation' EXIT
  if norm_stale; then
    echo "Normalising ClinVar into ${NORM_AT} ..."
    # The check above stopped the step if ClinVar or the reference changed since
    # Step 0 read their contigs, so its targets are this release's; one replaced
    # from now on is refused at the seal.
    # CLINVAR_NORM names the copy in this run's staging folder until cache_seal.
    run_in --rw "$(dirname "$CLINVAR_NORM")" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
      bash -o pipefail -c "set -e; bcftools view --no-version -T '$(cpath "$CLINVAR_TARGETS")' -Ou '$(cpath "$CLINVAR")' \
        | bcftools norm --no-version -m -any -c w -f '$(cpath "$REF")' -Oz -o '$(cpath "$CLINVAR_NORM")' -"
    bcftools_run --rw "$(dirname "$CLINVAR_NORM")" bcftools index -t "$(cpath "$CLINVAR_NORM")"
    cache_seal
  fi
  lock_release "${NORM_LOCK}.d"
  trap cleanup_input_validation EXIT
  exec 8<&-
fi

# The screen's run binds the normalised copy and its index to what the screen
# reads: its token takes them with ClinVar and the reference, and og cache
# refuses a copy whose receipt names another ClinVar or reference. Then the
# copy must still be the one its own run sealed for these inputs. A copy
# replaced after the check above therefore never reaches a screen: either it
# is not the sealed one, or screen_unchanged finds it changed since this
# token before any result is published. First the normalised copy's run
# checks its own token, which Step 0's contigs came from.
cache_unchanged noted
cache_step 06 screen
if ! cache_verified 06 norm norm_settings 2> >(grep -v '^og cache: run:' >&2); then
  echo "ERROR: ${CLINVAR_NORM} is not the copy made from this ClinVar file and reference." >&2
  echo "  Run this step again: it makes the copy again." >&2
  exit 2
fi

# Step 1b: the ClinVar file must be on this run's build. A GRCh37 file renamed
# to chr names passes the contig check above, then misses true hits and
# matches alleles at unrelated loci. og clinvar ref-check refuses it when its
# ##reference= line names GRCh37 or hg19, or when bcftools norm -c w finds a
# REF the reference lacks in more than 1 in 100 of its records. The copy is
# checked on every run, so one built before this check is checked too.
REFCHECK_LOG="${OUTPUT_DIR}/${SAMPLE}_clinvar_refcheck.log"
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c "set -e
    bcftools norm --no-version -c w -f '$(cpath "$REF")' -Ou -o /dev/null '$(cpath "$CLINVAR_NORM")' 2> '$(cpath "$REFCHECK_LOG")' \\
      || { cat '$(cpath "$REFCHECK_LOG")' >&2; exit 1; }
    /pgp-bin/og clinvar ref-check --log '$(cpath "$REFCHECK_LOG")' --label '${CLINVAR}' '$(cpath "$CLINVAR_NORM")'"
rm -f "$REFCHECK_LOG"

# Step 2: filter the sample. Callers that never write PASS (FILTER '.') would lose
# every record under -f PASS, so fall back to '.,PASS' only when no record is PASS.
# pipefail: a failed bcftools must stop the step, not read as "no PASS record".
# awk reads to the end, so bcftools never dies of SIGPIPE as it would under head.
# shellcheck disable=SC2016  # $1 is bash -c's own argument, expanded in the container
HAS_PASS=$(run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c 'bcftools view -H -f PASS -G "$1" | awk "END { print (NR > 0) }"' _ "$(cpath "$VCF")")
if [ "$HAS_PASS" -gt 0 ]; then
  FILTER="PASS"
  echo "Filter mode: PASS records only"
else
  FILTER=".,PASS"
  echo "NOTICE: ${VCF} has no PASS record; using records with FILTER '.' or PASS"
fi

if [ -n "$SAMPLE_DROPPED" ]; then
  DROPPED_REGIONS="${OUTPUT_DIR}/${SAMPLE}_dropped_contigs.tsv"
  printf '%s\n' "$SAMPLE_DROPPED" | awk -v OFS='\t' '{print $1, 1, 2147483647}' > "$DROPPED_REGIONS"
  LEFT_OUT=$(run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    bash -o pipefail -c "bcftools view -H -f '${FILTER}' -R '$(cpath "$DROPPED_REGIONS")' '$(cpath "$VCF")' | wc -l" | tr -d ' ')
  echo "NOTICE: ${LEFT_OUT:-0} '${FILTER}' records left out: they lie on $(grep -c . <<< "$SAMPLE_DROPPED") contigs that ClinVar or the reference lacks (first ones: $(head -5 <<< "$SAMPLE_DROPPED" | paste -sd, -))"
  rm -f "$DROPPED_REGIONS"
fi

# --multi-overlaps .: the split of a 1/2 record writes 1/. and ./1, not 1/0
# and 0/1. The other copy holds the other alt allele, not the reference, so a
# hit from such a record (one length of a poly-T tract) must not read as het.
# -c w warns REF_MISMATCH for a record whose REF is not the reference's and
# keeps it as written; such a record matches no ClinVar allele, so the
# summary counts them. --no-version keeps command lines out of the header:
# the input can be a private copy in a random folder (prepare_variant_inputs).
NORM_LOG="${OUTPUT_DIR}/${SAMPLE}_norm.log"
if ! run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c "set -e; bcftools view --no-version -f '${FILTER}' -T '$(cpath "$SAMPLE_TARGETS")' -Ou '$(cpath "$VCF")' \
    | bcftools norm --no-version -m -any --old-rec-tag PGP_SPLIT_FROM --multi-overlaps . -c w -f '$(cpath "$REF")' -Oz -o '$(cpath "$PASS_VCF")' -
    bcftools index -f -t '$(cpath "$PASS_VCF")'" 2> "$NORM_LOG"; then
  cat "$NORM_LOG" >&2
  rm -f "$NORM_LOG"
  exit 1
fi
cat "$NORM_LOG" >&2
REF_MISMATCH=$(grep -c '^REF_MISMATCH' "$NORM_LOG" || true)

# Step 2a: the ledger, one row for each type of variant: what the FILTER choice
# above and the contigs left out took away, and what is left to match.
OFF_CONTIGS="${OUTPUT_DIR}/${SAMPLE}_off_contigs.txt"
printf '%s\n' "$SAMPLE_DROPPED" > "$OFF_CONTIGS"
bcftools_run bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n' "$(cpath "$VCF")" \
  | "${PGP_ROOT}/bin/filter-ledger" "$FILTER" "$OFF_CONTIGS" "$NORM_LOG" > "${LEDGER}.part"
rm -f "$NORM_LOG" "$OFF_CONTIGS"

PASS_COUNT=$(bcftools_run bcftools index -n "$(cpath "$PASS_VCF")")
if [ "$PASS_COUNT" -eq 0 ]; then
  echo "ERROR: no records left in ${VCF} after the '${FILTER}' filter; nothing to screen." >&2
  exit 1
fi

# Step 2b: the combined alleles. A caller can write one complex allele (a
# delins) as two records a few bases apart on the same haplotype; matched one by
# one, the parts can hit single-submitter ClinVar records and miss the better
# reviewed record ClinVar holds for the whole allele. bcftools norm -m +any joins
# only records at the same position, so og clinvar join-adjacent builds, for
# each pair of neighbours that can be one allele (the second starts at most 10
# bases after the first ends, with the same phase set and GT, the same unphased
# GT, or one of them a complete hom alt; or their REF spans overlap, both are
# surely on one copy and they change different bases),
# the allele from the first part's start to the second part's end, with the
# reference bases between the parts read from the reference, left-aligned the
# way ClinVar is. The candidates matched below are the split calls plus these.
# A sample VCF annotated before (SnpSift, a vendor) can carry its own ClinVar
# tags. bcftools annotate leaves a tag in place when the matched ClinVar record
# has no value for it, so the sample's old condition or significance would read
# as ClinVar's. The candidates lose their ID and the ClinVar tags their header
# defines (naming an undefined tag would warn on every run), so everything the
# hits and the conflicting table carry comes from the ClinVar file.
STALE_TAGS="ID$(bcftools_run bcftools view --no-version -h "$(cpath "$PASS_VCF")" | awk '
  BEGIN { n = split("GENEINFO CLNSIG CLNSIGCONF CLNREVSTAT CLNDN CLNDISDB", t, " "); for (i = 1; i <= n; i++) want[t[i]] = 1 }
  /^##INFO=</ {
    line = $0; gsub(/"[^"]*"/, "", line)
    if (match(line, /(^##INFO=<|,)ID=[^,>]+/)) {
      id = substr(line, RSTART, RLENGTH); sub(/^.*ID=/, "", id)
      if (id in want && !seen[id]++) s = s ",INFO/" id
    }
  }
  END { printf "%s", s }')"
JOINED="${OUTPUT_DIR}/${SAMPLE}_joined.vcf.gz"
CANDIDATES="${OUTPUT_DIR}/${SAMPLE}_candidates.vcf.gz"
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c "set -e
    bcftools view --no-version '$(cpath "$PASS_VCF")' \
      | /pgp-bin/og clinvar join-adjacent --mode build --fasta '$(cpath "$REF")' \
      | bcftools norm --no-version -c w -d exact -f '$(cpath "$REF")' -Oz -o '$(cpath "$JOINED")' -
    bcftools index -f -t '$(cpath "$JOINED")'
    bcftools concat --no-version -a -Ou '$(cpath "$PASS_VCF")' '$(cpath "$JOINED")' \
      | bcftools annotate --no-version -x '${STALE_TAGS}' -Oz -o '$(cpath "$CANDIDATES")'
    bcftools index -f -t '$(cpath "$CANDIDATES")'"
echo "Combined alleles of neighbouring records: $(bcftools_run bcftools index -n "$(cpath "$JOINED")")"

# Step 3: keep the sample's records whose allele is in ClinVar, then copy ClinVar's
# ID, gene and significance onto them. isec -w1 writes the sample's side, which has
# no GENEINFO/CLNSIG of its own. (annotate -a needs an indexed target, so the
# shared records go to a file first.) Only records whose genotype carries an ALT
# allele are hits: the match is by allele, so after the split above a 0/0 or ./.
# record, the 0/0 half of a multiallelic record and a reference-only ALT '.' row
# would otherwise be listed. The test is a non-zero allele index anywhere in GT,
# not GT="alt", which drops a half call such as ./1 that does carry the ALT allele.
# --no-version keeps command lines out of the header. Last, the tag pass of
# og clinvar join-adjacent marks each part of a matched combined allele
# (PGP_PART_OF), two hits in one gene that can be one allele but matched no
# combined record (PGP_ONE_ALLELE), and, from the split calls, a hit with a
# called variant at most 10 bases away that can sit on its haplotype
# (PGP_NEIGHBOUR, cis or phase unknown): a nearby change on the same copy
# may affect how the single-record classification is interpreted.
# With GENCODE's gene lines (setup.sh) a neighbour outside the hit's gene is
# left out: it cannot change that gene's codon or frame.
# The condition goes on too: CLNDN (ClinVar's disease name) and CLNDISDB (its
# MONDO, OMIM and MedGen ids). A gene can carry more than one disease, and a
# later step needs to know which one ClinVar asserted for this allele. Every
# ClinVar release defines both; a hand-built ClinVar file without them (bcftools
# annotate stops on a tag the file does not define) gives hits without them.
CLINVAR_COLS="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNREVSTAT$(bcftools_run bcftools view --no-version -h "$(cpath "$CLINVAR_NORM")" \
  | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
case "$CLINVAR_COLS" in
  *CLNDN*CLNDISDB) ;;
  *) echo "NOTICE: ${CLINVAR} does not define CLNDN and CLNDISDB; the hits carry no ClinVar condition" ;;
esac
# The ##fileDate of the ClinVar file matched against goes into the hits VCF
# (##PGP_CLINVAR_FILEDATE), so the reports name the release behind the hits,
# not the one installed when they are built. awk reads to the end: no SIGPIPE.
CLINVAR_FILEDATE=$(bcftools_run bcftools view --no-version -h "$(cpath "$CLINVAR_NORM")" \
  | awk -F= '/^##fileDate=/ && d == "" { d = $2 } END { print d }')
[ -n "$GENES_ARG" ] || echo "NOTICE: GENCODE's gene annotation is not installed (setup.sh); the called neighbours of ClinVar hits are not checked against their gene"
SHARED="${OUTPUT_DIR}/${SAMPLE}_shared.vcf.gz"
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bash -o pipefail -c "set -e
    bcftools isec --no-version -n=2 -w1 -Oz -o '$(cpath "$SHARED")' '$(cpath "$CANDIDATES")' '$(cpath "$CLINVAR_NORM")'
    bcftools index -f -t '$(cpath "$SHARED")'
    bcftools annotate --no-version -a '$(cpath "$CLINVAR_NORM")' --pair-logic exact \
      -c '${CLINVAR_COLS}' -Ou '$(cpath "$SHARED")' \
      | bcftools view --no-version -i 'GT~\"[1-9]\"' -Ov -o '$(cpath "${HITS}.untagged")'
    /pgp-bin/og clinvar join-adjacent --mode tag --calls '$(cpath "$PASS_VCF")' ${GENES_ARG} '$(cpath "${HITS}.untagged")' > '$(cpath "${HITS}.part")'
    rm -f '$(cpath "${HITS}.untagged")'"
# Store the producer's record count in the VCF header so step 39 can
# reject a truncated copy that ends on a complete record or header line.
awk -v gq="$MIN_GQ" -v dp="$MIN_DP" -v fd="$CLINVAR_FILEDATE" '
  NR == FNR { if ($0 !~ /^#/) n++; next }
  /^#CHROM/ {
    print "##PGP_CLINVAR_HIT_COUNT=" n+0
    if (gq != 30 || dp != 10) print "##PGP_CALL_FLOOR=GQ=" gq ",DP=" dp
    if (fd != "") print "##PGP_CLINVAR_FILEDATE=" fd
  }
  { print }
' "${HITS}.part" "${HITS}.part" > "${HITS}.header"
mv "${HITS}.header" "${HITS}.part"
# The same hits as a table, one row per hit (og clinvar hits --table): the
# record's nine columns, then the marks the reports show (genotype in words,
# combined allele, DP, GQ, low confidence, the confirmation reason) and CLNDN.
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  /pgp-bin/og clinvar hits --table "$(cpath "${HITS}.part")" > "${HITS_TSV}.part"
# The hits stay .part files until step 4 has checked them: they are published
# with their cDNA read check, never beside the check of an earlier run.

# Step 3c: the conflicting records some labs call pathogenic, matched the way the
# hits are (the same candidates, a copy of the subset split and left-aligned on
# the same contigs), written to their own table by og clinvar conflicting-hits.
# Nothing above reads them, so the hits stay exactly what they were.
if has_conflicting; then
  CONF_COLS="ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNSIGCONF,INFO/CLNREVSTAT$(bcftools_run bcftools view --no-version -h "$(cpath "$CONFLICTING")" \
    | awk '/^##INFO=<ID=CLNDN,/ { a = ",INFO/CLNDN" } /^##INFO=<ID=CLNDISDB,/ { b = ",INFO/CLNDISDB" } END { printf "%s%s", a, b }')"
  CONF_NORM="${OUTPUT_DIR}/${SAMPLE}_conflicting_norm.vcf.gz"
  CONF_SHARED="${OUTPUT_DIR}/${SAMPLE}_conflicting_shared.vcf.gz"
  CONF_LOG="${OUTPUT_DIR}/${SAMPLE}_conflicting_norm.log"
  # The subset must be on this run's build too (Step 1b).
  run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    bash -o pipefail -c "set -e
      bcftools view --no-version -T '$(cpath "$CLINVAR_TARGETS")' -Ou '$(cpath "$CONFLICTING")' \\
        | bcftools norm --no-version -m -any -c w -f '$(cpath "$REF")' -Oz -o '$(cpath "$CONF_NORM")' - 2> '$(cpath "$CONF_LOG")' \\
        || { cat '$(cpath "$CONF_LOG")' >&2; exit 1; }
      /pgp-bin/og clinvar ref-check --log '$(cpath "$CONF_LOG")' --label '${CONFLICTING}' '$(cpath "$CONF_NORM")'
      bcftools index -f -t '$(cpath "$CONF_NORM")'
      bcftools isec --no-version -n=2 -w1 -Oz -o '$(cpath "$CONF_SHARED")' '$(cpath "$CANDIDATES")' '$(cpath "$CONF_NORM")'
      bcftools index -f -t '$(cpath "$CONF_SHARED")'
      bcftools annotate --no-version -a '$(cpath "$CONF_NORM")' --pair-logic exact -c '${CONF_COLS}' -Ou '$(cpath "$CONF_SHARED")' \\
        | bcftools view --no-version -i 'GT~\"[1-9]\"' -Ov \\
        | /pgp-bin/og clinvar conflicting-hits --min-gq '${MIN_GQ}' --min-dp '${MIN_DP}' > '$(cpath "${CONFLICTING_TSV}.part")'"
  rm -f "$CONF_NORM" "${CONF_NORM}.tbi" "$CONF_SHARED" "${CONF_SHARED}.tbi" "$CONF_LOG"
else
  run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$BCFTOOLS_IMAGE" \
    /pgp-bin/og clinvar conflicting-hits --skip "run setup.sh --refresh clinvar" > "${CONFLICTING_TSV}.part"
fi
rm -f "$SHARED" "${SHARED}.tbi" "${HITS_TSV}.body" "$CLINVAR_TARGETS" "$SAMPLE_TARGETS" \
  "$JOINED" "${JOINED}.tbi" "$CANDIDATES" "${CANDIDATES}.tbi"

# Step 3b: the always-report list. Every site of the list gets the sample's
# call: its record in the split PASS records above, else the gVCF record over
# it (a reference block gives "ref" with the block's GQ), else no call, with
# why. og clinvar deep-intronic words the genotype as the hits are, and reads
# the FILTER, GQ and depth (DP, and a gVCF block's MIN_DP) of a call against
# the floors above.
# query_format FILE: the bcftools query format og clinvar deep-intronic reads,
# with '.' for a GQ, DP or MIN_DP the file's header does not define.
query_format() {
  local h gq=. dp=. min_dp=.
  h=$(bcftools_run bcftools view --no-version -h "$(cpath "$1")")
  grep -q '^##FORMAT=<ID=GQ,' <<< "$h" && gq='[%GQ]'
  grep -q '^##FORMAT=<ID=DP,' <<< "$h" && dp='[%DP]'
  grep -q '^##FORMAT=<ID=MIN_DP,' <<< "$h" && min_dp='[%MIN_DP]'
  printf '%%CHROM\\t%%POS\\t%%END\\t%%REF\\t%%ALT\\t[%%GT]\\t%s\\t%s\\t%%FILTER\\t%s\\n' "$gq" "$dp" "$min_dp"
}
# header_contigs FILE: the contigs FILE's header declares, one a line. A site
# on another contig was not in the input, which the list tells apart from a
# site with no record on a contig the input has.
header_contigs() {
  bcftools_run bcftools view --no-version -h "$(cpath "$1")" | sed -n 's/^##contig=<ID=\([^,>]*\).*/\1/p'
}
SITES_POS="${OUTPUT_DIR}/${SAMPLE}_sites_pos.tsv"
awk -F'\t' -v OFS='\t' '!/^#/ && $1 != "chrom" && NF >= 7 {print $1, $2}' "$SITES" | sort -k1,1 -k2,2n -u > "$SITES_POS"
# The gVCF query reads every record over a site's full REF span, so the
# blocks and calls over a multi-base site are all seen.
SITES_SPAN="${OUTPUT_DIR}/${SAMPLE}_sites_span.tsv"
awk -F'\t' -v OFS='\t' '!/^#/ && $1 != "chrom" && NF >= 7 {print $1, $2, $2 + length($3) - 1}' "$SITES" | sort -k1,1 -k2,2n -k3,3n -u > "$SITES_SPAN"
bcftools_run bcftools query -T "$(cpath "$SITES_POS")" -f "$(query_format "$PASS_VCF")" \
  -o "$(cpath "${DEEP_TSV}.vcf")" "$(cpath "$PASS_VCF")"
: > "${DEEP_TSV}.gvcf"
HAS_GVCF=no
if [ -n "$GVCF" ]; then
  HAS_GVCF=yes
  bcftools_run bcftools query -R "$(cpath "$SITES_SPAN")" -f "$(query_format "$GVCF")" \
    -o "$(cpath "${DEEP_TSV}.gvcf")" "$(cpath "$GVCF")"
fi
NO_GVCF=(); [ "$HAS_GVCF" = yes ] || NO_GVCF=(--no-gvcf)
SITES_CONTIGS="${OUTPUT_DIR}/${SAMPLE}_sites_contigs.txt"
{
  header_contigs "$PASS_VCF"
  if [ "$HAS_GVCF" = yes ]; then header_contigs "$GVCF"; fi
} | sort -u > "$SITES_CONTIGS"
# The list can live outside GENOME_DIR (CLINVAR_ALWAYS_REPORT), so it goes in on stdin.
run_in -i -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$BCFTOOLS_IMAGE" /pgp-bin/og clinvar deep-intronic ${NO_GVCF[@]+"${NO_GVCF[@]}"} \
  --min-gq "$MIN_GQ" --min-dp "$MIN_DP" --contigs "$(cpath "$SITES_CONTIGS")" - "$(cpath "${DEEP_TSV}.vcf")" "$(cpath "${DEEP_TSV}.gvcf")" < "$SITES" > "${DEEP_TSV}.part"
rm -f "$SITES_POS" "$SITES_SPAN" "$SITES_CONTIGS" "${DEEP_TSV}.vcf" "${DEEP_TSV}.gvcf"

# Step 4: the cDNA read check. Spliced cDNA or expression-vector DNA (a lab
# contaminant) gives reads clipped exactly at an exon edge, with the rest of
# the read on the next exon; a variant it carries is called like any other.
# For each hit, og cdna check counts the alt and ref reads clipped at an
# exon edge and flags the hit when most alt reads are and few ref reads are.
# It reads only the reads at the hits. Then og cdna scan reads the reads over
# every exon and lists the loci with reads across two or more exon junctions
# (the same contamination, or a processed retrocopy, where no ClinVar hit
# is). og reads the BAM itself (docs/rust.md) and writes relative paths
# from OUTPUT_DIR.
if [ ! -f "$BAM" ] || [ ! -f "${BAM}.bai" ]; then
  CDNA_ARGS=(--skip "no BAM (${ALIGN_DIR:-aligned}/${SAMPLE}_sorted.bam with its .bai)")
elif [ ! -s "$EXONS_BED" ]; then
  CDNA_ARGS=(--skip "no GENCODE exons (scripts/setup.sh installs them)")
else
  CDNA_ARGS=(--bam "$(cpath "$BAM")" --exons "$(cpath "$EXONS_BED")")
fi
SCAN_ARGS=("${CDNA_ARGS[@]}")
[ "${CDNA_SCAN:-true}" = false ] && SCAN_ARGS=(--skip "CDNA_SCAN=false")
run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets:/pgp-assets:ro" \
  -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
  /pgp-bin/og cdna check --hits "$(cpath "${HITS_TSV}.part")" --out "${CDNA_TSV##*/}.part" \
  --construct /pgp-assets/construct_variants.tsv "${CDNA_ARGS[@]}"
run_in --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -w "$(cpath "$OUTPUT_DIR")" "$PYPGX_IMAGE" \
  /pgp-bin/og cdna scan --out "${SCAN_TSV##*/}.part" "${SCAN_ARGS[@]}"
# Every result is published here, after one last full read of the inputs. The
# earlier run's results went at the start, so a stop at any point leaves files of
# this run only. The check comes after the hits: hits then stand with their own
# check, or with no check.
screen_unchanged
mv "${CONFLICTING_TSV}.part" "$CONFLICTING_TSV"
mv "${DEEP_TSV}.part" "$DEEP_TSV"
mv "${HITS}.part" "$HITS"
mv "${HITS_TSV}.part" "$HITS_TSV"
mv "${CDNA_TSV}.part" "$CDNA_TSV"
mv "${SCAN_TSV}.part" "$SCAN_TSV"
mv "${LEDGER}.part" "$LEDGER"
printf '%s\n' "$MADE_FROM" "$(calls_row hits "$HITS")" "$(calls_row hits "$HITS_TSV")" > "${RUN_FILE}.part"
mv "${RUN_FILE}.part" "$RUN_FILE"

HIT_COUNT=$(grep -c -v '^#' "$HITS" || true)
echo "=== ClinVar screen complete ==="
echo "Hits: ${HITS} (sample records carrying a ClinVar Pathogenic/Likely_pathogenic allele)"
echo "Table: ${HITS_TSV}"
echo "cDNA read check: ${CDNA_TSV}"
echo "cDNA scan of every exon: ${SCAN_TSV}"
echo "Records read and left out, by type: ${LEDGER}"
"${PGP_ROOT}/bin/filter-ledger" --notes "$LEDGER" "$INPUT_VCF"
echo "Known deep intronic sites, always reported: ${DEEP_TSV}"
awk -F'\t' 'NR > 1 {printf "  %s %s %s:%s %s>%s: %s%s\n", $5, $6, $1, $2, $3, $4, $8, ($9 != "" ? ", " $9 : "")}' "$DEEP_TSV"
echo "Count: ${HIT_COUNT} pathogenic hits"
if grep -q '^# not checked: ' "$CONFLICTING_TSV"; then
  echo "Conflicting records some labs call pathogenic: $(sed -n '1s/^# //p' "$CONFLICTING_TSV")"
else
  echo "Conflicting records some labs call pathogenic (review with a clinician; not hits): $(awk 'NR > 1' "$CONFLICTING_TSV" | grep -c . || true) in ${CONFLICTING_TSV}"
fi
if [ "$HIT_COUNT" -gt 0 ]; then
  HIT_ROWS=$(run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$BCFTOOLS_IMAGE" /pgp-bin/og clinvar hits --with-call-evidence "$(cpath "$HITS")")
  read -r BELOW_COUNT HELD_COUNT < <(awk -F'\t' '$13 == "yes" { if ($14 == ".") below++; else held++ } END { print below+0, held+0 }' <<< "$HIT_ROWS")
  if [ "$HELD_COUNT" -gt 0 ]; then
    echo "Calls needing clinical confirmation among them: ${HELD_COUNT}"
  fi
  if [ "$BELOW_COUNT" -gt 0 ] || [ "$HELD_COUNT" -eq 0 ]; then
    echo "Low-confidence calls among them (GQ below ${MIN_GQ} or DP below ${MIN_DP}): ${BELOW_COUNT}"
  fi
fi
# A zero-star submission counts as a hit like an expert-panel one; the review
# status (CLNREVSTAT, copied on above) says how much weight each deserves.
# og clinvar hits maps it to ClinVar's stars, as both reports do, and its
# 10th column describes combined alleles. Columns 13 and 14 carry the
# low-confidence flag and any clinical confirmation reason, column 15 the note
# on a called variant nearby.
if [ "$HIT_COUNT" -gt 0 ]; then
  echo "By review status (ClinVar stars):"
  sort -t$'\t' -k1,1nr -k2,2V -k3,3n <<< "$HIT_ROWS" \
    | awk -F'\t' '{n[$1]++; line[$1] = line[$1] sprintf("    %s %s:%s %s>%s %s %s [%s]%s%s\n", $7, $2, $3, $4, $5, $6, $8, $9, ($10 != "." && $10 != "" ? " (" $10 ")" : "") ($15 != "." && $15 != "" ? " (" $15 ")" : ""), ($13 != "yes" ? "" : ($14 != "." ? " LOW-CONFIDENCE CALL: " $14 : " LOW-CONFIDENCE CALL (GQ " $12 ", DP " $11 "): check the reads")))}
        END {for (s = 4; s >= 0; s--) if (n[s]) printf "  %d star%s: %d\n%s", s, (s == 1 ? "" : "s"), n[s], line[s]}'
fi
# CFTR 5T (c.1210-12T[5], ClinVar 242535) is variable-penetrance: its effect
# depends on the TG repeat on the same copy and on the other copy.
if awk -F'\t' 'NR > 1 && $7 ~ /(^|\|)CFTR:/ { n = split($6, id, ";"); for (i = 1; i <= n; i++) if (id[i] == "242535") f = 1 } END { exit !f }' "$HITS_TSV"; then
  echo "NOTE: a hit is CFTR 5T (c.1210-12T[5], ClinVar 242535), a variable-penetrance allele: its effect depends on the TG repeat on the same copy (TG12 or TG13 raise the risk, TG11 less) and on what the other copy carries. Step 09's CFTR TG and poly-T row says which TG sits on the 5T copy when it can be read (STR_EXTRA_LOCI=yes at setup adds the tract)."
fi
echo "Records whose REF differs from the reference (REF_MISMATCH): ${REF_MISMATCH}"
if [ "$REF_MISMATCH" -gt 0 ]; then
  echo "NOTICE: ${REF_MISMATCH} sample records have a REF that is not the reference's (bcftools norm REF_MISMATCH above): they stay as written and match only a ClinVar allele with the same wrong REF, so a finding there can be missed. Check that the VCF was called on this reference."
fi
