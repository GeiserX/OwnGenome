#!/usr/bin/env bash
# VEP — Ensembl Variant Effect Predictor
# Full functional annotation: consequence, SIFT, PolyPhen, regulatory, etc.
# Requires: VEP cache (~26 GB download, one-time)
# Output: ${SAMPLE}_vep.vcf.gz and its .tbi in $GENOME_DIR/<sample>/vep/
#
# Same annotation as the Nextflow VEP module: --everything with the reference
# FASTA, without which VEP turns HGVS off. A finished run removes the files the
# later steps build from an older _vep output (vcfanno's _annotated.vcf.gz,
# the uncompressed _vep.vcf of earlier versions), so steps 30, 23 and 31
# rebuild from this one instead of reading the old annotation.
#
# PASS only: VEP reads the records with FILTER PASS or '.' (a caller that
# writes no FILTER), from a temporary copy made with bcftools. Steps 23 and
# 31, which read this output directly or through vcfanno (30), keep PASS
# records alone, so the others were annotated for nothing; the Nextflow VEP
# module selects the same records.
#
# Normalised: the PASS copy goes through bcftools norm -m -any -f <reference>
# (multiallelic records split, indels left-aligned) before VEP, because VEP
# matches an allele to gnomAD and ClinVar as those files write it. A deletion
# written right-shifted, or inside a multiallelic record, otherwise finds no
# known variant and gets no frequency, which step 23 would show as
# "frequency unknown" even for a common allele. Records on a contig the
# reference lacks are left out (bcftools norm cannot read their bases), and
# the step says how many contigs that is. A split keeps the AD sum and drops
# the half whose genotype carries no ALT (0/0). The Nextflow VEP_NORM process
# runs the same normalisation before VEP (docs/13-vep-annotation.md).
#
# ClinVar: when clinvar/clinvar_pathogenic_chr.vcf.gz is installed (setup.sh,
# the file step 06 screens against), VEP also annotates it with --custom: its
# CLNSIG, CLNREVSTAT and CLNDN become the CSQ fields ClinVar_CLNSIG,
# ClinVar_CLNREVSTAT and ClinVar_CLNDN. Step 23's ClinVar tier then follows a
# refresh of that file, not the ClinVar of the cache release (CLIN_SIG).
# --custom type=exact matches an allele only as both files write it, and the
# sample is left-aligned above, so VEP reads ClinVar split and left-aligned
# too: step 06's copy (clinvar_pathogenic_chr.norm.vcf.gz) when it is newer
# than the file, else a copy normalised here the same way, removed after.
# While a ClinVar refresh is incomplete (clinvar/.refresh-incomplete), the
# step stops when that file or its index is there, and runs on the cache
# alone, with a warning, when neither is.
# A run takes hours and a refresh can replace those files under it, so the step
# reads its own links (or copies) of the VCF and its index, taken before the
# first engine starts and checked to be of one release.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
validate_sample "$SAMPLE"
VCF_DIR=${VCF_DIR:-vcf}
VCF="${GENOME_DIR}/${SAMPLE}/${VCF_DIR}/${SAMPLE}.vcf.gz"
CACHE_DIR="${GENOME_DIR}/vep_cache"
OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/vep"
CLINVAR="${GENOME_DIR}/clinvar/clinvar_pathogenic_chr.vcf.gz"
# Decide once whether to use custom ClinVar. Inspect names without following
# links. For a path that resolves, probe its spelling directly so case aliases
# work on case-insensitive filesystems. For an apparently absent path, scan the
# directory by exact name. An absent name is a successful empty result, and
# this also sees a canonical name created after the initial check. Probe the
# marker last because refresh writes it before replacing either ClinVar file.
CUSTOM=()
listed=
if [ -e "${GENOME_DIR}/clinvar" ] || [ -L "${GENOME_DIR}/clinvar" ]; then
  listed=$(CDPATH='' cd -P -- "${GENOME_DIR}/clinvar" &&
    find . -mindepth 1 -maxdepth 1 \( -name .refresh-incomplete \
      -o -name "${CLINVAR##*/}" -o -name "${CLINVAR##*/}.tbi" \) -print &&
    for name in "${CLINVAR##*/}" "${CLINVAR##*/}.tbi" .refresh-incomplete; do
      if [ -e "$name" ] || [ -L "$name" ]; then
        find "./${name}" -maxdepth 0 -print || exit "$?"
      else
        find . -mindepth 1 -maxdepth 1 -name "$name" -print || exit "$?"
      fi
    done) || {
    printf 'ERROR: cannot list %s/clinvar (lookup exit %s). Treating the ClinVar refresh as interrupted. VEP will not run.\n' \
      "$GENOME_DIR" "$?" >&2
    exit 1
  }
fi
marker=false file=false index=false
while IFS= read -r n; do
  case $n in
    ./.refresh-incomplete) marker=true ;;
    "./${CLINVAR##*/}") file=true ;;
    "./${CLINVAR##*/}.tbi") index=true ;;
  esac
done <<<"$listed"
if $marker && { $file || $index; }; then
  printf 'ERROR: ClinVar refresh is incomplete. Run ./scripts/setup.sh --refresh clinvar %q\n' "$GENOME_DIR" >&2
  printf 'To refresh and rerun this sample: GENOME_DIR=%q bin/og recheck --sample %q --rerun --refresh-clinvar\n' \
    "$GENOME_DIR" "$SAMPLE" >&2
  exit 1
fi
USE_CLINVAR=false
if $file && $index && [ -f "$CLINVAR" ] && [ -f "${CLINVAR}.tbi" ]; then
  USE_CLINVAR=true
fi

echo "=== VEP Annotation: ${SAMPLE} ==="

# The index too: a VCF without one may be half written.
for f in "$VCF" "${VCF}.tbi" "$REF_FASTA" "${REF_FASTA}.fai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "$OUTPUT_DIR"

# The cache must be the release of VEP_IMAGE (VEP_CACHE_RELEASE in
# versions.env). Another release in the same directory, such as the one CPSR
# uses, does not count.
if [ ! -f "${CACHE_DIR}/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt" ]; then
  echo "VEP ${VEP_CACHE_RELEASE} cache not found in ${CACHE_DIR}. Installing (26 GB download)..."
  install_vep_cache "$CACHE_DIR" "$VEP_CACHE_RELEASE"
  echo "Cache installed at ${CACHE_DIR}/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/"
fi

OUT="${OUTPUT_DIR}/${SAMPLE}_vep.vcf.gz"
if $USE_CLINVAR; then
  echo "ClinVar: ${CLINVAR} (as ClinVar_CLNSIG; the file step 06 screens against)"
else
  echo "ClinVar: ${CLINVAR} is not installed; only the cache's CLIN_SIG (run setup.sh for the current file)"
  if $marker; then
    printf 'WARNING: ClinVar refresh is incomplete; VEP runs on the cache alone. Run ./scripts/setup.sh --refresh clinvar %q\n' "$GENOME_DIR"
  fi
fi
OUT_C="/genome/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"

# Run VEP into a temporary name, so a run that fails or is killed leaves the
# previous result in place. The cache stays writable as before: VEP builds an
# index for a FASTA it finds there without one, and no CI run shows it never
# writes. --compress_output bgzip: the whole-genome output is written
# compressed, ready for tabix.
rm -f "${OUT}.tmp.vcf.gz"
PASS_VCF="${OUTPUT_DIR}/${SAMPLE}.pass.tmp.vcf.gz"
NORM_VCF="${OUTPUT_DIR}/${SAMPLE}.norm.tmp.vcf.gz"
REF_TARGETS="${OUTPUT_DIR}/${SAMPLE}.ref_contigs.tmp.tsv"
NORM_LOG="${OUTPUT_DIR}/${SAMPLE}.norm.tmp.log"
CLINVAR_TMP="${OUTPUT_DIR}/${SAMPLE}.$(basename "${CLINVAR%.vcf.gz}").norm.tmp.vcf.gz"
PINNED="${OUTPUT_DIR}/${SAMPLE}.clinvar.tmp"
rm -rf "$PINNED"
trap 'rm -f "$PASS_VCF" "$NORM_VCF" "$REF_TARGETS" "$NORM_LOG" "$CLINVAR_TMP" "${CLINVAR_TMP}.tbi"; rm -rf "$PINNED"; cleanup_input_validation' EXIT

# pin_pair VCF: link (or copy) VCF and its .tbi into PINNED.
pin_pair() {
  local f
  for f in "$1" "${1}.tbi"; do
    rm -f "${PINNED}/${f##*/}" && stage_variant_input "$f" "${PINNED}/${f##*/}" 2>/dev/null || return 1
  done
}
# still_pinned VCF: true when the pair in clinvar/ is still the pinned one.
still_pinned() {
  local f
  for f in "$1" "${1}.tbi"; do
    [ "${PINNED}/${f##*/}" -ef "$f" ] || cmp -s "${PINNED}/${f##*/}" "$f" || return 1
  done
}
# The refresh writes its marker, replaces the VCF, then the index, then removes
# the marker. So the marker is looked at after the links are made, and the files
# are compared after that: no marker and no change means one release. A refresh
# that ended in between gives a changed file, and the pair is taken again.
CLINVAR_NORM="${CLINVAR%.vcf.gz}.norm.vcf.gz"
USE_NORM=false
if $USE_CLINVAR; then
  mkdir -p "$PINNED"
  pinned=false
  for _ in 1 2 3; do
    taken=true
    pin_pair "$CLINVAR" || taken=false
    USE_NORM=false
    if [ -f "$CLINVAR_NORM" ] && pin_pair "$CLINVAR_NORM"; then USE_NORM=true; fi
    require_clinvar_ready "$GENOME_DIR" || exit 1
    if $USE_NORM && ! still_pinned "$CLINVAR_NORM"; then USE_NORM=false; fi
    if $taken && still_pinned "$CLINVAR"; then pinned=true; break; fi
  done
  if ! $pinned; then
    echo "ERROR: ${CLINVAR} or its index changed each time this step read them. Run the step again when the ClinVar refresh has ended." >&2
    exit 1
  fi
  CLINVAR_LIVE=$CLINVAR
  CLINVAR="${PINNED}/${CLINVAR_LIVE##*/}"
  CLINVAR_NORM="${PINNED}/${CLINVAR_NORM##*/}"
fi
# Steps 23, 30 and 31 read this step's output and trust its PGP_ keys.
own_names_copy "$VCF" "$OUTPUT_DIR"
run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bcftools view -f PASS,. -Oz -o "$(cpath "$PASS_VCF")" "$(cpath "$CHECKED_VCF")"
# Split and left-align against the reference (see the header). -T keeps the
# contigs the reference holds: bcftools norm stops at the first record whose
# contig the FASTA lacks. -c wx warns on a REF base that differs and leaves
# the record out: an allele whose REF is not the reference's is not the
# variant it names, and VEP would annotate it as if it were.
# --multi-overlaps .: the other ALT of a split 1/2 becomes missing, not REF,
# so the halves read 1/. and ./1 (the default 0 writes 1/0 and 0/1, a REF
# copy the sample does not carry). --keep-sum AD (when the VCF has AD): each
# half keeps the reads of the other ALT in its REF count. The split writes
# the ALT the sample does not carry as 0/. (0/1 with ALT A,C gives a 0/.
# record for C), so the view after it keeps records with an observed ALT
# index. A partial genotype such as 1/. keeps its known ALT and its missing copy.
awk -v OFS='\t' '{print $1, 1, 2147483647}' "${REF_FASTA}.fai" > "$REF_TARGETS"
# The contigs come from the records themselves: an index beside the VCF may
# not list every contig the file holds, and only og reads an index it built.
OFF_REF=$(run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    bcftools query -f '%CHROM\n' "$(cpath "$CHECKED_VCF")" \
  | awk -F'\t' 'NR == FNR {ref[$1] = 1; next} !($1 in ref) && !seen[$1]++ {n++} END {print n + 0}' "${REF_FASTA}.fai" -)
if [ "${OFF_REF:-0}" -gt 0 ]; then
  echo "NOTICE: ${OFF_REF} contig(s) of ${VCF} are not in ${REF_FASTA}; their records are not annotated."
fi
# --keep-sum AD stops with an error when the header defines no FORMAT/AD.
KEEP_SUM=()
PASS_HDR=$(run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" bcftools view -h "$(cpath "$PASS_VCF")")
case "$PASS_HDR" in *'##FORMAT=<ID=AD,'*) KEEP_SUM=(--keep-sum AD) ;; esac
if ! run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bcftools norm -m -any --multi-overlaps . ${KEEP_SUM[@]+"${KEEP_SUM[@]}"} -c wx -f "$REF_FASTA_C" -T "$(cpath "$REF_TARGETS")" -Oz -o "$(cpath "$NORM_VCF")" "$(cpath "$PASS_VCF")" 2> "$NORM_LOG"; then
  cat "$NORM_LOG" >&2
  exit 1
fi
cat "$NORM_LOG" >&2
REF_MISMATCH=$(grep -c '^REF_MISMATCH' "$NORM_LOG" || true)
if [ "$REF_MISMATCH" -gt 0 ]; then
  echo "NOTICE: ${REF_MISMATCH} records have a REF that is not the reference's (bcftools norm REF_MISMATCH above): they are left out of the annotation. The first: $(awk -F'\t' '/^REF_MISMATCH/ && n < 5 {printf "%s%s:%s", (n++ ? ", " : ""), $2, $3}' "$NORM_LOG"). Check that the VCF was called on this reference."
fi
run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
  bcftools view -i 'ALT!="." && GT~"[1-9]"' -Oz -o "$(cpath "$PASS_VCF")" "$(cpath "$NORM_VCF")"
rm -f "$NORM_VCF"
# ClinVar for --custom, split and left-aligned as the sample is (see the
# header): step 06's copy when it is current, else a copy of its own, made
# with step 06's commands on the reference's contigs. Current means newer
# than ClinVar and than the reference's .fai: step 06 builds its copy on the
# reference's contigs, so a reference that gained contigs needs a new copy.
# The own copy is sorted after norm: left-alignment can move a record behind
# one bcftools norm has already written, and bcftools index refuses that.
if $USE_CLINVAR; then
  if $USE_NORM && [ "$CLINVAR_NORM" -nt "$CLINVAR" ] \
    && [ "$CLINVAR_NORM" -nt "${REF_FASTA}.fai" ]; then
    VEP_CLINVAR=$CLINVAR_NORM
    echo "ClinVar for VEP: ${CLINVAR_LIVE%.vcf.gz}.norm.vcf.gz (step 06's normalised copy)"
  else
    VEP_CLINVAR=$CLINVAR_TMP
    echo "ClinVar for VEP: ${CLINVAR_LIVE}, split and left-aligned into a temporary copy"
    run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
      bash -o pipefail -c "set -e; bcftools view -T '$(cpath "$REF_TARGETS")' -Ou '$(cpath "$CLINVAR")' \
        | bcftools norm -m -any -c w -f '${REF_FASTA_C}' -Ou - \
        | bcftools sort -Oz -o '$(cpath "$CLINVAR_TMP")' -
      bcftools index -f -t '$(cpath "$CLINVAR_TMP")'"
  fi
  CUSTOM=(--custom "file=$(cpath "$VEP_CLINVAR"),short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN")
fi
# Each VEP fork holds its own copy of the cache index: 2 GB per thread, 8 GB at least.
VEP_MEM=$(( THREADS * 2 > 8 ? THREADS * 2 : 8 ))
run_in \
  --cpus "${THREADS}" --memory "${VEP_MEM}g" \
  -v "${CACHE_DIR}:/opt/vep/.vep" \
  "${VEP_IMAGE}" \
  vep \
    --input_file "$(cpath "$PASS_VCF")" \
    -o "${OUT_C}.tmp.vcf.gz" \
    --vcf \
    --compress_output bgzip \
    --cache \
    --cache_version "${VEP_CACHE_RELEASE}" \
    --dir_cache /opt/vep/.vep \
    --offline \
    --assembly GRCh38 \
    --fasta "${REF_FASTA_C}" \
    --everything \
    --force_overwrite \
    --stats_file "/genome/${SAMPLE}/vep/${SAMPLE}_vep_summary.html" \
    --warning_file "/genome/${SAMPLE}/vep/${SAMPLE}_vep_warnings.txt" \
    --fork "${THREADS}" \
    ${CUSTOM[@]+"${CUSTOM[@]}"}

if ! wrote_vcf "${OUT}.tmp.vcf.gz"; then
  rm -f "${OUT}.tmp.vcf.gz"
  echo "ERROR: VEP exited without a complete output." >&2
  exit 1
fi
rm -f "${OUT}.tbi"
mv -f "${OUT}.tmp.vcf.gz" "$OUT"
run_in "$BCFTOOLS_IMAGE" bcftools index -f -t "$OUT_C"

# Outputs derived from an older VEP run: steps 30, 23 and 31 would read them
# instead of this one.
rm -f "${OUTPUT_DIR}/${SAMPLE}_annotated.vcf.gz" "${OUTPUT_DIR}/${SAMPLE}_annotated.vcf.gz.tbi" \
  "${OUTPUT_DIR}/${SAMPLE}_vep.vcf"

echo "=== VEP complete ==="
echo "Results: ${OUT}"
echo ""
echo "Filter HIGH impact variants:"
echo "  gzip -dc ${OUT} | grep 'HIGH' | head"
