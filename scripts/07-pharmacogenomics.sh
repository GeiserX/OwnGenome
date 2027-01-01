#!/usr/bin/env bash
# PharmCAT — Clinical pharmacogenomics (star alleles + drug recommendations)
# Input: VCF.gz + GRCh38 reference; the gVCF from step 03 when there is one;
#        the outside calls of step 36 (HLA-A, HLA-B, an agreed CYP2D6) when
#        that step wrote any; step 20's chrM calls for MT-RNR1 when there are
# Output: HTML + JSON reports with metabolizer status for 23 pharmacogenes
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# A fix changed what this step writes before receipts existed, so its
# CACHE_RECIPE started at 2 (docs/design/cache-keys.md, "Recorded instances");
# bumped to 3 when og pgx html-warning began stamping PharmCAT's HTML report.
# shellcheck disable=SC2034  # listed in assets/cache_recipes.tsv (og dev reuse check)
CACHE_RECIPE=3
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
trap cleanup_input_validation EXIT
validate_sample "$SAMPLE"
VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
REF="$REF_FASTA"
OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/vcf"

echo "=== PharmCAT: ${SAMPLE} ==="
echo "Input VCF: ${VCF}"
echo "Outputs: ${OUTPUT_DIR}/${SAMPLE}.report.html and ${OUTPUT_DIR}/${SAMPLE}.report.json"

# <sample>.pharmcat_run.tsv: the calls this report is made from. Step 27 and the
# reports leave a report out when the VCF beside it is another one (og pgx origin).
RUN_FILE="${OUTPUT_DIR}/${SAMPLE}.pharmcat_run.tsv"
withdraw_results "${OUTPUT_DIR}/${SAMPLE}.report.json" "${OUTPUT_DIR}/${SAMPLE}.report.html" "$RUN_FILE" \
  "${OUTPUT_DIR}/${SAMPLE}.report.pair.tsv" "${OUTPUT_DIR}/${SAMPLE}.match.json" "${OUTPUT_DIR}/${SAMPLE}.phenotype.json" "${OUTPUT_DIR}/${SAMPLE}.missing_pgx_var.vcf"

# Validate inputs (PharmCAT requires both VCF and its tabix index)
for f in "$VCF" "${VCF}.tbi" "$REF"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    if [ "$f" = "${VCF}.tbi" ]; then
      echo "  PharmCAT requires a tabix index. Generate it with:" >&2
      echo "  docker run --rm -v \"${GENOME_DIR}:/genome\" ${BCFTOOLS_IMAGE} bcftools index -t /genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz" >&2
    fi
    exit 1
  fi
done

# The outside calls below come from the reads. Ones from before the BAM was
# replaced are not this sample's current calls.
OUTSIDE="${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv"
MITO="${GENOME_DIR}/${SAMPLE}/mito/${SAMPLE}_chrM_filtered.vcf.gz"
BAM="${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"
if older_than_input ERROR "outside calls (step 36) file" "$OUTSIDE" "Run step 36 again, then steps 07 and 27." "$BAM"; then exit 1; fi
if older_than_input WARNING "chrM calls (step 20) file" "$MITO" \
  "It is left out, so MT-RNR1 stays No Result. Run step 20 again, then steps 07 and 27." "$BAM"; then MITO=""; fi

# Step 0: give PharmCAT only usable genotypes. It reads omitted positions as
# missing and does not check FILTER. A rejected alternate must not become a
# reference call through an overlapping gVCF block. When a gVCF is present,
# expand its blocks and fill multi-base reference calls only where the whole
# REF span has confident evidence. Ordinary VCFs supply their own calls only.
GVCF="${OUTPUT_DIR}/${SAMPLE}.g.vcf.gz"
PGX_INPUT="${SAMPLE}.pgx_regions.vcf.gz"
rm -f "${OUTPUT_DIR}/${PGX_INPUT}" "${OUTPUT_DIR}/${PGX_INPUT}.tbi"
prepare_variant_inputs "$VCF" "$GVCF"
INPUT_KIND=vcf
PGX_SOURCE=$(cpath "$CHECKED_VCF")
if [ -n "$CHECKED_GVCF" ]; then
  echo "Input: ${CHECKED_GVCF} (reference blocks expanded over PharmCAT's gene regions)"
  INPUT_KIND=gvcf
  PGX_SOURCE=$(cpath "$CHECKED_GVCF")
else
  echo "Input: ${VCF} (no gVCF: only explicit genotypes are available)"
fi
MADE_FROM=$(calls_row vcf "$VCF")
if [ -n "$CHECKED_GVCF" ]; then MADE_FROM+=$'\n'$(calls_row gvcf "$GVCF"); fi
# shellcheck disable=SC2016  # $1 to $4 belong to the inner bash
run_in \
  --cpus 1 --memory 2g \
  -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
  -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
  "${PHARMCAT_IMAGE}" \
  bash -euo pipefail -c '
    records=$(mktemp)
    trap '\''rm -f "$records" "$3.part" "$3.part.tbi"'\'' EXIT
    if [ "$4" = gvcf ]; then
      bcftools view --no-version -R /pharmcat/pharmcat_regions.bed -Ov -o "$records" "$2" &&
      bcftools convert --no-version --gvcf2vcf -f "$1" -R /pharmcat/pharmcat_regions.bed -Ou "$2" \
        | bcftools view --no-version --trim-alt-alleles -i "GT!=\"mis\"" -Ov \
        | /pgp-bin/og pgx refblock-fill /pharmcat/pharmcat_positions.vcf.bgz "$records"
    else
      bcftools view --no-version -Ov "$2" \
        | /pgp-bin/og pgx refblock-fill --input-kind vcf /pharmcat/pharmcat_positions.vcf.bgz "$2"
    fi | bcftools view --no-version -Oz -o "$3.part" --write-index=tbi
    mv -f "$3.part" "$3"
    mv -f "$3.part.tbi" "$3.tbi"' \
  _ "${REF_FASTA_C}" "$PGX_SOURCE" "/data/${PGX_INPUT}" "$INPUT_KIND"

# Step 1: Preprocess VCF (normalize, filter to PGx positions)
ref_dir=$(dirname "$REF_FASTA")
ref_name=$(basename "$REF_FASTA")
run_in --cpus 2 --memory 4g -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" -v "$ref_dir:/ref:ro" "${PHARMCAT_IMAGE}" python3 /pharmcat/pharmcat_vcf_preprocessor -vcf "/data/${PGX_INPUT}" -refFna "/ref/$ref_name" -o /data/ -bf "$SAMPLE"

# Step 2: PharmCAT up to 3.4.0 bundles vcf-parser 0.3.1, which stops with
# "Error parsing metadata: character to be escaped is missing" on a backslash
# in a ## header line. Such lines are valid VCF: bcftools writes one for a soft
# filter with a quoted string (-s LowDP -e 'GT!="0/0"'). Rewrite PharmCAT's own
# copy only, on ## lines: \" becomes ' and any other \ becomes /. Remove this
# once a PharmCAT release bundles vcf-parser newer than 0.3.1 (the PHARMCAT
# module in modules/local/pharmcat/main.nf does the same).
HEADER_FIX='/^##/ { gsub(/\\"/, "\047"); gsub(/\\/, "/") } { print }'
# pipefail: a preprocessed VCF that does not decompress whole stops the step,
# instead of handing PharmCAT the part gzip read.
# shellcheck disable=SC2016  # $1 to $3 belong to the inner bash
run_in \
  --cpus 1 --memory 1g \
  -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
  "${PHARMCAT_IMAGE}" \
  bash -euo pipefail -c 'gzip -dc "$1" | awk "$3" > "$2"' _ \
    "/data/${SAMPLE}.preprocessed.vcf.bgz" "/data/${SAMPLE}.pharmcat_input.vcf" "$HEADER_FIX"

# Step 3: Run PharmCAT on preprocessed VCF. PharmCAT types neither HLA nor
# CYP2D6 from a VCF; step 36 writes those calls from the BAM-based callers
# (T1K, and CYP2D6 only when pypgx and Cyrius agree), and PharmCAT reads them
# with -po. An empty file means nothing was agreed, and is not passed.
# PharmCAT 3.4.0 reads MT-RNR1 only as an outside call too: its matcher has no
# MT-RNR1 definition, so the gene is No Result from any VCF. When step 20
# wrote its chrM calls, og pgx mito-merge adds an MT-RNR1 line to a copy
# of step 36's calls: a PASS allele PharmCAT names at AF 0.05 or more,
# heteroplasmic included (CPIC sets no safe heteroplasmy level; the log gives
# the AF), or Reference when there is none and the BAM has 20 reads or more
# (samtools depth, MAPQ and base quality 20) at every position PharmCAT names
# an allele at; no line, with the reason in the log, for a named allele below
# AF 0.05 (when no other is called) or filtered, or a position without that
# depth (the PHARMCAT module does the same).
MERGED="${OUTPUT_DIR}/${SAMPLE}.pharmcat_outside_calls.tsv"
OUTSIDE_FROM="step 36"
rm -f "$MERGED"
if [ -s "$MITO" ]; then
  echo "chrM calls (step 20): ${MITO}"
  MERGE_ARGS=(--mito "/genome/${SAMPLE}/mito/${SAMPLE}_chrM_filtered.vcf.gz")
  [ ! -s "$OUTSIDE" ] || MERGE_ARGS+=(--outside "/genome/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv")
  # The BAM step 20 read: the depth over MT-RNR1 shows its positions were covered.
  BAM_C=""
  if [ -f "$BAM" ] && [ -f "${BAM}.bai" ]; then
    BAM_C="/genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"
  else
    echo "No BAM (aligned/${SAMPLE}_sorted.bam with .bai): MT-RNR1 can be a named allele, not Reference."
  fi
  # shellcheck disable=SC2016  # $1 and $@ belong to the inner bash
  run_in \
    --cpus 1 --memory 1g \
    -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
    "${PHARMCAT_IMAGE}" \
    bash -euo pipefail -c '
      depth=()
      if [ -n "$1" ]; then
        samtools depth -a -Q 20 -q 20 -r chrM:648-1601 "$1" > /tmp/mtrnr1.depth
        depth=(--depth /tmp/mtrnr1.depth)
      fi
      shift
      /pgp-bin/og pgx mito-merge "${depth[@]}" "$@"' _ "$BAM_C" \
      --jar /pharmcat/pharmcat.jar "${MERGE_ARGS[@]}" \
      --out "/genome/${SAMPLE}/vcf/${SAMPLE}.pharmcat_outside_calls.tsv"
  OUTSIDE=$MERGED OUTSIDE_FROM="step 36, and MT-RNR1 from step 20"
elif [ -n "$MITO" ]; then
  echo "No chrM calls (step 20 not run, no ${MITO}): MT-RNR1 stays No Result."
fi
OUTSIDE_ARGS=() PO_ARGS=()
if [ -s "$OUTSIDE" ]; then
  echo "Outside calls (${OUTSIDE_FROM}): ${OUTSIDE}"
  sed 's/^/  /' "$OUTSIDE"
  OUTSIDE_ARGS=(-v "${OUTSIDE}:/outside_calls.tsv:ro")
  PO_ARGS=(-po /outside_calls.tsv)
else
  echo "No outside calls (step 36 not run, or it passed none): HLA and CYP2D6 stay uncalled."
fi
# -w /tmp: the jar's built-in logback.xml writes pharmcat.log into the working
# directory. The image's is /pharmcat, which the calling user cannot write, so
# logback printed a "pharmcat.log (Permission denied)" stack trace on every
# run; /tmp is writable and goes away with the container.
PHARMCAT_XMX=$(jvm_xmx 4g)
run_in \
  --cpus 2 --memory 4g -w /tmp \
  -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
  ${OUTSIDE_ARGS[@]+"${OUTSIDE_ARGS[@]}"} \
  "${PHARMCAT_IMAGE}" \
  java "$PHARMCAT_XMX" -XX:+ExitOnOutOfMemoryError -jar /pharmcat/pharmcat.jar \
    -vcf "/data/${SAMPLE}.pharmcat_input.vcf" \
    ${PO_ARGS[@]+"${PO_ARGS[@]}"} \
    -o /data/ \
    -bf "$SAMPLE" \
    -reporterJson \
    -reporterHtml

# PharmCAT's own HTML report shows the same diplotypes and drug
# recommendations as step 27. When the file PharmCAT read (the companion gVCF
# when there is one, whose header can differ from the VCF's) holds genotyping
# array calls (chip-to-vcf.sh), or its header cannot be read, og pgx
# html-warning puts step 27's warning at the top of the report.
SOURCE_VCF=$VCF
if [ -n "$CHECKED_GVCF" ]; then SOURCE_VCF=$GVCF; fi
run_in --cpus 1 --memory 1g -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
  "${PHARMCAT_IMAGE}" \
  /pgp-bin/og pgx html-warning --vcf "/data/${SOURCE_VCF##*/}" --html "/data/${SAMPLE}.report.html"

rm -f "${OUTPUT_DIR}/${SAMPLE}.pharmcat_input.vcf" "${OUTPUT_DIR}/${SAMPLE}.pgx_regions.vcf.gz" \
  "${OUTPUT_DIR}/${SAMPLE}.pgx_regions.vcf.gz.tbi" "$MERGED"

PAIR_FILE="${OUTPUT_DIR}/${SAMPLE}.report.pair.tsv"
if [ -s "${OUTPUT_DIR}/${SAMPLE}.report.json" ]; then
  REPORT_ROW=$(calls_row report "${OUTPUT_DIR}/${SAMPLE}.report.json")
  # Without the record nothing says which calls the report is from: stop.
  {
    printf '%s\n' "$MADE_FROM" "$REPORT_ROW" > "${RUN_FILE}.part" && mv -f "${RUN_FILE}.part" "$RUN_FILE"
  } || exit 1
  if [ -s "${OUTPUT_DIR}/${SAMPLE}.report.html" ]; then
    JSON_SZ=$(wc -c < "${OUTPUT_DIR}/${SAMPLE}.report.json" | tr -d ' ')
    HTML_SZ=$(wc -c < "${OUTPUT_DIR}/${SAMPLE}.report.html" | tr -d ' ')
    if command -v sha256sum >/dev/null 2>&1; then
      JSON_SHA=$(sha256sum "${OUTPUT_DIR}/${SAMPLE}.report.json" | awk '{print $1}')
      HTML_SHA=$(sha256sum "${OUTPUT_DIR}/${SAMPLE}.report.html" | awk '{print $1}')
    else
      JSON_SHA=$(shasum -a 256 "${OUTPUT_DIR}/${SAMPLE}.report.json" | awk '{print $1}')
      HTML_SHA=$(shasum -a 256 "${OUTPUT_DIR}/${SAMPLE}.report.html" | awk '{print $1}')
    fi
    printf 'version\tpharmcat-pair-v1\njson\t%s\t%s\nhtml\t%s\t%s\n' \
      "$JSON_SZ" "$JSON_SHA" "$HTML_SZ" "$HTML_SHA" > "${PAIR_FILE}.part"
    mv -f "${PAIR_FILE}.part" "$PAIR_FILE"
  else
    rm -f "$PAIR_FILE"
  fi
else
  rm -f "$PAIR_FILE"
fi

echo "=== PharmCAT complete ==="
echo "Reports: ${OUTPUT_DIR}/${SAMPLE}.report.html and ${OUTPUT_DIR}/${SAMPLE}.report.json"
echo ""
echo "Key genes covered: CYP2C19, CYP2D6, CYP2B6, CYP3A5, UGT1A1, DPYD, NAT2, TPMT"
echo "NOTE: PharmCAT calls no CYP2D6 or HLA from a VCF. Step 36 gives it T1K's HLA types and a"
echo "  CYP2D6 call that pypgx (step 32) and Cyrius (step 21) agree on; run it, then this step again."
echo "  Nor MT-RNR1: step 20's chrM calls give it that; run step 20 before this step."
