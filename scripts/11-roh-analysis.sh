#!/usr/bin/env bash
# ROH Analysis — Runs of homozygosity (consanguinity screening)
# Detects long stretches of homozygous DNA that indicate shared ancestry.
# The summary keeps chr1 to chr22 only and leaves out the part of each segment in a centromere
# or heterochromatin band (og roh summary's MASKED_BANDS), where few markers map.
# With the allele-frequency panel setup.sh installs (roh_af/, ROH_AF_PANEL_URL in versions.env)
# bcftools roh reads each site's population frequency from it and uses the panel's sites only;
# without it every site gets a flat 0.4 (--AF-dflt). docs/11-roh-analysis.md says which and why.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
OUTPUT="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}_roh.txt"
PANEL="${GENOME_DIR}/roh_af/${ROH_AF_PANEL_URL##*/}"
ANCESTRY="${GENOME_DIR}/${SAMPLE}/ancestry/${SAMPLE}_ancestry.tsv"
GROUP_AF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}_roh_af.tsv.gz"

echo "=== ROH Analysis: ${SAMPLE} ==="

for f in "$VCF" "${VCF}.tbi"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done

# The ROH report belongs to one individual. The VCF sample ID can differ from
# the run name, but a joint VCF would put multiple individuals in one report.
if ! VCF_HEADER=$(run_in \
  -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
  "${BCFTOOLS_IMAGE}" \
  bcftools view -h "/data/${SAMPLE}.vcf.gz"); then
  printf 'ERROR: Could not read the VCF header in %s. Check that it is a readable VCF.\n' "$VCF" >&2
  exit 1
fi
SAMPLE_COUNT=$(awk -F '\t' '$1 == "#CHROM" {print (NF > 9 ? NF - 9 : 0); exit}' <<< "$VCF_HEADER")
SAMPLE_COUNT=${SAMPLE_COUNT:-0}
if [ "$SAMPLE_COUNT" -ne 1 ]; then
  printf 'ERROR: %s contains %s samples. Step 11 requires a VCF with exactly one sample.\n' "$VCF" "$SAMPLE_COUNT" >&2
  if [ "$SAMPLE_COUNT" -gt 1 ]; then
    printf '%s\n' 'Extract the intended sample with bcftools view -s <sample> -Oz and index it with bcftools index -t.' >&2
  fi
  printf '%s\n' 'Put the resulting indexed single-sample VCF at the path above and rerun step 11.' >&2
  exit 1
fi

# Auto-detect chip data: if FORMAT/PL is absent, use -G30 (genotype-only mode)
HAS_PL=$(grep -c '##FORMAT=<ID=PL' <<< "$VCF_HEADER" || true)
# An array VCF from scripts/chip-to-vcf.sh (its source line, or the older
# one): its probes typed homozygous reference have no ALT allele (below).
ARRAY=$(grep -Fxc -e '##source=OwnGenome-chip-to-vcf' -e '##PGP_SOURCE=genotyping_array' <<< "$VCF_HEADER" || true)

# The allele frequencies. With the panel: its global AF (column 4), or the AF
# of one continental group when step 26 gives that group a probability of
# 0.8 or more (EUR reads gnomAD's nfe). bcftools roh then uses the panel's
# sites only, with matching alleles (--AF-file restricts the markers by
# itself; it refuses -T). A group run gets its own 4-column file, with the
# group's AF of 0.01 to 0.99, the global panel's range, which og roh
# af-file writes and indexes. The Nextflow ROH module picks and cuts the same
# way. Without the panel: 0.4 at every site, whatever the record's INFO says.
AF_DESC="0.4 at every site (--AF-dflt 0.4)"
AF_LINE=""
AF_FILE=""
ROH_LOCKED=false
if [ -d "${PANEL%/*}" ]; then
  exec 9<"${PANEL%/*}"
  og_setup lock-roh "${PANEL%/*}" <&9 >&2
  ROH_LOCKED=true
fi
if "$ROH_LOCKED" && [ -s "$PANEL" ] && [ -s "${PANEL}.tbi" ]; then
  GROUP=$( [ ! -s "$ANCESTRY" ] || awk -F'\t' '$1 ~ /^probability_(AFR|AMR|EAS|EUR|SAS)$/ && $2 + 0 >= 0.8 {print substr($1, 13), $2}' "$ANCESTRY")
  if [ -z "$GROUP" ]; then
    AF_FILE="/genome/roh_af/${PANEL##*/}"
    if [ -s "$ANCESTRY" ]; then
      AF_DESC="global (panel ${PANEL##*/}); no step 26 group at 0.8 or more"
    else
      AF_DESC="global (panel ${PANEL##*/}); no step 26 ancestry table"
    fi
  else
    read -r POP PROB <<< "$GROUP"
    case "$POP" in AFR) GNOMAD_GROUP=afr ;; AMR) GNOMAD_GROUP=amr ;; EAS) GNOMAD_GROUP=eas ;; EUR) GNOMAD_GROUP=nfe ;; SAS) GNOMAD_GROUP=sas ;; esac
    rm -f "$GROUP_AF" "${GROUP_AF}.tbi"
    run_in \
      --cpus 2 --memory 1g \
      -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
      -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
      "${BCFTOOLS_IMAGE}" \
      /pgp-bin/og roh af-file --panel "/genome/roh_af/${PANEL##*/}" --group "$GNOMAD_GROUP" --out "/data/${SAMPLE}_roh_af.tsv.gz"
    AF_FILE="/data/${SAMPLE}_roh_af.tsv.gz"
    AF_DESC="${GNOMAD_GROUP} (panel ${PANEL##*/}); step 26 gives ${POP} ${PROB}"
  fi
  ROH_FLAGS=(--AF-file "$AF_FILE")
  AF_LINE="# AF used: ${AF_DESC}"
else
  ROH_FLAGS=(--AF-dflt 0.4)
  echo "  No allele-frequency panel at ${PANEL} (scripts/setup.sh installs it): every site gets AF 0.4"
fi
echo "  Allele frequencies: ${AF_DESC}"
if [ "${HAS_PL}" -eq 0 ]; then
  echo "  No FORMAT/PL tag detected (chip data) — using -G30 genotype-only mode"
  ROH_FLAGS+=(-G30)
fi

# Only PASS calls (and records with no filter, as chip VCFs have): DeepVariant's
# RefCall and other filtered records are not genotypes to count on. The same
# input as the Nextflow ROH module. pipefail: a failed view fails the step.
# (The flags and the validated sample name are plain words, safe inline.)
# An array VCF writes each probe typed homozygous reference with no ALT
# (ALT '.', GT 0/0), and bcftools roh skips a record with no ALT: inside a
# run these probes are most of the evidence. With the panel,
# scripts/lib/roh-array-fill.sh gives each the panel's REF,ALT where the
# panel has that SNP with the same REF, so --AF-file reads its frequency.
# Without the panel they stay out: at a flat AF of 0.4 for every probe
# (--include-noalt) the many reference calls at rare-ALT probes read as
# homozygosity and make runs that are not there.
ARRAY_LINE=""
if [ "$ARRAY" -gt 0 ] && [ -n "$AF_FILE" ]; then
  ARRAY_COUNTS=$(run_in \
    --cpus 2 --memory 2g \
    -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
    -v "${PGP_ROOT}/scripts/lib:/pgp-lib:ro" \
    "${BCFTOOLS_IMAGE}" \
    bash -euo pipefail -c "bash /pgp-lib/roh-array-fill.sh /data/${SAMPLE}.vcf.gz ${AF_FILE} /data/${SAMPLE}_roh_input.vcf && bcftools roh ${ROH_FLAGS[*]} -o /data/${SAMPLE}_roh.txt /data/${SAMPLE}_roh_input.vcf")
  rm -f "${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}_roh_input.vcf"
  read -r N_NOALT N_HOMREF N_FILLED <<< "$ARRAY_COUNTS"
  ARRAY_LINE="# Array probes with no ALT: ${N_NOALT}, typed 0/0: ${N_HOMREF}, given the panel's REF,ALT and used: ${N_FILLED}, left out: $((N_NOALT - N_FILLED))"
else
  run_in \
    --cpus 2 --memory 2g \
    -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
    "${BCFTOOLS_IMAGE}" \
    bash -euo pipefail -c "bcftools view -f PASS,. -Ou /data/${SAMPLE}.vcf.gz | bcftools roh ${ROH_FLAGS[*]} -o /data/${SAMPLE}_roh.txt -"
  if [ "$ARRAY" -gt 0 ]; then
    N_NOALT=$(gzip -dc "$VCF" | awk -F'\t' '!/^#/ && $5 == "." && ($7 == "PASS" || $7 == ".") {n++} END {print n+0}')
    ARRAY_LINE="# Array probes with no ALT: ${N_NOALT}, left out (no allele-frequency panel to give them an ALT)"
  fi
fi
if "$ROH_LOCKED"; then exec 9<&-; fi
rm -f "$GROUP_AF" "${GROUP_AF}.tbi"
# The table names the frequencies it was found with, when they came from the
# panel (bcftools roh's own header gives its command line).
# An array run also says how many of its no-ALT probes were used.
if [ -n "$AF_LINE" ] || [ -n "$ARRAY_LINE" ]; then
  { [ -z "$AF_LINE" ] || printf '%s\n' "$AF_LINE"
    [ -z "$ARRAY_LINE" ] || printf '%s\n' "$ARRAY_LINE"
    cat "$OUTPUT"; } > "${OUTPUT}.tmp"
  mv -f "${OUTPUT}.tmp" "$OUTPUT"
fi
N_MARKERS=$(grep -c '^ST' "$OUTPUT" || true)
echo "  Markers used by bcftools roh: ${N_MARKERS}"
if [ -n "$ARRAY_LINE" ]; then echo "  ${ARRAY_LINE#\# }"; fi

# Summary: autosomal segments with 5 Mb or more outside GRCh38's centromere
# and heterochromatin bands (the acen, gvar and stalk rows of UCSC's
# cytoBand.hg38.txt, merged; MASKED_BANDS in og's step 11 code, the one copy),
# the threshold of docs/11-roh-analysis.md and of the reports; length_bp and
# length_mb are of that part. The Nextflow module runs the same command.
SUMMARY="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}_roh_summary.txt"
run_in \
  --cpus 1 --memory 1g \
  -v "${GENOME_DIR}/${SAMPLE}/vcf:/data" \
  -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
  "${BCFTOOLS_IMAGE}" \
  /pgp-bin/og roh summary --sample "$SAMPLE" --roh "/data/${SAMPLE}_roh.txt" > "${SUMMARY}.tmp"
mv -f "${SUMMARY}.tmp" "$SUMMARY"

echo "=== ROH complete ==="
echo "Results: ${OUTPUT}"
echo "Summary: ${SUMMARY}"
echo ""
echo "Autosomal ROH of 5 Mb or more outside centromere and heterochromatin bands (potential consanguinity signal):"
awk -F'\t' 'NR > 3 {printf "%s:%s-%s  %sMB\n", $1, $2, $3, $5}' "$SUMMARY"
echo ""
if [ -n "$AF_LINE" ]; then
  echo "NOTE: allele frequencies: ${AF_DESC}. Only the panel's"
  echo "      sites were used. The long segments are the signal; segment edges and the short segments are estimates."
else
  echo "NOTE: no population allele frequencies were used. With --AF-dflt 0.4 bcftools roh gives every site an"
  echo "      alternate allele frequency of 0.4, also where the record carries INFO/AC and INFO/AN. That inflates"
  echo "      the short segments, so read the total and the short segments as rough; the long segments are the signal."
  if [ -n "$ARRAY_LINE" ]; then
    echo "NOTE: this array's probes typed homozygous reference (${N_NOALT} with no ALT) were not used, so a run made"
    echo "      mostly of them can be missed or cut short. Install the allele-frequency panel (scripts/setup.sh) and"
    echo "      run step 11 again to use them."
  fi
fi
# The summary withholds the relationship band and the UPD flag when no panel
# filled the no-ALT probes or more than half were left out (og-summary's
# ArrayProbes::inadequate, the same rule).
if [ -n "$ARRAY_LINE" ] && [ "$N_NOALT" -gt 0 ] && { [ -z "${N_FILLED:-}" ] || [ $((2 * (N_NOALT - N_FILLED))) -gt "$N_NOALT" ]; }; then
  echo "NOTE: most of this array's probes with no ALT were not used: no relationship band or UPD flag, and F_ROH is a lower bound."
fi
