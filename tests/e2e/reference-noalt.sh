#!/usr/bin/env bash
# A matching target passes. One extra ALT triggers target policy separately
# from the read-only recovery plan for the existing BAM.
. "$(dirname "$0")/lib.sh"

REF="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
BAM="${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"
# shellcheck disable=SC2016  # an awk program
check "the fixture reference has no ALT or HLA contig" \
  awk -F'\t' '$1 ~ /_alt$/ || $1 ~ /^HLA-/ {found = 1} END {exit found}' "${REF}.fai"
check "step 02 left a BAM (case 20)" test -s "$BAM"
N=$(grep -c . "${REF}.fai")

# The header checks docs/realignment.md gives for a realigned BAM.
HDR=$(sam view -H "${SAMPLE}/aligned/${SAMPLE}_sorted.bam")
check_eq "the BAM lists as many sequences as the .fai" "$(grep -c '^@SQ' <<< "$HDR")" "$N"
check_eq "the BAM lists no ALT or HLA contig" "$(grep -c -E 'SN:(chr[^[:space:]]*_alt|HLA-)' <<< "$HDR" || true)" 0
check "the minimap2 @PG line names the reference's index" \
  has 'GRCh38_no_alt_analysis_set\.sr\.mmi' "$(grep '^@PG' <<< "$HDR")"

# validate NAME [VAR=VALUE...]: validate-setup.sh for the sample, output in
# CASE_TMP/NAME.log. Its exit code is not checked: on the runner it also fails
# on the VEP cache and the images not pulled.
validate() {
  local name=$1
  shift
  echo "+ $* scripts/validate-setup.sh ${SAMPLE}"
  env INPUT=bam "$@" "${REPO}/bin/og" setup check "$SAMPLE" > "${CASE_TMP}/${name}.log" 2>&1
  echo "+ exit $?"
  grep -E 'ALT|BAM|Reference|reference' "${CASE_TMP}/${name}.log"
}

validate default
OUT=$(cat "${CASE_TMP}/default.log")
check "default: the reference passes the ALT check" has "\[OK\] +Reference has no ALT or HLA contigs \(${N} sequences\)" "$OUT"
check "default: the BAM matches the reference" has "\[OK\] +BAM header matches the reference: the same ${N} sequences in the same order" "$OUT"
check "default: the BAM is coordinate-sorted" has '\[OK\] +BAM is coordinate-sorted' "$OUT"
check "default: the BAM passes samtools quickcheck" has '\[OK\] +BAM passes samtools quickcheck' "$OUT"
check "default: no reference or BAM failure" lacks '\[FAIL\] +(Reference has|this BAM|BAM is sorted|BAM fails)' "$OUT"

# Never append through a link to the fixture.
ALT_DIR=$(mktemp -d "$GENOME_DIR/reference/with_alt.XXXXXXXX") || exit 1
ALT=$ALT_DIR/with_alt.fasta
cp "$REF" "$ALT" || exit 1
chmod u+w "$ALT" || exit 1
[ -z "$(tail -c 1 "$ALT")" ] || printf '\n' >> "$ALT"
awk 'BEGIN {print ">chr22_KI270879v1_alt"; for(i=0;i<304135;i++) printf "A%s", (i%60==59?"\n":""); print ""}' >> "$ALT"
sam faidx "${ALT#"$GENOME_DIR"/}" || exit 1
for label in with-alt with-alt-allowed; do
  allow=false
  [ "$label" != with-alt-allowed ] || allow=true
  validate "$label" REF_FASTA="${ALT#"$GENOME_DIR"/}" ALLOW_ALT_REFERENCE="$allow"
  OUT=$(cat "${CASE_TMP}/$label.log")
  if "$allow"; then
    check "allowed: target warning" has '\[WARN\] +Reference has 1 ALT/HLA contigs \(allowed by ALLOW_ALT_REFERENCE=true\)' "$OUT"
    check "allowed: no target failure" lacks '\[FAIL\] +Reference has' "$OUT"
  else
    check "ALT target fails" has '\[FAIL\] +Reference has 1 ALT/HLA contigs \(first: chr22_KI270879v1_alt\)' "$OUT"
    check_eq "only one ALT failure" "$(grep -c '\[FAIL\].*ALT/HLA contigs' <<< "$OUT")" 1
  fi
  check "$label: conditional recovery" has '\[WARN\].*automatic realignment if paired short reads' "$OUT"
  check "$label: first difference" has "First difference: sequence $((N + 1)) is absent in the alignment and chr22_KI270879v1_alt \(304135 bp\) in the reference\." "$OUT"
  check "$label: no blanket refusal" lacks 'this BAM was aligned to a different reference' "$OUT"
  check "$label: no preflight alignment" test ! -e "$GENOME_DIR/$SAMPLE/aligned/realigned"
done
rm -f "$ALT" "$ALT.fai"
rmdir "$ALT_DIR"
finish
