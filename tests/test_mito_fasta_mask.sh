#!/usr/bin/env bash
# Step 12's mtDNA FASTA writes N where the reads do not cover chrM.
#
# bcftools consensus fills every position without a call with the reference
# base, so an uncovered base read as an observed rCRS base. With the BAM, both
# paths (scripts/12-mito-haplogroup.sh and MITO_EXTRACT_CHRM) now count the
# depth over chrM with bcftools mpileup and pass the positions with fewer than
# 10 reads to consensus --mask; with no chrM call at all they write no FASTA.
#
# Checks:
#   1. scripts/lib/mito-depth-mask.awk turns "POS DP" lines into a BED of the
#      positions under 10 reads, a position with no line counting as 0, a
#      position listed twice taking its larger depth, a run at the end closed.
#   2. Both paths build the mask from the BAM with that file and pass --mask.
#   3. Both paths write no FASTA when the chrM VCF has no call to apply: an
#      empty VCF, or one with no-call rows only (./.), which a plain record
#      count let through as a full rCRS. They count the records that pass
#      the same -i filter bcftools consensus applies.
#   4. Both paths skip a chip (array) export of chip-to-vcf.sh, which types
#      too few chrM positions (docs/chip-data-guide.md), and the module's
#      chrM VCF output is optional so the skip does not fail the task. The
#      chip check of step 12 runs here on synthetic VCFs.
#   5. Without the BAM, both paths name the record
#      <sample>_chrM_reference_filled and say why in its description, so a
#      FASTA whose uncalled positions are the reference whether read or not
#      is labelled in the file itself (tests/e2e/haplogroup-explore-1-files.sh
#      reads the artifact of a run without a BAM).
#
# Run: bash tests/test_mito_fasta_mask.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
AWK="${REPO}/scripts/lib/mito-depth-mask.awk"
SH="${REPO}/scripts/12-mito-haplogroup.sh"
NF="${REPO}/modules/local/mito_haplogroup/main.nf"
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# 1. Positions 1 (5 reads), 4 (no line), 5 (9 reads) and 7-8 (no line) are
# low; 3 is listed twice (30 and 2 reads) and is not.
if [ -f "$AWK" ]; then
  got=$(printf '1\t5\n2\t12\n3\t30\n3\t2\n5\t9\n6\t10\n' | awk -v len=8 -v min=10 -v chrom=chrM -f "$AWK")
  want=$(printf 'chrM\t0\t1\nchrM\t3\t5\nchrM\t6\t8')
  if [ "$got" = "$want" ]; then pass "the mask holds the positions under 10 reads"
  else fail "the mask is '${got}', not '${want}'"; fi
  got=$(: | awk -v len=5 -v min=10 -v chrom=chrM -f "$AWK")
  if [ "$got" = "$(printf 'chrM\t0\t5')" ]; then pass "a chrM with no read is masked whole"
  else fail "a chrM with no read gives '${got}'"; fi
else
  fail "no ${AWK}"
fi

# 2. Each path counts the depth over chrM from the BAM, builds the mask with
# the awk file and hands it to bcftools consensus.
for f in "$SH" "$NF"; do
  name=${f#"${REPO}"/}
  grep -qE 'bcftools mpileup (--no-version )?-f .* -r chrM .*-a FORMAT/DP' "$f" || fail "${name}: no chrM depth from the BAM"
  grep -qE 'mito-depth-mask\.awk|-f [$][{]depth_mask[}]' "$f" || fail "${name}: the depth does not go through mito-depth-mask.awk"
  if ! grep -q 'mask=(--mask ' "$f" || ! grep -q 'bcftools consensus .*mask\[@\]' "$f"; then
    fail "${name}: bcftools consensus does not get the mask"
  fi
  grep -q 'not written (no chrM call' "$f" || fail "${name}: writes a FASTA with no chrM call"
  grep -qE 'bcftools view -H -i ("[$]5"|'\''[$][{]keep[}]'\'')' "$f" \
    || fail "${name}: an empty or no-call-only chrM VCF still gives a FASTA (the check counts every record)"
  grep -q "##source=OwnGenome-chip-to-vcf" "$f" || fail "${name}: a chip (array) VCF still runs the step"
  grep -qE 'FASTA_ID="[$][{](SAMPLE|meta[.]id)[}]_chrM_reference_filled read depth unknown [(]no BAM[)]: ' "$f" \
    || fail "${name}: a FASTA written without the BAM is not labelled reference-filled in the file"
  grep -qE 'awk -v n="([\\]?[$]FASTA_ID|[$]7)"' "$f" || fail "${name}: the record is not named from FASTA_ID"
done
# shellcheck disable=SC2016  # the dollar signs are the script's own
grep -q '"$FASTA_ID" "$BAM_C"' "$SH" || fail "scripts/12-mito-haplogroup.sh: the record name is not FASTA_ID"
grep -q 'emit: chrm_vcf, optional: true' "$NF" || fail "MITO_EXTRACT_CHRM fails when it skips a chip VCF"

# The chip check of step 12, run on synthetic VCFs: a chip export is
# skipped and a sequencing VCF is not.
CHIP_CHECK=$(grep -A1 '^  CHIP=' "$SH" | tr -d '\\\n' || true)
if [ -n "$CHIP_CHECK" ]; then
  T=$(mktemp -d)
  printf '##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchrM\t73\t.\tA\tG\t.\t.\t.\tGT\t1\n' | gzip > "$T/chip.vcf.gz"
  printf '##fileformat=VCFv4.2\n##source=DeepVariant\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchrM\t73\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n' | gzip > "$T/wgs.vcf.gz"
  # shellcheck disable=SC2034,SC2154  # VCF is read and CHIP set by the eval'd check
  for c in chip:1 wgs:0; do
    VCF="$T/${c%%:*}.vcf.gz"
    eval "$CHIP_CHECK"
    if [ "$CHIP" = "${c#*:}" ]; then pass "step 12 reads ${c%%:*}.vcf.gz as chip=${CHIP}"
    else fail "step 12 reads ${c%%:*}.vcf.gz as chip=${CHIP:-empty}, not ${c#*:}"; fi
  done
  rm -rf "$T"
else
  fail "step 12 has no chip check"
fi
grep -q 'path(depth_mask)' "$NF" || fail "MITO_EXTRACT_CHRM does not take the mask script"
grep -q 'mito-depth-mask.awk' "${REPO}/workflows/clinical.nf" || fail "workflows/clinical.nf does not pass the mask script"
grep -q 'join(ch_bam' <(sed -n '/MITO_EXTRACT_CHRM(/,/^        )/p' "${REPO}/workflows/clinical.nf") \
  || fail "workflows/clinical.nf does not give MITO_EXTRACT_CHRM the BAM"
[ "$FAILS" -eq 0 ] && pass "both paths mask the uncovered chrM positions"

if [ "$FAILS" -ne 0 ]; then echo "${FAILS} failure(s)"; exit 1; fi
echo "All checks passed."
