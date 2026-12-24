#!/usr/bin/env bash
# Step 16 (goleft indexcov) writes a .ped row for the sample. The slices are not a
# whole genome, so their copy numbers say nothing about the sex: the step warns
# that the declared sex is not checked, and goes on without SEX_CHECK=warn.
. "$(dirname "$0")/lib.sh"

run_step 16-indexcov.sh "$SAMPLE" male
check_step_exit 16-indexcov.sh

PED="${GENOME_DIR}/${SAMPLE}/indexcov/indexcov-indexcov.ped"
ROW=$(awk '!/^#/ && NF >= 6' "$PED" 2>/dev/null | awk 'NR == 1')
echo "ped header: $(awk 'NR == 1' "$PED" 2>/dev/null)"
echo "ped row:    ${ROW:-none}"
check "indexcov .ped has a sample row with at least 6 columns" test -n "${ROW:-}"
check "the sex is unknown on the slices" has 'Predicted sex: unknown \(the BAM is not a whole genome' "$(cat "$STEP_LOG")"
check "and the declared sex is not checked" has 'the declared sex \(male\) is not checked' "$(cat "$STEP_LOG")"

finish
