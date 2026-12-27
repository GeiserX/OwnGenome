#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# A capture BED on GRCh37 with chr names used to run to the end: DeepVariant
# called other regions than the kit read, and mosdepth measured the coverage
# over those same regions, so the report looked healthy.
#
# Steps 03 and 16b and main.nf now give the BED to `og setup capture-bed`
# before any container starts. Two synthetic kits hold one 120 bp target on
# each of the first 3000 coding exons of assets/callability_exons.tsv: as they
# are, and 61 kb further on, a shift as between GRCh37 and GRCh38. The rule
# itself (rows past a chromosome's end, the share of targets on exons, small
# BEDs) is tested in rust/crates/og-setup/src/capture_bed.rs.
#
# Needs og built for this machine (scripts/setup.sh --og). Without it the test is
# skipped with a note; with OG_REQUIRED set, the skip is a failure (the og-musl
# job of guard.yml sets it). STEP_ROOT runs the steps of another checkout (the
# check on the old code).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
ROOT=${STEP_ROOT:-$REPO}
export OG=${OG:-${REPO}/bin/og}
if ! "$OG" --version > /dev/null 2>&1; then
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: og is not built (scripts/setup.sh --og)"; exit 1; fi
  echo "skip: og is not built (scripts/setup.sh --og)"
  exit 0
fi
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

G="${WORK}/genome"
mkdir -p "${WORK}/bin" "${G}/s1/aligned" "${G}/reference"
for f in s1/aligned/s1_sorted.bam s1/aligned/s1_sorted.bam.bai reference/GRCh38_no_alt_analysis_set.fasta \
  reference/GRCh38_no_alt_analysis_set.fasta.fai; do printf 'x\n' > "${G}/${f}"; done
for shift in 0 61000; do
  awk -F'\t' -v OFS='\t' -v by="$shift" '!/^#/ && $1 != "exon" && ++n <= 3000 { print $4, $5 + by, $5 + by + 120 }' \
    "${REPO}/assets/callability_exons.tsv" > "${G}/kit_${shift}.bed"
done
gzip -c "${G}/kit_61000.bed" > "${G}/kit_61000.bed.gz"

# The fake docker says a container started, then fails, so a step ends there.
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
case "$1" in
  run) printf 'started\n' >> "$FAKE_LOG"; exit 9 ;;
  *) exit 0 ;;
esac
FAKE
chmod +x "${WORK}/bin/docker"

# step SCRIPT BED ARGS...: sets RC, OUT and STARTED
step() {
  local script=$1 bed=$2
  shift 2
  : > "${WORK}/log"
  RC=0
  OUT=$(PATH="${WORK}/bin:${PATH}" FAKE_LOG="${WORK}/log" GENOME_DIR="$G" MODEL_TYPE=WES CAPTURE_BED="${G}/${bed}" \
    bash "${ROOT}/scripts/${script}" "$@" 2>&1) || RC=$?
  STARTED=$(wc -l < "${WORK}/log" | tr -d ' ')
}
for script in 03-deepvariant.sh 16b-mosdepth.sh; do
  args=(s1)
  [ "$script" != 03-deepvariant.sh ] || args=(s1 female)
  for bed in kit_61000.bed kit_61000.bed.gz; do
    step "$script" "$bed" "${args[@]}"
    if [ "$RC" -eq 1 ] && [ "$STARTED" -eq 0 ] && grep -q "ERROR: capture BED .*/${bed}: is not on GRCh38" <<<"$OUT"; then
      pass "${script} stops on ${bed} before any container"
    else fail "${script} on ${bed}: exit ${RC}, ${STARTED} container(s) started: $(tail -n 3 <<<"$OUT")"; fi
  done
  step "$script" kit_0.bed "${args[@]}"
  if [ "$STARTED" -gt 0 ] && grep -q '100.0% of its .* intervals inside known genes touch a GRCh38 coding exon' <<<"$OUT"; then
    pass "${script} goes on with the kit on GRCh38"
  else fail "${script} on kit_0.bed: exit ${RC}, ${STARTED} container(s) started: $(tail -n 3 <<<"$OUT")"; fi
done

# main.nf asks the same command (the run itself: tests/e2e/nf-exome-1-stub.sh).
if awk "/params.model_type == 'WES'/ { on = 1 } /else if \\(params.capture_bed\\)/ { on = 0 } on" "${ROOT}/main.nf" \
  | grep "'setup', 'capture-bed', '-'" > /dev/null; then
  pass "main.nf gives --capture_bed to og setup capture-bed"
else fail "main.nf does not check the coordinates of --capture_bed"; fi

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "all checks passed"
