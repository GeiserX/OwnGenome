#!/usr/bin/env bash
# Strelka2 (03c) on an exome. Strelka2's high-depth filter weighs a site's
# depth against the whole chromosome's mean, so on an exome it fails calls in
# the deep capture regions; its guide asks for --exome on exome data, and
# takes call regions only as a bgzipped, tabix-indexed BED.
#   1. A whole-genome run (no MODEL_TYPE) configures no exome mode.
#   2. MODEL_TYPE=WES CAPTURE_BED=<bed> after it: the whole-genome run is not
#      reused; the configure line holds --exome and --callRegions with the
#      copy in vcf_strelka2/, sorted, kept to the reference's contigs, its
#      header lines and extra columns left out.
#   3. The same exome run is reused; other capture regions are called again;
#      a whole-genome run after the exome one is called again.
#   4. MODEL_TYPE=WES without CAPTURE_BED, or with no region on a reference
#      contig, stops before Strelka2 is configured. So does a BED on GRCh37,
#      whose contig names are the reference's (og setup capture-bed, as in
#      step 03), also over a finished run.
#   5. run-all.sh --model_type WES --capture_bed <bed> with
#      EXTRA_CALLERS=strelka2 reaches 03c in exome mode.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
# No step here checks the size, and each new content is read whole.
truncate -s 1000 "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
seed_sample "$G" sample1
use_output_hook
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" ${*:2} "
case "$args" in
  *" /genome/sample1/vcf_strelka2/capture.bed ")
    # bgzip and tabix from Strelka2's libexec: a gzipped copy and an index.
    f=$(host_path "${*: -1}")
    gzip -c "$f" > "${f}.gz" && rm -f "$f"
    printf 'TBI\001' > "${f}.gz.tbi"
    exit 0 ;;
  *"/runWorkflow.py "*)
    d=$(host_path /genome/sample1/vcf_strelka2/results/variants)
    mkdir -p "$d"
    printf 'placeholder\n' > "${d}/variants.vcf.gz"
    printf 'placeholder\n' > "${d}/variants.vcf.gz.tbi" ;;
  *" configureStrelkaGermlineWorkflow.py "*)
    d=$(host_path /genome/sample1/vcf_strelka2)
    mkdir -p "$d" && printf '#!/usr/bin/env python\n' > "${d}/runWorkflow.py" ;;
  *" bcftools stats "*)
    printf 'SN\t0\tnumber of samples:\t1\nSN\t0\tnumber of records:\t42\n' ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

SD="${G}/sample1/vcf_strelka2"
BED="${CASE_WORK}/capture.bed"
# A kit BED: header lines, an extra column, a contig of GRCh38 the reference
# lacks, a CRLF line ending, rows out of order.
printf 'track name=kit\nbrowser position chr1:1-2\n# targets\nchr1\t5000\t6000\ttarget2\nchr1_KI270766v1_alt\t1\t50\nchr1\t100\t200\r\n' > "$BED"
CONFIGURE='configureStrelkaGermlineWorkflow\.py --bam /genome/sample1/aligned/sample1_sorted\.bam --referenceFasta /genome/reference/GRCh38_no_alt_analysis_set\.fasta'

# --- 1. a whole genome ----------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 wgs "${SCRIPTS}/03c-strelka2-germline.sh" sample1
docker_log_has "${CONFIGURE} --runDir /genome/sample1/vcf_strelka2( |$)" "step 03c did not configure a whole-genome run"
if grep -q -- '--exome' "$FAKE_DOCKER_LOG"; then fail "step 03c configured exome mode without MODEL_TYPE=WES"; fi
output_lacks wgs 'Exome mode'

# --- 2. an exome after it ---------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes env MODEL_TYPE=WES CAPTURE_BED="$BED" "${SCRIPTS}/03c-strelka2-germline.sh" sample1
output_lacks wes 'already done'
output_has wes "^Exome mode: --exome, calling the regions of ${BED}$"
docker_log_has 'rm -rf /genome/sample1/vcf_strelka2' "step 03c reused the whole-genome run for an exome"
docker_log_has "${CONFIGURE} --exome --callRegions /genome/sample1/vcf_strelka2/capture\.bed\.gz --runDir /genome/sample1/vcf_strelka2( |$)" \
  "step 03c did not configure Strelka2's exome mode on the capture regions"
[ -s "${SD}/capture.bed.gz.tbi" ] || fail "step 03c left no index of the capture regions"
got=$(gzip -dc "${SD}/capture.bed.gz")
want=$(printf 'chr1\t100\t200\nchr1\t5000\t6000')
[ "$got" = "$want" ] || fail "the call regions are '${got}', want '${want}'"
output_has wes 'Capture regions: .*/capture\.bed\.gz \(2 regions\)$'

# --- 3. reuse -------------------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes-again env MODEL_TYPE=WES CAPTURE_BED="$BED" "${SCRIPTS}/03c-strelka2-germline.sh" sample1
output_has wes-again 'Strelka2 already done for sample1'
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then fail "step 03c ran a container again over a finished exome run"; fi
printf 'chr1\t100\t300\n' >> "$BED"
: > "$FAKE_DOCKER_LOG"
run_expect 0 wes-new-bed env MODEL_TYPE=WES CAPTURE_BED="$BED" "${SCRIPTS}/03c-strelka2-germline.sh" sample1
output_lacks wes-new-bed 'already done'
docker_log_has "${CONFIGURE} --exome --callRegions " "step 03c did not configure again on other capture regions"
: > "$FAKE_DOCKER_LOG"
run_expect 0 wgs-after-wes "${SCRIPTS}/03c-strelka2-germline.sh" sample1
output_lacks wgs-after-wes 'already done'
docker_log_has "${CONFIGURE} --runDir " "step 03c reused the exome run for a whole genome"

# --- 4. an exome without usable capture regions -----------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 1 wes-no-bed env MODEL_TYPE=WES "${SCRIPTS}/03c-strelka2-germline.sh" sample1
output_has wes-no-bed '^ERROR: MODEL_TYPE=WES needs CAPTURE_BED'
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then fail "step 03c started a container for an exome without CAPTURE_BED"; fi
printf 'chr1_KI270766v1_alt\t1\t50\n' > "${CASE_WORK}/other.bed"
: > "$FAKE_DOCKER_LOG"
run_expect 1 wes-other-contigs env MODEL_TYPE=WES CAPTURE_BED="${CASE_WORK}/other.bed" "${SCRIPTS}/03c-strelka2-germline.sh" sample1
output_has wes-other-contigs 'has no region on a contig of the reference'
if grep -q 'configureStrelkaGermlineWorkflow' "$FAKE_DOCKER_LOG"; then fail "step 03c configured Strelka2 with no capture region"; fi

# GRCh37's chr1 is longer than GRCh38's.
printf 'chr1\t100\t200\nchr1\t249000000\t249250000\n' > "${CASE_WORK}/grch37.bed"
: > "$FAKE_DOCKER_LOG"
run_expect 1 wes-grch37 env MODEL_TYPE=WES CAPTURE_BED="${CASE_WORK}/grch37.bed" "${SCRIPTS}/03c-strelka2-germline.sh" sample1
output_has wes-grch37 '^ERROR: capture BED .*grch37\.bed: is not on GRCh38'
if grep -q 'configureStrelkaGermlineWorkflow\|rm -rf' "$FAKE_DOCKER_LOG"; then fail "step 03c went on with a GRCh37 capture BED"; fi

# --- 5. through run-all.sh ------------------------------------------------------------------
rm -rf "$SD"
: > "$FAKE_DOCKER_LOG"
run_rc run-all env SKIP_VALIDATION=true TOOLS=mosdepth EXTRA_CALLERS=strelka2 "${SCRIPTS}/run-all.sh" sample1 male --model_type WES --capture_bed "$BED"
grep -q '^Exome mode: --exome' "${G}/sample1/logs/03c-strelka2-germline.log" 2>/dev/null \
  || fail "run-all.sh --model_type WES did not call 03c in exome mode: $(cat "${G}/sample1/logs/03c-strelka2-germline.log" 2>&1)"
docker_log_has "${CONFIGURE} .*--exome --callRegions /genome/sample1/vcf_strelka2/capture\.bed\.gz " \
  "run-all.sh --model_type WES did not configure Strelka2's exome mode"

# Relative --capture_bed resolves against Nextflow's launch directory (${S}/nextflow), not CWD.
rm -rf "$SD"
mkdir -p "${G}/sample1/nextflow"
printf "chr1\t1000\t2000\n" > "${G}/sample1/nextflow/targets.bed"
: > "$FAKE_DOCKER_LOG"
run_rc run-all-rel env SKIP_VALIDATION=true TOOLS=mosdepth EXTRA_CALLERS=strelka2 "${SCRIPTS}/run-all.sh" sample1 male --model_type WES --capture_bed targets.bed
grep -qF "Exome mode: --exome, calling the regions of ${G}/sample1/nextflow/targets.bed" "${G}/sample1/logs/03c-strelka2-germline.log" 2>/dev/null \
  || fail "run-all.sh did not resolve relative --capture_bed against ${G}/sample1/nextflow: $(cat "${G}/sample1/logs/03c-strelka2-germline.log" 2>&1)"
got=$(gzip -dc "${SD}/capture.bed.gz")
want=$(printf "chr1\t1000\t2000")
[ "$got" = "$want" ] || fail "relative --capture_bed regions are '${got}', want '${want}'"
echo "PASS: Strelka2 calls an exome in its exome mode on the capture regions, and never reuses a run of the other mode or other regions"
