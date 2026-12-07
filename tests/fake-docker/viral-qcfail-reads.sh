#!/usr/bin/env bash
# Step 47 (viral DNA in the unmapped reads) turns the unmapped reads and the
# reads on chrEBV into FASTQ for minimap2. FASTQ has no SAM flag, so a read
# the sequencer marked QC-failed (flag 0x200) would come back from the
# realignment as an ordinary read and count as viral evidence, while the human
# depth (samtools coverage --ff ...,QCFAIL) leaves it out. Both paths (the bash
# step and the Nextflow VIRAL_READS) must drop QC-failed reads when they
# extract: samtools view -f 4 -F 0x200 for the unmapped reads, and
# -F 0x204 for the mapped reads on chrEBV.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
VREF="${G}/reference/viral-${VIRAL_REF_VERSION}/viral_genomes.fa"
mkdir -p "$(dirname "$VREF")"
printf '>NC_000898.1 synthetic\nACGT\n' > "$VREF"

# Only the extraction command matters here: the hook stops the step at its
# first samtools call, after the fake docker has logged it.
cat > "${CASE_WORK}/hook-viral" <<'HOOK'
#!/usr/bin/env bash
case " $* " in *"_unmapped.fq"*) exit 3 ;; esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-viral"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-viral"

UNMAPPED='samtools view -@ [^ ]+ -u -f 4 -F 0x200 [^ ]+ \| samtools fastq - > [^ ]+_unmapped\.fq'
EBV='samtools view -@ [^ ]+ -u -F 0x204 [^ ]+ chrEBV \| samtools fastq - >> [^ ]+_unmapped\.fq'

: > "$FAKE_DOCKER_LOG"
run_rc viral-extract "${SCRIPTS}/47-viral.sh" sample1
docker_log_has "^run image=[^ ]*samtools.*${UNMAPPED}" \
  "step 47 takes QC-failed unmapped reads into the viral realignment"
docker_log_has "^run image=[^ ]*samtools.*${EBV}" \
  "step 47 takes QC-failed chrEBV reads into the viral realignment"

MOD="${REPO_ROOT}/modules/local/viral/main.nf"
BLOCK=$(awk '/^process VIRAL_READS/ { p = 1 } p && /^}/ { exit } p' "$MOD")
[ -n "$BLOCK" ] || fail "no VIRAL_READS process in ${MOD}"
grep -qE "${UNMAPPED}" <<<"$BLOCK" \
  || fail "VIRAL_READS takes QC-failed unmapped reads, unlike step 47"
grep -qE "${EBV}" <<<"$BLOCK" \
  || fail "VIRAL_READS takes QC-failed chrEBV reads, unlike step 47"
echo "Step 47 and VIRAL_READS leave QC-failed reads out of the viral realignment."
