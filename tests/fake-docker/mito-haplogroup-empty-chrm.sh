#!/usr/bin/env bash
# Step 12: chrM calls with no record (a long-read Clair3 VCF, which has no
# chrM calls, or a chrM with no reads) leave the haplogroup not assessed:
# no haplogrep3 run, no <sample>_haplogroup.txt (an earlier one is removed)
# and no mtDNA FASTA, since an empty list cannot tell a match to the
# reference chrM from a chrM that was never called. The same VCF with one
# chrM record is classified.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "$*" in
  *"bcftools view -r chrM"*)
    # The chrM records of the step 03 VCF ($2 after the _): FAKE_CHRM_RECORDS of them.
    while [ "$1" != _ ]; do shift; done
    {
      printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
      if [ "${FAKE_CHRM_RECORDS:-0}" -gt 0 ]; then printf 'chrM\t73\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n'; fi
    } | gzip -c > "$(host_path "$3")"
    exit 0 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

HG="${G}/sample1/mito/sample1_haplogroup.txt"
mkdir -p "${G}/sample1/mito"
printf 'SampleID\tHaplogroup\nsample1\tH2a2a1\n' > "$HG"   # from an earlier run

: > "$FAKE_DOCKER_LOG"
run_expect 0 empty-chrm env FAKE_CHRM_RECORDS=0 "${SCRIPTS}/12-mito-haplogroup.sh" sample1
output_has empty-chrm 'Haplogroup: not assessed'
if grep -q 'haplogrep3 classify' "$FAKE_DOCKER_LOG"; then
  fail "step 12 classified chrM calls that hold no record"
fi
[ ! -e "$HG" ] || fail "step 12 left a haplogroup for chrM calls that hold no record"
[ ! -e "${G}/sample1/mito/sample1_chrM.fasta" ] || fail "step 12 wrote the reference chrM as the sample's mtDNA sequence"

: > "$FAKE_DOCKER_LOG"
run_expect 0 one-record env FAKE_CHRM_RECORDS=1 "${SCRIPTS}/12-mito-haplogroup.sh" sample1
output_lacks one-record 'not assessed'
docker_log_has 'haplogrep3 classify' "step 12 did not classify chrM calls with a record"
