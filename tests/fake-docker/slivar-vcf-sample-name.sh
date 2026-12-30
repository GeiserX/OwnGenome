#!/usr/bin/env bash
# Step 31 fake-docker checks:
#   - the PED slivar reads names the VCF's sample;
#   - the closing summary's ClinVar lines follow the ClinVar tier;
#   - og comphet codons runs without --calls and stages .part outputs;
#   - a no-BAM run prints the future-tense notice and does not claim replacement
#     when it fails;
#   - failure before publication leaves prior outputs and the codon table intact;
#   - an interrupted publication leaving .prev followed by a failed retry keeps
#     .prev untouched; a subsequent successful BAM run publishes and removes .prev.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

EXPECTED_CASES=9
RAN_CASES=0
case_done() { RAN_CASES=$((RAN_CASES + 1)); }

export GENOME_DIR="${CASE_WORK}/genome"
G="${GENOME_DIR}/folder1"
seed_reference "$GENOME_DIR"
mkdir -p "${G}/vep" "${G}/clinvar"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${G}/vep/folder1_vep.vcf.gz"
: > "${G}/vep/folder1_vep.vcf.gz.tbi"
use_output_hook

cat > "${CASE_WORK}/slivar-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
case " $* " in
  *" slivar compound-hets "*)
    ped="${GENOME_DIR:?}/folder1/slivar/folder1.ped"
    if [ "$(cut -f2 "$ped")" != "vcf name" ]; then echo "no samples of the PED are in the VCF (fake)" >&2; exit 1; fi
    exit 0 ;;
  *" +split-vep -l "*)
    printf '0\tAllele\n1\tConsequence\n2\tIMPACT\n3\tSYMBOL\n4\tMAX_AF\n'
    if [ "${WITH_CLIN_SIG:-}" = 1 ]; then printf '5\tCLIN_SIG\n'; fi
    exit 0 ;;
  *"/og comphet phase "*)
    out="${GENOME_DIR:?}/folder1/slivar/folder1_compound_het"
    printf 'GENE\n' | tee "${out}_pairs.tsv.part" > "${out}s.tsv.part"
    exit 0 ;;
  *"/og comphet codons "*)
    printf '%s\n' "$*" > "${CASE_WORK:?}/codon-args"
    if [ "${FAIL_ON_CODON:-}" = 1 ]; then
      echo "simulated og comphet codons failure" >&2
      exit 2
    fi
    printf '%s\n' "${CODON_BODY:-new-codons}" > "${GENOME_DIR:?}/folder1/slivar/folder1_same_codon.tsv.part"
    exit 0 ;;
  *" query -l "*) echo "vcf name"; exit 0 ;;
  *"bcftools concat"*"_prioritized.part.vcf.gz"*)
    if [ "${FAIL_ON_PRIORITIZED:-}" = 1 ]; then
      exit 1
    fi
    printf 'staged-prioritized\n' > "${GENOME_DIR:?}/folder1/slivar/folder1_prioritized.part.vcf.gz"
    printf 'staged-tbi\n' > "${GENOME_DIR:?}/folder1/slivar/folder1_prioritized.part.vcf.gz.tbi"
    exit 0 ;;
  *"bcftools view -Oz -o /genome/folder1/slivar/folder1_compound_hets.part.vcf.gz"*)
    printf 'staged-comphet-vcf\n' > "${GENOME_DIR:?}/folder1/slivar/folder1_compound_hets.part.vcf.gz"
    exit 0 ;;
  *_clinvar_targets.tsv*) printf '##fileformat=VCFv4.2\nchr1\t100\t.\tA\tG\t.\tPASS\t.\n'; exit 0 ;;
esac
exec "${CASE_WORK:?}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/slivar-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/slivar-hook"
hits="${G}/clinvar/folder1_clinvar_hits.vcf"

# Case 1: Step 6 found a hit, and VEP wrote no CLIN_SIG: count and file are both shown.
printf '##fileformat=VCFv4.2\nchr1\t100\t.\tA\tG\t.\tPASS\t.\n' > "$hits"
run_expect 0 hit "${SCRIPTS}/31-slivar.sh" folder1
[ "$(cat "${G}/slivar/folder1.ped")" = "$(printf 'vcf name\tvcf name\t0\t0\t0\t-9')" ] || fail "the PED does not name the VCF's sample"
output_has hit '^    clinvar_pathogenic: '
output_has hit 'folder1_clinvar_path\.vcf\.gz .*ClinVar P/LP'
case_done

# Case 2: Step 6 found none, and VEP wrote CLIN_SIG: the count, and no file line.
printf '##fileformat=VCFv4.2\n' > "$hits"
export WITH_CLIN_SIG=1
run_expect 0 nohit "${SCRIPTS}/31-slivar.sh" folder1
output_has nohit '^    clinvar_pathogenic: +0$'
[ ! -e "${G}/slivar/folder1_clinvar_path.vcf.gz" ] || fail "a ClinVar tier file is there without a hit"
output_lacks nohit 'folder1_clinvar_path\.vcf\.gz'
case_done

# Case 3: No ClinVar source at all: neither line.
rm -f "$hits"
unset WITH_CLIN_SIG
run_expect 0 nosource "${SCRIPTS}/31-slivar.sh" folder1
output_lacks nosource '^    clinvar_pathogenic: '
output_lacks nosource 'folder1_clinvar_path\.vcf\.gz'
case_done

# Case 4: Even if a raw call VCF exists, --calls is NOT passed, and .part output is staged.
mkdir -p "${G}/vcf"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${G}/vcf/folder1.vcf.gz"
: > "${CASE_WORK}/codon-args"
CODON_BODY="no-bam-table" run_expect 0 nobam "${SCRIPTS}/31-slivar.sh" folder1
! grep -Fq -- '--calls' "${CASE_WORK}/codon-args" \
  || fail "step 31 still passed --calls to og comphet codons: $(cat "${CASE_WORK}/codon-args")"
grep -Fq -- '--out folder1_same_codon.tsv.part' "${CASE_WORK}/codon-args" \
  || fail "step 31 did not stage folder1_same_codon.tsv.part: $(cat "${CASE_WORK}/codon-args")"
output_has nobam 'will contain no read counts and will replace any earlier codon table when published\.'
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "no-bam-table" ] || fail "staged codon table was not published"
[ ! -e "${G}/slivar/folder1_same_codon.tsv.part" ] || fail "stray .part left after publish"
[ ! -e "${G}/slivar/folder1_same_codon.tsv.prev" ] || fail "stray .prev left after publish"
case_done

# Case 5: Failure before publication (tier merge fails) leaves prior codon table,
# prioritized VCF, compound-het pairs, and summary TSV intact.
printf 'good-bam-codons\n' > "${G}/slivar/folder1_same_codon.tsv"
printf 'good-prioritized\n' > "${G}/slivar/folder1_prioritized.vcf.gz"
printf 'good-pairs\n' > "${G}/slivar/folder1_compound_het_pairs.tsv"
printf 'good-summary\n' > "${G}/slivar/folder1_slivar_summary.tsv"
FAIL_ON_PRIORITIZED=1 run_rc failmerge "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "failed prioritized merge exited 0"
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "good-bam-codons" ] || fail "prior codon table lost on failed merge"
[ "$(cat "${G}/slivar/folder1_prioritized.vcf.gz")" = "good-prioritized" ] || fail "prior prioritized VCF lost on failed merge"
[ "$(cat "${G}/slivar/folder1_compound_het_pairs.tsv")" = "good-pairs" ] || fail "prior pairs table lost on failed merge"
[ "$(cat "${G}/slivar/folder1_slivar_summary.tsv")" = "good-summary" ] || fail "prior summary TSV lost on failed merge"
[ ! -e "${G}/slivar/folder1_prioritized.part.vcf.gz" ] || fail "stray prioritized .part left on failure"
case_done

# Case 6: Failed no-BAM og comphet codons does not claim a table was replaced and preserves prior table.
FAIL_ON_CODON=1 run_rc failcodon "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "failed og comphet codons exited 0"
output_has failcodon 'will contain no read counts and will replace any earlier codon table when published\.'
output_lacks failcodon 'were cleared'
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "good-bam-codons" ] || fail "prior codon table lost on codon failure"
[ ! -e "${G}/slivar/folder1_same_codon.tsv.part" ] || fail "stray codon .part left on failure"
case_done

# Case 7: Interruption between renames (.prev holds good BAM table, final table absent)
# followed by a failed retry MUST NOT overwrite or delete .prev.
mv "${G}/slivar/folder1_same_codon.tsv" "${G}/slivar/folder1_same_codon.tsv.prev"
FAIL_ON_PRIORITIZED=1 run_rc failedretry "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "failed retry exited 0"
[ ! -e "${G}/slivar/folder1_same_codon.tsv" ] || fail "final codon table should remain absent after failed retry"
[ "$(cat "${G}/slivar/folder1_same_codon.tsv.prev")" = "good-bam-codons" ] || fail ".prev recovery copy was lost or modified by failed retry"
case_done

# Case 8: Subsequent successful run with a BAM publishes the new table, prints no no-BAM notice,
# and deletes .prev only after the new table is in place.
mkdir -p "${G}/aligned"
: > "${G}/aligned/folder1_sorted.bam"
: > "${G}/aligned/folder1_sorted.bam.bai"
CODON_BODY="restored-bam-codons" run_expect 0 bamrestore "${SCRIPTS}/31-slivar.sh" folder1
output_lacks bamrestore 'will contain no read counts'
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "restored-bam-codons" ] || fail "BAM rerun did not publish restored codon table"
[ ! -e "${G}/slivar/folder1_same_codon.tsv.prev" ] || fail ".prev recovery copy was not cleaned after successful publish"
case_done

# Case 9: Both final codon table AND .prev exist (simulated crash right before removing .prev),
# and the next publish fails mid-swap (blocked prioritized rename): final codon table MUST be
# moved out of reader view without clobbering .prev; once unblocked, a clean publish removes
# both .prev and .replaced.
printf 'stale-final-codons\n' > "${G}/slivar/folder1_same_codon.tsv"
printf 'good-recovery-codons\n' > "${G}/slivar/folder1_same_codon.tsv.prev"
rm -f "${G}/slivar/folder1_prioritized.vcf.gz"
mkdir -p "${G}/slivar/folder1_prioritized.vcf.gz/folder1_prioritized.part.vcf.gz/blocker"
CODON_BODY="blocked-codons" run_rc bothprev "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "publish with blocked prioritized target exited 0"
[ ! -e "${G}/slivar/folder1_same_codon.tsv" ] || fail "final codon table stayed in reader view when .prev existed"
[ "$(cat "${G}/slivar/folder1_same_codon.tsv.prev")" = "good-recovery-codons" ] || fail ".prev recovery copy was clobbered"
[ "$(cat "${G}/slivar/folder1_same_codon.tsv.replaced")" = "stale-final-codons" ] || fail "final codon table was not moved to .replaced"
rm -rf "${G}/slivar/folder1_prioritized.vcf.gz"
CODON_BODY="clean-final-codons" run_expect 0 bothprev_clean "${SCRIPTS}/31-slivar.sh" folder1
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "clean-final-codons" ] || fail "clean publish after .prev+.replaced did not write final table"
[ ! -e "${G}/slivar/folder1_same_codon.tsv.prev" ] || fail ".prev left behind after clean publish"
[ ! -e "${G}/slivar/folder1_same_codon.tsv.replaced" ] || fail ".replaced left behind after clean publish"
case_done

echo "slivar-vcf-sample-name: expected ${EXPECTED_CASES} cases, ran ${RAN_CASES}"
[ "$RAN_CASES" -eq "$EXPECTED_CASES" ] || fail "ran ${RAN_CASES} cases, expected ${EXPECTED_CASES}"
echo "slivar-vcf-sample-name: PASS"
