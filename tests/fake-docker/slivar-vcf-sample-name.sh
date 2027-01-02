#!/usr/bin/env bash
# Step 31 fake-docker checks:
#   - the PED slivar reads names the VCF's sample;
#   - the closing summary's ClinVar lines follow the ClinVar tier;
#   - og comphet codons runs without --calls and stages .part outputs;
#   - a no-BAM run prints the future-tense notice and does not claim replacement
#     when it fails;
#   - failure before publication leaves prior outputs intact;
#   - an interrupted publication leaving <sample>_slivar.prev followed by a
#     failed retry keeps the recovery directory untouched; a subsequent clean
#     publish removes empty recovery directories;
#   - failing the first rename withdraws both summary and codon table before
#     any rename without clobbering an existing recovery directory;
#   - interrupting between the VCF renames and the pairs rename leaves no old
#     and new outputs side by side and og report render collects slivar as
#     missing (never ok with old trans pairs beside a new 0-variant VCF);
#   - two consecutive failures at the last rename followed by another attempt
#     never overwrite any recovery copy;
#   - cleanup removes only known step-31 files from exact .prev/.prev.<digits>
#     directories and never deletes saved copies, regular files, or extra files;
#   - an empty directory at a final output path is refused before anything is
#     moved and names the path;
#   - a failure while setting files aside prints the recovery directory and
#     keeps the original exit status.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

EXPECTED_CASES=14
RAN_CASES=0
case_done() { RAN_CASES=$((RAN_CASES + 1)); }

export GENOME_DIR="${CASE_WORK}/genome"
G="${GENOME_DIR}/folder1"
seed_reference "$GENOME_DIR"
mkdir -p "${G}/vep" "${G}/clinvar"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${G}/vep/folder1_vep.vcf.gz"
: > "${G}/vep/folder1_vep.vcf.gz.tbi"
use_output_hook

REAL_MV=$(command -v mv)
mkdir -p "${CASE_WORK}/failmv"
cat > "${CASE_WORK}/failmv/mv" <<MV
#!/usr/bin/env bash
if [ -n "\${FAIL_MV_TARGET:-}" ]; then
  for last in "\$@"; do :; done
  if [ "\$last" = "\$FAIL_MV_TARGET" ] && { [ -z "\${FAIL_MV_SRC:-}" ] || [ "\$1" = "\$FAIL_MV_SRC" ]; }; then
    echo "mv: simulated failure on \${last}" >&2
    exit "\${FAIL_MV_RC:-1}"
  fi
fi
exec "${REAL_MV}" "\$@"
MV
chmod +x "${CASE_WORK}/failmv/mv"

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
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfolder1\n' \
      | gzip -c > "${GENOME_DIR:?}/folder1/slivar/folder1_prioritized.part.vcf.gz"
    printf 'staged-tbi\n' > "${GENOME_DIR:?}/folder1/slivar/folder1_prioritized.part.vcf.gz.tbi"
    exit 0 ;;
  *"bcftools view -Oz -o /genome/folder1/slivar/folder1_compound_hets.part.vcf.gz"*)
    printf 'staged-comphet-vcf\n' > "${GENOME_DIR:?}/folder1/slivar/folder1_compound_hets.part.vcf.gz"
    exit 0 ;;
  *"_variants_raw.tsv"*)
    if [ -n "${SUMMARY_ROW:-}" ]; then
      printf '%s\n' "$SUMMARY_ROW" > "${GENOME_DIR:?}/folder1/slivar/folder1_variants_raw.tsv"
    else
      : > "${GENOME_DIR:?}/folder1/slivar/folder1_variants_raw.tsv"
    fi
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
[ ! -e "${G}/slivar/folder1_slivar.prev" ] || fail "stray recovery dir left after publish"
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

# Case 7: Interruption between renames (recovery dir holds prior outputs, final
# files absent) followed by a failed retry MUST NOT overwrite or delete recovery.
mkdir -p "${G}/slivar/folder1_slivar.prev"
mv "${G}/slivar/folder1_same_codon.tsv" "${G}/slivar/folder1_slivar.prev/"
mv "${G}/slivar/folder1_slivar_summary.tsv" "${G}/slivar/folder1_slivar.prev/"
FAIL_ON_PRIORITIZED=1 run_rc failedretry "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "failed retry exited 0"
[ ! -e "${G}/slivar/folder1_same_codon.tsv" ] || fail "final codon table should remain absent after failed retry"
[ ! -e "${G}/slivar/folder1_slivar_summary.tsv" ] || fail "final summary should remain absent after failed retry"
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_same_codon.tsv")" = "good-bam-codons" ] || fail "recovery codon copy was lost or modified by failed retry"
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv")" = "good-summary" ] || fail "recovery summary copy was lost or modified by failed retry"
case_done

# Case 8: Subsequent successful run with a BAM publishes the new outputs, prints
# no no-BAM notice, and removes the recovery directory only after publish.
mkdir -p "${G}/aligned"
: > "${G}/aligned/folder1_sorted.bam"
: > "${G}/aligned/folder1_sorted.bam.bai"
CODON_BODY="restored-bam-codons" run_expect 0 bamrestore "${SCRIPTS}/31-slivar.sh" folder1
output_lacks bamrestore 'will contain no read counts'
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "restored-bam-codons" ] || fail "BAM rerun did not publish restored codon table"
[ ! -e "${G}/slivar/folder1_slivar.prev" ] || fail "recovery dir was not cleaned after successful publish"
case_done

# Case 9: Both final outputs AND .prev exist, and the next publish fails at the
# first output rename (folder1_prioritized.vcf.gz.tbi): both final codon table
# and final summary MUST be moved out of reader view into .prev.1 without
# clobbering .prev; once unblocked, a clean publish removes both recovery dirs.
mkdir -p "${G}/slivar/folder1_slivar.prev"
printf 'good-recovery-codons\n' > "${G}/slivar/folder1_slivar.prev/folder1_same_codon.tsv"
printf 'good-recovery-summary\n' > "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv"
printf 'stale-final-codons\n' > "${G}/slivar/folder1_same_codon.tsv"
printf 'stale-final-summary\n' > "${G}/slivar/folder1_slivar_summary.tsv"
PATH="${CASE_WORK}/failmv:${PATH}" FAIL_MV_TARGET="${G}/slivar/folder1_prioritized.vcf.gz.tbi" \
  CODON_BODY="blocked-codons" run_rc bothprev "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "publish with failed first rename exited 0"
[ ! -e "${G}/slivar/folder1_same_codon.tsv" ] || fail "final codon table stayed in reader view when first rename failed"
[ ! -e "${G}/slivar/folder1_slivar_summary.tsv" ] || fail "final summary stayed in reader view when first rename failed"
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_same_codon.tsv")" = "good-recovery-codons" ] || fail ".prev codon recovery copy was clobbered"
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv")" = "good-recovery-summary" ] || fail ".prev summary recovery copy was clobbered"
[ "$(cat "${G}/slivar/folder1_slivar.prev.1/folder1_same_codon.tsv")" = "stale-final-codons" ] || fail "final codon table was not moved to .prev.1"
[ "$(cat "${G}/slivar/folder1_slivar.prev.1/folder1_slivar_summary.tsv")" = "stale-final-summary" ] || fail "final summary was not moved to .prev.1"
CODON_BODY="clean-final-codons" run_expect 0 bothprev_clean "${SCRIPTS}/31-slivar.sh" folder1
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "clean-final-codons" ] || fail "clean publish after .prev+.prev.1 did not write final table"
[ ! -e "${G}/slivar/folder1_slivar.prev" ] || fail ".prev left behind after clean publish"
[ ! -e "${G}/slivar/folder1_slivar.prev.1" ] || fail ".prev.1 left behind after clean publish"
case_done

# Case 10: Interruption between the VCF renames and the pairs rename
# (folder1_compound_hets.vcf.gz fails): every old output is withdrawn first, so
# og report render collects slivar as missing rather than mixing a new
# 0-variant prioritized VCF with an old trans pair.
printf 'CHROM\tPOS\tREF\tALT\tIMPACT\tSYMBOL\tConsequence\tExisting_variation\tGT\tMAX_AF\tgnomADe_AF\tgnomADg_AF\tFREQ_TIER\tTRANSCRIPT\tMANE_Consequence\nchr13\t32316450\tC\tT\tHIGH\tBRCA2\tstop_gained\t.\t0/1\t0.0001\t.\t.\trare\tMANE\tstop_gained\n' \
  > "${G}/slivar/folder1_slivar_summary.tsv"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfolder1\nchr13\t32316450\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n' \
  | gzip -c > "${G}/slivar/folder1_prioritized.vcf.gz"
printf 'GENE\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tDISTANCE\tPHASE\tCIS_READS\tTRANS_READS\tPHASE_NOTE\tPGP_READ_PHASE_V2\nBRCA2\tchr13\t32316450\tC\tT\t32316500\tG\tA\t50\ttrans\t0\t12\t.\tfolder1\n' \
  > "${G}/slivar/folder1_compound_het_pairs.tsv"
printf 'old-codons\n' > "${G}/slivar/folder1_same_codon.tsv"
PATH="${CASE_WORK}/failmv:${PATH}" FAIL_MV_TARGET="${G}/slivar/folder1_compound_hets.vcf.gz" \
  CODON_BODY="midfail-codons" run_rc midpublish "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "mid-publish failed compound_hets VCF rename exited 0"
[ ! -e "${G}/slivar/folder1_slivar_summary.tsv" ] || fail "old summary stayed in reader view after mid-publish failure"
[ ! -e "${G}/slivar/folder1_prioritized.vcf.gz" ] || fail "prioritized VCF exposed before companion tables were published"
[ ! -e "${G}/slivar/folder1_compound_het_pairs.tsv" ] || fail "old pairs stayed in reader view after mid-publish failure"
[ ! -e "${G}/slivar/folder1_same_codon.tsv" ] || fail "old codon table stayed in reader view after mid-publish failure"
[ -f "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv" ] || fail "old summary missing from .prev"
[ -f "${G}/slivar/folder1_slivar.prev/folder1_compound_het_pairs.tsv" ] || fail "old pairs missing from .prev"
"${OG:-${REPO_ROOT}/bin/og}" report render --assets "${REPO_ROOT}/assets" --sample folder1 --sample-dir "$G" \
  --json "${CASE_WORK}/mid.json" -o "${CASE_WORK}/mid.txt" > /dev/null \
  || fail "og report render failed after mid-publish interruption"
slivar_state=$(awk '
  /"slivar": \{/ { in_s = 1; next }
  in_s && /"state":/ { sub(/.*"state": *"/, ""); sub(/".*/, ""); print; exit }
' "${CASE_WORK}/mid.json")
[ "$slivar_state" = "missing" ] || fail "expected slivar state=missing after mid-publish interruption, got: ${slivar_state}"
! grep -Fq 'BRCA2' "${CASE_WORK}/mid.txt" || fail "collected report mixed old BRCA2 trans pair into interrupted publish"
CODON_BODY="after-mid-codons" run_expect 0 midpublish_clean "${SCRIPTS}/31-slivar.sh" folder1
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "after-mid-codons" ] || fail "clean publish after mid-publish interruption did not write codon table"
[ ! -e "${G}/slivar/folder1_slivar.prev" ] || fail ".prev left behind after mid-publish recovery"
case_done

# Case 11: Two consecutive failures at the last rename (folder1_prioritized.vcf.gz)
# followed by a third attempt MUST never overwrite any recovery copy; sets A, B,
# and C all survive until a clean publish removes all recovery dirs.
printf 'summary-A\n' > "${G}/slivar/folder1_slivar_summary.tsv"
printf 'codons-A\n' > "${G}/slivar/folder1_same_codon.tsv"
PATH="${CASE_WORK}/failmv:${PATH}" FAIL_MV_TARGET="${G}/slivar/folder1_prioritized.vcf.gz" \
  SUMMARY_ROW="$(printf 'chr1\t10\tA\tG\tHIGH\tGENE_B\tstop_gained\t.\t0/1\t0.001\t.\t.\trare\tMANE\tstop_gained')" \
  CODON_BODY="codons-B" run_rc lastfail1 "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "first failure at last rename exited 0"
PATH="${CASE_WORK}/failmv:${PATH}" FAIL_MV_TARGET="${G}/slivar/folder1_prioritized.vcf.gz" \
  SUMMARY_ROW="$(printf 'chr1\t10\tA\tG\tHIGH\tGENE_C\tstop_gained\t.\t0/1\t0.001\t.\t.\trare\tMANE\tstop_gained')" \
  CODON_BODY="codons-C" run_rc lastfail2 "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "second failure at last rename exited 0"
PATH="${CASE_WORK}/failmv:${PATH}" FAIL_MV_TARGET="${G}/slivar/folder1_prioritized.vcf.gz" \
  SUMMARY_ROW="$(printf 'chr1\t10\tA\tG\tHIGH\tGENE_D\tstop_gained\t.\t0/1\t0.001\t.\t.\trare\tMANE\tstop_gained')" \
  CODON_BODY="codons-D" run_rc lastfail3 "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "third failure at last rename exited 0"
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv")" = "summary-A" ] || fail "oldest recovery summary A was lost or overwritten"
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_same_codon.tsv")" = "codons-A" ] || fail "oldest recovery codons A was lost or overwritten"
grep -Fq 'GENE_B' "${G}/slivar/folder1_slivar.prev.1/folder1_slivar_summary.tsv" || fail "recovery summary B in .prev.1 was overwritten"
[ "$(cat "${G}/slivar/folder1_slivar.prev.1/folder1_same_codon.tsv")" = "codons-B" ] || fail "recovery codons B in .prev.1 was overwritten"
grep -Fq 'GENE_C' "${G}/slivar/folder1_slivar.prev.2/folder1_slivar_summary.tsv" || fail "recovery summary C in .prev.2 was missing"
[ "$(cat "${G}/slivar/folder1_slivar.prev.2/folder1_same_codon.tsv")" = "codons-C" ] || fail "recovery codons C in .prev.2 was missing"
grep -Fq 'GENE_D' "${G}/slivar/folder1_slivar_summary.tsv" || fail "latest visible summary D missing after third attempt"
SUMMARY_ROW="$(printf 'chr1\t10\tA\tG\tHIGH\tGENE_FINAL\tstop_gained\t.\t0/1\t0.001\t.\t.\trare\tMANE\tstop_gained')" \
  CODON_BODY="codons-final" run_expect 0 lastfail_clean "${SCRIPTS}/31-slivar.sh" folder1
grep -Fq 'GENE_FINAL' "${G}/slivar/folder1_slivar_summary.tsv" || fail "clean publish did not write final summary"
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "codons-final" ] || fail "clean publish did not write final codon table"
for d in "${G}/slivar/folder1_slivar.prev" "${G}/slivar/folder1_slivar.prev".*; do
  [ ! -e "$d" ] || fail "stray recovery dir left after clean publish: $d"
done
case_done

# Case 12: Cleanup removes only known step-31 files from exact .prev / .prev.<digits>
# directories, leaves saved directories (.prev.1.saved) and regular files (.prev.2)
# untouched, and does not fail when a recovery directory holds extra user files.
mkdir -p "${G}/slivar/folder1_slivar.prev.1.saved" "${G}/slivar/folder1_slivar.prev.3"
printf 'user-saved\n' > "${G}/slivar/folder1_slivar.prev.1.saved/folder1_slivar_summary.tsv"
printf 'not-a-dir\n' > "${G}/slivar/folder1_slivar.prev.2"
printf 'old-summary\n' > "${G}/slivar/folder1_slivar.prev.3/folder1_slivar_summary.tsv"
printf 'keep-me\n' > "${G}/slivar/folder1_slivar.prev.3/user-note.txt"
CODON_BODY="safe-cleanup-codons" run_expect 0 safeclean "${SCRIPTS}/31-slivar.sh" folder1
[ "$(cat "${G}/slivar/folder1_slivar.prev.1.saved/folder1_slivar_summary.tsv")" = "user-saved" ] || fail "cleanup deleted saved directory .prev.1.saved"
[ "$(cat "${G}/slivar/folder1_slivar.prev.2")" = "not-a-dir" ] || fail "cleanup deleted regular file .prev.2"
[ ! -e "${G}/slivar/folder1_slivar.prev.3/folder1_slivar_summary.tsv" ] || fail "cleanup did not remove known step-31 file from .prev.3"
[ "$(cat "${G}/slivar/folder1_slivar.prev.3/user-note.txt")" = "keep-me" ] || fail "cleanup deleted unrelated file in .prev.3"
rm -rf "${G}/slivar/folder1_slivar.prev.1.saved" "${G}/slivar/folder1_slivar.prev.2" "${G}/slivar/folder1_slivar.prev.3"
case_done

# Case 13: An empty directory at any of the seven final paths is refused before
# anything is moved, names the path, leaves the directory empty, and preserves
# prior outputs and existing recovery copies untouched.
mkdir -p "${G}/slivar/folder1_slivar.prev"
printf 'good-recovery-summary\n' > "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv"
printf 'good-summary\n' > "${G}/slivar/folder1_slivar_summary.tsv"
printf 'good-codons\n' > "${G}/slivar/folder1_same_codon.tsv"
rm -f "${G}/slivar/folder1_prioritized.vcf.gz"
mkdir "${G}/slivar/folder1_prioritized.vcf.gz"
run_rc dirpath "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -ne 0 ] || fail "empty directory at final path exited 0"
output_has dirpath 'folder1_prioritized\.vcf\.gz'
[ ! -e "${G}/slivar/folder1_prioritized.vcf.gz/folder1_prioritized.part.vcf.gz" ] || fail "staged file was moved inside directory at final path"
[ "$(cat "${G}/slivar/folder1_slivar_summary.tsv")" = "good-summary" ] || fail "prior summary was moved despite directory at final path"
[ "$(cat "${G}/slivar/folder1_same_codon.tsv")" = "good-codons" ] || fail "prior codon table was moved despite directory at final path"
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv")" = "good-recovery-summary" ] || fail "recovery copy was lost when final path was a directory"
rmdir "${G}/slivar/folder1_prioritized.vcf.gz"
rm -rf "${G}/slivar/folder1_slivar.prev"
case_done

# Case 14: A failure while setting prior files aside prints the recovery
# directory and notes remaining files in the output directory, keeping the
# original exit status.
printf 'prior-summary\n' > "${G}/slivar/folder1_slivar_summary.tsv"
printf 'prior-vcf\n' > "${G}/slivar/folder1_prioritized.vcf.gz"
PATH="${CASE_WORK}/failmv:${PATH}" FAIL_MV_SRC="${G}/slivar/folder1_prioritized.vcf.gz" \
  FAIL_MV_TARGET="${G}/slivar/folder1_slivar.prev/" FAIL_MV_RC=5 \
  run_rc withdrawfail "${SCRIPTS}/31-slivar.sh" folder1
[ "$RC" -eq 5 ] || fail "withdrawal failure exited ${RC}, expected original status 5"
output_has withdrawfail '^ERROR: failed while moving prior outputs into .*folder1_slivar\.prev; .*not yet moved are still in'
[ "$(cat "${G}/slivar/folder1_slivar.prev/folder1_slivar_summary.tsv")" = "prior-summary" ] || fail "already-moved file missing from recovery dir"
[ "$(cat "${G}/slivar/folder1_prioritized.vcf.gz")" = "prior-vcf" ] || fail "unmoved file missing from output dir"
case_done

echo "slivar-vcf-sample-name: expected ${EXPECTED_CASES} cases, ran ${RAN_CASES}"
[ "$RAN_CASES" -eq "$EXPECTED_CASES" ] || fail "ran ${RAN_CASES} cases, expected ${EXPECTED_CASES}"
echo "slivar-vcf-sample-name: PASS"
