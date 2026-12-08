#!/usr/bin/env bash
# Step 06's tag pass reads the sample's split calls, in both mirrors, so a
# lone P/LP hit with a called neighbour at most 10 bases away (PGP_NEIGHBOUR)
# is marked in the standalone and the Nextflow screen alike:
#   - scripts/06-clinvar-screen.sh runs og clinvar join-adjacent --mode tag
#     with --calls on its split, left-aligned PASS copy (<sample>_pass.vcf.gz),
#     the file the combined alleles are built from;
#   - modules/local/clinvar_screen/main.nf passes its own ${meta.id}_pass.vcf.gz.
# What the tag writes is checked in cargo test (og-clinvar tests/neighbour_tag.rs).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook

# The answers step 06 reads from bcftools, and the two cDNA tables og writes,
# so the step runs to its summary.
cat > "${CASE_WORK}/hook-step06" <<'HOOK'
#!/usr/bin/env bash
"${CASE_WORK:?}/hook-outputs" "$@" || exit $?
shift
out="${CASE_WORK}/genome/sample1/clinvar"
case "$*" in
  *"index -s "*) printf 'chr1\t248956422\t3\n' ;;
  *"index -n "*) echo 3 ;;
  *"view -H -f PASS "*) echo 1 ;;
  *"view -h "*) printf '##fileformat=VCFv4.2\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  *"--multi-overlaps"*)
    printf 'Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:\t4/0/0/0/0/0/0\n' >&2 ;;
  *"cdna check "*) : > "${out}/sample1_clinvar_cdna_check.tsv.part" ;;
  *"cdna scan "*) : > "${out}/sample1_clinvar_cdna_scan.tsv.part" ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/hook-step06"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-step06"

: > "$FAKE_DOCKER_LOG"
run_expect 0 step06 "${SCRIPTS}/06-clinvar-screen.sh" sample1
TAG=$(awk '/^run / && /og clinvar join-adjacent --mode tag /' "$FAKE_DOCKER_LOG")
[ -n "$TAG" ] || fail "step 06 runs no og clinvar join-adjacent --mode tag"
grep -qE -- 'og clinvar join-adjacent --mode tag --calls [^ ]*/genome/sample1/clinvar/sample1_pass\.vcf\.gz[^ ]* ' <<<"$TAG" \
  || fail "step 06's tag pass does not read the split PASS calls (--calls .../sample1_pass.vcf.gz): ${TAG}"

MOD="${REPO_ROOT}/modules/local/clinvar_screen/main.nf"
# shellcheck disable=SC2016  # the module's own text
grep -qF -- 'og clinvar join-adjacent --mode tag --calls ${meta.id}_pass.vcf.gz hits_untagged.vcf' "$MOD" \
  || fail "the ClinVar screen module's tag pass does not read its split PASS calls (--calls \${meta.id}_pass.vcf.gz)"
echo "both mirrors hand the tag pass the split PASS calls: PASS"
