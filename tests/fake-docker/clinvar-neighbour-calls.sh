#!/usr/bin/env bash
# Step 06's tag pass reads the sample's split calls, in both mirrors, so a
# lone P/LP hit with a called neighbour at most 10 bases away (PGP_NEIGHBOUR)
# is marked in the standalone and the Nextflow screen alike:
#   - scripts/06-clinvar-screen.sh runs og clinvar join-adjacent --mode tag
#     with --calls on its split, left-aligned PASS copy (<sample>_pass.vcf.gz),
#     the file the combined alleles are built from;
#   - modules/local/clinvar_screen/main.nf passes its own ${meta.id}_pass.vcf.gz.
# Both also hand it GENCODE's gene lines (--genes), so a neighbour outside the
# hit's gene is left out: step 06 from data_file gencode_genes when setup.sh
# installed it (a NOTICE when not), Nextflow from --hla_genes through
# main.nf -> PGX -> CLINVAR_SCREEN ([] when unset, a NOTICE in the task).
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
  *"view -h "*|*"view --no-version -h "*) printf '##fileformat=VCFv4.2\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  *"query -f '%CHROM"*) printf 'chr1\n' ;;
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
# No gene annotation installed: no --genes, and the step says so.
! grep -qF -- '--genes' <<<"$TAG" || fail "step 06 passes --genes with no gene annotation: ${TAG}"
grep -qF 'NOTICE: GENCODE'"'"'s gene annotation is not installed' "${CASE_WORK}/step06.out" \
  || fail "step 06 does not say the neighbours go unchecked against the gene"

# With GENCODE's gene lines installed, the tag pass reads them.
GC=$(sed -n 's/^GENCODE_RELEASE="\(.*\)"$/\1/p' "${REPO_ROOT}/versions.env")
[ -n "$GC" ] || fail "no GENCODE_RELEASE in versions.env"
gene_gtf="${GENOME_DIR}/reference/gencode.v${GC}.basic.genes.gtf"
printf 'chr1\tHAVANA\tgene\t1\t100\t.\t+\t.\tgene_id "G"; gene_name "G";\n' \
  > "${gene_gtf}"
: > "$FAKE_DOCKER_LOG"
run_expect 0 step06-genes "${SCRIPTS}/06-clinvar-screen.sh" sample1
TAG=$(awk '/^run / && /og clinvar join-adjacent --mode tag /' "$FAKE_DOCKER_LOG")
grep -qE -- "--calls [^ ]*sample1_pass\\.vcf\\.gz[^ ]* --genes [^ ]*/genome/reference/gencode\\.v${GC}\\.basic\\.genes\\.gtf[^ ]* " <<<"$TAG" \
  || fail "step 06's tag pass does not read GENCODE's gene lines (--genes): ${TAG}"
! grep -q 'NOTICE: GENCODE' "${CASE_WORK}/step06-genes.out" || fail "step 06 warns with the gene lines installed"

MOD="${REPO_ROOT}/modules/local/clinvar_screen/main.nf"
# shellcheck disable=SC2016  # the module's own text
grep -qF -- 'og clinvar join-adjacent --mode tag --calls ${meta.id}_pass.vcf.gz ${genes_arg} hits_untagged.vcf' "$MOD" \
  || fail "the ClinVar screen module's tag pass does not read its split PASS calls and gene lines"
# shellcheck disable=SC2016  # the module's own text
for want in "tuple val(genes_id), path(genes, stageAs: 'gencode_genes.gtf')" \
  "def genes_arg = genes ? '--genes gencode_genes.gtf' : ''" \
  'def genes_notice = genes ? '"''"' : '"'"'echo "NOTICE: no GENCODE gene annotation (--hla_genes)'; do
  grep -qF -- "$want" "$MOD" || fail "the ClinVar screen module lacks: ${want}"
done
# The channel reaches the module: main.nf hands PGX ch_hla_genes last, and
# PGX hands its last take (ch_genes_gtf) to CLINVAR_SCREEN last, with its digest.
PGX_NF="${REPO_ROOT}/workflows/pgx.nf"
awk '/^    take:/ { f = 1; next } /^    main:/ { f = 0 } f && NF && $1 !~ /^\/\// { last = $1 } END { exit last != "ch_genes_gtf" }' "$PGX_NF" \
  || fail "PGX's last take is not ch_genes_gtf"
awk '/CLINVAR_SCREEN\(/,/^        \)/' "$PGX_NF" | grep -vE '^ *\)$' | tail -1 | grep -E '^ *ch_genes_gtf\.map \{ .*content_id\(f\)' >/dev/null \
  || fail "PGX does not hand ch_genes_gtf to CLINVAR_SCREEN"
awk '/^    PGX\(/,/^    \)/' "${REPO_ROOT}/main.nf" | grep -vE '^ *(PGX\(|\))' | tail -1 | grep -E '^ *ch_hla_genes$' >/dev/null \
  || fail "main.nf does not hand ch_hla_genes to PGX last"
echo "both mirrors hand the tag pass the split PASS calls and GENCODE's gene lines: PASS"

# The launcher must select GENCODE even without HLA or archaic analysis.
# shellcheck source=../../scripts/lib/common.sh
hla=$(. "${REPO_ROOT}/scripts/lib/common.sh"; data_file hla_dat || true)
mkdir -p "$(dirname "$hla")"
echo fixture > "$hla"
use_output_hook
export SKIP_VALIDATION=true
for tools in clinvar clinvar,hla_typing; do
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 launch env TOOLS="$tools" "${SCRIPTS}/run-all.sh" sample1 male
  awk -v gene="$gene_gtf" '
    /^nextflow ::/ && /--clinvar / {
      for (i=1; i<NF; ++i) if ($i=="--hla_genes") {count++; if ($(i+1)==gene) good++}
    }
    END {exit !(count==1 && good==1)}' "$FAKE_DOCKER_LOG" || fail "expected one installed gene annotation for $tools"
done
