#!/usr/bin/env bash
# A tiny local reference, real bcftools and og. Run step 06 and CLINVAR_SCREEN
# with the GTF chosen by run-all.sh. Docker paths are mapped to the host.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export GENOME_DIR=$d OG=${OG:-$root/bin/og} PATH="$d/bin:$PATH" SKIP_VALIDATION=true
export ASSETS=$root/assets
cd "$d"
mkdir -p reference X/vcf clinvar bin
printf '#!/usr/bin/env bash\nexec "%s" "$@"\n' "$OG" >bin/og
chmod +x bin/og
ln -s "$root/bin/filter-ledger" bin/filter-ledger
cat >bin/docker <<'SH'
#!/usr/bin/env bash
set -eu
while (($#)); do
    case $1 in
        -w) cd "${2/\/genome/$GENOME_DIR}"; shift ;;
        bash|sh|bcftools|/pgp-bin/og)
            args=()
            for a in "$@"; do
                a=${a//\/genome/$GENOME_DIR}
                a=${a//\/pgp-assets/$ASSETS}
                a=${a//\/pgp-input-validation.sh/$ASSETS/../scripts/lib/input-validation.sh}
                args+=("${a//\/pgp-bin\/og/$OG}")
            done
            exec "${args[@]}" ;;
    esac
    shift
done
exit 1
SH
chmod +x bin/docker
ref=reference/GRCh38_no_alt_analysis_set.fasta
printf '>chr1\n%0200d\n' 0 | tr '0' 'A' >"$ref"
samtools faidx "$ref"
genes=$d/reference/gencode.v$(sed -n 's/^GENCODE_RELEASE="\(.*\)"/\1/p' "$root/versions.env").basic.genes.gtf
printf 'chr1\tfixture\tgene\t1\t102\t.\t+\t.\tgene_name "SYNTH";\n' >"$genes"
cat >header <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
##INFO=<ID=GENEINFO,Number=1,Type=String,Description="Gene">
##INFO=<ID=CLNSIG,Number=1,Type=String,Description="Significance">
##INFO=<ID=CLNREVSTAT,Number=1,Type=String,Description="Review">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Call">
VCF
cv=clinvar/clinvar_pathogenic_chr.vcf.gz
vcf=X/vcf/X.vcf.gz
{
    cat header
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t1\tA\tT\t.\tPASS\tGENEINFO=SYNTH:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided\n'
} | bgzip >"$cv"
{
    cat header
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n'
    printf 'chr1\t%s\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\n' 100 101 104
} | bgzip >"$vcf"
bcftools index -t "$cv"
bcftools index -t "$vcf"
bash "$root/scripts/06-clinvar-screen.sh" X >step.log
# Capture the real launcher arguments without starting a full workflow.
export FAKE_DOCKER_LOG=$d/args.log
(
    export REPO_ROOT=$root CASE_WORK=$d
    # shellcheck source=../../scripts/ci/fake-docker/lib.sh
    . "$root/scripts/ci/fake-docker/lib.sh"
    use_output_hook
    PATH="$root/scripts/ci/fake-docker:$PATH" TOOLS=clinvar bash "$root/scripts/run-all.sh" X male >plan.log 2>&1
) || true # Only the launcher's call counts here: the report steps after it need bin/.og.
grep -q '^nextflow ::.* --hla_genes ' args.log || {
    echo 'FAIL run-all.sh did not start Nextflow with the gene table'
    tail -n 20 plan.log
    exit 1
}
arg=$(awk '/^nextflow ::/ {for(i=1;i<NF;i++) if($i=="--hla_genes") print $(i+1)}' args.log)
cat >check.nf <<NF
include { CLINVAR_SCREEN } from '$root/modules/local/clinvar_screen/main'
include { content_id     } from '$root/workflows/pgx'
workflow {
    CLINVAR_SCREEN(tuple([id:'X'],file('$vcf'),file('$vcf.tbi'),[],[]),
        file('$cv'),file('$cv.tbi'),tuple(file('$cv'),file('$cv.tbi')),tuple([],[]),file('$ref'),file('$ref.fai'),
        file('$root/assets/deep_intronic_sites.tsv'), params.hla_genes ? content_id(file(params.hla_genes)) : ['', []])
}
NF
cat >nextflow.config <<'NF'
process.container = 'fixture:1'
params.hla_genes = null
params.outdir = 'results'
params.publish_dir_mode = 'copy'
NF
args=()
if [[ -n $arg ]]; then args+=(--hla_genes "$arg"); fi
nextflow run check.nf "${args[@]}" >nf.log
for f in X/clinvar/X_clinvar_hits.vcf results/X/clinvar/X_clinvar_hits.vcf; do
    grep -q 'PGP_NEIGHBOUR=chr1:101:A:T:1:unknown:same_gene' "$f" || { echo 'FAIL missing within-gene tag'; exit 1; }
    if grep -q 'chr1:104:' "$f"; then echo 'FAIL included outside-gene call'; exit 1; fi
done
echo 'PASS step 06 and ClinVar-only Nextflow gene boundary'
