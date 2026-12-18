#!/usr/bin/env bash
# Synthetic BAMs exercise the PGX workflow and its real platform gate.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export PATH="$d/bin:$PATH"
mkdir -p "$d/bin" "$d/install" "$d/bundle"
ln -s "${OG:-$root/bin/og}" "$d/bin/og"
cd "$d"
touch in.vcf.gz in.vcf.gz.tbi
for pl in PACBIO ILLUMINA ONT; do
    printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr22\tLN:50818468\n@RG\tID:1\tPL:%s\n' "$pl" | samtools view -b -o "$pl.bam"
    samtools index "$pl.bam"
done
# A final file alone cannot reveal two tasks publishing to the same path.
# Inspect each task directory before Nextflow's published copies hide a race.
echo "trace.fields = 'name,process,workdir'" >writers.config
check_writers() {
    local run=$1 sample=$2 mode=$3 suffix expected actual process dir
    for suffix in cyp2d6.tsv cyp2d6_depth_check.tsv; do
        expected=$(awk -F'\t' -v path="{sample}/cyrius/{sample}_$suffix" -v mode="$mode" '
            $1=="file" && $2==path {
                n=split($4,writers,",")
                for(i=1;i<=n;i++){
                    split(writers[i],item,"@")
                    if(item[2]==mode)print item[1]
                }
            }' "$root/assets/output_contract.tsv")
        actual=$(
            while IFS=$'\t' read -r _ process dir; do
                process=${process##*:}
                case "$process" in
                    CYRIUS|CYP2D6_PLATFORM|CYRIUS_CHECK)
                        if [[ -f "$dir/${sample}_$suffix" ]]; then echo "$process"; fi ;;
                esac
            done <"$run/trace.tsv"
        )
        if [[ "$actual" != "$expected" ]]; then
            echo "FAIL $mode $suffix expected '${expected:-none}', saw '${actual:-none}'" >&2
            return 1
        fi
    done
}
# Even identical published bytes must fail if two tasks wrote the call.
mkdir -p collision/{check,call}
touch collision/{check,call}/X_cyp2d6.tsv collision/call/X_cyp2d6_depth_check.tsv
printf 'check\tCYRIUS_CHECK\t%s\ncall\tCYRIUS\t%s\n' \
    "$PWD/collision/check" "$PWD/collision/call" >collision/trace.tsv
if check_writers collision X short-ready 2>collision/error; then
    echo 'FAIL two writers accepted for the same file' >&2
    exit 1
fi
grep -q 'FAIL short-ready cyp2d6.tsv' collision/error
grep -q CYRIUS_CHECK collision/error

run_workflow() {
    local run=$1 platforms=$2
    shift 2
    mkdir "$run"
    (
        cd "$run"
        echo 'sample,bam,bam_index,vcf,vcf_index,sex' >input.csv
        for platform in $platforms; do
            printf '%s,%s,%s,%s,%s,female\n' "$platform" "$d/$platform.bam" "$d/$platform.bam.bai" "$d/in.vcf.gz" "$d/in.vcf.gz.tbi" >>input.csv
        done
        nextflow run "$root/main.nf" -profile test -stub -ansi-log false -c "$d/writers.config" -with-trace trace.tsv \
            --input "$PWD/input.csv" --outdir "$PWD/out" --tools cyrius,pypgx,pharmcat \
            --pypgx_bundle "$d/bundle" "$@" >run.log 2>&1
    )
}
run_workflow long 'PACBIO ONT' || { echo 'FAIL long reads require an installation'; exit 1; }
for pl in PACBIO ONT; do
    check_writers long "$pl" long
    dir=long/out/$pl
    grep -q 'not_run_long_reads' "$dir/cyrius/${pl}_cyp2d6.tsv"
    grep -q 'unsupported_platform' "$dir/cyrius/${pl}_cyp2d6_depth_check.tsv"
    grep -q 'unsupported_platform' "$dir/pypgx/${pl}_cyp2d6_depth_check.tsv"
    grep -q 'CYP2D6.*long reads' "$dir/pgx_consensus/${pl}_pgx_consensus.tsv"
    if grep -q CYP2D6 "$dir/pgx_consensus/${pl}_outside_calls.tsv"; then exit 1; fi
done
grep -q ':CYP2D6_PLATFORM' long/trace.tsv
grep -q 'not_run_long_reads.*Unsupported platform' long/run.log
if grep -q ':CYRIUS_CHECK' long/trace.tsv; then exit 1; fi
if grep -Eq ':(CYP2D6_DEPTH|CYRIUS) ' long/trace.tsv; then exit 1; fi
echo 'PASS long reads without install'
run_workflow missing 'ILLUMINA PACBIO' || { echo 'FAIL missing install stopped the workflow'; exit 1; }
check_writers missing ILLUMINA short-missing
check_writers missing PACBIO long
short=missing/out/ILLUMINA
grep -q $'\tNone\tnot_installed$' "$short/cyrius/ILLUMINA_cyp2d6.tsv"
grep -q 'not_run_long_reads' missing/out/PACBIO/cyrius/PACBIO_cyp2d6.tsv
grep -q 'setup.sh --cyrius' missing/run.log
grep -q 'CYP2D6.*setup.sh --cyrius' "$short/pgx_consensus/ILLUMINA_pgx_consensus.tsv"
if grep -q CYP2D6 "$short/pgx_consensus/ILLUMINA_outside_calls.tsv"; then exit 1; fi
if grep -q ':CYRIUS ' missing/trace.tsv; then exit 1; fi
for process in CYP2D6_DEPTH PYPGX PHARMCAT; do
    grep -q ":${process} (ILLUMINA)" missing/trace.tsv
done
echo 'PASS missing install leaves short-read PyPGx and PharmCAT running'
# shellcheck source=../../versions.env
. "$root/versions.env"
if command -v sha256sum >/dev/null; then hash=$(sha256sum "$root/scripts/cyrius-constraints.txt")
else hash=$(shasum -a 256 "$root/scripts/cyrius-constraints.txt"); fi
printf 'python=%s lock=%s\n' "$PYTHON_IMAGE" "${hash%% *}" >install/INSTALLED
run_workflow mixed 'PACBIO ILLUMINA' --cyrius_install "$d/install"
for process in CYP2D6_DEPTH CYRIUS; do
    grep -q ":${process} (ILLUMINA)" mixed/trace.tsv
    if grep -q ":${process} (PACBIO)" mixed/trace.tsv; then exit 1; fi
done
check_writers mixed ILLUMINA short-ready
check_writers mixed PACBIO long
grep -q 'PASS' mixed/out/ILLUMINA/cyrius/ILLUMINA_cyp2d6.tsv
grep -q 'not_run_long_reads' mixed/out/PACBIO/cyrius/PACBIO_cyp2d6.tsv
echo 'PASS mixed workflow routing'

# Exercise the non-stub PGX workflow. Only the external PyPGx executable
# is replaced. Each VCF gene must reach it with variants and no depth.
ln -s "$root/assets" assets
ln -s "$root/scripts" scripts
ln -s "$root/versions.env" versions.env
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n' | gzip -c >in.vcf.gz
cat >bin/pypgx <<'SH'
#!/usr/bin/env bash
set -eu
[[ $1 == run-ngs-pipeline && $4 == --variants && " $* " != *" --depth-of-coverage "* ]] || exit 1
mkdir -p "$3"
touch "$3/vcf-only"
SH
chmod +x bin/pypgx
cat >check.nf <<NF
include { PGX } from '$root/workflows/pgx'
workflow {
    reads = channel.of(tuple([id:'X'],file(params.reads),file(params.reads + '.bai')))
    calls = channel.of(tuple([id:'X'],file('in.vcf.gz'),file('in.vcf.gz.tbi')))
    PGX(calls, channel.empty(),file('ref.fa'),file('ref.fa.fai'),[],[],[[],[]],
        reads, file('bundle'), channel.empty(),channel.empty(),
        [],channel.empty(),channel.empty(),[],[],[])
}
NF
cat >nextflow.config <<'NF'
process.container = 'fixture:1'
params.model_type = 'WGS'
params.publish_dir_mode = 'copy'
params.tools = 'cyrius,pypgx'
params.cyrius_install = 'absent'
params.outdir = 'real'
params.reads = 'PACBIO.bam'
NF
touch ref.fa ref.fa.fai
nextflow run check.nf >local.log 2>&1
grep -q 'not_run_long_reads' real/X/cyrius/X_cyp2d6.tsv
grep -q 'CYP2D6.*not callable on long reads by this path' real/X/pypgx/X_pypgx_summary.tsv
while read -r gene mode; do
    result="real/X/pypgx/X_pypgx_results/$gene/vcf-only"
    if [[ $mode == vcf ]]; then test -f "$result"; else test ! -e "$result"; fi
done < <(awk '$2=="vcf" || $2=="bam" {print $1,$2}' assets/pgx_genes.tsv)
echo 'PASS only VCF genes reached PyPGx with a missing install path'

# A direct Nextflow request may supply a nonexistent directory or a stale
# stamp. Neither should stage the caller or measure depth just for Cyrius.
mkdir stale
printf 'python=old lock=old\n' >stale/INSTALLED
for install in absent stale; do
    nextflow run check.nf -with-trace "$install.tsv" --reads ILLUMINA.bam --tools cyrius \
        --cyrius_install "$d/$install" --outdir "$install-out" >"$install.log" 2>&1
    grep -q $'\tNone\tnot_installed$' "$install-out/X/cyrius/X_cyp2d6.tsv"
    grep -q 'not_installed.*setup.sh --cyrius' "$install.log"
    if grep -Eq ':(CYP2D6_DEPTH|CYRIUS) ' "$install.tsv"; then exit 1; fi
done
echo 'PASS direct short-read requests with missing and stale installs'
