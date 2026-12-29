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
# ran TRACE PROCESS SAMPLE [STATUS]: the trace has that task
ran() { awk -F'\t' -v n=":$2 ($3)" -v s="${4:-COMPLETED}" 'index($0, n) && index($0, s) {f = 1} END {exit !f}' "$1"; }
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
        nextflow run "$root/main.nf" -profile test -stub -ansi-log false -with-trace trace.tsv \
            --input "$PWD/input.csv" --outdir "$PWD/out" --tools cyrius,pypgx,pharmcat \
            --pypgx_bundle "$d/bundle" "$@" >run.log 2>&1
    )
}
run_workflow long 'PACBIO ONT' --cyrius_install "$d/gone" || { echo 'FAIL long reads require an installation'; exit 1; }
for pl in PACBIO ONT; do
    dir=long/out/$pl
    grep -q 'not_run_long_reads' "$dir/cyrius/${pl}_cyp2d6.tsv"
    grep -q 'unsupported_platform' "$dir/cyrius/${pl}_cyp2d6_depth_check.tsv"
    grep -q 'unsupported_platform' "$dir/pypgx/${pl}_cyp2d6_depth_check.tsv"
    grep -q 'CYP2D6.*long reads' "$dir/pgx_consensus/${pl}_pgx_consensus.tsv"
    if grep -q CYP2D6 "$dir/pgx_consensus/${pl}_outside_calls.tsv"; then exit 1; fi
done
# A no-call is a finished task, so a step with no task never started.
for pl in PACBIO ONT; do for process in CYP2D6_DEPTH CYRIUS PYPGX; do ran long/trace.tsv $process $pl; done; done
grep -q 'not_run_long_reads.*Unsupported platform' long/run.log
echo 'PASS long reads without install'
# An install folder that is not there must not fail the staging of a task.
run_workflow missing 'ILLUMINA PACBIO' --cyrius_install "$d/gone" || { echo 'FAIL missing install stopped the workflow'; exit 1; }
short=missing/out/ILLUMINA
grep -q $'\tNone\tnot_installed$' "$short/cyrius/ILLUMINA_cyp2d6.tsv"
grep -q 'not_run_long_reads' missing/out/PACBIO/cyrius/PACBIO_cyp2d6.tsv
grep -q 'setup.sh --cyrius' missing/run.log
grep -q 'CYP2D6.*setup.sh --cyrius' "$short/pgx_consensus/ILLUMINA_pgx_consensus.tsv"
if grep -q CYP2D6 "$short/pgx_consensus/ILLUMINA_outside_calls.tsv"; then exit 1; fi
for process in CYP2D6_DEPTH CYRIUS PYPGX PHARMCAT; do ran missing/trace.tsv $process ILLUMINA; done
echo 'PASS missing install leaves short-read PyPGx and PharmCAT running'
# shellcheck source=../../versions.env
. "$root/versions.env"
if command -v sha256sum >/dev/null; then hash=$(sha256sum "$root/scripts/cyrius-constraints.txt")
else hash=$(shasum -a 256 "$root/scripts/cyrius-constraints.txt"); fi
lock=${hash%% *}
printf 'python=%s lock=%s\n' "$PYTHON_IMAGE" "$lock" >install/INSTALLED
run_workflow mixed 'PACBIO ILLUMINA' --cyrius_install "$d/install"
for process in CYP2D6_DEPTH CYRIUS; do for pl in ILLUMINA PACBIO; do ran mixed/trace.tsv $process $pl; done; done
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
# scripts/lib/pypgx-writer.sh patches a copy of the installed package, so the
# replacement brings the two lines that it looks for.
mkdir -p lib/python3/site-packages/pypgx/api
cat >lib/python3/site-packages/pypgx/api/utils.py <<'PY'
                variants = ','.join(star_alleles[allele])
                fractions = ','.join([str(fraction[x]) for x in star_alleles[allele]])
PY
cat >check.nf <<NF
include { PGX } from '$root/workflows/pgx'
workflow {
    reads = channel.of(tuple([id:'X'],file(params.reads),file(params.reads + '.bai')))
    calls = channel.of(tuple([id:'X'],file('in.vcf.gz'),file('in.vcf.gz.tbi')))
    PGX(calls, channel.empty(),file('ref.fa'),file('ref.fa.fai'),[],[],[[],[]],
        reads, file('bundle'), channel.empty(),channel.empty(),
        channel.value(params.cyrius_install ? file(params.cyrius_install, glob: false) : []),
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

# From here Cyrius is asked for alone, on short reads, by the tasks themselves.
# Only mosdepth and Cyrius are replaced. FAKE_CYRIUS=broken: it is installed and fails.
cat >bin/mosdepth <<'SH'
#!/usr/bin/env bash
set -eu
out=${*: -2:1}
printf 'chr22\t42050000\t42100000\tflank\t30\nchr22\t42123192\t42132032\tCYP2D6\t30\nchr22\t42200000\t42250000\tflank\t30\n' |
    gzip -c >"$out.regions.bed.gz"
SH
cat >bin/python3 <<'SH'
#!/usr/bin/env bash
set -eu
[[ "$1 $2" == '-m cyrius' ]]
if [[ -e "$PYTHONPATH/broken" ]]; then echo 'ModuleNotFoundError' >&2; exit 1; fi
while [[ $1 != --prefix ]]; do shift; done
call='*1/*2'
printf 'Sample\tGenotype\tFilter\nX\t%s\tPASS\n' "$call" >"$2.tsv"
SH
chmod +x bin/mosdepth bin/python3
# short NAME INSTALL OUTDIR [OPTION...]: that run; its trace is NAME.tsv, its output NAME.log
short() {
    local name=$1 install=$2 out=$3
    shift 3
    nextflow run check.nf -ansi-log false -with-trace "$name.tsv" --reads ILLUMINA.bam --tools cyrius \
        --cyrius_install "$d/$install" --outdir "$out" "$@" >"$name.log" 2>&1
}
call() { awk -F'\t' 'NR == 2 {print $2 "|" $3}' "$1/X/cyrius/X_cyp2d6.tsv"; }
install() { mkdir -p "$1"; printf 'python=fixture:1 lock=%s\n' "$2" >"$1/INSTALLED"; }

# A direct Nextflow request may supply a nonexistent directory or a stale
# stamp. The depth check of an earlier run must not stay beside the no-call.
install stale old
for name in absent stale; do
    mkdir -p "$name-out/X/cyrius"
    printf 'metric\tvalue\nstatus\tunsupported_platform\nmessage\tan earlier run\n' >"$name-out/X/cyrius/X_cyp2d6_depth_check.tsv"
    short "$name" "$name" "$name-out"
    [[ $(call "$name-out") == 'None|not_installed' ]]
    grep -q 'not_installed.*setup.sh --cyrius' "$name.log"
    grep -q $'^status\tok$' "$name-out/X/cyrius/X_cyp2d6_depth_check.tsv"
done
echo 'PASS direct short-read requests with missing and stale installs, and no old depth check stays'

# -resume: a no-call must not come from the cache once Cyrius is installed,
# nor a call once the pipeline wants another version.
short r1 later resume-out
[[ $(call resume-out) == 'None|not_installed' ]]
short r2 later resume-out -resume
ran r2.tsv CYRIUS X CACHED
install later "$lock"
short r3 later resume-out -resume
ran r3.tsv CYP2D6_DEPTH X CACHED
ran r3.tsv CYRIUS X
[[ $(call resume-out) == '*1/*2|PASS' ]]
short r4 later resume-out -resume
ran r4.tsv CYRIUS X CACHED
install later another
short r5 later resume-out -resume
ran r5.tsv CYRIUS X
[[ $(call resume-out) == 'None|not_installed' ]]
echo 'PASS -resume runs Cyrius again after an install and after a version change, and only then'

# A real failure stays one: an install that fails, and a header no one can read.
install broken "$lock"
touch broken/broken
if short broken broken broken-out; then echo 'FAIL a broken install ended well' >&2; exit 1; fi
ran broken.tsv CYRIUS X FAILED
grep -q ModuleNotFoundError broken.log
printf 'not a BAM\n' >BAD.bam
touch BAD.bam.bai
if short header later header-out --reads BAD.bam; then echo 'FAIL an unreadable BAM header ended well' >&2; exit 1; fi
ran header.tsv CYP2D6_DEPTH X FAILED
for out in broken-out header-out; do
    if [[ -e "$out/X/cyrius/X_cyp2d6.tsv" ]]; then echo "FAIL $out has a call" >&2; exit 1; fi
done
echo 'PASS a broken install and an unreadable header fail the run'
