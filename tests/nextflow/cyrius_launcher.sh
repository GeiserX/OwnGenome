#!/usr/bin/env bash
# Exercise the real launcher through main.nf with the Docker calls outside
# Nextflow faked. Only replace the execution profile and add tracing.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export REPO_ROOT="$root" CASE_WORK="$d" FAKE_DOCKER_LOG="$d/docker.log"
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "$root/scripts/ci/fake-docker/lib.sh"
use_output_hook
mkdir "$d/bin"
ln -s "$root/scripts/ci/fake-docker/docker" "$d/bin/docker"
ln -s "${OG:-$root/bin/og}" "$d/bin/og"
NEXTFLOW=$(command -v nextflow)
export NEXTFLOW PATH="$d/bin:$PATH" TOOLS=cyrius SKIP_VALIDATION=true
cat >"$d/bin/nextflow" <<'SH'
#!/usr/bin/env bash
set -eu
[[ $1 == run && $3 == -profile && $4 == docker ]]
main=$2
shift 4
exec "$NEXTFLOW" run "$main" -profile test -stub -with-trace route.tsv "$@"
SH
chmod +x "$d/bin/nextflow"

for input in ILLUMINA PACBIO FASTQ; do
    export GENOME_DIR="$d/$input"
    seed_reference "$GENOME_DIR"
    dir="$GENOME_DIR/X"
    if [[ $input == FASTQ ]]; then
        mkdir -p "$dir/fastq"
        touch "$dir/fastq/X_R1.fastq.gz" "$dir/fastq/X_R2.fastq.gz"
    else
        seed_sample "$GENOME_DIR" X
        printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr22\tLN:50818468\n@RG\tID:1\tPL:%s\n' "$input" |
            samtools view -b -o "$dir/aligned/X_sorted.bam"
        samtools index "$dir/aligned/X_sorted.bam"
    fi
    bash "$root/scripts/run-all.sh" X female >"$d/launcher.log" 2>&1 || { echo "FAIL $input launcher"; exit 1; }
    trace="$dir/nextflow/route.tsv"
    grep -q ':CYP2D6_PLATFORM' "$trace"
    if grep -Eq ':(CYP2D6_DEPTH|CYRIUS) ' "$trace"; then exit 1; fi
    if [[ $input == PACBIO ]]; then
        grep -q 'not_run_long_reads' "$dir/cyrius/X_cyp2d6.tsv"
        grep -q 'unsupported_platform' "$dir/cyrius/X_cyp2d6_depth_check.tsv"
        if grep -q ':CYRIUS_CHECK' "$trace"; then exit 1; fi
    else
        grep -q $'\tNone\tnot_installed$' "$dir/cyrius/X_cyp2d6.tsv"
        grep -q 'not_installed.*setup.sh --cyrius' "$d/launcher.log"
        if [[ $input == FASTQ ]]; then grep -q ':ALIGN_MINIMAP2' "$trace"; fi
    fi
    echo "PASS $input launcher without Cyrius"
done
