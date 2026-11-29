#!/usr/bin/env bash
# Call and score the public GIAB HG002 chr20 fixture from this checkout.
set -euo pipefail
cd "$(dirname "$0")/../.."

die() { echo "ERROR: $*" >&2; exit 1; }
region=chr20:10000000-10500000

score_summary() {
    # hap.py summary.csv groups assessed and unknown query calls in QUERY.TOTAL.
    awk -F ',' -v region="$region" '
        NR == FNR {
            if (FNR == 1) next
            split($0, row, "\t")
            for (i = 2; i <= 4; i++) {
                if (row[i] !~ /^0\.[0-9]+$/) exit 1
                floor[row[1], i] = row[i] + 0
            }
            next
        }
        FNR == 1 {
            for (i = 1; i <= NF; i++) col[$i] = i
            printf "region\tclass\ttruth_tp\tquery_tp\tfn\tfp\tprecision\trecall\tf1\n"
            next
        }
        $1 == "SNP" || $1 == "INDEL" {
            if ($(col["Filter"]) != "PASS") next
            if (++seen[$1] != 1) exit 1
            split("TRUTH.TP TRUTH.FN QUERY.TOTAL QUERY.FP QUERY.UNK", field, " ")
            for (i = 1; i <= 5; i++) {
                if (!(field[i] in col) || $(col[field[i]]) !~ /^[0-9]+$/) exit 1
                count[i] = $(col[field[i]]) + 0
            }
            truth_tp = count[1]
            fn = count[2]
            fp = count[4]
            query_tp = count[3] - fp - count[5]
            if (truth_tp < 1 || query_tp < 1) exit 1
            p = query_tp / (query_tp + fp)
            r = truth_tp / (truth_tp + fn)
            score[2] = p
            score[3] = r
            score[4] = 2*p*r/(p+r)
            split("class precision recall f1", metric, " ")
            for (i = 2; i <= 4; i++) {
                if (!(($1, i) in floor)) exit 1
                if (score[i] < floor[$1, i]) {
                    printf "%s %s %.9f is below the chr20 floor %.6f\n",
                        $1, metric[i], score[i], floor[$1, i] > "/dev/stderr"
                    failed = 1
                }
            }
            printf "%s\t%s\t%d\t%d\t%d\t%d\t%.9f\t%.9f\t%.9f\n", region, $1,
                truth_tp, query_tp, fn, fp, p, r, score[4]
        }
        END { if (failed || seen["SNP"] != 1 || seen["INDEL"] != 1) exit 1 }
    ' scripts/ci/hg002-accuracy-chr20.tsv "$1" || die "hap.py SNP or INDEL scores failed the chr20 accuracy check in $region"
}

if [[ ${1:-} == scores && $# == 2 ]]; then
    score_summary "$2"
    exit
fi

[[ ${1:-} == run && $# == 3 && "$2" == /* && "$3" == /* ]] || die "usage: $0 run WORK_DIR EVIDENCE_DIR (absolute paths) | scores SUMMARY.csv"
work=$2 evidence=$3
[[ ! -e "$evidence" ]] || die "use a fresh evidence directory"
[[ -z "$(git status --porcelain)" ]] || die "run the benchmark in a clean checkout"
revision=$(git rev-parse HEAD)
# shellcheck source=../../versions.env
source versions.env
input="$work/input"
data="$work/data"
aligned="$data/HG002/aligned"
mkdir -p "$input" "$aligned" "$evidence/tmp"
fixture=https://github.com/GeiserX/OwnGenome/releases/download/fixture-v9
manifest="$evidence/input-checksums.sha256"
cat > "$manifest" <<'PINS'
d51fe5b5648ed967b8c16d3e237204ecf594a1f2d535651439ca8741d8976fda  HG002_slice.bam
430c8afeb5b4df80e7009ddd06e8b357e933990a98e6cd267b0bc6803d3b5236  HG002_slice.bam.bai
529f166132b104ab95b4975a66e190e95c754e7e175e32173565cc126ec160fb  HG002_truth_chr20.bed
785e31f6a91b8e175b2740b2a9b8cd9a216cf7bc6d5dce1ec0be5bd439b83614  HG002_truth_chr20.vcf.gz
bd93bfc1dc8c2f54bcdcdd3a6b69254f70795dcb3404de4cc1c206a1207d9684  HG002_truth_chr20.vcf.gz.tbi
PINS
while read -r expected file; do
    if [[ ! -f "$input/$file" ]]; then
        curl --fail --location --retry 4 --continue-at - --output "$input/$file.partial" "$fixture/$file"
        printf '%s  %s\n' "$expected" "$input/$file.partial" | sha256sum --check -
        mv "$input/$file.partial" "$input/$file"
    fi
done < "$manifest"
(cd "$input" && sha256sum --check "$manifest")
scripts/ci/hg002-accuracy.sh reference "$data"
cp -f "$input/HG002_slice.bam" "$aligned/HG002_sorted.bam"
cp -f "$input/HG002_slice.bam.bai" "$aligned/HG002_sorted.bam.bai"
ref=GRCh38_no_alt_analysis_set.fasta
GENOME_DIR="$data" REF_FASTA="$data/reference/$ref" INTERVALS="$region" THREADS=2 DV_MEM=6g \
    scripts/03-deepvariant.sh HG002 male

# Use the exact chr20 sequence from the verified GRCh38 FASTA in vcfeval.
docker run --rm --network none --user "$(id -u):$(id -g)" \
    -v "$data/reference:/reference:ro" -v "$evidence/tmp:/out" "$SAMTOOLS_IMAGE" \
    bash -euc 'samtools faidx "$1" chr20 > /out/chr20.fa; samtools faidx /out/chr20.fa' \
    bash "/reference/$ref"

docker run --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp -e RTG_MEM=4g \
    -v "$data:/data:ro" -v "$input:/input:ro" -v "$evidence:/out" \
    --entrypoint hap.py "$HG002_HAPPY_IMAGE" --engine vcfeval --gender male --pass-only \
    --threads 2 --no-roc --scratch-prefix /out/tmp -r /out/tmp/chr20.fa \
    -f /input/HG002_truth_chr20.bed -o /out/chr20 \
    /input/HG002_truth_chr20.vcf.gz /data/HG002/vcf/HG002.vcf.gz

score_summary "$evidence/chr20.summary.csv" > "$evidence/scores.tsv"

cp "$data/HG002/vcf/HG002.vcf.gz"{,.tbi} "$evidence/"
(cd "$evidence" && sha256sum HG002.vcf.gz HG002.vcf.gz.tbi chr20.summary.csv scores.tsv > SHA256SUMS)
if [[ "$(git rev-parse HEAD)" != "$revision" ]] || ! git diff --quiet HEAD; then
    die "pipeline checkout changed during the benchmark"
fi
printf '%s\n' "$revision" > "$evidence/source-revision.txt"
