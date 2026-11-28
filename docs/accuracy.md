# HG002 variant-calling accuracy

OwnGenome 1.0.0 uses the public Genome in a Bottle (GIAB) sample HG002 to
check variant-calling accuracy from FASTQ on GRCh38. The input is the
[HG002 data freeze's](https://github.com/human-pangenomics/HG002_Data_Freeze_v1.0#illumina)
PCR-free Illumina HiSeq whole genome, downsampled to about 30× coverage.

DeepVariant 1.10.0 calls SNVs and indels. We score its PASS calls against
the [Q100 v5.0q draft](https://doi.org/10.64898/2026.09.23.752440) and
[v4.2.1](https://doi.org/10.1016/j.xgen.2022.100128) on GRCh38. Each score
uses that truth set's benchmark regions. v4.2.1 covers the autosomes.
Q100 also includes benchmark regions on chrX and chrY. The difficult-region
union, its complement, and the tandem-repeat subset come from
[GIAB's v3.6 stratifications](https://github.com/usnistgov/giab-stratifications).
The subsets can overlap.

Truvari scores OwnGenome's Manta 1.6.0 calls against the Q100 v5.0q SV
truth VCF and benchmark BED. Both callsets use PASS SVs of at least 50 bp.
Truvari skips standalone breakends because they lack a measured length.
Refinement uses MAFFT because the default aligner hit memory allocation
errors in this run. The benchmark settings follow
[the benchmark's usage instructions](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/NIST_HG002_v5.0q_variant-benchmarksets_README.md).

Precision divides matched query calls by assessed query calls. Recall
divides matched truth calls by truth calls in the benchmark regions.
F1 is the harmonic mean of precision and recall.

The FASTQ run used pipeline revision
`3ccca49c65f82d4b7f180cc81ef473e1b6541a24`.
[Pipeline revision](https://github.com/GeiserX/OwnGenome/commit/3ccca49c65f82d4b7f180cc81ef473e1b6541a24)

The public HG002 accuracy run omitted step 50 (MEGAnE) because its GRCh38
k-mer set was unavailable. The T3 all-in release run covers step 50.

## Measured accuracy

| Benchmark | Region | Class | Precision | Recall | F1 |
|---|---|---|---:|---:|---:|
| Q100 v5.0q | All | SNV | 0.995357 | 0.983920 | 0.989605 |
| Q100 v5.0q | All | Indel | 0.960130 | 0.883390 | 0.920163 |
| Q100 v5.0q | Difficult | SNV | 0.978805 | 0.927293 | 0.952353 |
| Q100 v5.0q | Difficult | Indel | 0.949825 | 0.854163 | 0.899457 |
| Q100 v5.0q | Outside difficult | SNV | 0.999516 | 0.999129 | 0.999323 |
| Q100 v5.0q | Outside difficult | Indel | 0.997928 | 0.996127 | 0.997027 |
| Q100 v5.0q | Tandem repeats | SNV | 0.960429 | 0.907855 | 0.933402 |
| Q100 v5.0q | Tandem repeats | Indel | 0.955750 | 0.888266 | 0.920773 |
| GIAB v4.2.1 | All | SNV | 0.998155 | 0.993138 | 0.995640 |
| GIAB v4.2.1 | All | Indel | 0.993567 | 0.987959 | 0.990755 |
| GIAB v4.2.1 | Difficult | SNV | 0.990293 | 0.964722 | 0.977340 |
| GIAB v4.2.1 | Difficult | Indel | 0.991050 | 0.983162 | 0.987090 |
| GIAB v4.2.1 | Outside difficult | SNV | 0.999866 | 0.999468 | 0.999667 |
| GIAB v4.2.1 | Outside difficult | Indel | 0.999734 | 0.999151 | 0.999442 |
| GIAB v4.2.1 | Tandem repeats | SNV | 0.990931 | 0.992801 | 0.991865 |
| GIAB v4.2.1 | Tandem repeats | Indel | 0.989010 | 0.977141 | 0.983039 |
| Q100 v5.0q | All | SV | 0.876108 | 0.231196 | 0.365848 |

## Fixed release gate

Each floor is the measured score rounded to six decimal places, minus
0.002 for SNVs and indels or 0.010 for SVs. `og dev evidence accuracy`
exits with status 1 if any precision, recall, or F1 score falls below
its floor or the scoring files lack any required row.

```tsv
benchmark	region	class	precision	recall	f1
Q100 v5.0q	All	SNV	0.993357	0.981920	0.987605
Q100 v5.0q	All	Indel	0.958130	0.881390	0.918163
Q100 v5.0q	Difficult	SNV	0.976805	0.925293	0.950353
Q100 v5.0q	Difficult	Indel	0.947825	0.852163	0.897457
Q100 v5.0q	Outside difficult	SNV	0.997516	0.997129	0.997323
Q100 v5.0q	Outside difficult	Indel	0.995928	0.994127	0.995027
Q100 v5.0q	Tandem repeats	SNV	0.958429	0.905855	0.931402
Q100 v5.0q	Tandem repeats	Indel	0.953750	0.886266	0.918773
GIAB v4.2.1	All	SNV	0.996155	0.991138	0.993640
GIAB v4.2.1	All	Indel	0.991567	0.985959	0.988755
GIAB v4.2.1	Difficult	SNV	0.988293	0.962722	0.975340
GIAB v4.2.1	Difficult	Indel	0.989050	0.981162	0.985090
GIAB v4.2.1	Outside difficult	SNV	0.997866	0.997468	0.997667
GIAB v4.2.1	Outside difficult	Indel	0.997734	0.997151	0.997442
GIAB v4.2.1	Tandem repeats	SNV	0.988931	0.990801	0.989865
GIAB v4.2.1	Tandem repeats	Indel	0.987010	0.975141	0.981039
Q100 v5.0q	All	SV	0.866108	0.221196	0.355848
```

## Published 30× comparisons

A 30× PCR-free HG002 NovaSeq run with DeepVariant 1.9 scored about 0.9983
SNV F1 and 0.9957 indel F1 on v4.2.1. The library and caller version differ
from the OwnGenome run. [Roche and Google, Figure 7](https://diagnostics.roche.com/content/dam/acadia/whitepaper/399/747/SBX002_Google%20DV%20white%20paper_v1-0-0326-MC-US-17767.pdf)

For SVs, a published Manta run on 30× HG002 Illumina reads reported 0.330
F1 against the Q100 v1.1 benchmark used in that study.
[Constellation benchmark, Figure 2D](https://doi.org/10.1101/2025.10.15.25337675)

## Reproduce the run

Run from the repository root on an x86-64 Linux machine with Docker and
[the setup prerequisites](getting-started.md). Set GENOME_DIR and EVIDENCE
to absolute paths on a disk with enough space for the
[full run and reference data](hardware-requirements.md).

```bash
set -euo pipefail
source versions.env

export GENOME_DIR=/path/to/data
EVIDENCE=/path/to/evidence
mkdir -p "$GENOME_DIR/HG002/fastq" "$EVIDENCE/input" "$EVIDENCE/tmp"

download() {
    local url=$1 sha=$2 file=$3
    if [[ ! -f "$file" ]]; then
        curl --fail --location --retry 5 --continue-at - \
            --output "$file.partial" "$url"
        printf '%s  %s\n' "$sha" "$file.partial" | sha256sum --check -
        mv "$file.partial" "$file"
    else
        printf '%s  %s\n' "$sha" "$file" | sha256sum --check -
    fi
}

download "$HG002_READS_URL/HG002_HiSeq30x_subsampled_R1.fastq.gz" \
    "$HG002_READS_R1_SHA256" "$GENOME_DIR/HG002/fastq/HG002_R1.fastq.gz"
download "$HG002_READS_URL/HG002_HiSeq30x_subsampled_R2.fastq.gz" \
    "$HG002_READS_R2_SHA256" "$GENOME_DIR/HG002/fastq/HG002_R2.fastq.gz"

```

Use the standard setup command and the optional installers listed in
`assets/everything.tsv`. The run scope above omits the MEGAnE k-mer installer.

```bash
./scripts/setup.sh "$GENOME_DIR"
while IFS=$'\t' read -r kind flag _; do
    if [[ "$kind" == setup && "$flag" != --megane-kmers ]]; then
        STR_EXTRA_LOCI=yes ./scripts/setup.sh "$flag" "$GENOME_DIR" < /dev/null
    fi
done < assets/everything.tsv
```

Use `TOOLS` and the switches from `assets/everything.tsv` to launch the
HG002 run. The run used a Nextflow executor cap of 16 CPUs and 30 GB
of memory. Published results used hard links on the same filesystem as
the Nextflow work directory. `run-all.sh` writes the HTML report.

```bash
unset EVERYTHING
TOOLS=$(awk -F '\t' '$1 == "tool" && $2 != "mei" && $2 != "html_report" {
    printf "%s%s", sep, $2
    sep = ","
}' assets/everything.tsv)
export TOOLS
while IFS=$'\t' read -r kind name value _; do
    if [[ "$kind" == switch ]]; then
        export "${name}=${value}"
    fi
done < assets/everything.tsv
cat > "$EVIDENCE/executor.config" <<'NFCONF'
executor {
    cpus = 16
    memory = '30 GB'
}
NFCONF
INPUT=fastq THREADS=16 ./scripts/run-all.sh HG002 male \
    -c "$EVIDENCE/executor.config" --max_memory '30.GB' --publish_dir_mode link
```

## Reproduce the scores

Download the benchmark inputs to EVIDENCE/input. The URLs and SHA-256
checksums are in [versions.env](https://github.com/GeiserX/OwnGenome/blob/main/versions.env).

```bash
q100_small=HG002_GRCh38_v5.0q_smvar
q100_sv=HG002_GRCh38_v5.0q_stvar
v421=HG002_GRCh38_1_22_v4.2.1_benchmark
difficult=GRCh38_alldifficultregions.bed.gz
outside=GRCh38_notinalldifficultregions.bed.gz
tandem=GRCh38_AllTandemRepeats.bed.gz

download "$HG002_Q100_URL/$q100_small.vcf.gz" \
    "$HG002_Q100_SMALL_VCF_SHA256" "$EVIDENCE/input/$q100_small.vcf.gz"
download "$HG002_Q100_URL/$q100_small.vcf.gz.tbi" \
    "$HG002_Q100_SMALL_TBI_SHA256" "$EVIDENCE/input/$q100_small.vcf.gz.tbi"
download "$HG002_Q100_URL/$q100_small.benchmark.bed" \
    "$HG002_Q100_SMALL_BED_SHA256" "$EVIDENCE/input/$q100_small.benchmark.bed"
download "$HG002_Q100_URL/$q100_sv.vcf.gz" \
    "$HG002_Q100_SV_VCF_SHA256" "$EVIDENCE/input/$q100_sv.vcf.gz"
download "$HG002_Q100_URL/$q100_sv.vcf.gz.tbi" \
    "$HG002_Q100_SV_TBI_SHA256" "$EVIDENCE/input/$q100_sv.vcf.gz.tbi"
download "$HG002_Q100_URL/$q100_sv.benchmark.bed" \
    "$HG002_Q100_SV_BED_SHA256" "$EVIDENCE/input/$q100_sv.benchmark.bed"
download "$HG002_V421_URL/$v421.vcf.gz" \
    "$HG002_V421_VCF_SHA256" "$EVIDENCE/input/$v421.vcf.gz"
download "$HG002_V421_URL/$v421.vcf.gz.tbi" \
    "$HG002_V421_TBI_SHA256" "$EVIDENCE/input/$v421.vcf.gz.tbi"
download "$HG002_V421_URL/$v421"_noinconsistent.bed \
    "$HG002_V421_BED_SHA256" "$EVIDENCE/input/$v421"_noinconsistent.bed
download "$HG002_STRATIFICATIONS_URL/Union/$difficult" \
    "$HG002_DIFFICULT_SHA256" "$EVIDENCE/input/$difficult"
download "$HG002_STRATIFICATIONS_URL/Union/$outside" \
    "$HG002_OUTSIDE_DIFFICULT_SHA256" "$EVIDENCE/input/$outside"
download "$TANDEM_REPEATS_URL" "$TANDEM_REPEATS_SHA256" "$EVIDENCE/input/$tandem"

printf '%s\t%s\n' \
    Difficult "/evidence/input/$difficult" \
    OutsideDifficult "/evidence/input/$outside" \
    TandemRepeats "/evidence/input/$tandem" > "$EVIDENCE/stratifications.tsv"
```

Use the reference from the run and the two digest-pinned benchmark containers.
hap.py uses vcfeval for genotype-aware comparison.

```bash
reference=/reference/GRCh38_no_alt_analysis_set.fasta
query=/sample/vcf/HG002.vcf.gz
mounts=(
    --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp
    -v "$GENOME_DIR/reference:/reference:ro"
    -v "$GENOME_DIR/HG002:/sample:ro"
    -v "$EVIDENCE:/evidence" -w /evidence
)
happy() {
    local truth=$1 bed=$2 stem=$3 calls=$4
    docker run "${mounts[@]}" -e RTG_MEM=8g \
        --entrypoint hap.py "$HG002_HAPPY_IMAGE" \
        --engine vcfeval --gender male --pass-only --threads 8 --no-roc -V \
        --scratch-prefix /evidence/tmp -r "$reference" \
        -f "/evidence/input/$bed" --stratification /evidence/stratifications.tsv \
        -o "/evidence/$stem" "/evidence/input/$truth" "$calls"
}

happy "$q100_small.vcf.gz" "$q100_small.benchmark.bed" q100 "$query"
happy "$v421.vcf.gz" "$v421"_noinconsistent.bed v421 "$query"
docker run "${mounts[@]}" "$HG002_TRUVARI_IMAGE" \
    truvari bench -b "/evidence/input/$q100_sv.vcf.gz" \
    -c /sample/manta/results/variants/diploidSV.vcf.gz -o /evidence/q100-sv \
    -f "$reference" --includebed "/evidence/input/$q100_sv.benchmark.bed" \
    --pick ac --passonly -r 2000 -C 5000 --sizemin 50 --sizefilt 50 \
    --sizemax -1 --bnddist -1
docker run "${mounts[@]}" --cpus 4 --memory 24g "$HG002_TRUVARI_IMAGE" \
    truvari refine --align mafft --threads 4 /evidence/q100-sv

awk '$0 == "```tsv" { copy = 1; next } copy && $0 == "```" { exit } copy' \
    docs/accuracy.md > "$EVIDENCE/gate.tsv"
sv_summary="$EVIDENCE/q100-sv/refine.variant_summary.json"
./bin/og dev evidence accuracy \
    "$EVIDENCE/q100.extended.csv" "$EVIDENCE/v421.extended.csv" \
    "$sv_summary" "$EVIDENCE/gate.tsv"
```

## Check the gate with altered calls

Use hap.py's annotated v4.2.1 VCF to select confirmed true SNVs from the
DeepVariant VCF. The first control removes one SNV for every 100 truth-matched
query calls. The second adds one false SNV for every 100 assessed query
calls. The added sites are within the v4.2.1 benchmark regions, at least 20
bases from every input variant and region boundary. The gate uses the same
thresholds for the measured run and both controls.

The controls removed 38,841 true SNV calls and added 38,938 false SNV
calls in their respective callsets.

The gate exited with status 1 for both controls on the v4.2.1 All SNV
row. Removing calls lowered recall to 0.981597 against a floor of
0.991138. Adding calls lowered precision to 0.986686 against a floor
of 0.996155.

```bash
./bin/og dev evidence accuracy-controls \
    "$GENOME_DIR/HG002/vcf/HG002.vcf.gz" "$EVIDENCE/v421.vcf.gz" \
    "$EVIDENCE/input/$v421.vcf.gz" "$EVIDENCE/input/$v421"_noinconsistent.bed \
    "$GENOME_DIR$reference" "$EVIDENCE/removed.vcf" "$EVIDENCE/added.vcf"

for control in removed added; do
    docker run "${mounts[@]}" "$BCFTOOLS_IMAGE" \
        bcftools sort -T /evidence/tmp -Oz -o "/evidence/$control.vcf.gz" \
        "/evidence/$control.vcf"
    docker run "${mounts[@]}" "$BCFTOOLS_IMAGE" \
        bcftools index -t "/evidence/$control.vcf.gz"
    happy "$v421.vcf.gz" "$v421"_noinconsistent.bed "$control" \
        "/evidence/$control.vcf.gz"
    status=0
    ./bin/og dev evidence accuracy \
        "$EVIDENCE/q100.extended.csv" "$EVIDENCE/$control.extended.csv" \
        "$sv_summary" "$EVIDENCE/gate.tsv" 2> "$EVIDENCE/$control.gate.log" || status=$?
    test "$status" -eq 1
    grep -q '^og dev evidence: accuracy gate failed:' "$EVIDENCE/$control.gate.log"
done
```
