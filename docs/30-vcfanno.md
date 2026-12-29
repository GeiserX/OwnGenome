# Step 30: Annotation Enrichment (vcfanno)

Adds pathogenicity scores (CADD, SpliceAI, REVEL, AlphaMissense) to VEP-annotated VCFs using vcfanno's TOML-driven annotation engine.

## Why

VEP (step 13) provides functional impact predictions, but thorough variant interpretation benefits from additional pathogenicity scores. CADD captures deleteriousness across coding and non-coding variants; SpliceAI finds cryptic splice-disrupting variants missed by rule-based methods; REVEL and AlphaMissense score missense variants using ensemble and structural approaches respectively.

vcfanno annotates in a single streaming pass per database, making it much faster than re-running VEP with plugins.

## Prerequisites

- VEP-annotated VCF from step 13 (`${SAMPLE}_vep.vcf.gz`). A plain `${SAMPLE}_vep.vcf`, which earlier versions of step 13 wrote, also works: this step makes the compressed file from it. When both files are there, they must hold the same: every column of every record, and the header line that gives the order of the `CSQ` fields. The other header lines are not compared, because they name the programs that wrote the file. If the files differ, or if the compressed one is damaged, the step stops, because no file time can show which one is right. Move the wrong one away and run the step again.
- One or more annotation databases in `${GENOME_DIR}/annotations/` (all optional)

See [docs/00-reference-setup.md](00-reference-setup.md) for download instructions.

## Annotation Databases

| Database | File | Size | License | Nextflow parameters |
|---|---|---|---|---|
| CADD v1.7 SNVs | `whole_genome_SNVs.tsv.gz` + `.tbi` | ~81.5 GB | Non-commercial | `--cadd_snv`, `--cadd_snv_index` |
| CADD v1.7 indels | `gnomad.genomes.r4.0.indel.tsv.gz` + `.tbi` | ~1.2 GB | Non-commercial | `--cadd_indel`, `--cadd_indel_index` |
| SpliceAI SNVs (masked) | `spliceai_scores.masked.snv.hg38.vcf.gz` + `.tbi` | ~27 GB | Academic and not-for-profit use only | `--spliceai_snv`, `--spliceai_snv_index` |
| SpliceAI indels (masked) | `spliceai_scores.masked.indel.hg38.vcf.gz` + `.tbi` | ~64 GB | Academic and not-for-profit use only | `--spliceai_indel`, `--spliceai_indel_index` |
| REVEL v1.3 | `revel_grch38.tsv.gz` + `.tbi` | ~526 MB | See REVEL terms below | `--revel`, `--revel_index` |
| AlphaMissense | `AlphaMissense_hg38.tsv.gz` + `.tbi` | ~613 MB | CC BY-NC-SA 4.0 | `--alphamissense`, `--alphamissense_index` |

All databases are optional. The script detects which files are present and annotates accordingly. A missing database is skipped with a `Skipping:` line in the log. In a Nextflow run each file and its `.tbi` are separate parameters (the last column); `run-all.sh` passes every pair it finds under `${GENOME_DIR}/annotations/`, and the step runs when `vcfanno` is in `--tools` and at least one file is given.

The pipeline uses SpliceAI's **masked** scores, which SpliceAI's authors recommend for variant interpretation. [Reference setup](00-reference-setup.md#spliceai-pre-scored-91-gb) downloads the masked files. The script also accepts the raw files (`spliceai_scores.raw.*`): when both sets are present and indexed it uses the raw ones, and the log names the file in use. The precomputed SpliceAI scores are not open source: they are free for academic and not-for-profit use, and other use needs a commercial license from Illumina.

The precomputed files score only what Illumina computed: every substitution, 1-base insertion and 1-4 base deletion inside a gene. A longer insertion or deletion, a complex indel, or a variant outside a gene gets no SpliceAI value. That means "not scored", not "no splice effect": such a variant cannot enter the splice tier of [step 23](23-clinical-filter.md#rare-cryptic-splice-step-30) or the SpliceAI hits of step 31, whatever its real effect on splicing. A change to the canonical splice site is still caught by VEP's consequence. The step 23 log says this beside the splice-tier count.

The REVEL authors make the scores freely available for non-commercial use. The [Zenodo record](https://doi.org/10.5281/zenodo.7072866) lists ODbL 1.0. For other uses, contact the maintainers through the [REVEL download page](https://sites.google.com/site/revelgenomics/downloads).

## Chromosome Naming Mismatch

CADD files use bare chromosome names (`1`, `2`, `3`) while the pipeline VCFs use chr-prefixed names (`chr1`, `chr2`, `chr3`). The script handles this with a two-pass approach:

1. **Pass 1 (CADD):** Strip `chr` prefix from VCF, annotate with CADD, re-add `chr` prefix
2. **Pass 2 (others):** Annotate with SpliceAI, REVEL, AlphaMissense. REVEL (as built in reference setup) and AlphaMissense are chr-prefixed. The SpliceAI files use bare names; for them this pass relies on vcfanno's tabix reader, which retries a region with the other naming when a chromosome is not in the index.

If only chr-prefixed databases are present (no CADD), a single pass is used.

## Docker Image

- `VCFANNO_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

Also uses the bcftools image to rename chromosomes, compress (`bcftools view -Oz`) and index (`bcftools index -t`).

## Usage

```bash
export GENOME_DIR=/path/to/your/data
./scripts/30-vcfanno.sh your_sample
```

## Output

| File | Description |
|---|---|
| `vep/${SAMPLE}_annotated.vcf.gz` | VCF with CADD_PHRED, SpliceAI, REVEL, AM_pathogenicity, AM_class in INFO |
| `vep/${SAMPLE}_annotated.vcf.gz.tbi` | Tabix index |
| `vep/${SAMPLE}_annotated.run` | The score tables this result was made with |

## When the step runs again

The step keeps a finished result only when it was made from the same VEP output and the same score tables. When you install, remove or replace a table or its index, the next run annotates again. The time of the VEP file and of its index does not count: each run makes the index again and replaces the one that is there only when that is another one or is damaged.

- **On a disk where og keeps checksums from run to run**, the receipt beside the result (an `.ogkey` file) holds the checksum of every file. og reads each table whole the first time. The step says so and prints the total size, because this can take long. Later runs do not read an unchanged table again.
- **On other disks, such as a network share**, reading up to 175 GB in every run only to skip would cost more than it saves. There the `.run` record names each table and its index with the size, the time and the first and last MiB. The step then prints "Score tables not read again". It does not see a table that changed only in the middle and kept its size and time. When only some tables are on such a disk, the record decides for all of them.
- **A result of the pipeline or of an earlier version** has no such record. The step keeps it while its calls and VEP annotation are those of the VEP output. Each run says that its inputs are unknown and prints the command that makes it again.

## Runtime

Not measured here; the end test does not run vcfanno. An estimate is 5-15 minutes depending on which databases are present, plus 2-3 minutes for the chromosome renaming of the two-pass CADD approach.

## INFO Fields Added

| Field | Source | Description |
|---|---|---|
| `CADD_PHRED` | CADD v1.7 | PHRED-scaled deleteriousness score (higher = more deleterious) |
| `CADD_PHRED_indel` | CADD v1.7 | CADD score for indels specifically |
| `SpliceAI` | SpliceAI | Splice impact prediction (delta scores for AG/AL/DG/DL) |
| `REVEL` | REVEL v1.3 | Ensemble missense pathogenicity score (0-1). The highest score over every transcript in which the variant is missense, which need not be the ranked (MANE Select) transcript |
| `AM_pathogenicity` | AlphaMissense | Structure-informed missense pathogenicity (0-1) |
| `AM_class` | AlphaMissense | Classification: likely_benign, ambiguous, or likely_pathogenic |

## Interpretation

See [docs/interpreting-results.md](interpreting-results.md) for score thresholds and clinical interpretation guidance.

## Query Examples

```bash
# Variants with CADD PHRED >= 20 (top 1% of predicted effects; a rank for review, not a classification)
bcftools view -i 'INFO/CADD_PHRED>=20' ${SAMPLE}_annotated.vcf.gz | head

# AlphaMissense likely pathogenic variants
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AM_class\n' \
  -i 'INFO/AM_class="likely_pathogenic"' ${SAMPLE}_annotated.vcf.gz

# REVEL at or above ClinGen's PP3_Supporting threshold (0.773 is Moderate, 0.932 Strong)
bcftools view -i 'INFO/REVEL>=0.644' ${SAMPLE}_annotated.vcf.gz
```

## Downstream Steps

- **Step 23 (Clinical Filter):** Automatically uses the enriched VCF if available, adding CADD/SpliceAI/REVEL/AlphaMissense filter tiers
- **Step 31 (slivar):** Uses vcfanno annotations for deleterious predictor filtering in the rare_moderate tier
