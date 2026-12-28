# Step 29: Somatic Variant Calling (Mutect2 Tumor-Only) [EXPERIMENTAL]

## What This Does

Detects **somatic mutations** -- variants acquired during your lifetime, not inherited from your parents. These include:

- **Clonal hematopoiesis of indeterminate potential (CHIP)**: Age-related mutations in blood cells, linked with cardiovascular risk and blood cancers. Clones at the usual 2% allele fraction are rare before about 50 and become more common with age: about 10% of people in their 70s carried one in the exome sequencing of blood by Jaiswal et al. 2014. Deeper sequencing finds small clones more often.
- **Mosaic variants**: Mutations present in only a fraction of cells, arising from post-zygotic events
- **Other acquired mutations**: Environmental damage, replication errors, etc.

This is fundamentally different from the germline variant calling in step 3 (DeepVariant), which finds variants you were born with. Somatic variants have **low allele fractions** (often 1-30%) because they only exist in a subset of cells.

## Why [EXPERIMENTAL]

This step runs Mutect2 in **tumor-only mode** -- meaning there is no matched normal sample for comparison. In a clinical setting, somatic variant calling uses a tumor sample AND a matched normal (blood) to distinguish somatic mutations from germline variants. Without a matched normal:

- **High false positive rate**: Many germline variants (especially rare ones not in gnomAD) will be called as somatic
- **Limited sensitivity for low-AF variants**: Without a normal sample to establish the baseline, true low-frequency somatic events are harder to distinguish from noise
- **Germline contamination**: Common germline SNPs that happen to be slightly off 0.5/1.0 allele fraction due to sequencing noise can appear "somatic"

The gnomAD resource and Panel of Normals help reduce false positives significantly, but cannot eliminate them entirely.

**Use this step for exploratory analysis only. Do not make medical decisions based on tumor-only somatic calls without clinical validation.**

## When Is This Useful?

- **CHIP screening**: Looking for large age-related clonal hematopoiesis clones (DNMT3A, TET2, ASXL1, TP53, etc.). At 30X a clone needs an allele fraction of about 14% to show 3 supporting reads 8 times in 10 (step 49's [read-support limit](49-chip.md#the-read-support-limit)), and Mutect2's filters find fewer; see [Allele Fraction](#allele-fraction-af-interpretation)
- **Mosaicism**: Detecting mosaic variants that germline callers miss because they expect 50%/100% allele fractions
- **Research**: Exploring somatic mutation burden, mutational signatures, or clonal dynamics
- **Complement to germline**: Some pathogenic variants in cancer genes may be somatic rather than germline

## Tool

- **GATK Mutect2** (Broad Institute) in tumor-only mode (no `-I normal` or `-normal` flags)

## Docker Image

- `GATK_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

Already used in step 20 (mitochondrial analysis). No additional download needed.

## Prerequisites

### Required

- Sorted BAM with index (from step 2)
- GRCh38 reference FASTA with `.fai` and `.dict` (see [00-reference-setup.md](00-reference-setup.md))

### Recommended Resources (Reduce False Positives)

These resources are optional but **strongly recommended**. Without them, the output will contain far more false positive somatic calls.

```bash
./scripts/setup.sh --somatic-data "$GENOME_DIR"
```

Setup downloads about 3 GiB and verifies each file against `versions.env`. It installs three datasets with their Tabix indexes under `somatic/`.

| Dataset | How Mutect2 uses it |
|---|---|
| gnomAD AF-only | Estimates whether a variant is inherited from its population frequency. |
| 1000 Genomes panel of normals | Filters recurrent technical artifacts. |
| ExAC common sites | Estimates contamination with GetPileupSummaries and CalculateContamination. |

Step 49 uses the same files.

## Command

```bash
export GENOME_DIR=/path/to/your/data
./scripts/29-mutect2-somatic.sh your_name
```

### Environment Variables

| Variable | Default | Description |
|---|---|---|
| `GENOME_DIR` | (required) | Path to your data directory |
| `THREADS` | 4 | CPU threads for Mutect2 |
| `INTERVALS` | `chip` | `chip`: the CHIP driver genes in `assets/chip_genes_grch38.bed` (minutes). `genome`: the whole genome (hours; an estimate of 2-6, not measured here). Anything else is passed to Mutect2 as it is: a region such as `chr22` or `chr17:7500000-7700000`, or a BED under `/genome`. With `SOMATIC=true`, `run-all.sh` takes such a BED too and gives it to this step alone: DeepVariant then calls the whole genome |
| `ALIGN_DIR` | `aligned` | Use `aligned_bwamem2` for BWA-MEM2 alignments |
| `SCATTER_JOBS` | THREADS/2 | With `INTERVALS=genome`: units Mutect2 runs at once (2 CPUs, 8 GiB each). Fewer run when their 8 GiB caps do not fit the container engine's memory. If the engine reports less than 8 GiB, the script stops before launching any worker with `ERROR: <engine> reports <bytes> bytes. A scatter worker needs 8 GiB (8589934592 bytes).` |
| `SCATTER` | `true` | `false` calls the whole genome in one Mutect2 process |

### What the script runs

1. Mutect2 in tumor-only mode on the intervals, with `--f1r2-tar-gz` (read orientation counts), the gnomAD germline resource and the Panel of Normals when present.
2. LearnReadOrientationModel, which turns the orientation counts into priors (`--ob-priors`) for FilterMutectCalls.
3. GetPileupSummaries and CalculateContamination estimate contamination from common sites across the BAM when the common-sites VCF is present.
4. FilterMutectCalls with all of the above.

### The whole genome

The default covers the CHIP genes only. For everything:

```bash
INTERVALS=genome ./scripts/29-mutect2-somatic.sh your_name
# hours in one process (estimate 2-6, not measured); scattered, about that divided by SCATTER_JOBS
```

Mutect2 multithreads only its PairHMM, so the whole genome is scattered: one Mutect2 per unit (chr1-22, chrX, chrY and chrM one each, the other contigs together), `SCATTER_JOBS` at a time, each with its own orientation counts. `MergeVcfs` joins the calls and `MergeMutectStats` their statistics (FilterMutectCalls needs both), and LearnReadOrientationModel reads every unit's counts. The units are under `somatic/scatter/` while the step runs and removed after the filter.

## Output

All files are written to `${GENOME_DIR}/${SAMPLE}/somatic/`:

| File | Description |
|---|---|
| `${SAMPLE}_somatic_unfiltered.vcf.gz` | Raw Mutect2 calls (before filtering) |
| `${SAMPLE}_somatic_unfiltered.vcf.gz.stats` | Mutect2 internal statistics (used by FilterMutectCalls) |
| `${SAMPLE}_somatic_filtered.vcf.gz` | Filtered calls with PASS/FAIL annotations |
| `${SAMPLE}_somatic_filtered.vcf.gz.tbi` | Tabix index for the filtered VCF |
| `${SAMPLE}_somatic_filtered.run` | How the filtered VCF was called: the `INTERVALS` value and which optional resources (gnomAD, Panel of Normals, common sites) were present. Written last |
| `chip_genes_grch38.bed` | The CHIP gene intervals used (a copy of `assets/chip_genes_grch38.bed`), with the default `INTERVALS` |
| `${SAMPLE}_f1r2.tar.gz`, `${SAMPLE}_read-orientation-model.tar.gz` | Read orientation counts and the model learned from them |
| `${SAMPLE}_pileups.table`, `${SAMPLE}_contamination.table`, `${SAMPLE}_segments.table` | Pileups at common sites and the contamination estimate (only with the common-sites VCF) |

## Interpreting Results

### What the FILTER Field Means

After FilterMutectCalls, each variant gets a FILTER status:

| Filter | Meaning |
|---|---|
| `PASS` | Passed all filters -- candidate somatic variant |
| `germline` | Likely germline (high gnomAD AF or high allele fraction) |
| `panel_of_normals` | Matches a Panel of Normals entry (technical artifact); only when a panel of normals is installed |
| `weak_evidence` | Low quality scores / insufficient reads supporting the variant |
| `strand_bias` | Variant reads come overwhelmingly from one strand (artifact signal) |
| `contamination` | Possible sample contamination |
| `orientation` | Read-orientation bias from DNA damage before sequencing: oxidation during library preparation (8-oxoG, G>T/C>A) in any sample, deamination (C>T) in FFPE. Expected at low VAF in blood and saliva WGS too: treat it as an artifact |

### Allele Fraction (AF) Interpretation

In tumor-only mode from 30X WGS:

| AF Range | Likely Source |
|---|---|
| 0.45-0.55 | Usually heterozygous germline (false positive); at a known CHIP hotspot it can be a large acquired clone, see the exception below |
| ~1.0 | Usually homozygous germline (false positive); an acquired clone with loss of heterozygosity (JAK2 V617F) can also reach it, see the exception below |
| 0.10-0.40 | Could be a large somatic clone, mosaic, or germline with noise |
| below 0.10 | One to three supporting reads at 30X: mostly noise |

These ranges assume two copies of the locus. At a single-copy locus (non-PAR chrX and non-PAR chrY in a typical XY sample) an inherited variant reads near 1.0, and the allele fraction of an acquired change is about the share of cells that carry it. There 0.45-0.55 is not a heterozygous germline call: it fits a clone in about half of the sampled cells. The two pseudoautosomal regions, PAR1 and PAR2, lie on both X and Y, so they keep two copies and the two-copy ranges. This reading also assumes a stable copy number and comparable read sampling; allele fraction alone cannot show that a call is acquired. The default CHIP genes include six such genes on chrX: ZRSR2, BCOR, KDM6A, STAG2, BCORL1 and BRCC3.

**The exception, a known CHIP hotspot:** a call at a known myeloid hotspot (JAK2 V617F, CALR exon 9, MPL W515, DNMT3A R882 and the like) near 0.50 can be a large acquired clone, and loss of heterozygosity of that chromosome arm can push JAK2 V617F towards 1.0. DeepVariant (step 3) reads the same BAM, so its call at about 50% does not show the variant is inherited. Clinical testing of a suitable specimen that is not blood or saliva (such as cultured skin cells) can help resolve where the variant came from. Ask a doctor before you act on such a call.




**Detection floor**: at 30X, a variant carried by 2% of the reads (the usual CHIP threshold) has 0.6 supporting reads on average, one at 5% has 1.5 and one at 10% about 3 on average, and fewer than 3 about 4 times in 10. As an illustration at a fixed depth of 30X, a clone needs about **14% allele fraction** to show 3 supporting reads 8 times in 10 (step 49's [read-support limit](49-chip.md#the-read-support-limit)). Mutect2 cannot separate one or two reads from sequencing errors, and its filters can reject a change that 3 reads carry, so what the step finds also depends on the read evidence and the filters. Most CHIP is smaller than that and is invisible to this step; a clean result does not rule it out. A consumer saliva or cheek-swab sample dilutes blood clones further, because part of its DNA comes from cheek cells.

**Key insight**: In a healthy individual's WGS, the vast majority of PASS calls will be germline variants that escaped filtering. True somatic variants large enough to see at 30X are rare.

### Finding CHIP Candidates

Clonal hematopoiesis variants are found in specific genes. `assets/chip_genes_grch38.bed` lists 33 of them (DNMT3A, TET2, ASXL1, TP53, JAK2, SF3B1, SRSF2, U2AF1, ZRSR2, PPM1D, CBL, GNB1, IDH1, IDH2 and others): each gene body from GENCODE 50's basic annotation, with 100 bp either side. With the default `INTERVALS=chip` every call is already inside those genes. The somatic VCF has no gene names in it, so after a whole-genome run filter by position with the same file:

```bash
source versions.env   # from the repository root
docker run --rm -v "${GENOME_DIR}:/genome" "${BCFTOOLS_IMAGE}" \
  bcftools view -f PASS -R /genome/${SAMPLE}/somatic/chip_genes_grch38.bed \
    "/genome/${SAMPLE}/somatic/${SAMPLE}_somatic_filtered.vcf.gz"
```

(Copy `assets/chip_genes_grch38.bed` into `${GENOME_DIR}/${SAMPLE}/somatic/` first if that run did not.)

### Cross-Referencing with Other Steps

| Step | How It Helps |
|---|---|
| Step 3 (DeepVariant) | Compare: if DeepVariant calls it at ~50% AF, it is usually germline. At a known CHIP hotspot it can still be a large clone: DeepVariant reads the same BAM |
| Step 6 (ClinVar) | Screens the germline VCF only, against ClinVar's germline classifications: it does not see Mutect2's calls. To look up a somatic call, search ClinVar for it and read its Oncogenicity and Somatic clinical impact classifications, not the germline one (a germline "Pathogenic" names an inherited disease, not the clone) |
| Step 13 (VEP) | Annotates the germline VCF only. Run VEP on `somatic/${SAMPLE}_somatic_filtered.vcf.gz` by hand to annotate the somatic calls |
| Step 49 (CHIP) | Calls 13 CHIP genes with its own Mutect2 run and keeps the changes in each gene's published CHIP classes: the place to read a blood clone, not ClinVar's germline class |
| Step 17 (CPSR) | Cancer predisposition report covers germline cancer gene variants |

## Runtime

Estimates, not measured here; the end test does not run step 29.

| Scope | Approximate Time | Memory |
|---|---|---|
| CHIP genes (default) | minutes | 8 GiB |
| Full genome (`INTERVALS=genome`) | 2-6 hours | 8 GiB |
| Single chromosome (`INTERVALS=chr22`) | 15-30 minutes | 8 GiB |
| Targeted region (e.g., TP53 locus) | <5 minutes | 8 GiB |

## Tumor-Only vs. Tumor-Normal: Why It Matters

| Aspect | Tumor-Only (this script) | Tumor-Normal (clinical) |
|---|---|---|
| **Input** | One BAM (blood/tissue) | Two BAMs (tumor + matched normal) |
| **Germline filtering** | gnomAD AF + PoN only | Direct subtraction of normal genotype |
| **False positive rate** | High (thousands of calls in healthy tissue) | Low (tens to hundreds of true somatic calls) |
| **Rare germline variants** | Often called as somatic | Correctly filtered out |
| **Use case** | CHIP screening, mosaicism research | Cancer genomics, treatment selection |
| **Clinical validity** | Exploratory only | Clinically actionable |

If you have access to a matched normal sample (e.g., blood for a solid tumor), you can modify the script to add the normal BAM:

```bash
# This is NOT implemented in the script -- manual modification needed
gatk Mutect2 \
  -R reference.fasta \
  -I tumor.bam \
  -I normal.bam \
  -normal normal_sample_name \
  --germline-resource af-only-gnomad.hg38.vcf.gz \
  -pon 1000g_pon.hg38.vcf.gz \
  -O somatic.vcf.gz
```

## Notes

- The script is **idempotent**: it skips execution when the receipt beside the filtered VCF matches this run: the same BAM, reference, images, `INTERVALS` value (with its BED) and optional resources, by content. A new gnomAD file or Panel of Normals at the same path calls again. A CHIP result is never returned for `INTERVALS=genome`, or the other way round, and installing gnomAD, the Panel of Normals or the common-sites VCF after a run makes the next run call again. Delete the output file to force a re-run.
- `--max-mnp-distance 0` prevents merging adjacent SNPs into multi-nucleotide polymorphisms (consistent with step 20).
- The `.stats` file generated by Mutect2 is automatically consumed by FilterMutectCalls. Do not delete it before filtering completes.
- The `ALIGN_DIR` variable lets you use BWA-MEM2 alignments (`ALIGN_DIR=aligned_bwamem2`) if available.
- GATK Docker image is ~2.2 GB but is shared with step 20 (mitochondrial analysis) -- no extra download if you already have it.
- Consumer vendors (Nebula, Dante, etc.) sequence DNA from saliva or a cheek swab, a mix of cheek cells and white blood cells. CHIP lives in the blood cells, so its allele fraction is diluted by the cheek cells. Tissue-specific somatic variants require sequencing the relevant tissue.
