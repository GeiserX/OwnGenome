# Step 3: Variant Calling (BAM to VCF and gVCF)

## What This Does
Identifies all positions where the sample's DNA differs from the reference genome: SNPs (single nucleotide changes) and small indels (insertions/deletions <50bp).

It writes two files:

- `vcf/${SAMPLE}.vcf.gz`: the variant sites only.
- `vcf/${SAMPLE}.g.vcf.gz` (a gVCF): the same calls plus "reference blocks", stretches where the sample matches the reference with a genotype quality. A position inside a block is written 0/0 with the block's GQ and its lowest read depth (`MIN_DP`). DeepVariant writes such blocks even where it saw few or no reads, so a block counts as a reference call only above a floor: GQ 20 or more and a read depth of 10 or more (an OwnGenome threshold) for PharmCAT (step 7), the PRS (step 25) and imputation prep with panel sites (step 14). For a block over more than one base the depth is its `MIN_DP`, the lowest over the whole span. For PharmCAT only, a one-site call without `MIN_DP` (a DeepVariant `RefCall`) gives its `DP`; the PRS and imputation prep need `MIN_DP` on every reference-block record. A position outside every block can still hold an explicit call, a variant or a one-site reference call; it has no call only when neither a block nor a call of its own covers it. The variant-only VCF cannot tell a reference position from a position with no call. PharmCAT (step 7), the PRS (step 25) and imputation prep with panel sites (step 14) read hom-ref genotypes from the gVCF.

## Why
The VCF file is the foundation for ALL downstream analyses: ClinVar screening, pharmacogenomics, PRS, ROH, etc.

## Tool
- **DeepVariant** v1.10.0 — Google's deep learning variant caller (state-of-the-art accuracy)

## Docker Image
- `DEEPVARIANT_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Prerequisites
- Sorted, indexed BAM file
- GRCh38 reference genome (FASTA + FAI)

## Command
```bash
./scripts/03-deepvariant.sh your_sample male    # or female; see "Sex chromosomes" below
```

What the script runs:

```bash
source versions.env   # from the repository root
REF_FASTA=reference/GRCh38_no_alt_analysis_set.fasta   # see 00-reference-setup.md#the-reference-path-on-every-page
SAMPLE=your_sample
GENOME_DIR=/path/to/your/data
THREADS=8

docker run --rm \
  --cpus ${THREADS} --memory 32g \
  -v ${GENOME_DIR}:/genome \
  -v "$PWD/assets/par_grch38.bed:/pgp/par_grch38.bed:ro" \
  "${DEEPVARIANT_IMAGE}" \
  /opt/deepvariant/bin/run_deepvariant \
    --model_type=WGS \
    --ref="/genome/${REF_FASTA}" \
    --reads=/genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam \
    --output_vcf=/genome/${SAMPLE}/vcf/${SAMPLE}.part.vcf.gz \
    --output_gvcf=/genome/${SAMPLE}/vcf/${SAMPLE}.part.g.vcf.gz \
    --intermediate_results_dir=/genome/${SAMPLE}/vcf/deepvariant_tmp \
    --sample_name="${SAMPLE}" \
    --num_shards=${THREADS} \
    --haploid_contigs=chrX,chrY \
    --par_regions_bed=/pgp/par_grch38.bed   # these two lines for a male sample only

# The script then renames the .part files (and their .tbi indexes) to
# ${SAMPLE}.vcf.gz and ${SAMPLE}.g.vcf.gz and removes deepvariant_tmp/.

# For WES data, use MODEL_TYPE=WES and the capture kit's BED (calls only its regions):
# MODEL_TYPE=WES CAPTURE_BED=/path/to/capture_regions.bed ./scripts/03-deepvariant.sh your_sample male

# To call only some regions, set INTERVALS (space-separated, passed to --regions):
# INTERVALS="chr20:10000001-10500000" ./scripts/03-deepvariant.sh your_sample male
# A region is a contig or contig:start-end. Anything else, such as a BED or a comma between two regions, stops the step.

# A second BAM (BWA-MEM2, long reads) into its own directory, so vcf/ is kept:
# ALIGN_DIR=aligned_bwamem2 VCF_OUT_DIR=vcf_bwamem2 ./scripts/03-deepvariant.sh your_sample male

# Output: ~93MB VCF with ~5.5M records (~4.6M PASS; the rest are RefCall and other filtered records), and the gVCF
```

Settings, all optional:

| Variable | Default | What it does |
|---|---|---|
| `THREADS` | 8 | CPUs of the container and DeepVariant's `--num_shards` |
| `DV_MEM` | `32g` | container memory |
| `DV_GPU` | unset | `1` runs `DEEPVARIANT_GPU_IMAGE`, the GPU build of the same release, with Docker's `--gpus all`; `call_variants` then runs on an NVIDIA GPU ([DeepVariant and a GPU](troubleshooting.md#step-3-deepvariant-and-a-gpu)) |
| `ALIGN_DIR` | `aligned` | where the BAM is, inside the sample directory |
| `VCF_OUT_DIR` | `vcf` | where the VCF and gVCF go, inside the sample directory. The step stops before DeepVariant starts when a VCF, a gVCF or an index that it cannot prove it wrote is already there. `VCF_OUT_DIR=vcf_deepvariant` keeps both |
| `MODEL_TYPE` | `WGS` | `WGS`, `WES`, `PACBIO` or `ONT_R104` |
| `INTERVALS` | whole genome | regions to call, separated by spaces: `chr20` or `chr20:1-1000000` |
| `CAPTURE_BED` | none | with `MODEL_TYPE=WES`, the capture kit's BED (`.bed` or `.bed.gz`): only its regions are called. Not with `INTERVALS`. Required with `MODEL_TYPE=WES`: without it the step stops before DeepVariant runs, as the Nextflow route does. A BED on another build, or with a contig name that GRCh38 does not have, stops steps 03, 03c and 16b ([the build of the BED](wes-guide.md#where-to-get-your-bed-file)) |

DeepVariant writes its outputs under `.part` names, and the script renames them only when the VCF, the gVCF and both indexes are complete, so a killed run leaves no VCF that looks finished. It records their sha256 in `.og-written.sha256` beside them, and a later run replaces only files that match this record. A VCF from your vendor or from `run-all.sh`, one you edited, a link, and one from a version before this record are not replaced. Its intermediate files go to `deepvariant_tmp/` in the output directory, not into the container's own disk, and are removed at the end of a run.

## Sex chromosomes

A male sample has one X and one Y. Outside the pseudoautosomal regions (PARs, the ends of X and Y that pair with each other), a heterozygous call on chrX or chrY cannot be real. With `male`, DeepVariant calls chrX and chrY haploid outside the PARs listed in `assets/par_grch38.bed` (the GRCh38 PAR1 and PAR2 of chrX and chrY), so those calls are homozygous. The PAR coordinates come from the [Genome Reference Consortium's GRCh38 page](https://www.ncbi.nlm.nih.gov/grc/human): PAR1 is chrX and chrY 10,001-2,781,479; PAR2 is chrX 155,701,383-156,030,895 and chrY 56,887,903-57,217,415 (1-based). The BED holds the same intervals with 0-based starts. It has no header line, because some of its readers take every line as an interval. `female` and no sex call every contig diploid; no sex prints a note saying so. `run-all.sh` passes the sex it was given.

The alternative callers (03a GATK, 03b FreeBayes, 03c Strelka2, 03d Octopus) take the same `male` or `female` second argument, and with `male` call chrX and chrY with ploidy 1 outside the same PARs:

| Step | How it calls a male's chrX and chrY outside the PARs |
|---|---|
| 03a GATK | the chrX and chrY units are cut at the PARs; the parts outside run as units of their own with `--sample-ploidy 1` |
| 03b FreeBayes | the same cut; the parts outside run with `--ploidy 1` |
| 03c Strelka2 | `--ploidy` with `<sample>.ploidy.vcf.gz` in `vcf_strelka2/`: one `CN=1` record per stretch outside the PARs, its column named after the BAM's read group sample (`@RG SM`) |
| 03d Octopus | Octopus sets ploidy per contig, so the parts outside run in a second Octopus run with `--contig-ploidies chrX=1 chrY=1`, and the two VCFs are joined. The first run passes `--contig-ploidies MT=1 chrM=1`, Octopus' default without its `chrY=1`, so chrY's PARs are diploid like chrX's |

`female` calls every contig diploid in 03a-03c. Octopus (03d) leaves a female's chrY out of the calling regions, so chrY has no calls, and calls chrM haploid. With no second argument, the steps take the sex `run-all.sh` was given for the sample, which it writes as `declared_sex` in `logs/run_status.tsv` before any step runs, and print a note saying so. `run-all.sh` starts the `EXTRA_CALLERS` steps with the sample name only, so that is how they get the sex. With no sex in either place they call as before and print a note; Octopus then keeps its default, so chrY is called haploid. A male run records `sex=male` in the step's run record, so a result called with the other ploidy is called again. In 03a-03c female and no sex call the same way and share a record; 03d records `sex=female`, so a female run and one with no sex do not reuse each other's result. None of these steps has a Nextflow module: they run only as these scripts. Clair3 (03e, long reads) takes the same `male` or `female` argument (`--gender`). With `male` Clair3 uses its haploid precise mode outside the PARs: a 1/1 call becomes haploid 1 and a 0/1 call is dropped from the VCF, not re-genotyped as hemizygous as DeepVariant does on the short-read path.

## Alternative callers: scatter

GATK HaplotypeCaller (03a) multithreads only its PairHMM and FreeBayes (03b) runs on one thread, so each would leave most of the CPUs idle for a whole genome. Both split the work into units: chr1-22, chrX, chrY and chrM one each and every other contig together, or each region of `INTERVALS` (space-separated, for example `INTERVALS="chr20 chr22"`). `SCATTER_JOBS` units (default THREADS/2, fewer when their 8 GiB each do not fit in the memory the container engine reports, with a note that says so) run at once, GATK with 2 CPUs and 8 GiB each, FreeBayes with 1 CPU and 8 GiB, and the parts are joined in reference order. If Docker or Podman reports less than one worker's 8 GiB cap, the caller stops before launching any worker with `ERROR: <engine> reports <bytes> bytes. A scatter worker needs 8 GiB (8589934592 bytes).` `SCATTER=false` runs one process over everything (32 GB); for a male sample, two in turn, the haploid parts of chrX and chrY and the rest. On chr20 and chr22 of the e2e fixture the scattered and the single run of each caller give the same records (`tests/e2e/sv-mito-telomere-steps-6-scatter.sh`).

Each region of `INTERVALS` must lie on its contig: a start of 1 or more, an end no larger than the contig's length in the reference's `.fai`, and the start not after the end. Two regions must not overlap, because the bases they share would be called twice and joined twice. Regions that only touch, such as `chr20:1-1000 chr20:1001-2000`, are fine. Any of these mistakes stops the step before a caller starts. Step 29 (Mutect2) scatters `INTERVALS=genome` the same way.

## Alternative callers: reruns

`run-all.sh` runs the callers of `EXTRA_CALLERS` (03a-03d) and step 29 on every invocation, so each keeps a finished result only when it was called the way this run would call it.

**03a-03d and 29** compare by content. A receipt beside the VCF (`<sample>.vcf.gz.ogkey`) holds the checksum of each file the step read, its settings and its images: the BAM, the reference and their indexes, `INTERVALS` (with its BED for 29), `SCATTER` for 03a and 03b, whether the sample is male (for 03d male, female or no sex), the capture BED of 03c with `MODEL_TYPE=WES`, and the optional resources of 29. Any difference calls again. A file with a new date and the same content does not. On a network disk or inside a container the step does not read the whole BAM again to skip. It then compares the size, the date and the first and last MiB, and says `BAM not read again`.

**03c** calls the whole genome, or with `MODEL_TYPE=WES` the regions of `CAPTURE_BED` in Strelka2's exome mode. Strelka2 first configures a run folder, `vcf_strelka2/`, and then works in it. The folder has a receipt of its own. An interrupted run goes on in it only when the BAM, the reference and the settings are still the same by content. In any other case the step removes the folder and configures it again. An unfinished run of an earlier version also starts again.

These steps also write a run record, `<sample>.run`, which tells a finished result once you delete the BAM. A result with a record and no receipt, from an earlier version, stays when its record fits this run. Each run then prints `NOTE: kept, inputs unknown` with the command that makes it again. A result with neither is called again.

Octopus also needs the VCF's `.tbi`: it indexes the VCF itself when Octopus did not, and a VCF without its index is called again. Delete the output folder to call again by hand.


## Resource Requirements
- CPU: `THREADS` (default 8) sets `--cpus` and `--num_shards`. `make_examples` runs one process per shard; `call_variants` on CPU scales sub-linearly ([upstream](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-details.md#call_variants)). `run-all.sh` runs DeepVariant with at most 8 shards, fewer when `--max_cpus` (`THREADS`) is lower; [CPU requirements](hardware-requirements.md#cpu-requirements) shows how to give it more
- RAM: 32GB recommended (`DV_MEM`)
- Disk: the intermediate files in `deepvariant_tmp/` need free space in the sample directory while the step runs
- GPU: optional, `DV_GPU=1` here and in `run-all.sh`, `--deepvariant_gpu` in Nextflow; only `call_variants` uses it ([DeepVariant and a GPU](troubleshooting.md#step-3-deepvariant-and-a-gpu))
- Time: see [Hardware and storage requirements](hardware-requirements.md#runtime-per-step)

## Output Interpretation
- **PASS** variants: high-confidence calls (~4.6M per 30X WGS sample)
- **RefCall**: a candidate DeepVariant did not call as a variant. Its GT may be 0/0 or ./., so it is not a confirmed reference genotype
- **LowQual**: low confidence
- **NoCall**: DeepVariant gave no genotype (GT ./.). Its VCF header says depth 0, but it also marks low-quality candidates that have reads this way (its own 1.10 test output has a NoCall with DP=44, GQ=3). Read it as "not genotyped", not as "no reads"
- GQ (Genotype Quality): higher = more confident
- DP (Read Depth): typical 25-35x for a 30X WGS sample

## Notes
- DeepVariant is the gold standard for SNPs/indels but does NOT detect:
  - Structural variants >50bp (use Manta, step 4)
  - Repeat expansions (use ExpansionHunter, step 9)
  - Copy number variants (use CNVpytor or GATK gCNV)
- bcftools can also call variants but is significantly less accurate than DeepVariant
- **The small model.** DeepVariant 1.8.0 added a small model, on by default in `run_deepvariant`, that calls the sites it finds easy and passes the rest to the full model. DeepVariant's release notes give a speed-up of about 1.7x (40% less runtime) for WGS with similar or better accuracy, and the flag `--disable_small_model=true` to turn it off. This pipeline runs DeepVariant 1.10.0 with the default, so the small model is on. On one real ~30x genome, a site whose alt reads came from contaminating cDNA was `RefCall` under DeepVariant 1.6 and `PASS` at a modest GQ under 1.10, with the same allele depths. We have not measured whether the small model caused that change, and the fixture has no such site. Turning the small model off would cost about the speed-up above, so the default stays. When such a site is a ClinVar hit, step 06's [cDNA read check](06-clinvar-screen.md#the-cdna-read-check) can flag it from the reads, whatever made it PASS
