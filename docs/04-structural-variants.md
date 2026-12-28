# Step 4: Structural Variant Calling (Manta)

## What This Does
Detects large DNA changes (>50bp) that DeepVariant misses: deletions, duplications, inversions, translocations, and insertions.

## Why
Structural variants, such as large deletions and duplications, cause many genetic diseases; they make up about a quarter of the rare gene-truncating variants in a typical genome ([gnomAD-SV, Collins et al. 2020](https://doi.org/10.1038/s41586-020-2287-8)), and many of them need a dedicated caller because standard SNP and indel callers miss them.

## Tool
- **Manta** (Illumina) — structural variant and indel caller

## Docker Image
- `MANTA_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Command
```bash
source versions.env   # from the repository root
REF_FASTA=reference/GRCh38_no_alt_analysis_set.fasta   # see 00-reference-setup.md#the-reference-path-on-every-page
SAMPLE=your_sample
GENOME_DIR=/path/to/your/data

THREADS=8

# Step 1: Configure Manta
docker run --rm \
  --cpus ${THREADS} --memory 16g \
  -v ${GENOME_DIR}:/genome \
  "${MANTA_IMAGE}" \
  configManta.py \
    --bam /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam \
    --referenceFasta "/genome/${REF_FASTA}" \
    --runDir /genome/${SAMPLE}/manta

# Step 2: Run Manta
docker run --rm \
  --cpus ${THREADS} --memory 16g \
  -v ${GENOME_DIR}:/genome \
  "${MANTA_IMAGE}" \
  /genome/${SAMPLE}/manta/runWorkflow.py -j ${THREADS}

# Step 3: Turn inversion breakend pairs into SVTYPE=INV records with the
# convertInversion.py, samtools, bgzip and tabix inside the Manta image, then
# check each one with og sv inv-filter, OwnGenome's static binary (bin/og,
# mounted at /pgp-bin; scripts/setup.sh --og builds it).
# Manta's own file is kept as diploidSV.raw.vcf.gz.
docker run --rm \
  -v ${GENOME_DIR}:/genome \
  -v "$PWD/bin:/pgp-bin:ro" \
  "${MANTA_IMAGE}" \
  bash -c 'set -euo pipefail
    L="$(dirname "$(readlink -f "$(command -v configManta.py)")")/../libexec"
    cd "$2"
    mv diploidSV.vcf.gz diploidSV.raw.vcf.gz
    mv diploidSV.vcf.gz.tbi diploidSV.raw.vcf.gz.tbi
    "$L/convertInversion.py" "$L/samtools" "$1" diploidSV.raw.vcf.gz > /tmp/converted.vcf
    /pgp-bin/og sv inv-filter diploidSV.raw.vcf.gz /tmp/converted.vcf | "$L/bgzip" -c > diploidSV.vcf.gz
    "$L/tabix" -f -p vcf diploidSV.vcf.gz' \
  _ "/genome/${REF_FASTA}" "/genome/${SAMPLE}/manta/results/variants"

# Output: diploidSV.vcf.gz (the structural variant calls)
```

`scripts/04-manta.sh` runs the same three steps. It reads the CPU count from `THREADS` (default 8) and the BAM from `${SAMPLE}/${ALIGN_DIR}/` (default `aligned`). With `MANTA_CALL_REGIONS` set to a bgzipped BED under `GENOME_DIR` (its `.tbi` beside it), Manta calls only those regions (`configManta.py --callRegions`), for example chr1-22, X and Y without the unplaced scaffolds and `chrEBV`. When Manta reported no inversion, the script copies `diploidSV.raw.vcf.gz` to `diploidSV.vcf.gz` instead of starting a container, and says so. It keeps a finished run only when its receipts, the `.ogkey` files beside the calls, fit. A receipt holds the checksums of the BAM, the reference, their indexes and the regions file, and the image. An interrupted run goes on when the receipt of its configured folder fits in the same way. In any other case the script moves `manta/` to `<sample>/previous/<time>/` and calls again. Delete that copy when you no longer need it. When only the conversion has to run again, the script replaces an older `diploidSV.vcf.gz` whose receipt shows that the script wrote it. Any other file of that name goes to `previous/<time>/` first. A finished result from an earlier version stays when its `manta/<sample>.done` names this BAM, and each run then says that its inputs are unknown and how to make it again. An unfinished run of an earlier version starts again.

### Inversions with one junction

Manta writes each inversion junction as two breakend records, flagged `INV3` or `INV5`. A balanced inversion has two junctions, one of each. `convertInversion.py` turns every pair into an `SVTYPE=INV` record from `POS` to `END`, a lone junction too, so a junction whose breakends lie 150 Mb apart became a 150 Mb inversion, and AnnotSV (step 5) annotated it over hundreds of genes. `og sv inv-filter` now reads Manta's file and the converted one and:

- marks an inversion `INV_JUNCTIONS=2` when the opposite junction is there too (an `INV5` record for an `INV3` one in the same Manta `EVENT`; failing that, one with `POS` and `END` each within 1,000 bp that has no partner of its own and no different `EVENT`, the nearest first, so each junction pairs with one other at most);
- marks one without it `INV_JUNCTIONS=1`. When it spans 1 Mb or more, it puts the two breakend records of Manta's file back in its place (each `INV_JUNCTIONS=1`), so no step reads it as a whole-span inversion;
- marks a lone junction shorter than 1,000 bp `INVDUP_CANDIDATE`: two breakends that close are more likely an inverted insertion or duplication than an inversion.

The step prints one line with the count of each kind (`Inversion check: ...`). A record it cannot read (fewer than 8 columns, or a `POS` that is not a whole number) stops it with exit 2, naming the file and line. The Nextflow `MANTA` process runs the same filter.

## Output
- `results/variants/diploidSV.vcf.gz` — main output: every SV call Manta scored and genotyped under its diploid model, with its FILTER (`PASS`, or the filters it failed, such as `MinQUAL`, `MinGQ`, `Ploidy`, `MaxDepth`, `NoPairSupport`), and with each inversion junction as one `SVTYPE=INV` record, except a lone junction of 1 Mb or more, which stays its two breakend records (see above); steps 15 and 22 read this file. Step 05 (AnnotSV) reads step 15's duphold-filtered calls (`duphold/<sample>_sv_filtered.vcf.gz`) first, and this file only when those are missing, have no `.tbi` or are older than it
- `results/variants/diploidSV.raw.vcf.gz` — the same calls as Manta wrote them, where each inversion junction is a pair of breakend (`SVTYPE=BND`) records
- `results/variants/candidateSV.vcf.gz` — unscored candidates, with no genotype: Manta neither scores nor filters them
- `results/variants/candidateSmallIndels.vcf.gz` — unscored, ungenotyped indel candidates (8-49 bp at Manta's default settings), meant as input to a small-variant caller such as Strelka2 (`--indelCandidates`); they are not variant calls, and no step reads them

## Important Notes
- `diploidSV.vcf.gz` is scored and filtered by Manta: read FILTER and use the `PASS` records (step 22 merges only records whose FILTER is `PASS` or `.`). Most `PASS` calls are still benign polymorphisms
- **Must run AnnotSV (step 5)** to classify pathogenicity
- Do not judge a call by its size alone. Large deletions and duplications are real in short-read genomes: gnomAD-SV found a rare SV of 1 Mb or more in about 4% of people (Collins 2020, PMID 32461652), and a larger copy change holds more genes, which makes it more likely to matter, not less (Riggs 2020, PMID 31690835). Check a deletion or duplication by its read depth: duphold ([step 15](15-duphold.md)) and CNVpytor ([step 18](18-cnvpytor.md)) show whether the depth falls or rises over it, and [step 35](35-paralogs.md) counts the copies of the loci in its catalog. An inversion or translocation does not change the depth: it needs both of its breakpoints (see the inversion check above) or another method. Confirm a large deletion or duplication that matters with a clinical test, such as a chromosomal microarray. A microarray does not see a balanced inversion or translocation: confirm one with a karyotype or FISH
