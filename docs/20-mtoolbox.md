# Step 20: Mitochondrial Variant Calling and Heteroplasmy Detection

## What This Does
Calls mitochondrial DNA variants with heteroplasmy fractions — detecting variants present in only a fraction of your mitochondrial copies. Uses GATK Mutect2 in mitochondrial mode. It also looks for single large mtDNA deletions with eKLIPse, counts the mtDNA copies per cell, and names the confirmed disease variants of a short curated list among the calls.

## Why
The main VCF (step 03) calls chrM as if it were a diploid nuclear contig. This step goes deeper, and step 12 then reads its calls for the haplogroup and the contamination check (run this step first):
- **Heteroplasmy detection**: Identifies variants present in only a fraction of mtDNA copies (clinically important for mitochondrial diseases)
- **Dedicated mitochondrial calling**: Mutect2's mitochondrial mode handles the unique properties of mtDNA (high copy number, circular genome, no recombination)
- **Low-level calls, within limits**: Mutect2 emits calls down to about 1% allele fraction (AF), but that is not a detection limit. In in-silico mixtures built from cell-line data, the gnomAD mtDNA study found sensitivity of 99% or more only from AF 0.05, and 32% at AF 0.01; those mixtures do not model NuMT misalignment. In its blood genomes it put NuMT misalignment at 43% or more of the calls from AF 0.01 to 0.05, and at about half of the calls at AF 0.01 ([Laricchia et al. 2022](https://doi.org/10.1101/gr.276013.121), Results and Discussion). The report counts heteroplasmy from AF 0.05 and flags calls under 0.10 (below). No detection limit has been validated in this pipeline, and the tissue sequenced (blood, saliva) changes what can be seen

## Tool
- **GATK Mutect2** (Broad Institute) in `--mitochondria-mode`
- **eKLIPse** ([dooguypapua/eKLIPse](https://github.com/dooguypapua/eKLIPse), AGPL-3.0, Goudenège et al. 2019, PMID 30393377) for large deletions, run as its own tool in its own container

> **Note:** This step was originally planned for MToolBox, but no working Docker image exists for MToolBox (see [lessons-learned.md](lessons-learned.md#mtoolbox-no-working-docker-image-exists)). GATK Mutect2 is the standard clinical alternative. The script is still called `scripts/20-mtoolbox.sh`; the name is historical.

## Docker Image
- `GATK_IMAGE`
- `EKLIPSE_IMAGE`: the BioContainers build of Bioconda's `eklipse` 1.8, pinned by digest. eKLIPse has no GitHub release and is no longer maintained; the Bioconda recipe builds upstream commit `3606cb2edac983d2623ddc667b49206c3d01373c` (2022-02-03) with three patches that port it to Python 3. The e2e case `tests/e2e/mito-extended-1-deletions.sh` reads the recipe inside the pinned build and checks that commit.
- `SAMTOOLS_IMAGE` for depth. `og` runs in `OG_IMAGE` (stock Ubuntu) for the copy number and the tables.

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Command
```bash
# Extract chrM reads
samtools view -b sorted.bam chrM > chrM.bam
samtools index chrM.bam

# Call variants in mitochondrial mode
gatk Mutect2 \
  -R reference.fasta \
  -I chrM.bam \
  -L chrM \
  --mitochondria-mode \
  --max-mnp-distance 0 \
  --read-filter MateOnSameContigOrNoMappedMateReadFilter \
  --read-filter MateUnmappedAndUnmappedReadFilter \
  --max-reads-per-alignment-start 75 \
  -O chrM_mutect2.vcf.gz

# The control region again on chrM rotated by 8000 bp (below)
og setup chrm-shift --fasta reference.fasta --out shifted/chrM_shifted.fasta \
  --intervals shifted/control.intervals
#   ... realign the chrM reads to it with GATK's BwaSpark, then Mutect2
#   -L shifted/control.intervals into shifted/shifted_mutect2.vcf.gz
og vcf shift-back --linear chrM_mutect2.vcf.gz \
  --shifted shifted/shifted_mutect2.vcf.gz --out shifted/merged_mutect2.vcf.gz

# Filter
gatk FilterMutectCalls \
  -R reference.fasta \
  -V shifted/merged_mutect2.vcf.gz \
  --stats chrM_mutect2.vcf.gz.stats \
  --mitochondria-mode \
  -O chrM_mutect2_fmc.vcf.gz

# Mask the six artifact-prone sites (a BED of m.301, m.302, m.310, m.316,
# m.3107 and m.16182; GATK's mitochondria pipeline does the same)
gatk VariantFiltration \
  -R reference.fasta \
  -V chrM_mutect2_fmc.vcf.gz \
  --apply-allele-specific-filters \
  --mask artifact_prone_sites.bed \
  --mask-name artifact_prone_site \
  -O chrM_mutect2_filtered.vcf.gz

# Mark possible NuMTs, given the median autosomal depth
gatk NuMTFilterTool \
  -R reference.fasta \
  -V chrM_mutect2_filtered.vcf.gz \
  --autosomal-coverage 30 \
  -O chrM_filtered.vcf.gz
```

Mutect2 runs with the read filters and the cap of Broad's mitochondria pipeline, on the linear chrM and in the shifted pass below. `MateOnSameContigOrNoMappedMateReadFilter` leaves out a read whose mate maps to another chromosome. Such a pair is the typical sign of a NuMT, a copy of mtDNA in the nuclear genome (below), and its chrM read carries the copy's bases, which look like low-level heteroplasmy. Mutect2's own read filters keep it. `MateUnmappedAndUnmappedReadFilter` leaves out an unmapped read and a paired read whose mate is unmapped, and `--max-reads-per-alignment-start 75` keeps up to 75 reads that start at one position (Mutect2's default is 50).

The script runs these steps: `./scripts/20-mtoolbox.sh your_sample`. Then it annotates every call with ClinVar and gnomAD (below).

### The shifted-reference pass for the control region

chrM is a circle, but GRCh38 writes it as a line from m.1 to m.16569. A read across the origin, where m.16569 joins m.1, aligns to neither end in full, so the control region around the origin is called from fewer and clipped reads. As Broad's mitochondria pipeline does, the step calls the control region (m.16025-16569 and m.1-575) a second time on chrM rotated by 8000 bp, where the origin lies in the middle:

1. `og setup chrm-shift` writes chrM of the reference rotated by 8000 bp (its base 1 is m.8001), with its `.fai`, and the control region in its positions (`chrM:8025-9144`). It runs in each sample's step, in under a second, so no setup step or extra reference file is needed. It refuses a chrM that is not the 16569 bp of the rCRS.
2. GATK realigns the chrM reads to it (`PrintReads` without duplicates, secondary or supplementary records, `RevertSam` grouped by name, then `BwaSpark` on local Spark: the GATK image has no `bwa` binary), and Mutect2 calls the control region on it. BwaSpark aligns the records two by two as pairs, so a read whose mate is not there is left out first. `RevertSam --SANITIZE` would do that too, but it re-encodes base qualities that are all Q31 or more as if they were the old phred+64 scale, so it is not used. When fewer than 90% of the reads are left as pairs, the pass fails: single-end, PacBio HiFi or ONT reads keep none, and the rotated pass would then drop the control region's calls. The public HG002 fixture keeps 98.8% (55,486 of 56,148 chrM reads). This container runs as root (`run_in --root`) and gives its files back to you when it ends: BwaSpark starts Hadoop's login, which needs a passwd entry for the user, and the GATK image has none for yours. Under Docker the Nextflow `MITO_VARIANTS` runs as root for the same reason and gives its work directory back to you when it ends, also when it fails. In both, the large files (the reads, their pairs, the realigned BAM) stay in the container's own `/tmp`, so even a container killed outright leaves only plain files that you can remove.
3. `og vcf shift-back` maps those calls back with `(pos - 1 + 8000) mod 16569 + 1`, so no chain file is needed, and merges them with the linear calls outside the control region. A rotated deletion of bases from m.1 onward, padded with m.16569 (`CG>C` at m.16569), is written at m.1 padded with the base after it (`GA>A`), as VCF writes a deletion at the start of a contig. Any other rotated call whose reference bases cross the origin, such as a deletion of bases on both sides of it, cannot be written on the linear chrM and is dropped. The linear pass's calls that start at the positions it covers are kept in its place, unless the rotated pass has its own call at that position, so such an event is not lost from both passes. The step log counts both. The merged VCF carries a `##og_shifted_pass=` header line, which the filters below keep.

FilterMutectCalls and NuMTFilterTool then run on the merged calls, with the linear pass's stats. `mito/shifted/` keeps the rotated calls and the merged ones; the BAMs never leave the container. Should any part of the pass fail, the step prints a `WARNING` and filters the linear calls alone, as before; the Nextflow `MITO_VARIANTS` does the same.

#### Follow-up for fallback before the pair count

The public test fixture did not reproduce the intermittent fallback before the pair count in two native arm64 Nextflow runs.
Both chrM cases run on every batch tip to detect a missing pair count or lost control-region calls.
Investigate the first failed command in the shifted pass if the warning returns without a count.
[Step 20 E2E case](https://github.com/GeiserX/OwnGenome/blob/main/tests/e2e/i411-chrm-shifted-ref-1-step20.sh), [Nextflow E2E case](https://github.com/GeiserX/OwnGenome/blob/main/tests/e2e/i411-chrm-shifted-ref-2-nextflow.sh).

### ClinVar and gnomAD beside each call

The step holds [the ClinVar lock](recheck.md#the-clinvar-lock) from its start, as step 6 does. A refresh of ClinVar waits until it ends, so the step cannot read a new VCF with an old index.

The last stage (`og mito annotate`, in `OG_IMAGE`) writes `${SAMPLE}_chrM_annotated.tsv`: one row per allele of the filtered VCF, with

- ClinVar's record of the same allele from `clinvar/clinvar_chr.vcf.gz`, the ClinVar file `setup.sh` installs: `clinvar_id`, `clinvar_significance` (CLNSIG), `clinvar_review` (CLNREVSTAT) and `clinvar_condition` (CLNDN);
- gnomAD v3.1's chrM sites of the same allele (`gnomad_mito/`, pinned in `versions.env`): `gnomad_af_hom` (the share of gnomAD's samples with the allele at 95% or more), `gnomad_af_het` (at 10% to 95%), `gnomad_max_hl` (the highest level gnomAD saw) and `gnomad_filter` (gnomAD's own site filter: `PASS`, or why gnomAD flagged the site, such as `indel_stack` or `npg`). The reports show a flagged site's frequencies with "filtered" and the filter beside them: gnomAD did not trust that site, so its frequencies are no plain population share.

Alleles are matched by position, REF and ALT after the bases they share are trimmed, so Mutect2's multi-allelic indels meet ClinVar's and gnomAD's single-allele records. An indel in a repeat can be written at any place in it, so an indel that finds no record that way is moved to the left end of its repeat on the rCRS (GRCh38's chrM) and matched there, on both sides. One C more in the m.311-315 tract then meets its record whether either side writes it m.310T>TC or m.315C>CC. An exact spelling wins over a moved one, and an allele whose REF, as written, is not the rCRS at its position is not moved. The table writes each call's position, REF and ALT trimmed as above (Mutect2's m.302 AC>ACC reads m.302 A>AC), never the moved spelling. A file that is not installed leaves its columns `.`, and the table's first lines say which. The reports list each PASS call that is heteroplasmic, or that ClinVar classes as anything but benign, with these columns. A ClinVar record with no classification (`not_provided`) is not a benign one: its call is listed too when the record names a condition, as "no classification provided". The reports also count the ClinVar pathogenic or likely pathogenic ones. A pathogenic or likely pathogenic record with no star (any review status below `criteria_provided`, such as `no_assertion_criteria_provided`, or none), or one whose only condition is a trait of cultured cells (chloramphenicol resistance), stays in the list with the reason it is not counted (`0-star ClinVar record (no assertion criteria)` only for the status `no_assertion_criteria_provided`; `no recognized nonzero ClinVar review status` for no status, `no_classification...` or a status the reader does not know), and it does not raise the live view's attention, even when the origin of the calls is unresolved.

Step 13's VEP annotates the main VCF, whose chrM records come from the nuclear caller: a heteroplasmic call only Mutect2 makes has no VEP record, so this step annotates its own calls. In the Nextflow pipeline `MITO_VARIANTS_ANNOTATE` does the same after `MITO_VARIANTS`, with the files of `--mito_clinvar` and `--gnomad_mito`; without them its table names each file as not given and leaves its columns `.`.

[MITOMAP](https://www.mitomap.org/) has the curated disease status of mtDNA variants. It stays a manual lookup: it answers scripted requests with a 403 and its redistribution terms are not settled, so no step reads it, and none of its tables is shipped.

### Confirmed disease variants

`assets/mito_confirmed.tsv` is a short list of mtDNA variants whose link to a disease is settled, one row each with its ClinVar variation id and the PubMed ids of the primary papers. The reports name every call of the list with its level (AF) and FILTER, whatever the filter says, so a confirmed variant is never hidden. The list holds five common point variants and the common deletion, so it is not a full screen: the reports label its count "Listed mtDNA disease variants" and say that other disease-causing mtDNA variants show only in the ClinVar pathogenic or likely pathogenic count, when ClinVar is annotated. The first rows:

| Variant | Gene | Disease | ClinVar | First described |
|---|---|---|---|---|
| m.3243A>G | MT-TL1 | MELAS; maternally inherited diabetes and deafness | 9589 | Goto 1990, PMID 2102678 |
| m.8344A>G | MT-TK | MERRF | 9579 | Shoffner 1990, PMID 2112427 |
| m.11778G>A | MT-ND4 | LHON | 9708 | Wallace 1988, PMID 3201231 |
| m.3460G>A | MT-ND1 | LHON | 9722 | Howell 1991, PMID 1928099 |
| m.14484T>C | MT-ND6 | LHON | 9688 | Johns 1992, PMID 1417830 |
| m.8470_13446del (4977 bp) | MT-ATP8 to MT-ND5 | Kearns-Sayre syndrome, CPEO, Pearson syndrome | 430680 | Schon 1989, PMID 2711184 |

`scripts/ci/build-mito-confirmed.sh --clinvar clinvar/clinvar.vcf.gz` writes the file: the curated part (the disease, the papers, a note on heteroplasmy) is a table in the script, and ClinVar gives the variation id, the gene and the HGVS name of the same allele. A deletion's genes are every rCRS gene it overlaps, from MITOMAP's gene coordinates in the script, because ClinVar's gene list for the common deletion leaves out MT-TR and MT-TS2. A variant ClinVar no longer holds, or no longer classes pathogenic, stops the build. Only those stable ClinVar fields go in, so any ClinVar release that holds the records writes the same file, and `--check` fails when the committed file is not what ClinVar gives. ClinVar writes the common deletion at the 3' end of its 13 bp repeat (m.8483_13459del); the file gives the left-aligned bases of ClinVar's VCF record (m.8470 to m.13446). To add a variant, add its row to the script's table and rerun it.

### Large deletions (eKLIPse)

A single large deletion removes several kilobases of the mtDNA in part of the molecules. It causes Kearns-Sayre syndrome, chronic progressive external ophthalmoplegia (CPEO) and Pearson syndrome; the commonest one, 4977 bp long, lies between two 13 bp direct repeats (Schon 1989, PMID 2711184). Short reads that cross the deletion's junction align on one side and are soft-clipped on the other. eKLIPse BLASTs the clipped parts against the mtDNA, keeps the breakpoints found from both sides, and gives each deletion's level: the share of the molecules that carry it, in %.

Stage 8 runs eKLIPse on the chrM reads of stage 1, against the rCRS GenBank file its image ships (GRCh38's chrM is the rCRS), with eKLIPse's default settings, and writes `${SAMPLE}_chrM_deletions.tsv` (`og mito deletions`): per deletion `bkp5` and `bkp3` (the last base kept before it and the first one kept after it, as eKLIPse writes them), the deleted length, the level and its forward and reverse strand estimates, the BLAST hits and depths at each breakpoint, and the repeat around it. eKLIPse's own files and its circular plot stay in `mito/eklipse/out/`.

The reports name a deletion of `assets/mito_confirmed.tsv` only when it is the same deletion: exactly the same length (4,977 bp for the common deletion, not one base more or less) and both ends shifted by the same amount within the direct repeat, since a deletion between two repeats can be written anywhere along them (for the common deletion, from m.8470_13446 to ClinVar's m.8483_13459). A deletion within 50 bp of both ends that is not the same one gets no name and no ClinVar ID: `summary.json` marks it `near_known`, and both reports say that its reported breakpoints do not establish a match to the listed deletion, that the catalog assigns it no ClinVar ID, and that the breakpoints need confirming (breakpoints from short reads can be imprecise). It is listed whatever its level. A `summary.json` written before this test may name the common deletion for a deletion that fails it; the reports check every named deletion again, by the same length and shift, and for one that fails they give no ClinVar ID, leave it out of the named count, and ask to collect the summary again. They list every named deletion, every deletion near a named one (`near_known`), and any other at a level of 1% or more, and count the rest. An empty table is not always a zero: when stage 7's copy-number table records no chrM reads, or fewer than 1,000 (about 9x at 150 bp), too few reads can span a junction, so the reports say large deletions were not assessed and give the read count. Whether a deletion is the sample's own is a separate question from whether its breakpoints match: a near or older-summary row keeps the unresolved-origin warning. A named row marks it `origin_unresolved`, and a near row marks it `near_origin_unresolved`. Readers older than `near_known` take `origin_unresolved` on a deletion as the named deletion's, so they would call a near one disease-associated; they ignore the near field.

**Blood often lacks the deletion.** In Kearns-Sayre syndrome and CPEO a single deletion is often found in muscle and not in blood; in Pearson syndrome it is in blood (GeneReviews, PMID 20301382; Moraes 1989, PMID 2541333). A blood genome with no deletion does not rule one out; a muscle biopsy is the usual sample to test.

### mtDNA copy number

Stage 7 reads the read counts of the BAM index (`samtools idxstats`): chrM reads per base over the reads per base of chr1-22, times 2 for the two nuclear copies, is the number of mtDNA copies per cell (`og mito copies`, `${SAMPLE}_mtdna_copies.tsv`; it reads chrM under any of the names `chrM`, `MT`, `chrMT` and `M`). It is the depth ratio that whole-genome studies use (Ding 2015, PMID 26172475; Longchamps 2020, PMID 32004343). The counts include duplicates and reads of any mapping quality, on chrM and the autosomes alike. The lengths are the full contig lengths of the index, assembly gaps (N) included: about 119 Mb of GRCh38's 2,875 Mb of chr1-22 is gap, where no read maps, so the autosomal reads per base come out about 4% low and the copy number about 4% high. A method that counts over non-gap bases (fastMitoCalc, Qian 2017, PMID 28453676) gives a number about 4% lower for the gaps alone. Dropping duplicates as well can move the number either way: it goes up when chrM reads have a lower duplicate rate than the autosomal reads, and down when they have a higher one. Under 20 reads per kb of autosome (about 3x at 150 bp reads) the BAM is a slice, a panel or a shallow genome, and the number is not assessed. The number is meant for whole-genome BAMs. With `MODEL_TYPE=WES`, step 03's setting for an exome, the step passes `--model-type WES` and the table reads `not assessed` with the reason `exome`: an exome's autosomal reads lie inside its capture, not spread over chr1-22, so their reads per base do not measure the nuclear depth and the ratio does not measure copies (Longchamps 2020 had to correct exome estimates for capture efficiency, and they still followed the known correlates of copy number less well than whole-genome ones). An exome run without `MODEL_TYPE=WES` can pass the floor and is not told apart. The Nextflow pipeline with `--model_type WES` does not run the copy number. The copy number depends on the tissue, and in blood on the mix of cells, and on the library, so it compares samples of one kind only.

The copy-number catalog (`bin/cn_loci.tsv`, [docs/cn-loci.md](cn-loci.md)) has no row for it yet: its engine reads targets and controls on one contig, and this ratio needs controls on the autosomes.

### NuMTs

NuMTs are copies of mitochondrial DNA in the nuclear genome. Their reads can map to chrM and look like low-level heteroplasmy. GATK's NuMTFilterTool marks an allele `possible_numt` when its depth is no more than such copies could give at the sample's autosomal depth. The script reads the median autosomal depth from step 16b's mosdepth output (`mosdepth/<sample>.mosdepth.summary.txt` and `.global.dist.txt`), so run step 16b first; `AUTOSOMAL_COVERAGE=30` sets it by hand. Without either, the filter runs at depth 0 and marks nothing. The step then prints a `WARNING`, and the annotation table gets a `# numt` header line that reads `NuMT filter used a default depth` (`og mito annotate --numt-default`). The Nextflow `MITO_VARIANTS` runs the same filter with the same depth, read from `MOSDEPTH`'s output when `mosdepth` is in `--tools` (a default tool). Without it the depth is 0: the run prints a warning on the console when it starts, and `MITO_VARIANTS_ANNOTATE` writes the same `# numt` line. A depth that was measured but is under 1, as on an exome whose reads lie inside its capture, leaves the filter marking nothing at 0 and at most an allele with one alternate read between 0 and 1: step 20 and `MITO_VARIANTS_ANNOTATE` (from `MITO_VARIANTS`'s `<id>_chrM_numt_depth.txt`) pass the measured depth to `og mito annotate --numt-depth`, which then adds a `# numt` line that reads `NuMT filter ran at depth <depth>` and says which of the two it was (in both paths). `summary.json` keeps the line as `annotation.numt`, and both reports and the live page print it beside the annotation, with a warning that low-level heteroplasmy can then come from nuclear copies of mtDNA.

## Output
- `${SAMPLE}_chrM_mutect2.vcf.gz` — Raw mitochondrial variant calls on the linear chrM, with its `.stats`
- `shifted/shifted_mutect2.vcf.gz` — raw calls of the control region on the rotated chrM, in its positions; `shifted/merged_mutect2.vcf.gz` — those calls mapped back, merged with the linear ones outside the control region (the bash step only; Nextflow keeps them in its work directory)
- `${SAMPLE}_chrM_mutect2_filtered.vcf.gz` — after FilterMutectCalls and the artifact-prone site mask
- `${SAMPLE}_chrM_filtered.vcf.gz` — after FilterMutectCalls, the mask and NuMTFilterTool, with PASS or the reasons a call failed (`possible_numt` and `artifact_prone_site` among them); the file the reports and step 12 (haplogroup, haplocheck) read. At multiallelic sites the VCF can say PASS even when individual alternates fail. The annotation table and step 12 use each alternate's own filter
- Each variant includes an `AF` (allele fraction) field indicating heteroplasmy level
- `${SAMPLE}_chrM_annotated.tsv` — each allele of the filtered VCF with its FILTER, AF, ClinVar record and gnomAD v3.1 frequencies (above)
- `${SAMPLE}_mtdna_copies.tsv` — the mtDNA copy number per cell, or why it was not assessed (from `${SAMPLE}_idxstats.txt`)
- `${SAMPLE}_chrM_deletions.tsv` — the large deletions eKLIPse found; `eklipse/out/` holds eKLIPse's own output. Should eKLIPse exit 0 without writing its `eKLIPse_deletions.csv`, the step warns and writes no table, and the report says the deletions were not looked for

## Interpreting Heteroplasmy
| AF Level | Meaning |
|---|---|
| 0.95 and above | Homoplasmic — effectively fixed variant; not in the heteroplasmic count |
| 0.10 to under 0.95 | Heteroplasmic — mixed population, clinically significant threshold varies |
| 0.05 to under 0.10 | Low level — counted as heteroplasmic and flagged `low_af`. In blood genomes these are often NuMT reads or technical artefacts; confirm before reading one as biological, although true low-level heteroplasmy exists |
| under 0.05 | Not counted as heteroplasmic, so not in `heteroplasmic_sites` or `heteroplasmic_low_af`. A call named in the annotation list (below) still carries `low_af` on its row. Sensitivity falls here and NuMT false positives are common. A call of `assets/mito_confirmed.tsv`, or one with a ClinVar class other than benign, is still named with its AF. A call whose allele-specific filter could not be resolved is named only when it is pathogenic or likely pathogenic |

Step 07 reads these calls for the aminoglycoside risk gene MT-RNR1: a PASS allele PharmCAT names (m.1555A>G, m.1494C>T and others) at AF 0.05 or more is passed to PharmCAT, heteroplasmic or not, because CPIC sets no heteroplasmy level at which aminoglycosides are safe ([Pharmacogenomics](07-pharmacogenomics.md#input-the-preprocessor-or-pharmcat-refuses)).

Count only PASS calls: a call marked `possible_numt` or with another filter is not evidence of heteroplasmy. Without the shifted-reference pass, calls near the two ends of the control region (m.1-500 and m.16000-16569) are less reliable: the reference is circular, so reads that span its end align poorly at both edges.

PASS alone does not make a call reliable, so `summary.json` flags two kinds of heteroplasmic call and keeps both in the count:

- `origin_edge`: the bases the call changes touch m.1-500 or m.16000-16569, the edges above. Only when the calls have no `##og_shifted_pass=` line, so only when the shifted-reference pass did not run: after it, no call sits next to a reference end, and step 20's section of `summary.json` names the pass in `shifted_pass`. One exception keeps the flag after the pass: where a rotated call across the origin is dropped and the rotated pass has no call of its own, `og vcf shift-back` keeps the linear call and tags it `OG_LINEAR_PASS` in INFO, and such a call keeps `origin_edge`.
- `low_af`: the AF is under 0.10, the low-level range above. NuMT reads that the filter missed look like calls in this range.

Each entry of `heteroplasmic_sites` carries both flags, and `heteroplasmic_origin_edge` and `heteroplasmic_low_af` count the flagged ones beside the `heteroplasmic` total. Each entry, and each count, is one passing alternate allele at its own AF: a multiallelic site with alleles at AF 0.90 and 0.08 gives two entries, the second with `low_af`. The poly-C alleles of one site stay one length-heteroplasmy entry. The rows of the annotation list carry the same two flags, so a ClinVar class on a flagged call reads as a class on a less reliable call. On those rows `origin_edge` is set for any listed call, homoplasmic or not, and `low_af` for any listed call with an AF under 0.10, including one under the 0.05 floor of the `heteroplasmic` count (`heteroplasmy_floor`): a ClinVar pathogenic call is listed at any AF, and one at 0.03 is less reliable than one at 0.07, not more. A flag never removes a call: the ClinVar pathogenic count and the confirmed variants still name it. A PASS m.3243A>G at AF 0.07 carries `low_af` and stays in both.

A third flag, `artifact_prone`, is set only when true: the call's reference bases, anchor base included, overlap m.301, m.302, m.310, m.316, m.3107 or m.16182. At these six sites the sequence context makes real variants hard to tell from technical artifacts, and GATK's mitochondria pipeline and gnomAD filter every call there ([Laricchia et al. 2022](https://doi.org/10.1101/gr.276013.121)). Step 20 masks them the same way: GATK's VariantFiltration gives a call there FILTER `artifact_prone_site`, in the script and in the Nextflow `MITO_VARIANTS`. At a site with two or more alternate alleles GATK marks each masked allele in `AS_FilterStatus`, so each allele is read by its own entry. `summary.json` reads a call whose only filter is `artifact_prone_site`, and a PASS call at one of the sites in a VCF from before the mask, flags it, counts it in `heteroplasmic_artifact_prone` and names the sites in `artifact_prone_sites`. Unlike the other two flags, these calls are not in the `heteroplasmic` count (nor, when masked, in `pass`): such a call is more often technical than real. They stay in `heteroplasmic_sites` with the flag, because a listed site can still carry a real variant. The annotation list keeps a masked call too, with the flag and `filter: artifact_prone_site`, but a masked call is not in the ClinVar pathogenic count. A call at m.310 lies inside the m.303-315 poly-C tract, so it goes to the list of length variants below instead, also out of the count.

Length variants in the D-loop length-variable tracts are common and often read as a mix of lengths: the poly-C tracts (m.303-315 and m.16184-16193), one C more or less, the AC repeat (m.514-524, which holds the common m.523-524 AC deletion) and the C run at m.568-573. The reports list them as "length heteroplasmy in the D-loop length-variable tracts" and leave them out of the heteroplasmic count. A call counts as in a tract when the bases it changes (an indel: the bases after its anchor base) overlap one. In the AC repeat and the m.568-573 C run only an indel that lies inside the repeat counts; a base change there, such as m.516C>T, stays in the heteroplasmic count. A base change inside a poly-C tract, such as m.16189T>C, is not a length variant, but a mixed call inside a C run is often misaligned reads, so it stays in that list, out of the count: `summary.json` marks it `substitution`, and the reports then name the list "calls in the D-loop length-variable tracts (length variants and substitutions)" and mark the call as a substitution.

## Runtime
1 to 2 minutes per sample through the pipeline, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)), before eKLIPse and the shifted-reference pass were added; eKLIPse's run on a whole genome's chrM reads has not been timed yet. The shifted-reference pass took about 3 minutes on 4 CPUs for the 2.5 million chrM reads of the public HG002 35x genome (about 18,000x on chrM), where the linear Mutect2 took about 6.

In the Nextflow pipeline `MITO_DELETIONS` runs stages 7 and 8 on the same BAM, beside `MITO_VARIANTS`, whenever `mito_variants` is in `--tools`. As in the script, an eKLIPse error or a run with no CSV leaves no deletion table and keeps the copy number; the report then says the deletions were not looked for.

## Notes
- `--mitochondria-mode` disables several filters inappropriate for mtDNA: no germline filtering, adjusted LOD thresholds, handles high copy number.
- `--max-mnp-distance 0` prevents merging nearby variants into multi-nucleotide polymorphisms.
- The GATK Docker image is large (~2.2 GB) but well-maintained and versioned.
- Disease annotation: ClinVar and gnomAD come with the step (`${SAMPLE}_chrM_annotated.tsv`); [MITOMAP](https://www.mitomap.org/) is a manual lookup in a browser, as it refuses scripted requests.
- The heteroplasmy level at which a variant causes disease differs by variant and by tissue, and no fixed blood level sets it. For m.3243A>G (MELAS, maternally inherited diabetes and deafness) the level in blood is often lower than in muscle or urine and falls with age, and it can be undetectable in blood in an affected person. A low blood level therefore does not rule out the disease; a clinician can test urine or another tissue.

## What is not done, and why

- **mtDNA-Server 2 (or mutserve) in place of this step.** Both were last released in December 2024 (mtDNA-Server 2.1.16, mutserve 2.0.3). The cheaper fix for the main source of false heteroplasmy, NuMT reads, is in place (NuMTFilterTool above), and haplocheck, the contamination check of the mtDNA-Server tools, runs in step 12 on these calls.



If Haplocheck reports mixed mitochondrial lineages, the reports retain disease-associated observations and their measured allele fractions with an unresolved-origin warning. These observations do not count as disease alleles attributable to the sample. Haplocheck cannot determine which lineage carries a particular allele from its fraction alone. A large deletion near a listed one, whose breakpoints do not match it, keeps the same warning but is not named or called disease-associated.
