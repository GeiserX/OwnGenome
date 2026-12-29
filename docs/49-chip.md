# Step 49: Clonal Haematopoiesis (CHIP)

## What This Does

Looks for mutations that blood stem cells acquired during life and that now sit in a clone of the blood: clonal haematopoiesis of indeterminate potential (CHIP). It calls low-VAF changes in 13 CHIP genes (DNMT3A, TET2, ASXL1, JAK2, TP53, PPM1D, SF3B1, SRSF2, U2AF1, CBL, GNB1, IDH1, IDH2), keeps the ones in a narrow set of each gene's best-known classes, and says how small a clone it could have found at the sample's depth. Opt-in.

This is not a diagnosis. CHIP becomes common with age, and most people who have it never get a blood cancer.

## Why

A whole genome from blood holds the blood's acquired mutations as well as the inherited ones. Jaiswal et al. found such mutations in 9.5% of people aged 70 to 79 in exome data of 17,182 people, most of them in DNMT3A, TET2 and ASXL1, and they were linked to a higher risk of blood cancer, of coronary heart disease and of death (PMID 25426837; Genovese et al., PMID 25426838, found the same for blood cancer and death; Jaiswal et al. 2017, PMID 28636844, for coronary heart disease). Bick et al. found CHIP in 4,229 of 97,691 whole genomes of the TOPMed programme (PMID 33057201). The term CHIP and its threshold, a VAF of at least 2% in a gene recurrently mutated in blood cancers, are from Steensma et al. (PMID 25931582).

The germline caller of step 3 is built for 50% and 100% alleles and does not report a change carried by a few reads. Step 29 runs Mutect2 on these genes but leaves its calls unread. This step reads them.

## Tool

- GATK Mutect2, tumour-only, then LearnReadOrientationModel and FilterMutectCalls; GetPileupSummaries and CalculateContamination for the contamination estimate
- bcftools csq, which names each change on the gene's MANE Select transcript, and bcftools mpileup for the depth
- `og chip prepare` and `og chip report` (the Rust binary `og`, `rust/crates/og-chip`), applying the gene table `assets/chip_genes.tsv`; `og chip check-table` checks that table

## Docker Image

- `GATK_IMAGE`, `BCFTOOLS_IMAGE` and `OG_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tags.

## Input

- `${SAMPLE}/aligned/${SAMPLE}_sorted.bam` with its `.bai` (`ALIGN_DIR` as for the other BAM steps)
- the reference with its `.fai` and `.dict`
- Ensembl's GRCh38 gene annotation, `reference/ensembl/Homo_sapiens.GRCh38.<release>.chr.gff3.gz` (`ENSEMBL_GFF_RELEASE` in `versions.env`, about 110 MB). Install it once with `./scripts/setup.sh --chip-data "${GENOME_DIR}"`; it is checked against `ENSEMBL_GFF_SHA256`.
- Optional, and the same files as [step 29](29-mutect2-somatic.md): gnomAD's AF-only germline resource `somatic/af-only-gnomad.hg38.vcf.gz` and a panel of normals `somatic/1000g_pon.hg38.vcf.gz`, each with its `.tbi`. Without gnomAD, inherited variants are left out by their VAF only.
- Optional, and recommended together with gnomAD: step 29's common-sites VCF `somatic/small_exac_common_3.hg38.vcf.gz` with its `.tbi` ([step 29](29-mutect2-somatic.md) says how to download it). With it the step estimates how much of the sample is another person's DNA and FilterMutectCalls reads that estimate. Without it the log says there is no contamination estimate, and a contaminant's alleles can pass as a small clone. With it but without gnomAD the log warns that the estimate changes few calls (step 2 below says why).

## Command

```bash
./scripts/setup.sh --chip-data "${GENOME_DIR}"      # once
./scripts/setup.sh --somatic-data "${GENOME_DIR}"   # once, optional and recommended: gnomAD, the panel of normals, the common sites
./scripts/49-chip.sh your_name
```

With `run-all.sh`: `TOOLS=...,chip`. It is opt-in, so a run lists step 49 only when `TOOLS` names it, and it is skipped without a BAM or without the annotation. In the Nextflow pipeline: `chip` in `--tools` with `--chip_gff` (and optionally `--chip_germline_resource`, `--chip_pon` and `--chip_common_sites`; `run-all.sh` passes each one installed under `somatic/`), processes `CHIP_PREPARE`, `CHIP_MUTECT2`, `CHIP_ANNOTATE` and `CHIP_REPORT`. `CHIP_GENES=FILE` runs the script with another table in the same layout. A change on chrX outside the pseudoautosomal regions is judged at 4% VAF in a male, who has one copy of chrX (WHO fifth edition, Khoury et al. 2022, PMID 35732831), so give the sex: the script's second argument (`male` or `female`, else the sex `run-all.sh` was given), or the samplesheet's `sex` in Nextflow. With no sex such a call keeps the 2% cut and its note says so. The shipped table has no gene on chrX.

## How it decides

1. For each gene of `assets/chip_genes.tsv` the step takes the transcript Ensembl tags `MANE_Select`, and calls inside its coding exons, 10 bases wider on each side so the splice donor and acceptor sites are in. That is 162 exons and about 35 kb with Ensembl 116.
2. Mutect2 calls in tumour-only mode, with the read orientation model, and with gnomAD and the panel of normals when they are installed. With the common-sites VCF, GetPileupSummaries counts the reads at every one of its 59,295 sites across the genome, CalculateContamination estimates from them how much of the sample is another person's DNA, and FilterMutectCalls gets that estimate (`--contamination-table`). Another person's DNA adds its own alleles at a low VAF, the VAF of a small clone; with the estimate, FilterMutectCalls marks a call that contamination explains `contamination`, and the call reads `filtered`. The pileups do not stop at the CHIP exons, as in step 29: the exons hold 8 of the 59,295 sites, too few for an estimate. FilterMutectCalls weighs each allele by its population frequency, which Mutect2 takes from gnomAD, so the estimate does its work only with gnomAD installed too. On public data (GIAB's HG002 reads with HG005's reads mixed in, 19,365 of 209,006 reads, over DNMT3A, SF3B1 and IDH1 and 450 windows around common sites on chr2), CalculateContamination read 0.147 (error 0.023) for the mix and 0.006 for HG002 alone. With gnomAD, the mix had 35 PASS calls without the estimate and 4 with it, as many as HG002 alone; without gnomAD the estimate removed none of them. Step 33's VerifyBamID2 gives a second, separate estimate (FREEMIX).
3. Each call that changes the protein is put in the gene's class from the table:

| Gene | Counted | Source (PMID) |
|---|---|---|
| DNMT3A | truncating anywhere; missense at R882 | 25426837, 21067377 |
| TET2 | truncating anywhere | 25426837, 19474426 |
| ASXL1 | truncating in the last two exons, 12 and 13 (11 and 12 in the older transcript numbering of the CHIP studies) | 25426837, 19388938 |
| JAK2 | V617F | 25426837, 15858187 |
| TP53 | truncating anywhere; missense only when on the curated TP53 list of [Vlasschaert et al. 2023](https://doi.org/10.1182/blood.2022018825) (285 changes, pinned at commit 8af2f67 of [the authors' filter](https://github.com/briansha/Annovar_Whitelist_Filter_WDL)). Another missense change, even in the DNA-binding domain, is not counted: some there keep p53 working, such as N235S, which the ClinGen TP53 expert panel classifies benign | 25426837, 8023157, 36652671 |
| PPM1D | truncating in the last exon (6) | 23242139, 29954749 |
| SF3B1 | missense at K666 and K700 | 21995386, 23335386, 25426837 |
| SRSF2 | missense at P95, and the recurrent in-frame deletion P95_R102del (c.284_307del, this exact allele only) | 21909114, 23335386 |
| U2AF1 | missense at S34 and Q157 | 22158538, 23335386 |
| CBL | missense candidates at residues 366 to 420 in the studied linker and RING-finger region ([UniProt P22681](https://www.uniprot.org/uniprotkb/P22681/entry)) | 19620960, 19276253 |
| GNB1 | missense at K57 | 25485910 |
| IDH1 | missense at R132 | 19657110, 26016821 |
| IDH2 | missense at R140 and R172 | 20171147, 26016821 |

"Truncating" is a frameshift, a stop gained, or a change of a splice donor or acceptor site. Every codon and exon is numbered on the MANE Select transcript; the residue at each hotspot was checked against Ensembl's protein sequence of that transcript. These are the best-known classes only, narrower than the variant lists of the large CHIP studies: a change outside them is listed as `other_change` and not counted.

4. Each change then gets a status:

| Status | Rule |
|---|---|
| `high_fraction_hotspot` | A named hotspot at 35% VAF or above, with at least 5 reads with the change and depth of at least 20. Only `PASS` or `germline` alone qualifies. The report preserves the filter and lists the change separately for review because its origin is unresolved |
| `filtered` | FilterMutectCalls did not pass it; its filters are in the `note` column. At a site with two or more alternate alleles, FilterMutectCalls passes the site when one allele passes, so each allele is judged by its own entry in `AS_FilterStatus`. Only an entry of `SITE` passes an allele. An allele of a split site with no entry of its own, or with no `AS_FilterStatus` at all, reads `allele_status_unknown` and is not counted. An entry that is not `SITE` and not a list of filters, such as `PASS`, reads `allele_status_unknown:` followed by the entry, and is not counted either |
| `low_support` | fewer than 3 reads with the change |
| `likely_germline` | Other calls at 35% VAF or above. This legacy status marks an exclusion from the count. The fraction alone cannot distinguish a large clone from a constitutional variant |
| `low_vaf` | VAF under 2%, the VAF that defines CHIP (Steensma et al., PMID 25931582), or under 4% for a change on chrX outside the pseudoautosomal regions in a male. Not counted |
| `chip` | passed FilterMutectCalls, in the gene's class, VAF from 2% to under 35%, at least 3 reads with the change |
| `other_change` | a protein change outside the gene's class |

The rules are tested in that order, so a call is `low_vaf` only when it passed the filters and has 3 reads. Synonymous, intronic and UTR changes are left out.

A `chip` row is a possible finding, not a diagnosis, and its `note` starts with `possible clonal haematopoiesis (not a diagnosis)`, then the class rule it matched. CHIP itself is a clinical term: it also needs no unexplained low blood count and no diagnosed blood disorder. A low count with a known cause does not rule CHIP out; a clone with a persistent low count that has no other cause can be CCUS (clonal cytopenia of undetermined significance), but only after a haematologist has excluded a defined myeloid neoplasm, such as a myelodysplastic syndrome. A genome cannot tell these apart.

Two rules guard against sequencing artifacts, as in the CHIP curation of Vlasschaert et al. (PMID 36652671). FilterMutectCalls needs reads with the change on both strands (`--min-reads-per-strand 1`): a change on one strand only is filtered `strict_strand` and reads `filtered`. And ASXL1 has a run of 8 G in exon 13 (chr20:32,434,639-32,434,646) where PCR and sequencing add or drop a G. One G less, c.1934delG (p.G645Vfs*58), was an artifact at every VAF in that study's exome data, and one G more, c.1934dupG (p.G646Wfs*12), was real only from 10% VAF. A passing call of the deletion, or of the duplication under 10%, gets the status `artifact_prone`, tested after `low_vaf`: it is listed and not counted, and its `note` says a clinical test can confirm it.

5. A `chip` call whose reads also fit an inherited heterozygous variant keeps its status and gets one more sentence in its `note`: `10 of 30 reads also fit an inherited heterozygous variant`. Every counted call at a VAF of 25% or more gets it, at any depth. A call under 25% gets it when a binomial count at 50% says so: the reads fit when at least 1 in 100 inherited heterozygous variants at that depth would show as few reads with the change, or fewer. At 20x that is 5 reads of 20 and up (25%), and at 21x it is 5 of 21 and up (23.8%). At greater depths it takes 25% or more. The 25% rule is there because real inherited variants spread wider than a binomial count at 50% allows: reference bias pulls them under 50%, and indels and hard exons spread them further. From about 40x the binomial alone would leave an inherited variant read at 30% to 34% without the sentence. These calls stay counted, because a real clone at a VAF of 25% to 35% looks the same, and the step's log line counts them apart: `2 CHIP calls in 13 genes (possible clonal haematopoiesis, not a diagnosis; 1 of them also fits an inherited variant; ...)`.

6. A `chip` call with fewer than 5 reads with the change, or a depth under 20x, also keeps its status and gets one more sentence in its `note`: `weak support, 3 reads with the change at 30x: calls with fewer than 5 reads or under 20x are more often sequencing artifacts; a targeted deep test can confirm it`. This is a different risk from the read-support limit below. The limit is about sampling: how often a real clone shows 3 reads. This sentence is about artifacts: a change on 3 or 4 reads is more often a sequencing error that passed the filters. In the curation of Vlasschaert et al. (PMID 36652671), an estimated 5-25% of the calls on 3 reads were false in PCR-free 40x genomes, and more in PCR-amplified exomes; that curation also needed a depth of 20.

## The read-support limit

Here and below, the coding bases are those of the calling BED: each coding exon with 10 bases on each side for the splice sites (step 1), so they include about 3 kb of splice-site sequence among the 35 kb. The step counts the depth of each coding base with bcftools mpileup: mapping quality 20 and up, base quality 10 and up, unmapped, secondary, QC-failed and duplicate reads left out, and the reads of a pair that is not properly paired kept (`-A`), as Mutect2 keeps them. Mutect2 has read filters of its own as well (read length, CIGAR and others), so this depth is close to the reads the caller used, not the same count. A base with no pileup line has depth 0.

Each gene then gets a read-support limit: the smallest VAF at which a clone shows at least 3 reads with the change 8 times in 10, averaged over the gene's assessed bases, each at its own depth (a binomial count per base). The assessed bases are the gene's coding bases, except for a hotspot-only gene (below). A base the run did not read counts as a base where no clone can show. With every base at one depth, the limit is about 20% at 20x, 14% at 30x, 10% at 40x, 7% at 60x and 4% at 100x. Uneven depth raises it: half the bases at 20x and half at 40x give about 16%, where the mean of 30x would say 14%.

A hotspot-only gene is the exception. Its counted changes can sit only at named codons (no truncating change counts, and every missense rule is a codon or an exact change: JAK2 V617F, SF3B1, SRSF2, U2AF1, GNB1, IDH1 and IDH2). So its assessed bases are the three bases of each hotspot codon, not its coding bases. Each hotspot codon gets its own limit and status over its three bases. The worst hotspot sets the gene's: the highest limit, none when one hotspot has none, and the worst status. A hotspot codon the coding sequence does not hold counts as three unread bases. So JAK2 read at 30x everywhere but shallow at V617F reads `too_shallow`.

It is a read count, not the caller's sensitivity. Mutect2's model and FilterMutectCalls can still reject a change that 3 reads carry, so they find fewer clones than the limit says. No call at or above 35% enters the CHIP count, even when a supported hotspot is shown separately for review. At low depth a clone near the limit often reaches that fraction by chance. With every base at one depth, a clone at the limit gives a counted call about 8 times in 10 at 25x and up, 7 in 10 at 20x, 6 in 10 at 15x and under 5 in 10 at 12x. At 11x and under, the limit itself is 35% or more, so the gene gets no limit.

The status of each gene, over its assessed bases (its coding bases, or its hotspot codons' bases for a hotspot-only gene):

| Status | Rule |
|---|---|
| `covered` | some VAF under 35% reaches 8 in 10; `detection_limit_vaf` holds it |
| `partly_covered` | some assessed bases have 3 reads or more, but too few: no VAF under 35% reaches 8 in 10 (a fifth of the bases or more under 3 reads is enough, and so is every base at 10x). No limit |
| `too_shallow` | no assessed base has 3 reads. No limit |
| `not_on_reference` | none of its coding bases is on the reference |

`detection_limit_vaf` is rounded up at the third decimal, so a clone at the written VAF reaches 8 in 10 (0.138 at 30x, where the limit is 0.1373). The stated limit of the run is the median of the covered genes' written limits. The step's log line, the summary (`median_limit`) and both reports give that one figure, with the median of the covered genes' mean depths. The live page's chart draws each gene's own read-support limit; a call below its gene's limit came from a site with more reads than the gene's average, or showed enough changed reads by chance.

Three more columns help to find a gene with a region the run did not read:

- `callable_fraction`: the share of the gene's assessed bases with 10 reads or more.
- `assessable_fraction`: the share of its assessed bases where a clone at the stated limit, as written, shows 3 reads 8 times in 10. The limit is an average over bases, so a gene read near the median depth has only part of its bases at full power, often under half. Compare genes by it: a gene far below the others has bases the run did not read. Empty when no gene is covered.
- `hotspot_depth`: for each named codon of the gene's class, the fewest reads at any of its three bases, such as `S34:30,Q157:0` for U2AF1. Under 3 reads no clone can show the 3 reads a call needs, so that codon is not assessable. `-` instead of a number means that the transcript's coding sequence does not hold the codon. Empty for a gene with no named codon. DNMT3A has a named codon (R882) but also counts truncating changes, so its limit, status and shares stay over all its coding bases.

For a hotspot-only gene both shares are over its hotspot codons' bases, not its coding bases. `coding_bases` stays the count of all its coding bases, so a full share there does not say the rest of the gene was read, and a low share does not say the rest was missed: U2AF1 with S34 covered and Q157 unread has an `assessable_fraction` of 0.500 and reads `too_shallow`, even when nearly every other coding base is covered.

A coding base that two genes of the BED share counts for the limit and both shares of each gene. Its depth counts in the mean depth of only the last of them in the BED, as before. The CHIP genes' exons do not overlap, so this matters only for a BED of your own with overlapping or padded rows.

So at the depth of a usual 30x genome, a clone has to hold about 14% of the alleles to show its reads reliably. CHIP starts at 2%, so a clone between 2% and the limit is likely missed: a result with no call does not rule out CHIP. A gene whose depth is far below the genome's (reads that map with low quality there) gets a higher limit, `partly_covered` when part of it has no reads, or `too_shallow`.

## Output

| File | Contents |
|---|---|
| `chip/${SAMPLE}_chip.tsv` | one row per protein change in a CHIP gene: `gene`, `chrom`, `pos`, `ref`, `alt`, `consequence`, `protein_change` (for example `R882H`, `Q1200fs`), `exon`, `vaf`, `alt_reads`, `depth`, `filter`, `status`, `class` (truncating, missense or inframe_deletion, for a change in the gene's class), `note` |
| `chip/${SAMPLE}_chip_depth.tsv` | one row per gene: `transcript`, `chrom`, `coding_bases`, `mean_depth`, `detection_limit_vaf` (the read-support limit), `status` (covered, partly_covered, too_shallow, not_on_reference), `callable_fraction`, `assessable_fraction`, `hotspot_depth`, `filters` (the filters Mutect2 had: `none`, or a comma list of `gnomad`, `pon` and `contamination`; the same on every row) |
| `chip/${SAMPLE}_chip_filtered.vcf.gz` | Mutect2's calls after FilterMutectCalls |
| `chip/${SAMPLE}_chip.gff3`, `chip/${SAMPLE}_chip.bed` | the transcripts and exons it called on (the bash step) |
| `chip/${SAMPLE}_chip_contamination.table` | CalculateContamination's estimate, with the common-sites VCF (the bash step) |

Both reports show a "Clonal Haematopoiesis (CHIP)" section: the calls, the stated read-support limit, the genes that are not covered, and how many other changes were listed. Beside a call, the section names each of gnomAD, the panel of normals and the contamination estimate that the run lacked, or says that the run does not record them. When the estimate ran without gnomAD, it says that the estimate removes few calls. The live site shows the same line on the CHIP card and with each call's finding. The same caveat accompanies a high-fraction hotspot.

The separate review list in `sections.chip.data.high_fraction_hotspots` retains the allele, protein change, FILTER, VAF, alternate reads, depth and note. It appears only when populated. An exact change such as JAK2 V617F, a missense change at a named codon such as DNMT3A R882H, or the exact SRSF2 P95_R102 deletion qualifies. A broad class, range, exon or truncating consequence alone does not. A `germline` filter alone permits review only at the stated fraction and read support. Any additional failure (for example `germline;weak_evidence`) keeps the row `filtered`. These rows contribute to neither `calls` nor `other`. Older runs need step 49 rerun to produce this list.

`summary.json` records the resources as `sections.chip.data.filters`, from the `filters` column: `gnomad` is the germline resource, `contamination` is the estimate from the common-sites VCF, and a name that is not in the list was missing. A summary of a table without that column has no `filters`, which means not recorded, not missing.

## Runtime

Not measured on a whole genome. Mutect2 reads about 35 kb of the BAM, which takes minutes, not hours. With the common-sites VCF, GetPileupSummaries also reads the BAM at the VCF's 59,295 sites.

## Notes

- A `chip` row is a possible finding worth showing a haematologist, together with a blood count. CHIP also went with more coronary heart disease in the studies above, so a clinician can review the usual heart risk factors (blood pressure, cholesterol, smoking, diabetes) too; this screen does not measure that risk. It does not mean a blood cancer, and the risks the studies report are averages over many people.
- Tumour-only calling cannot prove a change is acquired. The VAF rule removes most inherited variants, but a change at 35% or more is never counted, and a real large clone can also fall above the cut. The report names supported hotspots there for review. A counted call with the germline-fit sentence may be inherited. A call without it is not shown to be acquired either: the sentence marks the calls most likely to be inherited, it does not clear the rest. To tell the two apart, a clinical laboratory tests DNA from cells that are not blood cells, chosen with a doctor: cultured skin fibroblasts are the usual choice, and hair follicles or nails where the laboratory has validated them. A cheek swab or saliva is not such a sample: it holds white blood cells, which can carry the same clone. A parent without the variant does not settle it either, because an inherited-type (constitutional) variant can also arise new in the person (de novo).
- The step reads the DNA as blood DNA. A saliva or cheek-swab genome, as most consumer services sequence, holds fewer blood cells, so a blood clone shows at a lower VAF and is missed more often.
- A variant under 2% VAF is not CHIP by its definition, so a call under 2% is `low_vaf` and not counted. VAF is the share of reads, not of cells: for a heterozygous change on a two-copy locus, about twice the VAF of the blood cells carry it (a 10% VAF is about 20% of cells). This does not hold where the clone changed the copy number or lost the other copy, or for an X-linked gene in a man, where VAF and the share of cells are about the same. Such a call needs 3 reads with the change, so more than 150 reads over the site: it shows only where the depth is far above a usual 30x genome.
- **U2AF1 on the default reference.** GRCh38 added to the short arm of chr21 a near copy of the U2AF1 locus that real genomes do not have, and the no-ALT analysis set keeps it. Reads from U2AF1 then fit both copies equally well and get mapping quality 0. Miller et al. 2022 (PMID 35041928) found that GRCh38 pipelines missed U2AF1 mutations for this reason, and that they were found again once the copy was masked. This step counts depth and Mutect2 reads only from mapping quality 20 up, so on the default reference expect U2AF1 to show `too_shallow` or `partly_covered` in `chip_depth.tsv`, or a read-support limit far above the other genes'. Either way, no call at S34 or Q157 does not mean there is none. The fix is the masked reference, at the same coordinates: `setup.sh --masked-reference` builds it, with the false copies set to N as FixItFelix (Behera et al. 2023, PMID 36810122) and GIAB do, and a sample realigned to it gets its U2AF1 reads back ([the masked reference](realignment.md#the-masked-reference)). On chr21 of GIAB's HG002, step 16b reads U2AF1 on the masked reference and not on the default one (CI case `fixitfelix-chr21-1`); this step has not been measured on a whole genome either way.
- Steps 29 and 49 call CHIP genes in two ways: step 29 calls the gene bodies of 33 CHIP genes (`assets/chip_genes_grch38.bed`) and leaves the calls unread, step 49 calls the coding exons of 13 of them (`assets/chip_genes.tsv`) and reads them.
