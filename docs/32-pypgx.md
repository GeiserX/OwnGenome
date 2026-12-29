# Step 32: Comprehensive Pharmacogenomics (pypgx)

## What This Does

Pharmacogenomic star allele calling for 29 listed genes, 28 of them callable on the default reference, 12 of those with structural variation (SV) detection from BAM read depth: gene deletions, duplications and hybrids. GSTT1 needs an ALT contig the default reference does not have (see Limitations). Complements PharmCAT (step 7) by covering genes that VCF-only callers miss entirely, including gene deletions and duplications. See Limitations before trusting a CYP2D6 copy-number call.

## Why

PharmCAT (step 7, version 3.4.0) matches 19 genes from VCF data alone. This works well for simple SNP-based star alleles but fails for genes with structural variation: CYP2D6, CYP2A6, GSTM1, GSTT1, UGT2B17 and others have common whole-gene deletions, duplications or hybrids that VCF callers cannot represent. CYP2D6 alone affects 25% of all prescribed drugs, and PharmCAT does not call it from a VCF at all: it reports CYP2D6 only from an outside call, which step 36 passes when pypgx and Cyrius agree.

Cyrius (step 21) was designed specifically for CYP2D6 but can fail on some WGS samples due to CYP2D7 pseudogene homology. pypgx calls copy number from read depth, a different method; neither tool settles CYP2D6 alone (see Limitations).

pypgx also calls genes absent from PharmCAT entirely, among them COMT, MTHFR, ABCB1, GSTM1, UGT2B17 and SULT1A1.

## Tool

- **pypgx** v0.26.0, by Seung-been (Steven) Lee
- License: MIT (GPL-3.0 compatible), the `LICENSE` file of the pinned tag
- Publication: [Lee et al., 2022](https://doi.org/10.1371/journal.pone.0272129), "ClinPharmSeq: A targeted sequencing panel for clinical pharmacogenetics implementation", PLOS ONE: the article pypgx asks users to cite. pypgx grew out of Stargazer, by the same author, and asks for its two articles too: [Lee et al., 2019](https://doi.org/10.1002/cpt.1552) and [Lee et al., 2018](https://doi.org/10.1038/s41436-018-0054-0). Those two describe Stargazer, not pypgx.

## Docker Image

- `PYPGX_IMAGE` runs pypgx and `og pgx cyp2d6-measure`.
- `MOSDEPTH_IMAGE` measures depth. The Bash step runs the other `og` helpers in `OG_IMAGE` (stock Ubuntu).

Pinned in `versions.env`; [Image versions](versions.md) lists the current tags.

## Prerequisites

### Whole-genome data

The step needs whole-genome data, also when you run it on its own. pypgx calls copy number from read depth with a model normalized for whole genomes, so an exome's capture depth gives wrong copy numbers for the BAM-based genes. A defining site that the data does not read can be taken as the reference allele, so a star allele defined there can be missed. The Nextflow route does not run it for `--model_type WES` ([WES guide](wes-guide.md)); `scripts/32-pypgx.sh` does not check, so do not run it on an exome or on a targeted panel ([pypgx CLI](https://pypgx.readthedocs.io/en/latest/cli.html)). The summary's CYP2C19 marker evidence (rs4244285) needs the VCF alone, so on an exome [step 27](27-cpic-lookup.md) reads it without this step.

### pypgx-bundle (required, one-time download)

pypgx requires a companion data bundle containing 1000 Genomes phasing panels (for Beagle haplotype estimation) and CNV classifier models. The bundle is **not included** in the Docker image and must be downloaded separately (~370 MB):

```bash
cd ${GENOME_DIR}/reference
git clone --branch 0.26.0 --depth 1 https://github.com/sbslee/pypgx-bundle.git
```

The bundle version must match the pypgx version (`0.26.0`). The script validates the bundle exists at `${GENOME_DIR}/reference/pypgx-bundle/` and exits with download instructions if missing.

The pypgx-bundle repository has no licence file at tag `0.26.0`, and its README grants no terms, so who may copy or share it is not known. pypgx's MIT licence covers the tool's code, not the 1000 Genomes panels and copy-number models in the bundle. OwnGenome never ships, mirrors or uploads a copy: each user clones it from upstream onto their own machine, as above.

### Input files

- BAM from alignment (step 2): `${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam` (+ `.bai` index)
- VCF from variant calling (step 3): `${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz` (+ `.tbi` index)

For short-read depth calls the BAM must be aligned to a reference without ALT or HLA contigs. After checking the sequencing platform the step checks its contigs (`og cn check-bam`): a BAM with such contigs stops it with a `REFUSED` line and exit 1. When that check cannot run (the header cannot be read, or the check itself fails), the step stops with an `ERROR` line and exit 2, so unchecked depth never reaches pypgx. The platform check itself always requires a readable BAM header.

The copy-number models of the `bam` genes read short-read depth. Before any short-read work, the step reads the BAM's header with `og pgx cyp2d6-check --bam`, which looks for the same signs as `og longread platform`. When a read group or the aligner's `@PG` line names PacBio or ONT, the CYP2D6 depth check (below) has the status `unsupported_platform` and its depth figures read `not measured`. The ALT contig checks and the depth measurement do not run, no gene is called from depth, and each `bam` gene reads `not callable on long reads by this path` in the summary. The `vcf` genes are called from the VCF as usual, and step 36 passes no CYP2D6 call to PharmCAT.

## Command

```bash
./scripts/32-pypgx.sh your_name
```

## Gene List

The genes come from one table, `assets/pgx_genes.tsv`, one row per gene, read by this script and by the Nextflow `PYPGX` module. Adding a gene is adding a row. Its columns:

| Column | Values | What it does |
|---|---|---|
| gene | a pypgx gene name | the gene, in the order the genes run |
| mode | `bam` or `vcf` | `bam`: copy number from read depth plus the VCF; `vcf`: star alleles from the VCF only |
| callable_without_alt | `yes` or `no` | `no`: the gene lies on an ALT contig of GRCh38, so a BAM aligned to the default no-ALT reference cannot hold it (GSTT1, see Limitations) |
| alt_contig | a contig name or `.` | the contig a `no` row needs; the step looks for it in the BAM header |
| second_caller | `cyrius`, `pharmcat` or `none` | the other tool in this pipeline that calls the gene |
| pharmcat_outside_call | `yes` or `no` | a record, not a switch: `yes` marks the gene whose call [step 36](36-pgx-consensus.md) can pass to PharmCAT (CYP2D6, only when pypgx and Cyrius agree). Step 36 decides that in its own code and does not read this column, so changing it changes nothing |

A malformed row (another mode, a gene twice, a `no` row without its contig) stops the step before any container runs. `PGX_GENES=/path/to/table.tsv ./scripts/32-pypgx.sh your_name` runs the script with another table.

### BAM-based genes (structural variation detection)

A gene is a `bam` row when pypgx can call copy number for it: its own gene table (`pypgx/api/data/gene-table.csv` at the pinned tag, `PYPGX_BUNDLE_VERSION` in `versions.env`) marks it `SV=TRUE`, and the pypgx-bundle has its copy-number model (`cnv/GRCh38/<gene>.zip`). In 0.26.0 there are 13 such genes, and every one is a `bam` row. `tests/test_pypgx_genes.sh` reads that gene table and fails when a `bam` row has `SV=FALSE` (SLC28A3, a pypgx target gene with no copy-number model, could only be a `vcf` row; it is not in the table) or when an `SV=TRUE` gene is not a `bam` row. Depth is prepared once for all of them, and each is called with `--depth-of-coverage` and `--variants`.

The structural variants named below are the ones pypgx's own gene pages at tag 0.26.0 list from real NGS studies (pypgx's SV names in brackets, which is what the `CNV_call` column shows).

| Gene | Structural variants pypgx calls | Drug relevance |
|---|---|---|
| CYP2D6 | deletion (\*5), duplications, CYP2D6/CYP2D7 hybrids and tandems | 25% of all drugs; codeine, tamoxifen, SSRIs (CPIC A) |
| CYP2A6 | whole-gene deletions (\*4), duplications, CYP2A6/CYP2A7 hybrids | nicotine, tegafur |
| GSTM1 | whole-gene deletion (null genotype), duplication | detoxification, carcinogen metabolism |
| GSTT1 | whole-gene deletion (null genotype) | detoxification, drug conjugation |
| CYP2B6 | duplication (`WholeDup1`), CYP2B6/CYP2B7 hybrid \*29 (`Hybrid1`) | efavirenz, methadone (CPIC A, [Desta et al. 2019](https://pubmed.ncbi.nlm.nih.gov/31006110/)) |
| CYP2E1 | whole and partial duplications, multiplication | no CPIC guideline |
| CYP4F2 | whole-gene deletion (`WholeDel1`) | warfarin (vitamin K cycle, CPIC A) |
| G6PD | one copy in males (`Male`): on chrX, so pypgx calls the copy number from depth to tell one X from two, not a deletion | rasburicase, primaquine, dapsone (CPIC A) |
| SLC22A2 | non-coding and partial deletions | no CPIC guideline |
| SULT1A1 | deletion, duplication, multiplications | no CPIC guideline |
| UGT1A4 | non-coding deletions and duplication | no CPIC guideline |
| UGT2B15 | whole and partial deletions | no CPIC guideline |
| UGT2B17 | whole-gene deletion, also on both chromosomes, and partial deletions | no CPIC guideline |

### VCF-based genes (SNP/indel star alleles)

These are called from the VCF only. Star alleles are determined from variant calls.

| Gene | Key Drugs | CPIC Level | Notes |
|---|---|---|---|
| CYP1A2 | Caffeine, clozapine, theophylline | no CPIC pair | CPIC lists no gene-drug pair for CYP1A2 |
| CYP2C9 | Warfarin, phenytoin, NSAIDs | A | |
| CYP2C19 | Clopidogrel, SSRIs, PPIs | A | |
| CYP3A4 | Tacrolimus (with CYP3A5) | C (tacrolimus, provisional) | CPIC's statin guideline assesses CYP3A4 but makes no genotype-based recommendation for it; the tacrolimus guideline is for CYP3A5 |
| CYP3A5 | Tacrolimus | A | |
| DPYD | Fluorouracil, capecitabine | A | |
| TPMT | Azathioprine, mercaptopurine | A | |
| NUDT15 | Azathioprine, mercaptopurine | A | |
| UGT1A1 | Irinotecan, atazanavir, bilirubin | A | |
| SLCO1B1 | Simvastatin, statins | A | |
| VKORC1 | Warfarin | A | |
| NAT2 | Hydralazine; isoniazid | A (hydralazine), C (isoniazid) | |
| COMT | Catecholamine metabolism | -- | Not in PharmCAT |
| MTHFR | Folate metabolism, methotrexate | -- | Not in PharmCAT |
| ABCB1 | Drug efflux (broad substrate range) | -- | Not in PharmCAT |
| IFNL3 | Peginterferon (historical, DAAs replaced) | A | |

### Weakly supported genes

pypgx has a phenotype rule for only some of the genes it calls: its own gene table gives the others no `PhenotypeMethod`. For those, pypgx writes `Indeterminate` as the phenotype, and the summary says `no pypgx phenotype rule`. Four of them (CYP3A4, CYP4F2, VKORC1 and NAT2) also get a call from PharmCAT, and CYP3A4 and NAT2 also get a phenotype there. The other 13 rest on pypgx alone: no phenotype, and no other tool in this pipeline calls the gene (`second_caller` is `none` in `assets/pgx_genes.tsv`). Read their star alleles and copy numbers as research calls, not as results on a par with the CPIC genes.

**No pypgx phenotype rule (17):** CYP2A6, GSTM1, GSTT1, CYP2E1, CYP4F2, SLC22A2, SULT1A1, UGT1A4, UGT2B15, UGT2B17, CYP1A2, CYP3A4, VKORC1, NAT2, COMT, MTHFR, ABCB1.

**Weakly supported, pypgx alone (13):** CYP2A6, GSTM1, GSTT1, CYP2E1, SLC22A2, SULT1A1, UGT1A4, UGT2B15, UGT2B17, CYP1A2, COMT, MTHFR, ABCB1.

These two lists are for pypgx 0.26.0. `tests/test_pypgx_genes.sh` derives both from pypgx's gene table and `assets/pgx_genes.tsv` and fails when either line here differs.

## CYP2D6 Structural Variation Detection

CYP2D6 is the most complex pharmacogene. It has a tandemly duplicated pseudogene (CYP2D7) with >90% sequence identity, and common structural variants in the general population:

- **Gene deletion (*5)**: Entire CYP2D6 removed. Homozygous = poor metabolizer.
- **Gene duplication (*1x2, *2x2, etc.)**: Extra functional copies. Can produce ultra-rapid metabolizer status.
- **CYP2D6/CYP2D7 hybrids (*36, *13, etc.)**: Recombination between gene and pseudogene.

pypgx detects these by analyzing read depth across the CYP2D6/CYP2D7 locus. A drop in coverage indicates deletion; elevated coverage indicates duplication. VCF data alone cannot represent these copy number changes, which is one reason PharmCAT does not call CYP2D6 from a VCF.

The BAM-based calling uses both `--variants` and `--depth-of-coverage` per the upstream pypgx WGS workflow, combining SNV/haplotype information with read-depth SV detection for the most complete genotype call.

## CYP2D6 depth check

A copy-number call from depth is only as good as the depth. Before pypgx runs, the step measures, with mosdepth (`${MOSDEPTH_IMAGE}`), the mean depth over CYP2D6 (chr22:42,123,193-42,132,032, the region Cyrius uses) and over two 50 kb flanks outside the CYP2D6-CYP2D8 cluster (chr22:42.05-42.10 Mb and 42.20-42.25 Mb), once for all reads and once for reads with MAPQ >= 1 (callers ignore MAPQ 0 reads). `og pgx cyp2d6-check` then judges it (the regions come from `og pgx cyp2d6-bed`):

- **unreliable** when more than 40% of the reads at CYP2D6 (if it has at least 15% of the flank depth) or in the flanks have MAPQ 0: the aligner placed them on more than one sequence. The step writes `CYP2D6 copy number unreliable: reads are multi-mapped (was this BAM aligned to a reference with ALT contigs?)` to its log and to `${SAMPLE}_cyp2d6_depth_check.tsv`, and the summary's CYP2D6 row says `Indeterminate` (pypgx's own call stays in `CYP2D6/results.zip`).
- **unreliable** too when the flanks have under 10x at MAPQ >= 1, the reads the callers use. The message is `CYP2D6 copy number unreliable, agreement not counted (depth): the flanks of CYP2D6 (chr22:42.05-42.25 Mb) have under 10x at MAPQ >= 1, too few reads for a copy-number call`, and the summary's CYP2D6 row says `Indeterminate` as above. At that depth two callers can agree on noise, so their agreement does not count. Multi-mapped reads are named first when both apply, because that cause can be fixed by realigning.
- **ok** otherwise. A real deletion leaves few reads at CYP2D6, but those map uniquely and the flanks keep their depth, so it passes.

Beside the verdict, the check gives three more figures, which do not change it. Cyrius's region includes REP6 and the 3' flank of the gene, where a sizeable share of the depth is MAPQ 0 even on a clean BAM, so its MAPQ >= 1 share reads worse than the gene is. `og pgx cyp2d6-measure` counts, from the BAM itself, the depth over that region and over the gene body alone, CYP2D6's MANE Select transcript (chr22:42,126,499-42,130,810, without REP6), for all reads, MAPQ >= 1 and MAPQ >= 20, leaving out the reads mosdepth leaves out (unmapped, secondary, QC-failed, duplicate). The check file then has `gene_mapq1_share` (the share the verdict reads), `gene_mapq20_share`, `body_depth_all`, `body_mapq1_share` and `body_mapq20_share`. A share reads `not measured` when the measurement did not run, and `no reads` when there was no depth to divide by. The two shares on real 30x genomes are still to be measured; the verdict rule stays the one above until they are.

Why the share of uniquely mapped reads, not the ratio of CYP2D6 to flank depth: on the e2e fixture's CYP2D slice mapped to the default no-ALT reference, CYP2D6 has 0.62 of the flank depth with all reads and 0.57 at MAPQ >= 1, its normal value; mapped to the Broad hg38 FASTA with ALT contigs, a third of the reads go to `chr22_KI270879v1_alt` and CYP2D6 keeps 0.28 of the flank depth with all reads. A ratio cut at 0.6 flags the clean BAM and passes the broken one. The share of MAPQ >= 1 reads at CYP2D6 is 0.91 without ALT contigs and 0.005 with them. The ALT depth A/B workflow (`scripts/ci/alt-depth-ab.sh`) runs the check on both mappings and fails unless it passes the first and flags the second.

[Step 36](36-pgx-consensus.md) reads the check: with `unreliable`, no CYP2D6 call reaches PharmCAT, whatever the callers say. The summary is written as `${SAMPLE}_pypgx_summary.tsv.partial` and renamed only after the check's verdict is applied, so a run that stops in between leaves no unchecked CYP2D6 call.

## Depth check of the other BAM-based genes

pypgx calls the copy number of every BAM-based gene from depth, not only CYP2D6's, and reads it against the depth of a control gene, VDR. Before pypgx runs, `og pgx pypgx-depth` measures, from the BAM, the mean depth over each other BAM-based gene's region and over VDR's (the `GRCh38Region` of pypgx 0.26.0's gene table), for all reads and for MAPQ >= 1, leaving out the reads mosdepth leaves out and counting the two mates of a pair once where they overlap. It judges each gene with the CYP2D6 rule above, VDR in the place of the flanks:

- **unreliable** when VDR has under 10x at MAPQ >= 1, or when more than 40% of the reads at VDR, or at the gene (if it has at least 15% of VDR's depth), have MAPQ 0;
- **ok** otherwise. The depth floor is on VDR, not on the gene: a real whole-gene deletion (GSTM1, UGT2B17) empties the gene's own region.

A gene the check does not call `ok`, or does not list because the check did not run, is `Indeterminate` in the summary: Phenotype `Indeterminate (depth check)`, CNV_call `N/A (depth check)`, Status `no call (depth check)`, and pypgx's own call stays in `<gene>/results.zip`. Its copy-number row in the reports reads `not called: its depth check failed`; a gene that passed reads `(pypgx, read depth; depth checked)`. The check gives one verdict for a gene. When its rows of a gene differ, or a row gives no status, the gene is `Indeterminate` as above and does not count as called, whichever row comes last. A cell that holds a quote and is not one whole text between two quotes (` "GSTM1`, `GSTM1"`), in any row and any column, and a row that has a cell and names no gene, damage the whole table: such a row may be a row of any gene, so every gene is `Indeterminate` as above. The thresholds are CYP2D6's and are not yet calibrated per gene on real genomes.

## Output

For CYP2D6, `Defining_filter` reports `not in the VCF` for an absent variant or a listed ALT that is missing from the sample's complete genotype, such as a `0/0` call.

All output is written to `${GENOME_DIR}/${SAMPLE}/pypgx/`.

| File | Contents |
|---|---|
| `<gene>/results.zip` | Per-gene pypgx archive with genotype data. It is there only when pypgx succeeded on the gene in this run: the step removes each gene's results of an earlier run before pypgx starts, and writes each gene to `<gene>.part`, renamed to `<gene>` only when pypgx exits 0 |
| `${SAMPLE}_pypgx_summary.tsv` | Consolidated: gene, diplotype, phenotype, pypgx's copy-number call, source |
| `${SAMPLE}_cyp2d6_depth_check.tsv` | The CYP2D6 depth check: status (`ok` or `unreliable`), its message, the four depths and the MAPQ shares (see the depth check above). The file holds one status. Step 36 and the summary read the file with one reader. Status rows that differ are unreliable, whichever row comes last, and so is a status row with no value. The key `status` counts without the spaces around it and in any case, and without quotes around it: `"status"` is the status row, and a status in quotes is that status. A key or a status that opens a quote and does not close it is a damaged row, so the check is unreliable |
| `${SAMPLE}_pypgx_depth_check.tsv` | The depth check of the other BAM-based genes: one row per gene with its status (`ok`, `unreliable` or `not measured`), its message, and the depths of the gene and of VDR, all reads and MAPQ >= 1. Step 32 and the summary read the file with one reader. Rows of one gene whose statuses differ are not `ok`, in either order, and neither is a row with no status. The gene's name counts without the spaces around it and in any case, and without quotes around it. The first line must be the header: it names `gene`, `status` and `message`, each once in any case, and a cell is read by the name of its column. With no such header (the line is missing, or it names a column twice) no gene of the file is `ok`. A row must hold one cell for each column of the header: a row cut short after the status, or with a cell more, is not `ok`. When the summary is collected beside a check that does not say `ok` for a gene the summary calls, the gene is not counted as called and its copy number reads `not called: its depth check does not confirm the call` |
| `cyp2d6_depth/` | mosdepth's region files the check read, and `mapq_shares.tsv`, the depths `measure` counted |
| `${SAMPLE}_pharmcat_comparison.tsv` | Side-by-side comparison with PharmCAT. Step 27 (CPIC lookup) writes it here when steps 7 and 32 have both run; rerunning step 32 alone keeps it |

### Summary TSV columns

| Column | Description |
|---|---|
| Gene | Gene symbol |
| Diplotype | Star allele call (e.g., \*1/\*4); `Indeterminate` for CYP2D6 when the depth check failed (multi-mapped reads, or flanks under 10x), or for a gene pypgx itself could not call; `FAILED` for a gene pypgx wrote no result for; `N/A` for a gene not callable on this reference (see Status) |
| Phenotype | Predicted metabolizer status (e.g., Intermediate Metabolizer). For CYP2D6, OwnGenome uses its dated CPIC activity table and requires verified ALT copies, strict phase, and no unexplained ALT at any CYP2D6 defining site. When the evidence is incomplete or a reference allele is unverified, the phenotype is indeterminate. The original PyPGx result remains in the CYP2D6 archive. For the nine other genes with a PyPGx phenotype rule (`CYP2C19`, `CYP2B6`, `SLCO1B1`, `G6PD`, `CYP2C9`, `CYP3A5`, `DPYD`, `UGT1A1`, `IFNL3`), step 32 verifies defining-site ALT dosage, strict phase across multi-site records, pinned `UGT1A1` repeat synonyms, `G6PD` Female/AssumeNormal/Male ploidy, single-sample VCF validity, and absence of unexplained called ALTs, holding unverified or structural phenotypes as `Indeterminate (defining-site variant evidence)` while keeping `Status = called` and raw `Diplotype`/`CNV_call` (step 27 marks held rows `unresolved` with one neutral `NOTE`). TPMT and NUDT15 take CPIC's phenotype from a dated snapshot, as described under [Low-GQ star alleles](#low-gq-star-alleles). For verified CYP2B6 and SLCO1B1 calls the phenotype ends in `(legacy pypgx 0.26.0 label)`: pypgx 0.26.0 still uses allele functions CPIC has changed (CYP2B6 `*22`, `*24`, `*35`, `*37`; SLCO1B1 `*39`, `*41`, `*45`), so its label may be stronger or weaker than CPIC's current one. `no pypgx phenotype rule` for a gene pypgx has no phenotype rule for (no `PhenotypeMethod` in its own gene table; in 0.26.0 the 17 genes listed under [Weakly supported genes](#weakly-supported-genes)), where pypgx itself writes `Indeterminate` |
| CNV_call | The copy-number call pypgx itself made from read depth (its `CNV` field, for example `Normal` or `WholeDel1`). BAM-based genes only; `N/A` for VCF-based genes, and `N/A (CYP2D6 depth check)` for CYP2D6 when the depth check failed. Earlier versions guessed a Yes/No flag from the allele names, which flagged any name containing `*5` and missed the GSTM1/GSTT1/CYP2A6 whole-gene deletions |
| Source | BAM (SV genes) or VCF (variant-based genes) |
| Status | `called`, `no call` (pypgx ran and gave no diplotype), `no call (CYP2D6 depth check)`, `failed`, or `not callable on this reference` (GSTT1 on a reference without ALT contigs, see Limitations). `called` is beside every diplotype the step called. For CYP2D6 that is a diplotype of star alleles by [step 36](36-pgx-consensus.md)'s grammar: beside any other text of pypgx (`*4/*?`, `4/4`, `*4/*4x0`) the step writes `no call`, and step 27 and the summary's count ask the same rule of the row they read. [step 36](36-pgx-consensus.md) and the summary read a CYP2D6 diplotype beside another status as no call, and the summary keeps the status with the proof of a probable call. [Step 27](27-cpic-lookup.md) reads it the same way. The readers take a column by its name without the spaces around it and in any case, so `Status ` is this column. A summary whose header names a column twice gives no call to any reader. Two names that differ only in case are one name. Neither does a header with no `Status` column, unless it is one an earlier step 32 wrote: every column then has a name step 32 has written, none is a column that came with `Status` (`Min_GQ`, `Weakest_variant`, `Defining_filter`, `Quality`), and no row has a filled cell past the header, however far past it. So a table whose `Status` name is blank or misspelled (`Statu`) is refused, not read by its diplotypes. The readers take a gene's name in any case: `cyp2c19` is CYP2C19. Rows of a gene that are the same but for the spelling of its name are one row, and the summary files the gene's copy number under the one name. The summary's count of called genes is a count of genes. A named gene counts once, when its row has a diplotype and the status `called` (or `ok` or `normal`, which earlier tables hold there). A row with any other status, or with none, does not count, whatever its diplotype. The total beside the count is a count of named genes too, so a gene listed in two rows reads `1/1` |
| Defining_variants | For a called gene: how many of the variants that define its star alleles (pypgx's core variants for each allele, `pypgx.list_variants`) the VCF has, as `2/2 in the VCF`; `none` when the alleles are defined by no variant (\*1, a whole-gene deletion) |
| Min_GQ | The lowest GQ among those variants in the VCF |
| Weakest_variant | That variant with its GQ and AD, for example `chr10:94781859 G>A GQ 12 AD 26,3` |
| Defining_filter | `PASS` when every defining variant is in the VCF with FILTER `PASS`; otherwise the ones that are not PASS (`RefCall`, `LowQual`..., or `no filter` for FILTER `.`) or not in the VCF, and any star allele pypgx's table lacks (`not in pypgx's table: *99`). For CYP2D6 an ALT listed in the VCF must also occur in the sample's complete GT, and the sample's FT must not mark a failed genotype. A reference-allele prediction lacks that evidence and is flagged separately. For a plain two-copy CYP2D6 call (one star allele on each side, each defined by variants), the ALT copies must also fit the call: a call with one star allele on both sides needs that allele's defining variant on both copies, so a `0/1` genotype there reads `CYP2D6 ALT copies do not fit ...` and the call is not verified. A call with a duplication, a hybrid or tandem, or the `*5` deletion has copies a diploid genotype cannot count: it reads `CYP2D6 copies of the defining variants not verified: not a plain two-copy call`. The same holds for a star allele that pypgx's allele table marks as a structural allele, and for one the table does not mark either way. The ALT copies are not verified when pypgx's own copy-number call for the gene (`CNV_call`) is anything but `Normal`, a missing call (`.`, empty or `N/A`) included, or when a defining variant is in more than one VCF record, because the records then give no one ALT copy number. |
| Quality | `low-confidence: check the reads` when a defining variant has a GQ below the floor, `GQ not in the VCF: check the reads` when one has no GQ, `ok` otherwise, `N/A` without defining variants. CYP2D6 uses `ok (defining ALT copies, phase and sites verified)` when every defining ALT passed these checks, its copy number fits a plain two-copy call, multi-site single-copy calls are phased onto opposite copies, and no other CYP2D6 defining site carries an unexplained called ALT (`Defining_filter`). Earlier tokens (`ok (defining ALT copies verified)` and `ok (defining ALT genotypes verified)`) no longer qualify a lone PyPGx call; rerun step 32 and regenerate the summary. A CYP2C19 row held for diplotype review keeps the low-confidence label and existing defining-variant evidence when a defining variant falls below the floor. A low-GQ marker also receives that label. |
| Core_dosage | Verified rs4244285-A dosage for CYP2C19, as `0`, `1` or `2`. The value is blank when dosage could not be established and for other genes. |

A Diplotype of `Indeterminate` is no call, in any case and also as one allele (`*1/Indeterminate`): step 36 counts it neither as agreeing nor as disagreeing with Cyrius, and step 27 gives it no comparison match. Step 27 can raise a clinical-confirmation warning for CYP2C19 when the review phenotype flags a problem with rs4244285-A dosage. Ordinary no-calls do not trigger that warning.

### Low-GQ star alleles

A star allele can rest on a single heterozygous variant called with a low genotype quality. Such a call prints like any other diplotype, so the summary looks each defining variant up in the VCF, and a call with one below GQ 20 gets `low-confidence: check the reads` in its Quality column and in both reports, with the weakest variant and its AD. Set the floor with `PYPGX_GQ_FLOOR=15 ./scripts/32-pypgx.sh your_name`, or for the Nextflow module with `withName: 'PYPGX' { ext.gq_floor = 15 }` in a config passed with `-c`. Mapping the defining variants back to the VCF uses pypgx's allele table; a variant pypgx names differently from the VCF (a multi-base change written another way) reads as `not in the VCF`, so check such a call by hand. `og pgx pypgx-summary` (`rust/crates/og-steps/src/pypgx_summary.rs`) writes the summary and finds the allele table beside the pypgx on `PATH` (`--pypgx-data` names it). Without the tables, or without an index for the VCF, it still writes the summary and warns on stderr: Defining_variants says `not looked up` and the other four evidence columns say `N/A`, so a Quality of `N/A` there means no check ran.

TPMT and NUDT15 phenotypes come from CPIC, never from pypgx. pypgx 0.26.0's own labels predate CPIC's 2025 and 2026 allele function changes: it calls many TPMT and NUDT15 Poor Metabolizers `Possible Intermediate Metabolizer` (TPMT `*3A/*5`, NUDT15 `*3/*6`). The summary looks the diplotype up in a dated snapshot of CPIC's diplotype table (`rust/crates/og-steps/data/thiopurine-cpic.tsv`, retrieved from the CPIC API) and uses its phenotype when the defining calls support the diplotype. An incomplete diplotype or a non-reference allele with no defining ALT leaves the phenotype indeterminate. The allele table must contain defining sites before a reference call can be verified. A defining ALT both alleles share must be homozygous. Every other defining ALT must be on one copy, and when there are two or more, they need the same VCF phase set, with each allele's ALTs together on one haplotype and the other allele's on the other. So TPMT `*1/*3A` needs its two ALTs phased on one copy: unphased, they may be `*3B/*3C`, a Poor Metabolizer. Two phased calls with no PS field share the implicit set defined by VCF. A missing value in an explicit PS field provides no phase-set evidence. All defining calls must pass at the genotype quality floor. Without that evidence the phenotype is `Indeterminate (thiopurine diplotype evidence)`, and a diplotype the snapshot does not list (a copy-number form such as `*3/*5x2`, or an allele newer than the snapshot) is `Indeterminate (diplotype not in the CPIC thiopurine table)`. `*1` has no defining ALT: pypgx imputes a site the VCF lacks, so `*1` there is a default, not a call. A diplotype with `*1` (`*1/*1`, `*1/*3A`) gets CPIC's phenotype only when every other defining site of the gene in pypgx's allele table has a passing reference call in the VCF: a record at the site with FILTER `PASS`, a passing FORMAT/FT, GQ at the floor and a complete GT of REF (or of the diplotype's own ALTs). A site with several reference bases (a deletion such as NUDT15 `*9`) needs such a call over every one of them: one record with the whole REF, a reference block whose `FORMAT/LEN` or `END` reaches past it, or one record per base. A site missing from the VCF, a no-call, a failed or low-GQ call, another record over the site without a passing reference call (except a called ALT neither allele explains, which gives `Indeterminate (thiopurine diplotype evidence)`), a VCF with more than one person's calls, or a run without the VCF or the allele table gives `Indeterminate (*1 not verified: a defining site has no passing reference call)`. Step 3's VCF has no passing reference calls (DeepVariant writes reference sites to the gVCF, and marks a reference candidate in the VCF `RefCall`), so in a normal run a TPMT or NUDT15 diplotype with `*1` reads this way. PharmCAT (step 7) also calls both genes, and fills reference sites from the gVCF when step 3 wrote one. For any listed, non-retired TPMT or NUDT15 diplotype, a called ALT on any VCF record overlapping a defining site that does not match one of the diplotype's own exact defining variants — including a `*` spanning-deletion marker or an allele sharing an `END`-extended record — gives `Indeterminate (thiopurine diplotype evidence)`. NUDT15 `*2` is a retired allele name: CPIC's table still lists it, but the 2026 correction says it was retired before publication, so a NUDT15 diplotype with `*2` is `Indeterminate (NUDT15 *2 is a retired allele name; CPIC gives it no current phenotype)`. For example, CPIC assigns Intermediate Metabolizer to TPMT `*8/*8`, Normal Metabolizer to TPMT `*1/*8` and Poor Metabolizer to NUDT15 `*3/*5`. [CPIC API diplotype table](https://api.cpicpgx.org/v1/diplotype?genesymbol=in.(TPMT,NUDT15)&select=genesymbol,diplotype,generesult) · [CPIC thiopurine update, Table 1](https://doi.org/10.1002/cpt.70209) · [Corrected Table 1](https://doi.org/10.1002/cpt.70298) (NUDT15 `*2` retired) · [CPIC curation panel, Table 3](https://doi.org/10.1002/cpt.70433)

CYP2C19 `*2` now has rs4244285-A as its only core variant. If the caller diplotype conflicts with verified ALT dosage, including zero, the summary holds the result for review and preserves the genotype evidence. A matching partial genotype with passing site and sample filters can trigger review below the genotype quality floor. Only calls that meet the floor can establish dosage. When the PyPGx archive is missing, the caller result stays `FAILED` and the summary still shows the marker evidence available. A no-call or a missing archive with a verified dosage of zero is not held for review, because zero A copies leave nothing to explain; `Core_dosage` still reads `0`. If the marker-only query fails, the summary warns, leaves dosage blank, and writes the other gene results. A single marker cannot resolve the complete diplotype or assign a drug recommendation. [ClinPGx definition update](https://blog.clinpgx.org/cyp2c19-2-core-allele-definition-update/)

### In the reports

The pypgx section of both reports also lists the genes not assessable on this reference, the low-confidence calls and the depth check with its MAPQ shares. The Nextflow `HTML_REPORT` gets the depth check file too, so its report shows the same line. A **PGx copy number** block lists pypgx's copy-number call for each BAM-based gene, UGT2B17 included, labelled `(pypgx, read depth)`; a gene pypgx failed on reads `not called: pypgx failed`, CYP2D6 withheld by the depth check `not called: the CYP2D6 depth check failed`, and one with no copy-number value `not called: pypgx gave no copy-number call`, so every BAM-based gene has a row. A gene the summary lists in rows that differ has no copy-number call, whichever row comes last: its line says that the summary lists the gene in more than one row and that the rows differ. pypgx is the one caller of UGT2B17's copy number: the copy-number catalog of the depth engine (`bin/cn_loci.tsv`) has no UGT2B17 row, and CNVpytor's calls over the gene (step 18) are no longer read for it. The CYP2D6 block shows pypgx's call labelled `probable (one caller: pypgx)` when [the one-caller evidence checks](36-pgx-consensus.md) pass; it never reaches PharmCAT.

### PharmCAT comparison TSV columns

| Column | Description |
|---|---|
| Gene | Gene symbol |
| PharmCAT_diplotype | Diplotype from step 7 |
| pypgx_diplotype | Diplotype from this step |
| Match | Yes, No, pypgx only, PharmCAT only, or `unresolved` (when pypgx's phenotype is held for missing or contradictory defining-site VCF evidence, `Indeterminate (defining-site variant evidence)`, so the row cannot confirm or contradict PharmCAT; step 27 emits a neutral `NOTE` instead of a conflict `WARNING`). Allele names are compared after two renames: PharmCAT's `rs9923231 reference (C)` and pypgx's `Reference` are the same allele, and so are `rs9923231 variant (T)` and `rs9923231`; and pypgx's NAT2 `*12` is PharmCAT's NAT2 `*1`, the haplotype of the GRCh38 reference, so `*4/*12` matches `*1/*4`. The Pypgx column keeps pypgx's own names. For G6PD, pypgx writes a male call as `<allele>/MALE`, where `MALE` marks the one X; it matches PharmCAT's `<allele>` or `<allele>/<allele>` |
| Called_by | `both` when both tools called the gene (Match is Yes or No), `unresolved` when Match is `unresolved`, otherwise which tool did. PharmCAT's `Unknown/Unknown` and pypgx's `FAILED`, `N/A` and `Indeterminate` (in any case, or as one allele such as `*1/Indeterminate`) count as no call; a gene neither tool called is left out |
| PharmCAT_phenotype | PharmCAT's phenotype for the gene, as step 27's phenotypes table shows it |
| pypgx_phenotype | The Phenotype column of the summary above. For CYP2B6 and SLCO1B1 it ends in `(legacy pypgx 0.26.0 label)`: pypgx 0.26.0 still uses allele functions CPIC has changed (CYP2B6 `*22`, `*24`, `*35`, `*37`; SLCO1B1 `*39`, `*41`, `*45`), so its label may be stronger or weaker than CPIC's current one. A row with no diplotype or a row held as `Indeterminate (defining-site variant evidence)` carries no legacy suffix. Step 27's warning for a non-held legacy gene, when PharmCAT did not call it or called another diplotype, gives the diplotype without pypgx's non-normal label |

## Runtime

5.5 to 10 minutes for the earlier list of 23 genes (four of them BAM-based), peak memory about 4 GB, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)). The nine BAM-based genes added since make the depth preparation and the calls longer; that time is not measured yet. All genes run sequentially inside a single Docker container to avoid repeated container startup overhead.

## Resource Requirements

```
--cpus 4 --memory 8g
```

The BAM-based SV detection (the 13 `bam` rows) is the most memory-intensive phase due to read-depth calculation across the locus.

## Comparison with PharmCAT

| Aspect | PharmCAT (step 7) | pypgx (step 32) |
|---|---|---|
| Input | VCF only | BAM + VCF |
| CYP2D6 SVs | Cannot detect | Read-depth detection |
| GSTM1/GSTT1/UGT2B17 | Not called | Deletion detection |
| COMT, MTHFR | Not covered | Covered |
| Drug recommendations | Yes (HTML/JSON report) | No (star alleles only) |
| CPIC integration | Built-in | Manual lookup via [CPIC guidelines](https://cpicpgx.org/guidelines/) |
| Validation | Widely used (research tool) | Less extensively validated |

The comparison reads PharmCAT 3.x reports in both shapes (a flat `genes` map or one nested by source), like step 27. If a PharmCAT report is found but cannot be parsed, or yields no gene, the step exits non-zero instead of writing a comparison where every gene is "pypgx only" and the report shows 0 conflicts.

The two tools are complementary. PharmCAT provides drug recommendations for the genes it covers; pypgx extends coverage to genes PharmCAT cannot call. When both tools call the same gene, concordance is expected for simple genotypes but discrepancies can occur for complex haplotypes. Neither tool is definitively "correct" in all cases — discrepancies should be investigated by examining the underlying variant calls. Neither tool constitutes a clinical test; results should be confirmed by a certified pharmacogenomics laboratory before making prescribing decisions.

## Note on Aldy

[Aldy](https://github.com/0xTCG/aldy) is widely considered the best CYP2D6 caller, with superior handling of complex structural rearrangements and hybrid alleles. However, Aldy is released under a custom academic-only license that is incompatible with GPL-3.0 redistribution. pypgx (MIT) is the GPL-compatible alternative used in this pipeline. If you are using this pipeline for personal/academic analysis and Aldy's license terms are acceptable, it can be run separately.

## Limitations

- pypgx gene coverage (88 total) is broader than the 29 here: every gene pypgx can call copy number for, plus the CPIC Level A/B genes and key PharmCAT gaps. Add a row to `assets/pgx_genes.tsv` to add more; a `bam` row must be a gene pypgx marks `SV=TRUE`.
- Star allele definitions evolve. pypgx 0.26.0 uses a specific PharmVar database snapshot that may not include the latest allele definitions.
- SV detection accuracy depends on sequencing depth. 30X WGS is adequate; lower depths produce less reliable copy number calls.
- **Whole genomes only.** The copy-number model is normalized for whole-genome depth, and a defining site the data does not read can default to the reference allele. An exome or a panel gives wrong copy numbers and can miss star alleles, so the step is for whole-genome data, whether run alone or through Nextflow (see Prerequisites).
- pypgx does not produce drug recommendations directly. Its CYP2D6 call reaches PharmCAT, and so the CPIC recommendations of step 27, only through [step 36](36-pgx-consensus.md), when Cyrius (step 21, after `setup.sh --cyrius`) gives the same diplotype and the depth check passed. A lone PyPGx call appears as probable only when the report has a passing depth check and positive evidence for the CYP2D6 alleles. Step 27 also lists the genes PharmCAT could not call but pypgx did; for the other genes consult [CPIC guidelines](https://cpicpgx.org/guidelines/).
- **The image and the bundle must be the same release.** The pinned pair is image `pypgx:0.26.0--pyh7e72e81_0` with the `0.26.0` branch of pypgx-bundle; with that pair all 23 genes of the earlier list, including its four BAM-based ones, were called on a real 30x genome (see [lessons learned](lessons-learned.md)). The 0.27.0 image against the 0.26.0 bundle failed every gene. Bump both together and rerun a known sample before trusting the new calls.
- **GSTT1 needs an ALT contig, which the default reference does not have.** In GRCh38, GSTT1 lies on `chr22_KI270879v1_alt`. The pipeline's reference, the no-ALT analysis set, has no such contig (it leaves ALT contigs out so CYP2D6 and the other BAM genes keep their depth, see [realignment](realignment.md)). The step then prints a notice, leaves GSTT1 out of depth preparation (otherwise it fails for every BAM-based gene) and writes GSTT1 with Status `not callable on this reference`, not `FAILED`: nothing went wrong, the reference cannot hold the gene. Both reports list it as not assessable on this reference. The other 28 genes are called. The rule comes from the table: a row with `callable_without_alt` `no` and its `alt_contig`.
- **A copy-number call is only as good as the depth it reads.** On a reference with ALT contigs and an aligner that is not run ALT-aware, reads at CYP2D6 split between the primary and ALT copies, depth on the primary drops, and pypgx can report a deletion that is not there. The [CYP2D6 depth check](#cyp2d6-depth-check) marks such a call `Indeterminate`, as it does a call from flanks under 10x, and step 36 reports CYP2D6 to PharmCAT only when two callers agree.
- Individual gene failures do not stop the pipeline. However, if **all** genes fail, the script exits with status 1 before generating the summary TSV — this signals a systemic problem (e.g., wrong BAM path, corrupted index, missing pypgx-bundle). Rerun with verbose output to identify the root cause. For partial failures, check the summary TSV for "FAILED" entries. A gene that failed in this run reads `FAILED` even when an earlier run called it: the earlier run's result is removed before pypgx starts.

## Maintenance

- pypgx is pinned to `0.26.0` in `versions.env`. Check [pypgx releases](https://github.com/sbslee/pypgx/releases) periodically for updates to star allele definitions or algorithm improvements.
- The pypgx-bundle must match the pypgx version. When updating pypgx, re-download the bundle: `cd ${GENOME_DIR}/reference && rm -rf pypgx-bundle && git clone --branch <new_version> --depth 1 https://github.com/sbslee/pypgx-bundle.git`
- If you update pypgx, rerun on a known sample and compare diplotype calls against the previous version before adopting the new results.
- When pypgx is bumped, `tests/test_pypgx_genes.sh` reads the new release's gene table: a gene that gains or loses `SV=TRUE` fails it until its row's mode follows.
- The gene list should be reviewed against [CPIC guideline updates](https://cpicpgx.org/guidelines/) at least quarterly.

## Links

- [pypgx documentation](https://pypgx.readthedocs.io/)
- [pypgx GitHub](https://github.com/sbslee/pypgx)
- [PharmVar database](https://www.pharmvar.org/) (star allele definitions)
- [CPIC guidelines](https://cpicpgx.org/guidelines/)
- [Aldy](https://github.com/0xTCG/aldy) (academic-only alternative for CYP2D6)
