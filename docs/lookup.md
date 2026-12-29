# Look Up a Variant, an rsID or a Gene

## What This Does

Answers "what is my genotype at rs4988235?", "what do I have at chr2:135851076?" or "what do I carry in CFTR?" from the files the pipeline already wrote. You do not open a VCF by hand. With `--why` it answers "why do the reports have no finding for TP53?" ([below](#why-is-there-no-finding)).

- **A site** (an rsID or a GRCh38 position): your genotype from the gVCF of [step 3](03-variant-calling.md), its read depth and genotype quality, and, when you carry a variant there, its gene, consequence, ClinVar significance and gnomAD frequency from the annotated VCF of [step 13](13-vep-annotation.md). With [secondary findings](results/secondary-findings.md#turn-off-secondary-findings) off, the ClinVar lines of a variant in a secondary-only ACMG SF gene are withheld, and one line says so: "ClinVar classification withheld: secondary findings are off (gene ...)". The line is printed for variants in such a gene when the queried gene or VEP/PGP consequence annotations name it and ClinVar's `GENEINFO` does not name a nonhidden gene, with or without a ClinVar record. Real `GENEINFO` naming a nonhidden gene overrides that consequence-gene fallback, so the ClinVar classification is shown and no withheld notice is printed. When `GENEINFO` is absent or unassigned (`.`), withholding uses the queried gene and the genes the variant lies in. VEP also lists every gene within 5,000 bp as `upstream_gene_variant` or `downstream_gene_variant`; such a neighbour does not withhold the classification of a gene the variant lies in, and counts only when the variant lies in no gene.
- **A gene**: variants from the annotated VCF when available, with the same details. Step 13 annotates only calls that pass the caller's filter, so lookup then also lists the ALT calls that failed it, from the selected gVCF or variant VCF, apart and without annotation; read them as uncertain, not as reference. A site query says so too when the call there failed the filter. Otherwise, lookup lists variants from the selected gVCF or variant VCF and omits consequence, ClinVar and gnomAD annotations. Lookup counts usable genotypes across the gene from the selected gVCF or variant VCF.
- Both end with what the reports already say about the gene or the rsID: PharmCAT and CPIC, the ClinVar screen, the couple carrier screen, the traits panel and every other section of `summary.json` that names it. A ClinVar hit names its rsIDs when step 13 ran (VEP's `Existing_variation`), so an rsID query finds the hit too. A position asked as `chr:pos` is first looked up in the same tables as an rsID (below), and the rsID they give it is the name the reports are searched for; the traits panel names its sites by rsID, also where you match the reference. A position that no table and no variant of yours names has no name to search for: the answer then says that no report section is indexed by the position alone, which is not the same as no report covering it. Ask by rsID or gene instead.
- To find which sections name a gene or rsID without reading the genome, use the list the HTML report closes with, or the search box on the live site. Both come from `<sample>_search_index.json` ([HTML report](24-html-report.md)), built with the same rule as the "in the reports" part here, so the two find the same sections. The index also holds the genes of steps 23 and 31 from their tables, which `summary.json` only counts.

## Why

Most questions about a genome are about one variant or one gene, often one a doctor, a paper or a relative named. The answer sits in two large compressed VCFs, and reading them right is easy to get wrong: a variant-only VCF has no line where you match the reference, so "no line" does not mean "reference". The gVCF does have those lines (reference blocks), and the lookup reads it that way. A block ends at its `INFO/END`. A VCF 4.5 gVCF can give the length in the sample's `FORMAT/LEN` instead (POS included), and the lookup reads that too. The index lookup finds such a block only when the index was built with its full length, as the pipeline's bcftools 1.24 and `og` do.

## Tool

- **`og lookup query`** (OwnGenome's Rust binary, `rust/crates/og-lookup`) finds each query's region and writes the answer, for every query of the command line in one process. It reads a gVCF or annotated VCF region by region only through an index og built for that exact file, so only the region's blocks are read. The launcher builds one for its private copy; `og vcf index --own FILE` builds one by hand. og never reads another index beside the file.

## Docker Image

- `OG_IMAGE`, pinned in `versions.env`; [Image versions](versions.md) lists the tag. `og` is a static binary, so it needs no tool from the image; it needs `./scripts/setup.sh --og` once ([The Rust core](rust.md)). The command adds no image.

## Input

| File | Needed | What it gives |
|---|---|---|
| `${SAMPLE}/vcf/${SAMPLE}.vcf.gz` (step 3) | yes | a variant call at a site |
| `${SAMPLE}/vcf/${SAMPLE}.g.vcf.gz` (step 3) | optional, with a recorded pair, both input indexes, and the reference FASTA index (`.fai`) even for site queries | a variant or a reference genotype at a covered site |
| `${SAMPLE}/vep/${SAMPLE}_annotated.vcf.gz` (step 30) or `_vep.vcf.gz` (step 13) | no | gene, consequence, HGVS, ClinVar, gnomAD of your variants |
| `${SAMPLE}/summary.json` (`generate-report.sh`) | no | what the reports say |
| `reference/consumer/23andme_v5_sites_dbsnp<build>.tsv.gz` (`setup.sh --consumer-sites`) | no | the position of 613,971 rsIDs, also where you match the reference |
| `reference/gencode.v<release>.basic.genes.gtf` (`setup.sh`) | for gene queries | the gene's GRCh38 span |

If the annotated VCF is older than `${SAMPLE}/vcf/${SAMPLE}.vcf.gz`, it can hold the genotypes of an earlier callset: lookup prints a warning and marks each genotype it reads from that file. Rerun step 13 (and 30) after you replace the callset. When step 30's file is older than step 13's (step 13 ran again after it), lookup reads step 13's newer file instead and prints a note; rerun step 30 for its scores.

Lookup requires a `.tbi` or `.csi` index for both files before it can validate the recorded pair. If a file lacks an index or the gVCF lacks a pair record, lookup reads the variant VCF alone and tells you. A reference site absent from the variant VCF then reads as a no call. Restore the matching variant VCF index to validate the companion. If you rebuild either index, verify and record the pair again because the record includes both index checksums. Lookup stops if a recorded pair fails validation. See [Nextflow samplesheet inputs](nextflow.md) for how to record a verified pair.

How an rsID is found, in this order: the consumer site table, then `assets/traits.tsv` and `assets/bloodtype_markers.tsv`, then the ID column and VEP's `Existing_variation` of the annotated VCF. The annotated VCF only holds variants you carry, so an rsID where you match the reference is found only through the site table. If none of them has it, look the rsID up on [dbSNP](https://www.ncbi.nlm.nih.gov/snp/) and ask for its GRCh38 position instead.

## Command

```bash
GENOME_DIR=/path/to/data ./scripts/owngenome-lookup.sh your_name rs4988235
GENOME_DIR=/path/to/data ./scripts/owngenome-lookup.sh your_name chr2:135851076 CFTR   # several queries at once
```

On Nextflow output, which keeps the same per-sample folders, use the output directory as `GENOME_DIR`. When the reference folder is not inside it, point `REF_DIR` at it:

```bash
GENOME_DIR=./results REF_DIR=/path/to/data/reference ./scripts/owngenome-lookup.sh your_name CFTR
```

To ask why the reports have no finding for a query, put `--why` first:

```bash
GENOME_DIR=/path/to/data ./scripts/owngenome-lookup.sh --why your_name TP53 rs4988235
```

A position is `chr7:117559590`, `7:117559590` or `chr7:117,559,590`; `chrM` and `chrMT` are the same. The chromosome must be one of GRCh38's (1 to 22, X, Y, M or MT) and the position must lie on it; anything else is refused as an invalid query (exit 2), not answered "no call". PLINK and AncestryDNA number X, Y, the X/Y pseudoautosomal region and MT as 23 to 26: `chr23:5000000` is refused with a hint to ask for `chrX:5000000`. A gene is its HGNC symbol as GENCODE names it (`CFTR`).

## Output

The answer is printed; nothing is written beside your results. A made-up example, shortened (the impact, HGVSc and rsID lines are left out):

```text
== rs1001: chr7:250 (GRCh38; from the annotated VCF (a variant called in this sample))
  genotype: C/T (heterozygous; REF C, ALT T)
  evidence: depth 33, genotype quality 40, QUAL 42.5
  strand: bases are on the GRCh38 forward (+) strand, as dbSNP gives them; a paper or test may name them on the gene's strand; for a gene on the minus strand each base is then the complement (A-T, C-G)
  variant: chr7:250 C>T C/T (heterozygous)
    gene: GENEA
    consequence: missense_variant
    HGVSp: ENSP1:p.Arg4Cys
    ClinVar (pipeline's ClinVar file): Pathogenic
    ClinVar review status: criteria provided, multiple submitters
    gnomAD genomes AF: 0.0003
  in the reports:
  PharmCAT (step 07):
    - gene=GENEA, diplotype=*1/*2, phenotype=Intermediate
```

How to read the genotype line:

| Genotype line | Meaning |
|---|---|
| `A/A (homozygous reference, inside the reference block ...)` | no variant was called here, with two copies assumed; the base is shown when the site table or a pipeline table knows it, else `ref/ref` |
| `C/T (heterozygous ...)`, `T/T (homozygous ...)` | a variant call, the alleles in the order of the gVCF's GT field. A VCF 4.4 or later GT can open with a phase mark (examples under this table); it names no allele. A leading slash marks the first allele unphased, a leading vertical bar phased |
| `copy number: not checked; ...` | under a homozygous or homozygous-reference line: the genotype comes from the small-variant calls, which assume two copies. A deletion of one copy (for example CYP2D6 `*5`) leaves only the other copy's reads, so it reads the same. `og lookup` does not read the structural-variant or copy-number output; look for a deletion over the site in those sections of the report |
| `no call (no gVCF record covers this position)` | the file gives no genotype evidence here |
| `no call (reference block ... has no genotype)` | the block supplies no called allele |
| `no usable call (...; VCF GT ...)` | zero read depth, genotype quality below 20, a failed caller filter, a sample genotype filter (`FORMAT/FT`) other than `PASS`, or a reference block of more than one base that records neither its lowest depth (MIN_DP) nor a genotype quality. `FT=.`, an empty value and an absent field supply no failed-filter evidence. The original GT and available depth and quality are shown. The annotated `variant:` line of such a genotype, and a gene query's variant list, show its raw GT as no usable call too |
| `A/. (half call ...)` | the file supplies one allele and leaves the other unknown |
| `A (reference, one allele recorded (ploidy not resolved) ...)` | a reference block records one allele where you have two copies (an autosome, the PARs, a female's X), or on X or Y outside the PARs when no sex-check result in `summary.json` says male; the other copy is unknown, and the base does not count toward a gene's coverage |
| `A (one allele recorded (ploidy not resolved); REF A, ALT G)` | the same for a variant row (in the gVCF, in a VCF without reference blocks, and in the annotated VCF's `variant:` lines) whose genotype records one allele: it is hemizygous only on chrM and on a male's X or Y outside the PARs. A call with one allele counts toward a gene's coverage only on the bases where you have one copy, so a block that runs into a PAR counts only its part outside the PAR |
| `this position lies inside the variant called at ...` | the position is part of a longer variant (a deletion) that starts before it |
| `A/G; this position also lies inside the deletion chr1:998 CTAG>C, genotype CTAG/C (heterozygous). Read these calls together: the genotype at this position may not show how many copies are left.` | two calls meet here: a variant at the position, and a passing deletion that starts before it and covers it. The caller writes each call on its own, so together they do not say which copies carry which base, or how many copies are left. The words heterozygous, homozygous and hemizygous are therefore left out for the variant, and each deletion over the position is named with its own genotype. A longer variant that deletes nothing here is named the same way, with only `Read these calls together.` |
| `not resolved (the annotated VCF calls a variant at this position but the gVCF has a reference block here ...)` | step 13 left-aligns indels and the gVCF keeps the caller's position, so in a repeat one indel can sit at different positions in the two files. The `gVCF reading:` line below shows what the block says; read the `variant:` line and check the reads |
| `filter: RefCall` (or another filter) | the caller did not pass the call; read it as uncertain |
| `G/G (mtDNA call ...)`, `A/A (mtDNA reference call ...)` | a call on chrM. mtDNA has many copies per cell, so the words homozygous and heterozygous do not apply. The `mtDNA:` line under it says that a germline call does not measure heteroplasmy and can miss a variant carried by a minority of the copies; the mitochondrial analysis of step 20 looks for those |

A VCF 4.4 or later GT that opens with a phase mark, unphased and phased:

```text
/0/1
|0|1
```

The `strand:` line says every base in the answer is on the GRCh38 forward (+) strand, the strand dbSNP uses. A paper, a consumer test or a gene resource may name the alleles on the gene's strand instead. For a gene on the minus strand each base is then the complement (A-T, C-G). For example, rs4988235 is G>A here and in dbSNP, and the lactase papers name it -13910 C>T. At an A/T or C/G site the complement of one allele is the other allele, so the letters alone cannot show which strand a source used. There the answer adds a `palindromic site (A/T or C/G)` line. Find the source's strand in the source or in dbSNP before you compare alleles.

On a `variant:` line, a call with two ALT alleles needs care. Step 13 splits such a call into one record per ALT, and the split writes the other ALT as `.`, so a `1/2` call reads `1/.` and `./1`. Lookup prints such a half call as it stands and does not look for the original genotype. In an annotated VCF from an older step 13 the other ALT is `0`, so the call reads `1/0` and `0/1`. The rest of this paragraph is about those records. The split also left-aligns each record on its own, so a record can move away from the position of its call. Lookup links a record to its call only when one call in the gVCF holds the same REF and ALT (compared with their shared bases trimmed), and no other record of the annotated VCF holds them too. Step 13 drops every call whose FILTER is not `PASS` or `.` before it splits, so for a record that passed, a call that failed its filter is never its source: the record names the failed call and says the other copy is not known. A lookup reads only the calls over its own span, so a second such record may come from a call outside it. If that call has one ALT, the record's genotype and a usable genotype (the checks of `no usable call` above), the record's genotype is printed as it stands. If it has more ALTs and a usable genotype that the split turns into the record's genotype (this ALT as 1, any other allele as 0), lookup prints that genotype, such as `C/G (two different ALT alleles, no REF copy; genotype of the original call chr7:100 A>C,G ...)`. When the call and the record are both phased, the order of the alleles must match too, because the split keeps the phase: a `0|1` call is not the source of a `1|0` record, and `1|2` splits into `1|0` and `0|1`. Otherwise lookup does not print the `0` as a reference copy: it prints only the ALT the record carries, such as `C carried (the other copy is not known: ...)`.

For a gene, `N of M bases of the whole gene span, introns included, have a usable genotype call` counts bases with a complete GT that passes the checks above. Reference blocks use their minimum depth when available. A block's DP is not the depth at each of its bases, so a block of more than one base with no minimum depth counts only when it has a genotype quality. The checks use the quality and depth fields the file supplies. Each base counts once, even where records overlap. A partial alternate call masks an overlapping reference block. A separate variant with a usable genotype still counts those bases if it covers them.

The whole span is mostly intron, so a coding exon with no call moves that share by a fraction of a percent. The next line counts the same bases over the gene's coding exons only: the coding exons of its MANE Select transcript with 2 splice-site bases on each side, from `assets/callability_exons.tsv`, the table [step 16b](16b-mosdepth.md) checks. Each coding exon under 90% usable, or whose first or last 2 bases have no usable call, is listed by name. Clinical sequencing reports coverage over the coding exons and their splice sites and names the gaps there ([Rehm et al. 2013, ACMG laboratory standards for next-generation sequencing](https://doi.org/10.1038/gim.2013.92)). A gene the table does not list says `coding exons: not measured`; read its span share with that in mind.

In the reports part, each entry is one line of `key=value` pairs, cut at 300 characters. The entry starts with the `low_confidence` mark, then the locus (`chrom`, `pos`, `ref`, `alt`), then the longer marks that say a call or a variant may not be what it looks like (`call_evidence`, `cdna`), so the cut never removes the marks or the locus. When step 6's cDNA/transgene read check flagged a ClinVar hit, a line `cDNA/transgene read check: flagged` with the check's note comes before the entry: its alt reads are clipped at exon edges, the mark of spliced cDNA, a vector or a processed retrocopy rather than of a plain variant, so check the reads before trusting the call. A hit that the check did not look at gets the line `cDNA/transgene read check: not checked` with the reason. Without a read-check table, one line under the ClinVar title says that no hit was checked. The genotype of a low-quality call reads `not shown (low-quality call)`, as in the reports.

**APOE.** An answer about the gene APOE, rs429358 or rs7412 opens with the warning the reports put before their APOE lines, before any genotype. Many people choose not to learn this result ([step 42](42-traits.md)). For one of the two sites, the reports part also gives the APOE line, which reads both sites together, in full. When the call at one of these sites is not usable, the answer gives the reason and not the genotype, because it could name an allele you do not have.

An rsID found in a site or pipeline table gives a position, not an allele. So under each `variant:` line of an rsID query, lookup says when that record is not the rsID: `this is a different variant at the same position, not rs... (this record: rs...)` when the record names other rsIDs, and its gene, consequence and ClinVar lines then belong to that other variant. When the record names no rsID, the line says `matched by position only`: the record may be the rsID or a different variant, and lookup cannot tell which. Read its gene, consequence and ClinVar lines as uncertain until you compare its REF and ALT with the rsID's alleles in dbSNP.

Two ClinVar lines can appear. `ClinVar (pipeline's ClinVar file)` comes from the ClinVar release step 13 annotated with, the one [step 6](06-clinvar-screen.md) screens against. That file holds only the Pathogenic and Likely pathogenic records, so the line shows a class only for a variant that release calls P/LP. For any other annotated variant it reads `not listed as pathogenic or likely pathogenic in this release`: a benign, uncertain or conflicting class in the current release is not shown, and neither is a variant ClinVar does not list. `clinical significance (VEP cache)` is Ensembl's copy inside the VEP cache, fixed with the cache release, so it can be older than the first. A variant that the cache still calls pathogenic but the current release has downgraded shows the cache's class under the `not listed` line.

### Why is there no finding?

`--why` runs `og lookup why`, which reads `summary.json` and the same files as a lookup. A made-up answer:

```text
== TP53
  No step of this run reports a finding for it.
  Not read well enough to call: exon TP53:exon5 is 0.0% callable (bases with 10 or more reads of mapping quality 20 or more); a call needs 90.0%.
  Steps with no result of this run: Cancer predisposition (CPSR) (step 17): did not run.
  This is not a negative clinical test. The reports do not list variants of uncertain significance, likely benign variants or benign variants.
```

The answer gives what applies, in this order:

| Line | Meaning |
|---|---|
| `The reports have a result for it: ...` | a section reports it; read it there. A section marked `in part from an earlier run` read some older files |
| `This run has no result for it. The reports still show one of an earlier run: ...` | the step did not complete in this run, and the reports keep its older result |
| `Held back, not a confirmed finding: ...` | a step saw something and did not report it as a confirmed finding: a weak call, a variant of a gene that needs two, a class 3 structural variant, a genotype with positions not read. The reports can list it for review |
| `Not assessed: ...` | nothing of this run shows whether the gene was read: step 16b or the ClinVar screen did not run or failed, or its result is from an earlier run or cannot be read |
| `Not read: it is outside what this run called.` | the run was limited to some regions, or has no calls on that chromosome |
| `Not read well enough to call: ...` | [step 16b](16b-mosdepth.md) measured the gene, and a coding exon or the whole gene had too few reads |
| `Its reads were there: ...` | step 16b measured the gene and it passed. The line gives the number of coding exons and the mean depth of the genome |
| `Not shown to be read: ...` | step 16b has no complete result for this gene. The mean depth of the genome cannot show a gap in one gene |
| `Not matched to the reports: ...` | for a position: no table and no annotated variant gives an rsID there, so the answer cannot tell whether a step reports a finding at it. Also for a called insertion or deletion that no annotation has at this position: step 13 can write it at another position, under an rsID that this answer does not see. Also for a called variant that the annotated VCF does not have and no table names: the steps that read that file did not look at it. Ask for the gene |
| `Steps with no result of this run: ...` | the screens that did not run, failed, or wrote a file that cannot be read |

For a gene the answer then lists the calls in its coding exons that were held back, and for a site what the genotype file shows there. `Read in part` means that the genotype file does not give the base of every copy there (`0/.`, or one allele at a site with two copies), so the site is not read as reference. `Not resolved` means that the annotated VCF calls a variant there and the genotype file does not: an indel in a repeat can be written at another position in each file. `Its class` is the class of the allele the genotype file calls. An annotated variant with other alleles is named with them, and the answer says that its relation to the call is not resolved. When the genotype file calls two different alleles, each class names its allele. When the annotated VCF is older than the callset, a note says so before the class of a variant. The [live page's search](24-html-report.md) and [`og_findings`](mcp.md#answers-in-detail) give the same reasons from `summary.json` alone. `og_findings` uses fixed words and leaves out the steps' own notes, because its answers leave the computer.

With [secondary findings](results/secondary-findings.md#turn-off-secondary-findings) off, a gene of that list gets one fixed answer, `closed by settings: ...`. So does an rsID or a position in such a gene, and an rsID that no fixed table places. The words are the same whether or not you have a variant there. For any other position, `--why` then leaves the annotated VCF out: it gives no class, and it does not say when that file has a variant there.

## Runtime

For a recorded pair, the launcher runs validation containers before the query container. Validation hashes the complete VCF, gVCF, and both indexes, even for a single-site query. The query container answers all queries. With indexed files, it reads the region for a site or gene query, which takes well under a second inside that container. An rsID that is in neither the site table nor the pipeline tables makes the command read the whole annotated VCF once, for all such rsIDs of the command line together, on two cores. Lookup streams a standalone variant VCF or an annotated VCF without an index for each region and prints a note. A streamed file skips the launcher's intake check, so lookup checks its header itself: a file that declares a primary chromosome with its GRCh37 length or with `assembly=GRCh37` (or hg19, b37), or whose `##reference` line names GRCh37 or one of its FASTA files (hg19, b37, `Homo_sapiens_assembly19`, `human_g1k_v37`, `hs37d5`), is refused before any record is read. A `##assembly` line is not read: VCF keeps it for a file of assembled breakpoint contigs. When the header gives no GRCh38 chromosome length, a note says the build is not verified. Streaming keeps only records in the queried region in memory and can take minutes on a whole genome. `og vcf index --own` speeds up these queries. An index og did not build for that exact file is never read, whatever its age, because it may lack a chromosome the file has: the file is streamed whole, with a note.

## Notes

- Positions are GRCh38, the pipeline's reference. A position from a GRCh37 (hg19) source points elsewhere: convert it first, or ask by rsID.
- The command reads one sample, the one you name. It stops on a genotype or annotation VCF with more than one sample column, so it never shows another person's genotype under your name. Extract yours first with `bcftools view -s NAME`. It also stops on a file with no sample column (a sites-only VCF) or with no valid `#CHROM` header line, which cannot say whose genotypes it holds. The one sample column must carry your sample name, and the annotation VCF must name the same sample. A provider's VCF often uses its own id for you. Then set `LOOKUP_VCF_SAMPLE` to that id, for example `LOOKUP_VCF_SAMPLE=VENDOR123 ./scripts/owngenome-lookup.sh your_name CFTR`. It changes nothing in your results.
- The reports part reads `summary.json` as it is. After rerunning a step, rerun `generate-report.sh` so the lookup sees the new result. Sections that did not run are not read; a section from an earlier run is marked stale. Every answer names the sections that were not read, each with its step and state (`not read: ClinVar screen (step 06, unreadable), Cancer predisposition (CPSR) (step 17, missing)`), also when another section mentions the query, so a screen that failed or never ran does not read as a clean result. With the ACMG secondary findings switched off, `summary.json` has no section for them, so `not read:` does not name them. The sections that classify variants (the ClinVar screen, the ACMG secondary findings, the carrier list, CPSR and the clinical filter) come first. When no section mentions the query, the line opens with "none of the reports mentions X in the sections that ran".
- An answer here is a reading of your own files, not a clinical result. A finding that matters goes to a genetic counsellor or physician and is confirmed by a clinical test.
