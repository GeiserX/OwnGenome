# Glossary

Terms used throughout this pipeline's documentation, explained for people who are not bioinformaticians.

---

**Allele** — One of the possible versions of a gene or variant at a specific position. You have two alleles at most positions (one from each parent). Example: at a SNP position, the reference allele might be `A` and the alternate allele `G`.

**Allele Frequency (AF)** — How common a variant is in a population. AF=0.01 means 1% of the copies of that stretch of DNA in the population (alleles, two per person on an autosome) carry it. That is about 2% of people with at least one copy on an autosome, if the population mates at random (Hardy-Weinberg): the share of people is not the AF. Common in gnomAD and ClinVar annotations. On mitochondrial DNA (chrM), reported AF is instead the sample's allele fraction—the share of mtDNA copies carrying the variant—not a population frequency.

**ALT** — The alternate allele; the version that differs from the reference genome. In a VCF file, ALT lists the alternate allele(s) seen at the site; the sample's genotype (GT) says which alleles it carries: `0` is REF, `1` the first ALT, `2` the second, `.` no call. With `REF=A, ALT=G`, a GT of `0/1` carries one `G`, and `0/0` carries none.

**Autosomal Dominant** — A variant in one copy of a gene is enough to cause the condition. Contrast with autosomal recessive.

**Autosomal Recessive** — Both copies of a gene must be affected (homozygous or compound heterozygous) for the condition to manifest. Having one copy makes you a carrier.

**BAM** — Binary Alignment Map. A binary file containing sequencing reads aligned to a reference genome. Typically 80-120 GB for 30X WGS. Requires a `.bai` index file.

**Benign** — A variant classification meaning the variant is not disease-causing. The opposite of pathogenic.

**BND** — Breakend. VCF notation for one side of a junction between two genome positions that are not adjacent in the reference, with the partner position and orientation in ALT. It can encode a deletion, duplication, inversion or translocation; GRIDSS writes every call this way. The supporting evidence (split reads, read pairs, assembly) and the call quality are separate: judge each call by its FILTER and caller support, not by its BND notation.

**Carrier** — A person who has one copy of a recessive disease variant (heterozygous). Carriers of an autosomal recessive condition are typically unaffected but can pass the variant to children. A woman with one X-linked variant can have signs of the condition (see X-linked).

**chrM** — Chromosome M (mitochondrial). The small circular genome inside mitochondria (~16,569 bp). Inherited maternally.

**ClinVar** — NCBI's public database of clinically significant genetic variants. Each entry includes a significance classification (pathogenic, benign, VUS, etc.) and supporting evidence.

**Conflicting classifications (ClinVar)** — ClinVar's label for a variant that labs classify differently, for example two labs calling it pathogenic and one uncertain. Such a record is not a hit of step 06. When at least one lab calls it pathogenic or likely pathogenic, step 06 lists it apart in `<sample>_clinvar_conflicting.tsv`, to review with a clinician.

**CNV** — Copy Number Variant. A region of the genome that is deleted or duplicated relative to the reference. Detected by CNVpytor (depth-based) and Manta/Delly (read-pair based).

**Compound Heterozygous** — Having two different variants in the same gene, one on each copy (in trans). Usually one comes from each parent, but one can be de novo. Two pathogenic variants in trans can cause a recessive condition even though neither variant is homozygous; whether they do depends on the variants and the disease mechanism.

**Coverage / Depth** — The average number of sequencing reads covering each position. "30X" means each position is read ~30 times on average. Higher coverage = more accurate variant calling.

**CRAM** — Compressed Reference Alignment Map. A compressed version of BAM (40-60% smaller) that stores reads as differences from the reference genome.

**De Novo** — A variant that appeared for the first time in an individual (not inherited from either parent). Typically 50-100 de novo SNVs per genome.

**DEL** — Deletion. A structural variant where a segment of DNA is missing compared to the reference.

**DeepVariant** — Google's deep learning-based variant caller. Uses a neural network trained on labeled sequencing data to call SNPs and indels.

**DUP** — Duplication. A structural variant where a segment of DNA is copied one or more extra times.

**FASTQ** — A text-based format for storing raw sequencing reads and their quality scores. Paired-end sequencing produces two files (R1 and R2).

**gnomAD** — Genome Aggregation Database. Version 4.1, which the pipeline uses, holds allele frequencies from 807,162 people: 730,947 exomes and 76,215 genomes. The standard reference for how common a variant is in the general population. Its participants are not a screened healthy cohort: they were not checked for each condition, cohorts recruited for severe paediatric disease are left out, but people with adult-onset conditions (in biobanks and adult case-control studies) are in it, so a disease allele can be present.

**GRCh37 / hg19** — The older human genome reference assembly (2009). Some vendors still deliver data aligned to this build. Their nuclear chromosomes match, but hg19's original chrM is a different mitochondrial sequence (16,571 bp), so its positions do not line up with the rCRS (16,569 bp) used by GRCh37's MT and GRCh38's chrM: the offset depends on the position, and some positions have no rCRS equivalent, so convert with a conversion table, not a fixed shift; see the [chip data guide](chip-data-guide.md#step-2-convert-raw-data-to-grch38-vcf).

**GRCh38 / hg38** — The current human genome reference assembly (2013, with updates). This pipeline uses GRCh38 exclusively.

**Haplogroup** — A group of similar genetic variants inherited together, used to trace ancestry through maternal (mitochondrial) or paternal (Y-chromosome) lineages.

**Heteroplasmy** — Having more than one mitochondrial DNA sequence in a cell or tissue. OwnGenome reports Mutect2's `AF`, its estimate of the fraction of the variant in the sequenced sample's mtDNA (usually blood), not a raw count of reads; it is averaged over many cells, not the mixture inside any one cell. Low-level heteroplasmy (<5%) is normal and increases with age.

**Heterozygous (het, 0/1)** — Having two different alleles at a position. In VCF genotype fields, `0` is the reference allele and `1`, `2` and up are the alternate alleles in the ALT column. A reference and an alternate allele is `0/1`; two different alternate alleles is `1/2`, with no reference copy.

**HLA** — Human Leukocyte Antigen. A highly polymorphic gene complex on chromosome 6 involved in immune function. Difficult to type accurately from short-read WGS.

**Homozygous (hom, 1/1)** — Having two copies of the same allele at a position. Homozygous reference is `0/0`; homozygous alternate is `1/1`, or `2/2` for the second alternate allele. A male has one copy of chrX and chrY outside the pseudoautosomal regions, so a call there is hemizygous (one allele), even when the caller writes it as `1/1`.

**Imputation** — Statistical prediction of missing genotypes based on known patterns of genetic variation (linkage disequilibrium). Used to fill gaps in genotyping array data.

**Indel** — An insertion or deletion of one or more bases. Distinct from structural variants (which are larger, typically >50 bp).

**INV** — Inversion. A structural variant where a segment of DNA is flipped in orientation relative to the reference.

**Likely Pathogenic** — A variant classification one step below "Pathogenic": very probably disease-causing (by the ACMG/AMP convention, more than 90% certainty), with somewhat less evidence than Pathogenic. It is treated like Pathogenic for follow-up. Whether it causes disease in you still depends on the gene, the inheritance and the penetrance.

**Loss of Function (LoF)** — A variant that is predicted to destroy the function of a gene (stop-gain, frameshift, splice donor/acceptor disruption). It is not the same as VEP's "HIGH impact", a consequence category on one transcript that also holds stop-lost, start-lost and transcript amplification. Whether a variant really destroys the gene's function depends on the transcript and on how the gene causes disease.

**MAF** — Minor Allele Frequency. The frequency of the less common allele at a variant position. Often used interchangeably with AF for rare variants.

**Manta** — An SV caller that uses paired-end read distance and split reads to detect structural variants. Fast and accurate for deletions and duplications.

**Missense** — A single nucleotide change that results in a different amino acid in the protein. May or may not affect protein function.

**PASS** — A VCF FILTER value meaning the variant passed every filter that was applied. The FILTER column has three kinds of value: `PASS`; a named filter, such as `LowQual` or `RefCall`, which means the variant failed that filter (review it or leave it out); and `.`, which means no filter was applied, so its quality was not judged. A `.` is common in array conversions and in raw output of some callers: filter such calls before you use them, rather than treat them as failed.

**Pathogenic** — A variant classification meaning the variant is known to cause disease. The strongest clinical significance level in ClinVar.

**Penetrance** — The proportion of people with a pathogenic variant who actually develop the associated disease. "Incomplete penetrance" means not everyone with the variant gets sick.

**PGx / Pharmacogenomics** — The study of how genetic variants affect drug metabolism and response. Used to guide medication selection and dosing.

**PolyPhen** — A tool that predicts whether an amino acid change is damaging to protein function. Scores range from 0 (benign) to 1 (probably damaging).

**REF** — The reference allele; the version found in the reference genome at that position.

**ROH** — Run of Homozygosity. A long stretch of DNA where both copies are identical. Large ROH segments can indicate parental relatedness.

**SIFT** — A tool that predicts whether an amino acid change affects protein function. Scores below 0.05 are predicted "deleterious"; 0.05 or above are "tolerated." VEP rounds the score to two decimals, so a displayed 0.05 can be either: read the word VEP prints.

**SNP / SNV** — Single Nucleotide Polymorphism / Variant. A single base-pair change (e.g., A>G). The most common type of genetic variant (roughly 3.5-4.3 million SNVs per genome, depending on ancestry; about 4-5 million variant sites in all, with indels). These are published medians, a rough guide, not a QC range.

**Star Allele** — A standardized naming system for pharmacogene variants (e.g., CYP2C19\*2, CYP2D6\*4). Used by PharmCAT and pharmacogenomics databases.

**STR** — Short Tandem Repeat. A short DNA motif, usually 1-6 bases, repeated many times in a row (e.g., CAGCAGCAG...). Pathogenic expansions cause diseases like Huntington's. The STRchive catalog that step 9 reads also includes some longer disease-related tandem repeats, such as the 12-base CSTB repeat.

**SV** — Structural Variant. A large-scale genomic rearrangement (>50 bp): deletion, duplication, inversion, insertion, or translocation.

**Tabix / TBI** — An index format for coordinate-sorted, block-compressed files (VCF, BED). Allows rapid random access to specific genomic regions. The `.tbi` file must accompany `.vcf.gz` files.

**VCF** — Variant Call Format. A tab-delimited text file listing genetic variants with their position, alleles, quality scores, and annotations. The standard format for variant data.

**VEP** — Variant Effect Predictor. Ensembl's tool for annotating variants with functional consequences, population frequencies, and pathogenicity predictions.

**VUS** — Variant of Uncertain Significance. Not enough evidence to classify as pathogenic or benign. Not clinically actionable. May be reclassified in the future as more data accumulates.

**WGS** — Whole Genome Sequencing. Sequencing the entire ~3.1 billion base pairs of a genome. Produces FASTQ files that are processed through this pipeline.

**X-linked** — A gene located on the X chromosome. Males (XY) have only one copy, so a single pathogenic variant can cause disease. Females (XX) have two copies: often a carrier, but one changed copy can cause signs, mild or full, in some genes (for example Fabry disease, GLA, and OTC deficiency) and causes disease in X-linked dominant conditions. How likely and how severe depends on the condition.
