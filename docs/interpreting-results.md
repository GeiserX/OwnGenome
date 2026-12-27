# Interpreting Your Results

You've run the pipeline. Now you have directories full of VCFs, TSVs, and HTML reports. This guide explains what to look at first and what it all means — no bioinformatics degree required.

## Before You Look: What the Pipeline Can Tell You

Decide what you want to know before you open the reports. A default run looks further than most people expect:

- **Secondary findings: when a run screens them.** A secondary finding is a pathogenic or likely pathogenic variant in a gene of the ACMG SF list, found while you looked for something else. The list includes genes for inherited heart conditions that can cause sudden death (cardiomyopathies, arrhythmias), familial hypercholesterolaemia and some metabolic diseases. A finding there can be serious and actionable even though you never asked about it. Two parts of the pipeline screen these genes:
    - Step 17 (CPSR) runs with `--secondary_findings`, so it reports the ACMG SF genes beside its cancer genes.
    - The report's secondary-findings card reads step 6's ClinVar hits. When step 23 left a clinical VCF (it needs the VEP cache), the card also reads its rare HIGH-impact variants.

    Whether they run depends on how you start the pipeline:

    | How you run | CPSR's secondary findings (step 17) | The report's card |
    |---|---|---|
    | `run-all.sh` after a plain `setup.sh` | Yes. Setup installs the CPSR bundle and its VEP cache by default. | Yes, from the ClinVar hits and the HIGH-impact variants |
    | `run-all.sh` after `setup.sh --no-clinical-data`, or after a clinical download that failed | No. `run-all.sh` skips step 17 and prints why in its plan. | Yes, from the ClinVar hits only. It says that HIGH-impact variants were not checked. |
    | `run-all.sh` with `TOOLS` set | Only when `TOOLS` names `cpsr` and the CPSR data is installed | Only when `TOOLS` names `clinvar` |
    | A direct `nextflow run` with the default `--tools` | No | No |

    The default `--tools` of a direct `nextflow run` has neither `clinvar` nor `cpsr`, so that run screens no secondary findings. To screen them, add `clinvar` (with `--clinvar` and `--clinvar_index`) and `cpsr` (with `--pcgr_data` and `--vep_cache_cpsr`) to `--tools`, as in the [example with the tools that need databases](getting-started.md#nextflow-directly). `run-all.sh` passes all of these for you.
- **APOE and Alzheimer's disease.** Step 25 computes a score for late-onset Alzheimer's disease (PGS000334). Its two largest weights are the APOE variants rs429358 and rs7412, which define the ε2, ε3 and ε4 alleles, and the summary report lists that score with the others. The ε4 allele raises the risk; it does not say who will get the disease. Many people choose not to learn their APOE status. Decide before you open the step 25 output.
- **Your relatives.** A result about you is also information about your family. You share half your DNA with each parent and child, and about half with each brother or sister. Take a pathogenic variant on one copy of a gene on chromosomes 1 to 22. Each of your children has a 50% chance to inherit it. One of your parents most likely carries it too, unless it arose new in you (de novo). If a parent carries it, each brother or sister has a 50% chance to carry it. A variant on chromosome X, or one on both copies of a gene, follows other patterns. Whether a relative who carries the variant is affected depends on the gene. In a dominant gene one copy can cause the disease, though not always. In a recessive gene one copy makes a carrier. Comparing two genomes (see [multi-sample](multi-sample.md)) can also reveal unexpected family relationships.
- **Insurance.** The rules depend on where you live. In the United States, GINA stops covered health plans and most employers from using genetic information. Its employment rules do not apply to employers with fewer than 15 employees or to the US military, which may use genetic information in employment decisions. Its health-insurance protections include the Veterans Health Administration. TRICARE may not use genetic information for coverage, underwriting or premiums, but TRICARE depends on military employment, so a result can still affect access to it. GINA does not cover life, disability or long-term-care insurance. Elsewhere the rules differ. Some insurers ask whether you have had a genetic test, and a result entered in your medical record can count. Check what applies to you before you act on a finding.
- **Some genes cannot be read well with short reads.** In a gene inside a segmental duplication, over a false duplication of GRCh38 or only on an ALT contig, short reads often fit two places equally and get mapping quality 0, so no caller uses them. A "no finding" in such a gene says nothing. The report's section "Genes this genome could not read reliably" (Quality chapter, from step 16b) judges the genes of `assets/callability_genes.tsv`: the hard-to-read genes and, on lines of their own, the other ACMG SF and CPIC genes. On a genome, a gene is listed when fewer than 90% of its bases, or fewer than 90% of the bases of any one of its coding exons, had 10 or more reads of mapping quality 20 or more. A genome's gene with no measured coding exon, and every gene of a run (genome or exome) without step 16b's exon table, is judged on all its bases alone; an ACMG SF or CPIC gene that is not hard to read is then listed as `coding exons not measured`. On an exome with that table, a gene is judged on its coding exons alone, and the share of the whole gene is ignored. A gene the table has no coding exon of is then not judged: it is listed as `not assessed on an exome`. The section gives the share each listed gene reached (a gene listed for one exon names that exon, so it can show a share above 90%: ["When no hit means less"](results/clinvar.md#clinvar-screen-step-6)), and it lists the genes the default reference cannot hold at all ("not on this reference": GSTT1, LILRA3 and others). Genes with a step of their own (SMN1 and SMN2 in step 35, the pypgx genes in step 32, HBA1, HBA2, LPA and RHD in the depth engine, HLA-DRB3, HLA-DRB4 and several KIR genes in step 08) are listed apart; read that step's section for them. GSTT1 is not one of them: step 32 cannot call it on the default reference. [Step 16b](16b-mosdepth.md#gene-callability) says where the list comes from.
- [Turn off secondary findings](results/secondary-findings.md#turn-off-secondary-findings) to hide them in the report, the live site and the OwnHealth handoff. CPSR still reports primary cancer findings.

---

## Before You Panic: What Every Genome Looks Like

If this is your first time looking at your own genomic data, the numbers can be alarming. Every healthy genome has findings like the ones below.

The ranges are rough guides for a 30x short-read whole genome. OwnGenome did not measure them, and they are not limits. Your own counts depend on:

- your ancestry: the reference genome and the databases are closer to some populations than to others;
- read depth and coverage;
- the caller and its filters;
- the gene panel or database release a step reads.

A count outside a range is not a finding by itself. Read the findings, not the count.

| Finding | Rough typical range | Why It Seems Scary |
|---|---|---|
| Variants (PASS, genotype with an ALT allele) | about 4-5 million PASS calls (more in African ancestry; all VCF records, RefCall and filtered calls included, run higher) | Sounds like millions of "mutations" — but >99.9% are normal human variation. The VCF record count above it is higher: it also holds RefCall (reference-looking) and filtered records |
| ClinVar pathogenic hits (step 6) | a handful, often under 10 | Step 6 screens against Pathogenic/Likely_pathogenic only, at any review status. Many hits are one copy in an autosomal recessive gene (carrier status). A hit in a dominant gene, an X-linked hit in a male (one copy is all he has) or in a female for some X-linked conditions, or two hits in one recessive gene can matter; how much depends on the inheritance, genotype, phase and penetrance of each hit |
| HIGH impact variants (VEP) | from about 150 to a few hundred (a typical genome has 149-182 protein-truncating sites alone, [1000 Genomes 2015](https://doi.org/10.1038/nature15393); VEP's HIGH class also counts start and stop losses and takes the most severe effect on any transcript) | Most are heterozygous in non-essential genes. For recessive genes, one copy is typically tolerated (but see haploinsufficiency). |
| Structural variants | thousands | Most are in non-coding regions. Your parents had them too. The count depends strongly on the callers you ran. |
| Low-level heteroplasmic mitochondrial variants | from none to dozens | The count depends on read depth on chrM and on the caller's allele-fraction floor. Low-level heteroplasmy is common and often age-related. |
| VUS (Variants of Uncertain Significance) | 20-200+ | "Uncertain" means **not enough data yet**, not "probably bad" |

---

## Start Here: The Three Most Important Outputs

1. [ClinVar Screen (Step 6)](results/clinvar.md#clinvar-screen-step-6){ #1-clinvar-screen-step-6 }
2. [PharmCAT Report (Step 7)](results/pharmacogenomics.md#pharmcat-report-step-7){ #2-pharmcat-report-step-7 }
3. [CPSR Report (Step 17)](results/secondary-findings.md#cpsr-report-step-17){ #3-cpsr-report-step-17 }

---

## The Report Chapters

Each chapter of the report has its own page in this guide. The links below keep the old addresses of the sections on this page working.

- [Secondary Findings and Carrier Status](results/secondary-findings.md)
    - [Carrier Status Is Not Disease](results/secondary-findings.md#carrier-status-is-not-disease){ #carrier-status-is-not-disease }
    - [Clinical Filter (Step 23)](results/secondary-findings.md#clinical-filter-step-23){ #clinical-filter-step-23 }
    - [Variant Prioritization (Step 31)](results/secondary-findings.md#variant-prioritization-step-31){ #variant-prioritization-step-31 }
- [ClinVar and Variant Annotation](results/clinvar.md)
    - [The VUS Trap](results/clinvar.md#the-vus-trap){ #the-vus-trap }
    - [ClinVar Star Ratings](results/clinvar.md#clinvar-star-ratings){ #clinvar-star-ratings }
    - [VEP Annotation (Step 13)](results/clinvar.md#vep-annotation-step-13){ #vep-annotation-step-13 }: [What It Adds](results/clinvar.md#what-it-adds){ #what-it-adds }, [gnomAD Frequency: Your Best Sanity Check](results/clinvar.md#gnomad-frequency-your-best-sanity-check){ #gnomad-frequency-your-best-sanity-check }, [Filtering Strategy](results/clinvar.md#filtering-strategy){ #filtering-strategy }, [What "HIGH Impact" Means](results/clinvar.md#what-high-impact-means){ #what-high-impact-means }
    - [Pathogenicity Scores (Step 30 — vcfanno)](results/clinvar.md#pathogenicity-scores-step-30-vcfanno){ #pathogenicity-scores-step-30-vcfanno }: [CADD](results/clinvar.md#cadd-combined-annotation-dependent-depletion){ #cadd-combined-annotation-dependent-depletion }, [REVEL](results/clinvar.md#revel-rare-exome-variant-ensemble-learner){ #revel-rare-exome-variant-ensemble-learner }, [AlphaMissense](results/clinvar.md#alphamissense){ #alphamissense }, [SpliceAI](results/clinvar.md#spliceai){ #spliceai }, [gnomAD Gene Constraint (Step 23 summary)](results/clinvar.md#gnomad-gene-constraint-step-23-summary){ #gnomad-gene-constraint-step-23-summary }
    - [Quick Variant Filtering Recipes](results/clinvar.md#quick-variant-filtering-recipes){ #quick-variant-filtering-recipes }
- [Pharmacogenomics and HLA](results/pharmacogenomics.md)
    - [HLA Typing (Step 8)](results/pharmacogenomics.md#hla-typing-step-8){ #hla-typing-step-8 }
    - [More Pharmacogenomics: Cyrius, CPIC, pypgx and the Consensus (Steps 21, 27, 32, 36)](results/pharmacogenomics.md#more-pharmacogenomics-cyrius-cpic-pypgx-and-the-consensus-steps-21-27-32-36){ #more-pharmacogenomics-cyrius-cpic-pypgx-and-the-consensus-steps-21-27-32-36 }
- [Structural Variants, Copy Number and Repeats](results/structural-and-repeats.md)
    - [Structural Variants (Steps 4, 5, 15, 18, 19, 22)](results/structural-and-repeats.md#structural-variants-steps-4-5-15-18-19-22){ #structural-variants-steps-4-5-15-18-19-22 }: [What Are Structural Variants?](results/structural-and-repeats.md#what-are-structural-variants){ #what-are-structural-variants }, [A Note About BND (Breakend) Calls](results/structural-and-repeats.md#a-note-about-bnd-breakend-calls){ #a-note-about-bnd-breakend-calls }, [How Many Is Normal?](results/structural-and-repeats.md#how-many-is-normal){ #how-many-is-normal }, [Which Callers to Trust?](results/structural-and-repeats.md#which-callers-to-trust){ #which-callers-to-trust }, [SV Consensus (Step 22)](results/structural-and-repeats.md#sv-consensus-step-22){ #sv-consensus-step-22 }, [AnnotSV Output](results/structural-and-repeats.md#annotsv-output){ #annotsv-output }
    - [STR Expansions (Step 9)](results/structural-and-repeats.md#str-expansions-step-9){ #str-expansions-step-9 }: [What Are Repeat Expansions?](results/structural-and-repeats.md#what-are-repeat-expansions){ #what-are-repeat-expansions }, [How to Read ExpansionHunter Output](results/structural-and-repeats.md#how-to-read-expansionhunter-output){ #how-to-read-expansionhunter-output }, [Stranger Annotation (Step 9b)](results/structural-and-repeats.md#stranger-annotation-step-9b){ #stranger-annotation-step-9b }
    - [CNVpytor Results (Step 18)](results/structural-and-repeats.md#cnvpytor-results-step-18){ #cnvpytor-results-step-18 }
    - [Delly Results (Step 19)](results/structural-and-repeats.md#delly-results-step-19){ #delly-results-step-19 }
    - [SMN1 and SMN2 Copy Number (Step 35, opt-in)](results/structural-and-repeats.md#smn1-and-smn2-copy-number-step-35-opt-in){ #smn1-and-smn2-copy-number-step-35-opt-in }
    - [Lp(a) and the LPA KIV-2 Count (Step 46, opt-in)](results/structural-and-repeats.md#lpa-and-the-lpa-kiv-2-count-step-46-opt-in){ #lpa-and-the-lpa-kiv-2-count-step-46-opt-in }
    - [Mobile Element Insertions (Step 50, opt-in)](results/structural-and-repeats.md#mobile-element-insertions-step-50-opt-in){ #mobile-element-insertions-step-50-opt-in }
- [Ancestry, Lineage and Polygenic Scores](results/ancestry-and-lineage.md)
    - [ROH Analysis (Step 11)](results/ancestry-and-lineage.md#roh-analysis-step-11){ #roh-analysis-step-11 }: [What It Means](results/ancestry-and-lineage.md#what-it-means){ #what-it-means_1 }, [How to Read](results/ancestry-and-lineage.md#how-to-read){ #how-to-read }, [Centromeres and Heterochromatin](results/ancestry-and-lineage.md#centromeric-artifacts){ #centromeric-artifacts }
    - [Mitochondrial Haplogroup (Step 12)](results/ancestry-and-lineage.md#mitochondrial-haplogroup-step-12){ #mitochondrial-haplogroup-step-12 }: [What It Means](results/ancestry-and-lineage.md#what-it-means_1){ #what-it-means_2 }, [Common European Haplogroups](results/ancestry-and-lineage.md#common-european-haplogroups){ #common-european-haplogroups }, [Medical Relevance](results/ancestry-and-lineage.md#medical-relevance){ #medical-relevance }, [Exploring Your Branch](results/ancestry-and-lineage.md#exploring-your-branch){ #exploring-your-branch }
    - [Mitochondrial Variants (Step 20)](results/ancestry-and-lineage.md#mitochondrial-variants-step-20){ #mitochondrial-variants-step-20 }
    - [Ancient Populations (Step 44, opt-in)](results/ancestry-and-lineage.md#ancient-populations-step-44-opt-in){ #ancient-populations-step-44-opt-in }
    - [Polygenic Risk Scores (Step 25)](results/ancestry-and-lineage.md#polygenic-risk-scores-step-25){ #polygenic-risk-scores-step-25 }
- [Telomeres and Somatic Variants](results/traits-and-somatic.md)
    - [Relative Telomere Content (Step 10)](results/traits-and-somatic.md#relative-telomere-content-step-10){ #telomere-length-step-10 }: [What It Means](results/traits-and-somatic.md#what-it-means){ #what-it-means }, [How to Interpret](results/traits-and-somatic.md#how-to-interpret){ #how-to-interpret }, [Limitations](results/traits-and-somatic.md#limitations){ #limitations }
    - [Somatic Variants (Step 29) [EXPERIMENTAL]](results/traits-and-somatic.md#somatic-variants-step-29-experimental){ #somatic-variants-step-29-experimental }
- [Data Quality and Reports](results/quality.md)
    - [Reads, Alignment, Variant Calling and Coverage (Steps 1b, 2, 3, 16, 16b)](results/quality.md#reads-alignment-variant-calling-and-coverage-steps-1b-2-3-16-16b){ #reads-alignment-variant-calling-and-coverage-steps-1b-2-3-16-16b }
    - [Reports (Steps 24 and 28)](results/quality.md#reports-steps-24-and-28){ #reports-steps-24-and-28 }

---

## What to Do Next

1. **Share your PharmCAT report** with your prescribing physician or pharmacist
2. **Review ClinVar pathogenic hits** — check if any are in dominant genes, on the X chromosome or in the mitochondrial DNA, or if you carry two copies of a recessive gene's variants ([which hits need follow-up](results/clinvar.md#clinvar-screen-step-6))
3. **Read the CPSR HTML report** (when step 17 ran) — it's designed for clinical interpretation and will highlight anything that needs attention
4. **If you find something concerning:** Don't panic. Discuss with a genetic counselor. Many "pathogenic" variants have incomplete penetrance (not everyone with the variant gets the disease)
5. **For carrier status findings:** Relevant mainly for family planning. If both partners carry a pathogenic variant for the same recessive condition, each child has a 25% chance of inheriting both; whether that causes disease depends on the variants and the condition. For an X-linked condition, a woman with one changed copy passes it to each child with a 1 in 2 chance: a son who inherits it can be affected whatever her partner carries, the risk for a daughter also depends on the X she gets from her father, and the woman may have signs herself

---

## Re-running with Updated Databases

Genomic databases are updated continuously. Variants classified as VUS today may be reclassified next year. Periodic re-analysis is one of the most valuable things you can do.

### What to Update and When

| Database | Update Frequency | Pipeline Steps Affected | How to Update |
|---|---|---|---|
| ClinVar | Monthly (the release `setup.sh` downloads; NCBI also builds weekly files) | Step 6 (ClinVar screen) | Re-download from NCBI FTP (see [00-reference-setup.md](00-reference-setup.md)) |
| VEP cache | Every 6 months | Step 13 (VEP annotation) | Download new release from Ensembl FTP |
| PCGR/CPSR data | Every 6-12 months | Step 17 (CPSR) | Download new bundle from PCGR GitHub releases |
| PharmCAT | Every few months | Step 7 (pharmacogenomics) | Bump `PHARMCAT_IMAGE` in `versions.env`, then pull it |
| AnnotSV annotations (ClinGen dosage, OMIM morbid genes, known pathogenic and benign SVs) | With each AnnotSV release (about yearly) | Step 5 (AnnotSV), and the SV class 4 and 5 calls in the secondary findings and the reports | Bump `ANNOTSV_IMAGE` and `ANNOTSV_ANNOTATIONS_VERSION` together in `versions.env`. Move `$GENOME_DIR/annotsv_annotations` aside (setup keeps a bundle already in place), run `./scripts/setup.sh --annotsv-data $GENOME_DIR`, then rerun step 5 and the reports (`bin/og recheck --sample your_sample --rerun` does it) |

### Recommended Re-analysis Schedule

- **Every 6 months:** Refresh ClinVar and rerun what reads it: `./scripts/setup.sh --refresh clinvar <genome_dir>`, then the same `run-all.sh` command (or `bin/og recheck --sample your_sample --genome-dir <genome_dir> --rerun`), as [When to rerun](delta-report.md#when-to-rerun) says. This reruns the steps of your run that read the ClinVar file: the ClinVar screen (step 6), VEP's ClinVar fields (step 13) and the mitochondrial annotation (step 20), then the clinical filter (step 23) and the couple screen (step 39). It then rebuilds the reports. Both commands run only the steps your run selects, and `og recheck --rerun` keeps the `TOOLS` of the last run. If you set `TOOLS`, it must name `clinvar`, and also the other steps above that you want on the new release, such as `vep` and `clinical_filter`. A step it leaves out does not run again and keeps its old results. Without `clinvar`, `vep` and `clinical_filter` do not read the new file: `run-all.sh` passes it to them only when `clinvar` runs. If the recorded `TOOLS` lacks a step, run `run-all.sh` yourself with the longer list. VEP makes it a run of hours, not minutes (4 h 3 min to 4 h 37 min measured, [runtime](hardware-requirements.md#runtime-per-step)). Rerunning steps 6 and 17 by hand leaves the clinical filter and both reports on the old release. CPSR (step 17) reads the ClinVar release bundled with its PCGR data, so it changes when that bundle is updated.
- **Every 12 months:** Re-run step 13 (VEP) with updated cache for new gnomAD frequencies and consequence predictions.
- **After major database releases:** ClinVar periodically reclassifies large batches of variants. Follow [@ClinVarUpdates](https://twitter.com/ClinVarUpdates) or check the NCBI blog for announcements.

### What You Do NOT Need to Re-run

- Steps 2-3 (alignment + variant calling): Your variants don't change. Only re-run if a major DeepVariant version is released with improved accuracy.
- Steps 4, 18, 19 (SV callers): Structural variant calling is compute-intensive, and the SV calls do not change with database updates. Their AnnotSV class does: it comes from step 5 and its annotation bundle (see the table above).
- Step 10 (telomere): Telomere content doesn't change with database updates.

---

## Example Outputs: What Correct Results Look Like

Invented examples in the real output formats, so you know what to expect. Every number and every call below is made up; none comes from a real genome.

### Variant Calling (Step 3)

```
bcftools stats output:
SN  0  number of samples:     1
SN  0  number of records:     5500000
SN  0  number of SNPs:        4200000
SN  0  number of indels:      1300000
SN  0  number of multiallelic sites:  45000

# PASS variants only: 4,650,000-4,700,000
# Ti/Tv ratio: 2.05-2.10 (if < 1.8, something is wrong)
```

### ClinVar Screen (Step 6)

The text report shows step 6's hits like this (some lines appear only when they apply):

```
## ClinVar Pathogenic Screen
---
  Pathogenic/Likely Pathogenic hits: 3
  ClinVar file date: <YYYY-MM-DD>
  By review status: 4 stars 0, 3 stars 1, 2 stars 2, 1 star 0, 0 stars 0

  Hits (best-reviewed first, up to 50): gene, position, genotype, significance [review status] stars
    <GENE>     chr<N>:<pos> <REF>><ALT>  het  Pathogenic [reviewed by expert panel] 3*
               frequency: gnomAD AF <af>
    <GENE>     chr<N>:<pos> <REF>><ALT>  het  Pathogenic [criteria provided, multiple submitters, no conflicts] 2*
               frequency: gnomAD AF <af>
    <GENE>     chr<N>:<pos> <REF>><ALT>  het  Likely pathogenic [criteria provided, multiple submitters, no conflicts] 2*
               frequency: gnomAD AF <af>
```

The screen does not state inheritance: look the gene's condition up in ClinVar or OMIM before reading a heterozygous hit as carrier status. A handful of heterozygous hits in genes for recessive conditions is the usual result.

### PharmCAT (Step 7)

The HTML report will show a table like:

```
Gene        Diplotype           Phenotype              Affected Drugs
CYP2C19    *x/*y               <phenotype>             PPIs, SSRIs, clopidogrel
CYP2C9     *x/*y               <phenotype>             Warfarin, NSAIDs
NAT2       *x/*y               <phenotype>             Isoniazid, hydralazine
DPYD       *x/*y               <phenotype>             5-FU
SLCO1B1    *x/*y               <phenotype>             Statins
```

The phenotype column reads Poor, Intermediate, Normal, Rapid or Ultrarapid Metabolizer for enzymes such as CYP2C19, and Increased, Normal, Decreased, Possible Decreased or Poor Function for SLCO1B1 ([CPIC statin guideline](https://cpicpgx.org/guidelines/cpic-guideline-for-statins/)). Other genes have their own labels. A call the genotype cannot settle reads Indeterminate, but a definite phenotype can still hide uncertainty: from unphased TPMT data PharmCAT can report `*1/*3A` (Intermediate) while it cannot rule out `*3B/*3C` (Poor). Read the diplotype and any alternatives the report lists.

PharmCAT 3.4.0 reports 23 genes. It matches 19 of them from the VCF. CYP2D6, HLA-A, HLA-B and MT-RNR1 it takes only as calls from other steps: step 36 for HLA-A, HLA-B and CYP2D6, step 20's chrM calls for MT-RNR1. A gene without a call reads "Not called" or "No Result", which is not a normal result. A default run gives PharmCAT no CYP2D6 call: step 36 passes one only when pypgx and the opt-in Cyrius (step 21) give the same diplotype and the depth at CYP2D6 passes its check.

### ExpansionHunter (Step 9)

```json
{
  "LocusResults": {
    "HTT": { "Genotype": "<repeats>/<repeats>" },
    "FMR1": { "Genotype": "<repeats>" },
    "C9orf72": { "Genotype": "<repeats>/<repeats>" },
    "ATXN1": { "Genotype": "<repeats>/<repeats>" },
    "DMPK": { "Genotype": "<repeats>/<repeats>" }
  }
}
```

Each number is the repeat count on one allele. The report shows these counts and, with step 9b (Stranger), lists the loci it marks `pre_mutation` or `full_mutation`. It gives no all-clear verdict.

### CPSR (Step 17)

The HTML report counts the variants in each class:

```
Pathogenic:                  0 variants
Likely pathogenic:           0 variants
VUS:                        22 variants
Likely benign:             <n> variants
Benign:                    <n> variants
Secondary findings:          0 variants
```

No Pathogenic or Likely pathogenic variant, in the cancer panel or in the secondary findings, means CPSR found no actionable small variant (SNV or short indel) among the calls in those genes. It does not rule out a large deletion or duplication, a variant in a region the short reads could not cover, a variant the caller missed, or a risk shown by family history, which can still call for a clinical evaluation. The VUS count varies widely (20-200+) and is not cause for concern.

### ROH (Step 11)

```
Autosomal ROH of 5 Mb or more outside centromere and heterochromatin bands (potential consanguinity signal):

NOTE: allele frequencies: <source>. Only the panel's
      sites were used. The long segments are the signal; segment edges and the short segments are estimates.
```

No line under the heading means no segment of 5 Mb or more: no evidence of related parents. If there are some, add them up (their lengths already leave out the bands, so subtract nothing) and compare the total with the table in [step 11](11-roh-analysis.md#total-roh-and-parental-relationship).

### Relative Telomere Content (Step 10) { #telomere-length-step-10_1 }

```
tel_content: <value>
```

No universal "normal" range — compare only with samples of a similar age from the same specimen type (saliva and blood differ), the same library preparation and the same sequencing batch; a shared platform alone is not enough.

---

## Investigating Specific Variants

Found something interesting? These free tools help you dig deeper:

### Visual Inspection

- **[IGV Web](https://igv.org/app/)** — Load your BAM file (or a region of it) to visually inspect read-level evidence for a variant. Essential for confirming structural variants and checking for sequencing artifacts.
- **[gene.iobio](https://gene.iobio.io/)** — Clinically-driven variant interrogation tool. Load your VCF and BAM, search for specific genes, and see coverage, variant calls, and population frequency in one view.
- **[UCSC Genome Browser](https://genome.ucsc.edu/)** — Search for any genomic coordinate to see the surrounding genes, conservation, regulatory elements, and known variants.

### Database Lookups

- **[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/)** — Search by rsID, gene name, or genomic position. Check the review status (stars) and submission history.
- **[gnomAD](https://gnomad.broadinstitute.org/)** — Search any variant to see its population frequency across 800,000+ individuals (v4). A variant common in gnomAD is usually benign, but some disease alleles are common, mostly recessive or low-penetrance ones: see [gnomAD Frequency](results/clinvar.md#gnomad-frequency-your-best-sanity-check).
- **[OMIM](https://www.omim.org/)** — The definitive catalog of genetic disorders. Search by gene name to understand what conditions it causes and the inheritance pattern.
- **[GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1116/)** — Expert-written disease descriptions for genetic conditions. The single best resource for understanding a specific genetic disease.

---

## Annotation Tool Disagreement

An important caveat: **different annotation tools may classify the same variant differently**.

VEP (used in step 13), SnpEff, and ANNOVAR are the three most common variant annotation tools. They disagree most on the calls that matter most. In one comparison (McCarthy et al., Genome Medicine 2014), ANNOVAR and VEP on the same Ensembl transcripts agreed on 87% of exonic variants but only 65% of loss-of-function variants. The same tool on RefSeq versus Ensembl transcripts agreed on only 44% of loss-of-function variants. Transcript choice matters as much as the tool: read the consequence on the MANE Select transcript, which step 23 uses first (its `TRANSCRIPT` column says `MANE`), and treat a HIGH call that holds only on another transcript with more doubt.

**What this means for you:**
- If VEP says a variant is "HIGH impact" but ClinVar says it is benign, **trust ClinVar** (human-reviewed evidence > computational prediction)
- If VEP's ClinVar fields agree with step 6, that is not a second opinion. VEP makes no pathogenicity call of its own: its `ClinVar_CLNSIG` is copied from the same ClinVar file step 6 screens, and its `CLIN_SIG` from an older ClinVar import in its cache. A match is ClinVar agreeing with itself
- If you find a potentially significant variant using VEP that is NOT in ClinVar, search gnomAD for its population frequency before drawing conclusions
- For the most important findings, a second annotation tool can cross-check the transcript and the predicted consequence. It reads the same genotype call, so it cannot confirm the call or its clinical meaning: confirm those with clinical testing

The pipeline uses VEP because it is the most widely used and well-maintained tool, with direct gnomAD frequency integration. But no single tool is perfect.

---

## What This Pipeline Does Not Assess

A clean result from these steps says nothing about the following. Each needs a different test or a different kind of data. [What the pipeline does not report](not-reported.md) has the full list, with the results left out on purpose and a source for each item.

- **Copy-number changes in genes with a near-identical copy**, except the loci the opt-in step 35 counts: SMN1/SMN2, GBA1, PMS2, STRC, NCF1, C4A/C4B, the CFH cluster and the rest of its [paralog catalog](35-paralogs.md#the-paralog-catalog), the number of alpha-globin genes, the dosage loci HP, LCE3B/LCE3C and CCL3L1 ([copy number loci](cn-loci.md)), and CYP21A2 deletions and possible gene conversions, read from depth and six sites where CYP21A2 differs from its pseudogene ([the CYP21A2 row](cn-loci.md#the-cyp21a2-row)). For every catalog locus but SMN1, step 35 counts the gene and its paralog together: it can show a copy lost or gained, not which copy. Most alpha-thalassaemia changes (HBA1/HBA2 deletions) sit in regions where short reads cannot tell the gene from its paralog. The CYP21A2 call is a screen: it does not say which chromosome carries a change, and a two-copy result does not rule out two copies on one chromosome and none on the other. The VCF-based screens do not see them, and without step 35 neither is SMA carrier status. Step 35 counts HBA1 and HBA2 together from read depth: it can show a gene lost, not which one or on which chromosome. The count has been checked on one real genome only (HG002, four genes), so a count under four is marked unconfirmed and needs a clinical test. When the estimate is one gene or more, a BAM whose aligner gives no mapping-quality-0 reads over the two genes (novoalign by default) is reported as not assessed, because the reads that fit both genes are missing from it. Step 35 estimates SMN1 copy number but cannot see a "2+0" carrier; SMA carrier status still needs a clinical SMN1 test.
- **Mobile-element insertions**, unless the opt-in step 50 ran. Manta reports insertions but does not classify them as Alu, LINE-1 or SVA insertions; step 50 (MEGAnE) does, and reads three known disease insertions.
- **Methylation and phasing from long reads.** The long-read branch stops at alignment, small variants and structural variants; see the [long-read guide](long-read-guide.md).
- **Mosaic copy-neutral loss of heterozygosity**, present in only some cells (common in blood with age), unless the opt-in [step 51](51-mocha.md) (MoChA) ran and assessed the sample. Step 11 sees runs of homozygosity that are in every cell; it cannot see a change carried by a fraction of them. Step 51 reads the autosomes only and reports a large event only when its share of cells is at or above a floor ([at least 5%](51-mocha.md#how-it-works), higher at lower depth); an event above the floor is not always found, so no call from step 51 does not rule one out.
- **Repeat expansions outside STRchive's 82 disease loci** (ExpansionHunter's 31 without `setup.sh`'s STRchive catalog) and accurate sizing of very large expansions. Of the 82 STRchive loci, the reports grade 60 by size. The [other 22](09-str-expansions.md#which-catalog-runs) are genotyped without a size grade: 20 have no usable thresholds, and at 2 [the count cannot be relied on](09-str-expansions.md#counts-that-are-not-graded). Not graded is not normal.

## What Each Clinical Section Is Validated For

No section has been through clinical validation. CI and the benchmarks check each section on public data, mostly a slice of the reference sample HG002. A section can be checked for one thing and not for another:

| Section | What has been checked | What has not |
|---|---|---|
| Small variants (steps 2 and 3) | DeepVariant's SNV recall and precision on HG002's chr20 slice, against both GIAB truth sets (at least 0.9 each). On one whole HG002 run, against the Q100 v5.0q benchmark regions: SNV recall 0.98 and precision 0.995, indel recall 0.88 and precision 0.96; in GIAB's difficult regions SNV recall 0.93 and indel recall 0.85 ([accuracy](accuracy.md)). [Benchmarking](benchmarking.md) says how to score a whole HG002 run. | Accuracy on your genome, and on regions outside GIAB's benchmark regions, where the truth is unknown |
| ClinVar screen (step 6) | That the step finds a planted ClinVar record and matches a variant written as two records as one combined allele ([step 6](06-clinvar-screen.md)) | How many of your disease variants it finds. A variant the caller misses, or one in a gene short reads cannot read, gives no hit. |
| Secondary findings (the report's card and step 17) | That the card applies each gene's ACMG rule as written in `assets/acmg_sf.tsv`. For CPSR, only its image and its command line: CI never runs real CPSR ([testing](testing.md)). | CPSR's classifications, and agreement of either with a clinical laboratory's calls on real genomes |
| Pharmacogenomics (steps 7, 32 and 36) | That the steps run on HG002's slices of the PGx genes and keep their rules (reference blocks, depth checks, outside calls) | Calls on your genome for prescribing. PharmCAT is a research tool, not a clinically validated test ([step 7](07-pharmacogenomics.md)). Confirm a result with a certified laboratory first. |
| HLA (step 8) | HG002's published HLA-A pair, and agreement of the two callers on the fixture ([step 8](08-hla-typing.md#second-caller-optitype-opt-in)) | How often the two callers agree on a full-depth genome. Agreement is not clinical validation. |
| Copy number of SMN1, SMN2, HBA1 and HBA2 (step 35) | The HBA1 and HBA2 count on one real genome (HG002) | Other genomes. SMN1 "2+0" carriers cannot be seen from copy number alone. Both need a clinical test. |
| Structural variants (steps 4, 5 and 22) | That each step runs on the fixture and keeps its rules (AnnotSV's inputs, the caller votes of the merge). Manta's PASS SVs of 50 bp or more on one whole HG002 run, against the Q100 v5.0q benchmark: recall 0.23, precision 0.88, so about three in four benchmark SVs were not called ([accuracy](accuracy.md)). Standalone breakends, the other callers and the merge were not scored. | How many of your SVs the callers find, and the count after the merge on a real genome. A call from two callers is caller agreement, not validation ([step 22](22-survivor-merge.md)). |
| Mobile-element insertions (step 50, opt-in) | Alu calls on HG002's chr20, scored against GIAB's insertions ([step 50](50-mei.md#validation)) | L1 and SVA calls |

## Important Caveats

- **This is not a clinical diagnosis.** These tools use the same algorithms as clinical labs, but the pipeline has not been clinically validated.
- **False positives exist.** Short-read WGS has limitations in repetitive regions, homologous genes (CYP2D6, HLA), and structural variants.
- **False negatives exist.** Short reads have trouble in segmental duplications (some duplicated regions can still yield calls, but mapping is difficult and calls need caution), have limited accuracy for repeat expansions longer than a read (ExpansionHunter can estimate some with important limits, and certain loci need a custom catalog; see [step 9](09-str-expansions.md#notes)), and do not always detect large structural variants. Deep intronic variants are different: WGS reads them like the rest of the genome, but their effect on splicing is hard to tell, so filters built around exons pass over them. Step 6 checks a short list of known deep intronic sites ([the always-report list](06-clinvar-screen.md#the-always-report-list)); others are not interpreted.
- **VUS (Variants of Uncertain Significance)** are not actionable. They may be reclassified in the future as more data accumulates.
- **ClinVar classifications can change.** A variant classified as pathogenic today may be reclassified as benign (or vice versa) as new evidence emerges. Re-run step 6 periodically with updated ClinVar databases.
