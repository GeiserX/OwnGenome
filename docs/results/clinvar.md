# ClinVar and Variant Annotation

Part of [Interpreting Your Results](../interpreting-results.md). Read [Before You Look](../interpreting-results.md#before-you-look-what-the-pipeline-can-tell-you) first.

## The VUS Trap

The single biggest source of unnecessary anxiety in personal genomics is **VUS — Variants of Uncertain Significance**. These are variants where:

- There is not enough scientific evidence to classify them as either pathogenic or benign
- Most VUS stay VUS for years. Of those that are later reclassified, most move to benign or likely benign, but some move to pathogenic
- They are **not actionable** — no clinical decision should be made based on a VUS
- CPSR may report dozens or hundreds of VUS. This is normal and expected.

**Rule of thumb:** If a variant is classified as VUS, treat it the same as if it were not tested. Do not change screening or management based on a VUS. Check back in 1-2 years when ClinVar may have reclassified it.

**One nuance:** If you have a strong family history of a condition AND a VUS appears in the relevant high-penetrance gene (e.g., BRCA1/2, TP53, MLH1/MSH2), it may be worth mentioning to a genetic counselor — not to act on the VUS, but because the family history itself may warrant enhanced screening regardless of the variant's classification.

## ClinVar Star Ratings

Not all ClinVar classifications are equally reliable. Each entry has a **review status** indicated by stars. The stars say how the classification was reviewed, not a measured chance that it is right:

| Stars | Review Status | Reliability |
|---|---|---|
| 0 | No assertion criteria provided, no classification provided, or no classification for the individual variant | Low — submitter did not explain their reasoning, or there is no classification |
| 1 | Criteria provided, single submitter; or criteria provided, conflicting classifications | Moderate — one lab's interpretation. For conflicting classifications the labs disagree, so the class is unresolved (see [conflicting records](#conflicting-records-to-review) below) |
| 2 | Two or more submitters, no conflict | Good — multiple labs agree |
| 3 | Expert panel reviewed | High — reviewed by specialists |
| 4 | Practice guideline | Highest — established clinical standard |

**Stars show how much review a classification has had, not whether it is right.** Most pathogenic records have one star because one lab submitted them, and a well-supported single-submitter result can be important. A 0-star record (no assertion criteria) deserves the most scrutiny. For any hit that worries you, read the ClinVar entry at [ncbi.nlm.nih.gov/clinvar](https://www.ncbi.nlm.nih.gov/clinvar/) (its "Review status" and "Last evaluated" date) and take it to a genetic counsellor.

**Stars show the review status of a record, not how well a classification holds across ancestries.** Some variants once reported as pathogenic were later found to be benign and common in groups that had been studied less. In one study of hypertrophic cardiomyopathy, patients of African or unspecified ancestry got reports that called a variant pathogenic; all of those variants were later recategorized as benign, and the most common ones were more frequent among Black Americans than among white Americans (Manrai et al., N Engl J Med 2016, [doi:10.1056/NEJMsa1507092](https://doi.org/10.1056/NEJMsa1507092)). In another study, of 217 P/LP records in ClinVar with a frequency above 0.5% in at least one gnomAD ancestry group, 87 (40%) were downgraded to benign, likely benign or uncertain (Xiang et al., Sci Rep 2020, [doi:10.1038/s41598-019-57335-5](https://doi.org/10.1038/s41598-019-57335-5)). Check the condition-specific record and the variant's frequency in the matching population (gnomAD's genetic ancestry groups).

---

## ClinVar Screen (Step 6)

**What it tells you:** Known pathogenic variants in your genome, as classified by ClinVar (NCBI's public database of clinically significant variants).

**Where to look:** `${SAMPLE}/clinvar/`

**How to read it:**
- Each line in the output VCF is a variant in your genome that matches a known ClinVar entry
- Step 6 intersects against the **pathogenic-only** ClinVar subset (Pathogenic + Likely_pathogenic). Every hit in this output is at a position ClinVar classifies as disease-associated — benign/VUS entries are excluded at the database level
- The `CLNSIG` field confirms the classification
- The screen checks alleles ClinVar classifies on their own. A classification given only to a haplotype or a genotype (`CLNSIGINCL` in ClinVar's VCF) and records classified only as drug response are outside it (records with a pathogenic classification alongside drug response can still appear as hits); drug response is in the [pharmacogenomics chapter](pharmacogenomics.md)

**What to expect:**
- OwnGenome gives no typical number of hits for a 30X WGS. The count is not a measured range: it depends on your ancestry, the ClinVar release, read depth and the caller, and step 6 counts records of every review status. Read each hit, not the count
- Many pathogenic hits are **carrier status** (heterozygous) for recessive conditions — you carry one copy and are usually not affected
- Because step 6 keeps P/LP records at every review status and population frequency, the hits also include common zero-star records, records in dominant genes and likely artefacts, some of them homozygous. The stars and the gnomAD frequency beside each hit say which ones deserve attention
- One heterozygous pathogenic variant in a recessive gene (like GJB2 for hearing loss) usually means you're a **carrier**. This screen can miss a second variant in the same gene (a deletion, a variant not in ClinVar, a region the reads did not cover), and a carrier result matters for a partner and a pregnancy ([carrier status](secondary-findings.md#carrier-status-is-not-disease))
- A homozygous pathogenic variant, or a heterozygous variant in a dominant gene, needs attention

**Follow up with a clinician or genetic counsellor if** (examples, not a complete list):
- Pathogenic variant in a **dominant** gene (one copy can cause disease or raise risk; how likely depends on the allele's penetrance)
  - A classification that ends in `,_low_penetrance` (`Pathogenic,_low_penetrance` or `Likely_pathogenic,_low_penetrance` in `CLNSIG` and the report's Significance column) is an allele that raises the risk of the condition, but most people who carry it do not develop it, and the risk varies by variant
- **Two** pathogenic variants for the same recessive condition. On different copies of the gene (in trans), they are evidence for the condition that needs clinical confirmation. On the same copy (in cis), they affect one copy only, but this screen can miss a variant on the other copy, so that does not prove you are only a carrier. The genotypes alone do not show which copy each sits on. Step 31 phases some close pairs ([step 31](secondary-findings.md#variant-prioritization-step-31)); for other pairs ask for help to establish the phase, which can need clinical testing (testing the parents, or long-read sequencing)
- Pathogenic variant on the **X chromosome**: a man has one X, so one variant can cause the condition; a woman with one copy can still have signs for some conditions (for example GLA in Fabry disease, OTC, DMD), and each child has a 50% chance to inherit it
- Pathogenic **mitochondrial** (chrM) variant: read it with the mitochondrial screen ([step 20](ancestry-and-lineage.md#mitochondrial-variants-step-20)), which measures the share of mtDNA copies that carry it
- Pathogenic variant in a cancer predisposition gene, high or moderate risk (BRCA1, BRCA2, MLH1, MSH2, CHEK2, ATM, etc.). MUTYH is recessive: the high colorectal cancer risk needs two copies
- Symptoms or a family history that fit the condition of any hit, a carrier hit included: ask for clinical testing of the whole gene

**When "no hit" means less:** no hit in a gene says nothing when the reads could not see the gene. The Quality chapter lists the hard-to-read genes this genome did not read ([step 16b](../16b-mosdepth.md#gene-callability)) and, on a line of their own, the other ACMG SF and CPIC genes it did not read, such as TP53 or BRCA2. A gene can be on that list even when most of it was read: one of its coding exons had fewer than 90% of its bases at 10 reads of mapping quality 20. The text and HTML reports list it with the other genes not read and name that exon with its own share, as in `GENE (95.0%; exon GENE:exon3 not read, 41.0%)`. `summary.json` marks it `exon not read` and names that exon (`worst_exon`, as `GENE:exonN`). Each share prints at one decimal, so a gene at 89.88% reads 89.9%, never the 90% a gene needs; the share counts every base of the gene, introns included, and the card says whether this run checked the exons. A gene that a step of its own calls (Parascopy, pypgx, the copy-number engine) is listed apart; when that step gave no result in this run, the report says so (`owner step 35 not run`) and counts it, so the gene does not read as answered. A pathogenic variant in that exon could be missed, so a ClinVar screen with no hit there is not a clean result for that gene.

### Conflicting records to review

ClinVar calls a record conflicting when its submissions disagree about it. When at least one submission calls it pathogenic or likely pathogenic, step 6 lists the ones you carry in their own table ([step 6](../06-clinvar-screen.md#conflicting-records-some-labs-call-pathogenic)). Both reports and the live page show them under "Conflicting classifications with a P/LP submission: review, not counted": the gene, the variant, the genotype, how many ClinVar submissions gave each class (one group can make several submissions for different conditions, for example `Pathogenic(2), Uncertain_significance(1)`), the stars, the condition and the call quality. A combined allele of two neighbouring calls carries the same note as a hit; built from two unphased het calls, it may not exist, since the parts may sit on different copies.

One star indicates conflicting submissions with assertion criteria. Zero stars can mean that the submissions gave no assertion criteria. Three stars indicate expert-panel review and four indicate a practice guideline. Panels can assess the same variant for different conditions. Read each submission and its condition in ClinVar and seek clinical confirmation before acting on a result.

These records are not in the P/LP count, the stars, the secondary findings, the carrier list or the couple screen, and the live page makes no finding of them. The list puts calls not flagged low-confidence first, then records with a larger share of P/LP submissions, then more of them. Each view shows the first 50 rows and says how many more are in `clinvar/<sample>_clinvar_conflicting.tsv`, which keeps every row in genome order. The order only decides which rows come first. It is not a clinical ranking. Take each one to a clinician or a genetic counsellor. When setup did not build the subset, the list reads `not checked: run setup.sh --refresh clinvar`, never 0.


---

## VEP Annotation (Step 13)

### What It Adds

VEP annotates every variant with:
- **Consequence type:** missense, nonsense, synonymous, splice site, etc.
- **SIFT score:** Predicts if amino acid change is deleterious (below 0.05) or tolerated (0.05 or above), as Ensembl defines it. VEP rounds the score to two decimals, so a displayed 0.05 can be either: read the word VEP prints (`deleterious` or `tolerated`) for that transcript
- **PolyPhen score:** Predicts the effect of a missense change. Read the label VEP writes beside the score (`benign`, `possibly_damaging`, `probably_damaging`). VEP uses PolyPhen-2's HumVar model, whose bands are benign (<= 0.446), possibly damaging (> 0.446 to <= 0.908) and probably damaging (> 0.908). Like SIFT, it is supporting evidence at most.
- **gnomAD frequencies:** How common this variant is in gnomAD's exomes (`gnomADe_AF`) and genomes (`gnomADg_AF`)

### gnomAD Frequency: Your Best Sanity Check

The single most useful annotation VEP adds is the **gnomAD allele frequency** — how common a variant is in the general population. Step 13 runs VEP with `--everything`, which turns on both `--af_gnomade` and `--af_gnomadg`, so each variant gets two frequencies: `gnomADe_AF` from gnomAD's exomes and `gnomADg_AF` from its genomes. A non-coding variant outside exome capture regions has no exome frequency but can still have a genome frequency, so check both before calling a variant absent from gnomAD. The recipes below do that.

**Key principle:** For a variant no one has classified, frequency is strong evidence. A variant that is common in the general population is usually benign, whatever a prediction tool says. gnomAD is not a screened healthy cohort, though: it leaves out cohorts recruited for severe paediatric disease but includes people with adult-onset conditions, so presence in gnomAD alone does not make a variant benign. Frequency does not override a pathogenic or likely pathogenic ClinVar record from an expert panel, a practice guideline or several agreeing submitters: some well-established disease alleles are common.

VEP's `gnomADe_AF` and `gnomADg_AF` are pooled over all of gnomAD's ancestry groups. A variant can be rare overall and common in one group. The ACMG/AMP stand-alone benign rule (BA1) uses the frequency in the most frequent well-sampled continental group, and ClinGen keeps a list of common variants it does not apply to. The gnomAD browser shows the group frequencies.

For a variant ClinVar has not classified, or calls a VUS:

| gnomAD AF | Interpretation | Action |
|---|---|---|
| > 5% (0.05) | Common polymorphism | Usually benign (BA1), if the frequency comes from a continental group with at least 2,000 observed alleles, no gene- or variant-specific BA1 rule says otherwise, and the variant is not on ClinGen's BA1 exception list ([Ghosh 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6188666/)) |
| 1-5% | Low-frequency variant | Unlikely to cause a severe dominant disease; can still be a recessive or low-penetrance allele |
| 0.1-1% | Uncommon | No verdict from frequency alone. Compare the frequency in the relevant group with a threshold for the specific disease and inheritance ([Whiffin 2017](https://www.nature.com/articles/gim201726)), then check ClinVar |
| 0.01-0.1% | Rare | Worth investigating if in a disease gene |
| < 0.01% | Very rare | Potentially significant. Check ClinVar + literature |
| Absent | Novel or ultra-rare | Could be significant OR a sequencing artifact. Verify with a second method |

**If a variant is "pathogenic" in ClinVar but has gnomAD AF > 1%:** do not dismiss it. A frequent pathogenic allele usually means a recessive condition, where carriers are healthy and a person with two disease-causing alleles can develop the condition (not everyone does: GJB2 p.Val37Ile, for example, has incomplete penetrance), or a low-penetrance or milder condition. Examples: CFTR p.Phe508del (cystic fibrosis, about 1.2% in gnomAD v4 exomes), HBB p.Glu7Val (sickle cell disease, about 1.3% in gnomAD v4 genomes and higher in African-ancestry groups), and HFE p.Cys282Tyr and GJB2 p.Val37Ile, both above 5% in some groups and both on the ClinGen BA1 exception list. Check the review status and how the condition is inherited. A high frequency argues against a high-penetrance dominant disease, and against a recessive one when it is above the highest frequency the condition's prevalence can explain. For a 0- or 1-star record with nothing else behind it, it can also mean the classification is out of date.

### Filtering Strategy

Step 23 (the [clinical filter](secondary-findings.md#clinical-filter-step-23)) already applies the filters most people want. For your own queries, use the [Quick Variant Filtering Recipes](#quick-variant-filtering-recipes) below. Do not `grep` the VEP VCF: VEP writes its values by position inside the pipe-separated `CSQ` field, never as `name=value`, so a grep for `gnomAD_AF` or `SYMBOL=` matches nothing, and a grep for `HIGH` or `1/1` can match text in other fields. `bcftools +split-vep` reads the fields by name.

### What "HIGH Impact" Means

VEP classifies variant impact as:

| Impact | Types | Interpretation |
|---|---|---|
| HIGH | Stop gained, frameshift, splice donor/acceptor, stop lost, start lost, transcript ablation or amplification | Predicted to disrupt the transcript; not always a loss of function: the effect depends on the transcript and on how the gene causes disease |
| MODERATE | Missense, in-frame insertion/deletion | Changes the protein, may or may not matter |
| LOW | Synonymous, splice region | Probably no functional effect |
| MODIFIER | Intronic, intergenic, UTR | Effect hard to predict. Most have none, but deep intronic and UTR variants can change splicing or expression ([step 6's deep intronic list](../06-clinvar-screen.md#the-always-report-list)) |

**Everyone has ~100-150 HIGH impact variants.** Most are in one copy (heterozygous) of non-essential genes. Don't panic at the number.

---

## Pathogenicity Scores (Step 30 — vcfanno)

If you ran step 30, your VCF now includes quantitative pathogenicity scores beyond VEP's qualitative SIFT/PolyPhen predictions. These scores are widely used as computational evidence in variant interpretation (see ClinGen's PP3/BP4 calibration framework).

### CADD (Combined Annotation Dependent Depletion)

Scores **all** variant types (coding, non-coding, splice, regulatory). The PHRED score is a rank: it says how a variant's predicted effect compares with every possible single-base change in the genome, where higher = more deleterious. It is not a classification. The CADD authors advise against one cutoff for benign or pathogenic.

| CADD PHRED | Rank among all possible single-base changes | How to use it |
|---|---|---|
| < 10 | Outside the top 10% | Lower priority. Not evidence that the variant is benign |
| 10-20 | Top 10% to top 1% | Lower priority |
| 20-25 | Top 1% to top 0.3% | Steps 23 and 31 use 20 as the cutoff for their review lists of rare variants |
| 25-30 | Top 0.3% to top 0.1% | Higher priority for review |
| > 30 | Top 0.1% | Highest priority for review |

ClinGen calibrated CADD as PP3/BP4 evidence for missense variants. The intervals come from Table 2 of [Pejaver et al. 2022](https://doi.org/10.1016/j.ajhg.2022.10.013).

| CADD PHRED | ClinGen evidence level |
|---|---|
| ≤ 0.15 | BP4_Strong |
| > 0.15 to ≤ 17.3 | BP4_Moderate |
| > 17.3 to ≤ 22.7 | BP4_Supporting |
| > 22.7 to < 25.3 | No evidence |
| ≥ 25.3 to < 28.1 | PP3_Supporting |
| ≥ 28.1 | PP3_Moderate |

These thresholds apply to the missense calibration. PP3_Moderate was the highest evidence strength for pathogenicity. The study predates the CADD v1.7 scores the pipeline installs.

**When to use CADD:** Best for non-coding and splice-region variants where SIFT/PolyPhen don't apply. For missense variants, REVEL and AlphaMissense are more specific.

### REVEL (Rare Exome Variant Ensemble Learner)

Scores **missense variants only**. Combines 13 individual tools into a single 0-1 score. Recommended by ClinGen for ACMG PP3/BP4 evidence.

The levels below are the REVEL row of Table 2 in [Pejaver et al. 2022](https://doi.org/10.1016/j.ajhg.2022.10.013), the ClinGen calibration of PP3/BP4:

| REVEL Score | ClinGen Evidence Level | Interpretation |
|---|---|---|
| <= 0.003 | BP4_Very Strong | Very strong evidence of benign |
| > 0.003 to <= 0.016 | BP4_Strong | Strong evidence of benign |
| > 0.016 to <= 0.183 | BP4_Moderate | Moderate evidence of benign |
| > 0.183 to <= 0.290 | BP4_Supporting | Supporting evidence of benign |
| > 0.290 to < 0.644 | No evidence | Indeterminate: adds no PP3/BP4 evidence |
| >= 0.644 to < 0.773 | PP3_Supporting | Supporting evidence of pathogenicity |
| >= 0.773 to < 0.932 | PP3_Moderate | Moderate evidence of pathogenicity |
| >= 0.932 | PP3_Strong | Strong evidence of pathogenicity |

There is no PP3 Very Strong level for REVEL: no score reached it in the calibration.

**When to use REVEL:** First-line score for evaluating missense variants. If REVEL >= 0.644, investigate the variant seriously.

### AlphaMissense

DeepMind's protein-structure-informed **missense** classifier. Uses AlphaFold2 protein structure predictions to assess amino acid substitution impact.

| am_pathogenicity | am_class | Interpretation |
|---|---|---|
| < 0.34 | likely_benign | Predicted benign by protein structure analysis |
| 0.34-0.564 | ambiguous | Uncertain — use other evidence |
| > 0.564 | likely_pathogenic | Predicted damaging based on protein structure |

These cut-offs are AlphaMissense's own class boundaries, set by its authors. They are not ACMG/ClinGen evidence levels.

**When to use AlphaMissense:** Complements REVEL as a second opinion. If they disagree, investigate further. Agreement does not add up to stronger PP3 evidence: ClinGen's calibration recommends one tool, used genome-wide, for PP3/BP4, so picking whichever tool scores a variant highest would bias the result.

### SpliceAI

Deep learning model predicting **splice-altering** variants. Scores four types of splice disruption: acceptor gain (AG), acceptor loss (AL), donor gain (DG), donor loss (DL).

| Max Delta Score | Interpretation |
|---|---|
| <= 0.1 | Low predicted splicing impact (ClinGen BP4 range) |
| > 0.1 to < 0.2 | Indeterminate: adds no evidence for or against a splice effect |
| 0.2-0.5 | May affect splicing — investigate. 0.2 is the pipeline's candidate threshold ([step 23](../23-clinical-filter.md#rare-cryptic-splice-step-30)) |
| 0.5-0.8 | Likely affects splicing |
| > 0.8 | High-precision prediction of splice disruption |

The 0.1 and 0.2 cut-offs are the ClinGen SVI Splicing Subgroup's ([Walker et al. 2023](https://doi.org/10.1016/j.ajhg.2023.06.002)), calibrated for variants outside the canonical GT/AG dinucleotides: 0.2 or more counts as supporting PP3 evidence, 0.1 or less as supporting BP4 evidence, and a score in between counts as neither. A higher score does not raise the evidence above supporting.

**When to use SpliceAI:** VEP already flags canonical splice site variants (GT/AG dinucleotides). SpliceAI catches **cryptic** splice variants — intronic or exonic variants that create new splice sites or disrupt existing ones through more subtle mechanisms.

### gnomAD Gene Constraint (Step 23 summary)

These are per-gene metrics (not per-variant) added to the clinical filter summary TSV. They measure how intolerant a gene is to different types of mutations.

| Metric | Threshold | Meaning |
|---|---|---|
| LOEUF < 0.6 | Constrained for loss-of-function (gnomAD's cutoff for the v4.1 table; v2 used < 0.35) | Gene is intolerant to LoF mutations — a HIGH impact variant here is more likely to cause disease |
| pLI >= 0.9 | Loss-of-function intolerant | Same as LOEUF but older metric. LOEUF is preferred. |
| mis_Z > 3.09 | Constrained for missense | Gene is intolerant to missense mutations — a REVEL-high missense here is more concerning |

**Combining scores:** These scores do not add up to a classification, and no one of them is required. For a variant ClinVar lists as pathogenic or likely pathogenic, the ClinVar record is the main evidence. Check that its condition fits the gene and the inheritance, and check its review status in the star table above: a practice guideline (four stars) carries the most weight, then an expert panel (three stars), then several submitters with no conflict (two stars).

Then check your own call (genotype, depth, allele balance) and whether the number of copies fits the inheritance. One detected pathogenic allele for an autosomal recessive condition is usually consistent with carrier status, but a screen can miss a second allele (another variant in the same gene, a deletion, or a region it does not read well), so the copy count alone cannot rule out the condition. The record cannot tell you that your call is real.

In this report, the raw CADD, REVEL, AlphaMissense and SpliceAI scores are supporting information, useful mainly for variants ClinVar has not classified; they do not lower a well-reviewed P/LP record. ClinGen's calibrated thresholds can give some tools, REVEL among them, more than supporting weight, but this report does not apply them. Which constraint measure is relevant depends on the variant type and the disease mechanism. Loss-of-function constraint (LOEUF, pLI) helps only for a loss-of-function variant in a gene where losing one copy causes disease. Missense constraint (mis_Z) can help assess a missense variant. Many disease genes are not constrained for loss of function, among them BRCA1 and BRCA2 (adult-onset cancer) and genes of recessive conditions such as CFTR and HFE. Rarity is no requirement either: some pathogenic founder and recessive alleles are above 0.01% in gnomAD.

---

### Quick Variant Filtering Recipes

Copy-paste these commands to extract the most clinically relevant variants. They read step 13's output, `${GENOME_DIR}/${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz`, with `bcftools +split-vep` from the pipeline's pinned bcftools image, which picks each value out of the `CSQ` field by name (the same way step 23 does). `-s worst` keeps the most severe consequence of each variant; `-d` keeps every transcript.

```bash
# Run from the repository root, with GENOME_DIR and SAMPLE set
source versions.env
bcf() { docker run --rm -i -v "${GENOME_DIR}:/genome" -w /genome "${BCFTOOLS_IMAGE}" bcftools "$@"; }
VEP_VCF="${SAMPLE}/vep/${SAMPLE}_vep.vcf.gz"   # relative to GENOME_DIR

# Rare: below 0.1% in gnomAD exomes and genomes, or absent from them
RARE='(gnomADe_AF="." || gnomADe_AF<0.001) && (gnomADg_AF="." || gnomADg_AF<0.001)'
FIELDS='%CHROM\t%POS\t%REF\t%ALT\t%SYMBOL\t%Consequence\t%gnomADe_AF\t%gnomADg_AF\t[%GT]\n'

# 1. Homozygous high-impact variants (stop gained, frameshift, splice donor/acceptor)
bcf view -i 'GT="AA"' "$VEP_VCF" |
  bcf +split-vep - -s worst -i 'IMPACT="HIGH"' -f "$FIELDS"

# 2. Rare high-impact variants
bcf +split-vep "$VEP_VCF" -s worst -i "IMPACT=\"HIGH\" && ${RARE}" -f "$FIELDS"

# 3. Compound heterozygous candidates: genes with two or more rare heterozygous
#    HIGH or MODERATE variants. The phase is unknown: both can sit on the same
#    copy of the gene, so this is a list to curate, not a finding.
bcf view -i 'GT="het"' "$VEP_VCF" |
  bcf +split-vep - -s worst -i "(IMPACT=\"HIGH\" || IMPACT=\"MODERATE\") && ${RARE}" -f '%SYMBOL\n' |
  sort | uniq -c | awk '$1 >= 2' | sort -rn

# 4. HIGH or MODERATE variants in genes you name, matched on the exact symbol.
#    The list here is a few cancer genes for illustration; CPSR (step 17) already
#    reports the full ACMG secondary-findings list. For pharmacogenes, use
#    GENES="CYP2D6 CYP2C19 CYP2C9 DPYD UGT1A1 SLCO1B1 TPMT NUDT15".
GENES="BRCA1 BRCA2 MLH1 MSH2 MSH6 PMS2 APC MUTYH TP53"
bcf +split-vep "$VEP_VCF" -d -i 'IMPACT="HIGH" || IMPACT="MODERATE"' -f "$FIELDS" |
  awk -F'\t' -v genes="$GENES" 'BEGIN { n = split(genes, g, " "); for (i = 1; i <= n; i++) want[g[i]] = 1 } $5 in want' |
  sort -u

# 5. Rare missense variants that SIFT and PolyPhen both call damaging
bcf +split-vep "$VEP_VCF" -s worst \
  -i "Consequence~\"missense_variant\" && SIFT~\"^deleterious[(]\" && PolyPhen~\"^probably_damaging\" && ${RARE}" \
  -f "$FIELDS"

# 6. Missense variants absent from both gnomAD sets (novel or ultra-rare)
bcf +split-vep "$VEP_VCF" -s worst \
  -i 'Consequence~"missense_variant" && gnomADe_AF="." && gnomADg_AF="."' -f "$FIELDS"
```

If the VCF came from a VEP run without gnomAD frequencies, `+split-vep` stops with `the tag "gnomADe_AF" is not defined`: drop the `RARE` term and the two gnomAD columns from `FIELDS`. PharmCAT (step 7) misses some alleles, and CYP2D6 needs the BAM-based callers (steps 21 and 32), so recipe 4 with the pharmacogene list is a cross-check, not a replacement.

**Important:** These are starting points, not definitive screens. Any interesting finding should be cross-referenced with ClinVar and ideally confirmed by a second method (Sanger sequencing or a clinical lab).
