# Ancestry, Lineage and Polygenic Scores

Part of [Interpreting Your Results](../interpreting-results.md). Read [Before You Look](../interpreting-results.md#before-you-look-what-the-pipeline-can-tell-you) first.

## ROH Analysis (Step 11)

### What It Means

Runs of Homozygosity (ROH) are long stretches where both copies of your DNA are identical. Everyone has some ROH, but extensive ROH can indicate:
- Parental relatedness (consanguinity)
- Uniparental disomy
- Population bottleneck effects

### How to Read

Add up the autosomal segments of 5 Mb or more and compare the total with the table in [step 11](../11-roh-analysis.md#total-roh-and-parental-relationship), which gives the expected total for each parental relationship (about 45 Mb for second cousins, 180 Mb for first cousins). In short:

- **No segments of 5 Mb or more, or a total well below about 45 Mb:** no sign of closely related parents. Judge by the total and not by the number of segments: the children of second cousins carry about 45 Mb on average, often in only about three segments
- **Many small segments (1-5 Mb):** population-level background, typical of population isolates (Ashkenazi, Finnish, etc.)
- **One chromosome carrying most of the long runs:** possible uniparental disomy rather than related parents. The reports flag a chromosome when its segments of 5 Mb or more add up to at least 20 Mb and to more than half of all such autosomal segments ([step 11](../11-roh-analysis.md#one-chromosome-carrying-most-of-the-runs-possible-uniparental-disomy)). The flag lists overlapping imprinted regions with PubMed citations and names no syndrome; when chromosome scope is partial or unverified, the reports show F_ROH over the covered autosomes with no relationship band or UPD flag
- **A run limited to intervals (`--intervals`):** the reports show no F_ROH, relationship band or UPD flag, so the table above does not apply. The runs listed are called from the markers inside the intervals, and a run can span gaps between those markers that were not sampled

### Centromeres and Heterochromatin { #centromeric-artifacts }

The step already removes the part of a run that lies in a centromere or heterochromatin band, where few markers map and runs are artefacts. The length the report gives is the part outside the bands. That part is what the step reports, not proof that the run is real: with sparse markers a chromosome can lack coverage, and segment edges are estimates. Do not subtract anything by hand. A run next to a centromere can matter, for example near the imprinted 15q11-q13 region beside the chromosome 15 centromere ([step 11](../11-roh-analysis.md#centromere-and-heterochromatin-bands)).

---

## Mitochondrial Haplogroup (Step 12)

### What It Means

Your mitochondrial haplogroup traces your maternal ancestry lineage. It's determined by the specific set of variants in your mitochondrial DNA (inherited only from your mother).

### Common European Haplogroups

The origins are where studies of whole mitochondrial genomes place each lineage's start. They are estimates, and they are not where the lineage is most common today.

| Haplogroup | Origin / where common | Notes |
|---|---|---|
| H | Near East; spread through Europe after the last Ice Age | Most common in Europe (~40%) |
| U | Near East; now across Europe, North Africa, the Near East and South Asia | Second most common (~15%) |
| T | Near East / Mediterranean | ~10% of Europeans |
| K | Near East | A branch of U (U8b); ~6% of Europeans, Ashkenazi ~30% |
| J | Near East | ~8% of Europeans |
| V | Southwestern Europe (Iberian Ice Age refuge); spread north, most common today in the Saami | ~4% |
| I | Near East / Europe | ~3% |

### Medical Relevance

The pipeline gives no health reading for a haplogroup. Most reported links between haplogroups and diseases come from small case-control studies, which population structure in mtDNA easily misleads, and many did not replicate (Salas and Elson, J Genet Genomics 2015, PMID 25953355). One effect has clinical support: in people who carry a primary LHON variant (m.11778G>A or m.14484T>C), the haplogroup changes how often they lose vision, and haplogroup J raises it (Hudson et al., Am J Hum Genet 2007, PMID 17668373). It matters only together with an LHON variant from step 20, and the reports do not combine the two. The main clinical value is in step 20 (GATK Mutect2 mitochondrial mode), which detects disease-causing mitochondrial variants and heteroplasmy.

### Exploring Your Branch

Both reports link your haplogroup to FamilyTreeDNA Discover (free, no upload) and to YFull's tree. Discover shows the branch's age, where its testers live and the ancient DNA samples on it. For the Y haplogroup of step 37 the reports add the same two links, along with the current-tree placement's path breadth and any competing-lineage conflict, and step 45's Y-STR counts with their confidence counts ([step 45](../45-y-str.md#output) says what each confidence means). Only the 24 markers with a published counting rule are on FamilyTreeDNA's scale; the other called markers are on the reference's scale and can differ from FamilyTreeDNA's count by a fixed number of repeats ([step 45](../45-y-str.md#comparing-with-familytreedna)). The free and paid routes, what each one takes and what an upload shares: [step 12](../12-mito-haplogroup.md#explore-your-branch-further) and [step 37](../37-y-haplogroup.md#explore-your-branch-further). The pipeline never uploads anything.

---

## Mitochondrial Variants (Step 20)

GATK Mutect2 in mitochondrial mode detects variants with heteroplasmy fractions — the estimated fraction of mitochondrial DNA copies in the sequenced sample (usually blood) that carry each variant.

**Where to look:** `${SAMPLE}/mito/${SAMPLE}_chrM_filtered.vcf.gz`

**Key field:** `AF` (allele fraction) is the share of mtDNA copies that carry the variant in the sample you sequenced. It is a measurement in that tissue, not a clinical verdict:

| AF in this sample | Meaning |
|---|---|
| 0.95 or more | Homoplasmic: in nearly all copies. Most are haplogroup markers, but some pathogenic variants are usually homoplasmic, such as the LHON variants m.11778G>A, m.3460G>A and m.14484T>C, and MT-RNR1 m.1555A>G (hearing loss after aminoglycosides) |
| 0.10 to under 0.95 | Heteroplasmic: in some copies. Whether a level matters depends on the variant and the tissue, not on this range |
| 0.05 to under 0.10 | Low-level heteroplasmy: often age-related somatic, and the range where reads from nuclear copies of mtDNA (NUMTs) pass as heteroplasmy. The report flags these calls (`low_af`). Each passing allele counts at its own allele fraction: at a site with alleles at 0.06 and 0.20, the 0.06 allele counts in the heteroplasmy and low-level counts and the chrM chart flags it, while the 0.20 allele has no flag. The 0.06 allele's row in the annotated list carries `low_af` too |
| <0.05 | Near the detection limit: the report does not count these calls as heteroplasmy |

**What to expect:**
- Homoplasmic variants mark your haplogroup. Their number depends on how far your maternal line is from the reference mitochondrial sequence, so it differs a lot between haplogroups.
- Low-level heteroplasmic calls (mostly under 5%) range from none to dozens. Their number depends on read depth on chrM, the caller's allele-fraction floor and the age of the person. We have no measured range for them.
- Length variants in the D-loop length-variable tracts (the poly-C tracts m.303-315 and m.16184-16193, the AC repeat m.514-524 and the C run m.568-573) are common: the reports list them apart and do not count them as heteroplasmy

**When to investigate further:**
- A known pathogenic variant at any fraction, homoplasmic ones included: the report lists each call ClinVar classes as anything but benign, whatever its AF. At a multiallelic site that passes, it leaves out an allele that fails its own filter. It also leaves out an allele whose own filter is unresolved (Mutect2's `AS_FilterStatus` gives it no status, as in `PASS|.`) unless ClinVar classes it pathogenic or likely pathogenic, so such an allele classed as a VUS is missing too. A missing row is not proof that the VCF has no such call: check the VCF itself
- Heteroplasmic variant at a known disease position: the report lists each heteroplasmic call, each call ClinVar classes as anything but benign, and each call whose ClinVar record names a condition but gives no classification (`not_provided`), with its ClinVar class and gnomAD v3.1 frequency (`mito/<sample>_chrM_annotated.tsv`). [MITOMAP](https://www.mitomap.org/) has the curated status; look it up by hand, as it refuses scripted requests
- m.3243A>G (MELAS) or m.8344A>G (MERRF) at detectable heteroplasmy levels
- Any position in MT-ATP6, MT-ND genes with AF >0.10

**Important caveats about heteroplasmy thresholds:**
- There is **no single absolute heteroplasmy threshold** that determines clinical significance. Thresholds vary by variant and by tissue (ClinGen/MSeqDR mtDNA interpretation specifications)
- **Blood and saliva underrepresent heteroplasmy** for many mitochondrial diseases. WGS from saliva, a cheek swab or blood may show lower heteroplasmy levels than affected tissues (muscle, nerve). m.3243A>G in particular shows different clinical phenotypes at very different heteroplasmy levels across tissues
- The AF values from this pipeline reflect the tissue your sample came from. A low or absent heteroplasmy level there does **not** rule out clinically significant heteroplasmy in other tissues
- Any listed call under 0.10 AF (including a listed ClinVar call under the 0.05 heteroplasmy floor) is less reliable, whatever its ClinVar class, and so is one at the edges of the control region (m.1-500 and m.16000-16569) when step 20 could not call that region again on a rotated chrM ([the shifted-reference pass](../20-mtoolbox.md#the-shifted-reference-pass-for-the-control-region); `shifted_pass` in `summary.json` says it ran). The flag can stay after that pass: where the rotated pass dropped a call that crosses the origin, step 20 keeps the linear-pass call it covers, and that call keeps `origin_edge`. `summary.json` flags such a call (`low_af`, `origin_edge`) and never removes it ([step 20](../20-mtoolbox.md#interpreting-heteroplasmy)). A heteroplasmic call (AF 0.05 to under 0.95) also stays in the count, beside the number of flagged calls, and the text report, HTML report, live view and chrM chart show its flags. A listed call under 0.05 carries `low_af` on its row of the annotation list only: it is not in `heteroplasmic_sites`, not in `heteroplasmic_low_af` and not in the chrM chart. A flagged m.3243A>G is still named
- For any detected pathogenic mtDNA variant, discuss with a specialist who can order tissue-specific testing if warranted

**Cross-reference:** Compare with step 12 (haplogrep3) — your homoplasmic variants should match your assigned haplogroup.

---

## Ancestry Projection (Step 26)

**Where to look:** `${SAMPLE}/ancestry/${SAMPLE}_ancestry.tsv`: `population`, the most similar of the panel's five continental groups, `population_low_confidence`, and `probability_<POP>` for each group.

The population is a placement among reference groups, not an origin, and the probabilities say how the classifier split its vote, not what share of your genome comes from each group. A top probability under 0.5 means you sit between groups or far from all of them; two groups both at 0.2 or more means you sit between those two. Either way, step 25's percentiles are then less reliable. [Step 26](../26-ancestry.md#interpreting-results) explains the columns.

## Archaic Ancestry (Step 43, opt-in)

**Where to look:** `${SAMPLE}/archaic/${SAMPLE}_archaic.tsv`, the Neanderthal and Denisovan share of the analysed span with the segment count and the longest segments, and `${SAMPLE}/archaic/${SAMPLE}_archaic_segments.tsv`, every segment.

The Neanderthal percentage is inflated relative to published totals: on public HG002 the Neanderthal total was 2.1 times the median of the published per-person calls, and for one person with released calls it was 3.0 to 3.2 times that person's released figure. The Denisovan share has not been measured against published calls. So compare either share only between runs of this step, not with a consumer test or a published percentage. A match is not always DNA from the archaic genomes: part of what any person gets is sequence they share with modern humans for other reasons, including gene flow from early modern humans into Neanderthals, and IBDmix cannot tell the direction. [Step 43](../43-archaic.md#runtime) gives the measurements.

## Fine-Grained Ancestry (Step 26b, opt-in)

**Where to look:** `${SAMPLE}/ancestry_fine/${SAMPLE}_ancestry_fine.tsv` holds your fraction of each continental and regional group, with a bootstrap range (`low` to `high`). `${SAMPLE}/ancestry_fine/${SAMPLE}_painting.png` shows your chromosomes, each segment coloured by the continental group it is most similar to.

A fraction says how similar your genome is to a reference group, not what share of your ancestors came from a country. Read it with its range: a regional fraction with a wide range is not supported by the data. The continental level is well supported for the groups the panel models, except between West Eurasia and Central and South Asia, which lie on a cline: a split between them is weak evidence. Oceania is not one of them on the default panel, so an Oceanian ancestry is spread over the other groups. The regional level is weaker, and splits within Iberia are weak for every method. In the painting, a recent ancestor from another group usually leaves long segments (tens of cM), but segment length varies, and recombination can also leave a short one, near a chromosome end for example. A short segment of another group is weak evidence on its own: it can come from a recent ancestor, from ancestry many generations back, or from a painting error. [Step 26b](../26b-ancestry-fine.md#interpreting-results) explains the groups, the engines and their limits.

## Ancient Populations (Step 44, opt-in)

**Where to look:** `${SAMPLE}/ancient/${SAMPLE}_ancient.tsv`, the 20 ancient groups nearest to you on a PCA of present-day West Eurasians, with their dates, places and number of people (`n`), and `${SAMPLE}/ancient/${SAMPLE}_ancient_pca.svg`, the plot with you marked.

Closeness on the PCA is genetic similarity, not descent: being near an ancient group does not mean you descend from those people. A group with `n` of 1 or 2 has a noisy position. The axes describe West Eurasia only, so a genome with most of its ancestry from elsewhere lands at the edge and its nearest groups say little. `sites_used` in `${SAMPLE}_ancient_info.tsv` tells how many panel sites your gVCF covered; a whole genome covers nearly all of them (1,133,951 of the 1,150,106 that lift to GRCh38, for a gVCF built from the public GIAB HG002 genotypes). [Step 44](../44-ancient.md) explains the columns.

## Polygenic Risk Scores (Step 25)

**Where to look:** `${SAMPLE}/prs/${SAMPLE}_prs_summary.tsv`, one row per condition, and the PRS section of the report.

With the ancestry panel installed (`scripts/setup.sh --ancestry-panel`), each score has a **Percentile** and an **Ancestry_Group**: the 80th percentile means your score is higher than 80% of the reference samples whose genetic ancestry is most similar to yours (step 26 names that group). A percentile is still not a probability. What a high percentile means depends on how common the condition is: for a rare condition most people at a high percentile never get it, while for a common one, such as coronary artery disease or type 2 diabetes, the risk at a high percentile can be substantial. An absolute risk needs a model calibrated for that condition, an age span and clinical context; lifestyle, family history and measured risk factors (cholesterol, blood pressure, glucose) still weigh in. Percentiles of different conditions are not comparable either.

The report also shows a PCA-adjusted percentile when pgsc_calc supplies `Z_norm2`. This estimate uses a normal distribution and appears first when the group assignment is uncertain. Both percentiles can be unreliable if the score performs poorly for your ancestry.

Check the share of squared effect weight alongside the variant count. A few missing variants can account for most of the weight. [Step 25](../25-prs.md) explains when the report can calculate this share.

Without the panel the report says "Raw score only": the sum cannot be compared with anyone, so read nothing into its size. A score with `NA` as its sum matched under 75% of its variants and was not scored; `Matched_Pct` says how many. When the input lists variants only (a VCF without its gVCF), the sums leave out the sites where you match the reference ([step 25](../25-prs.md#hom-ref-sites-come-from-the-gvcf) explains why). Each score then keeps its raw sum but gets no percentile, `Percentile_Note` says `percentile withheld: the input lists variants only`, and the report says "Percentile withheld" in place of "Raw score only". When the ancestry match sits between two reference groups, the caveat names both groups. Academic-only PGS scores not opted into (`PRS_ACADEMIC=true` / `--prs-academic`) are listed as skipped with `academic-only licence`. A score keeps its percentile when the genotypes have a reference call (0/0) at one genotyped position in five or more, which a chip VCF usually has. When `ChrX` says `left out`, the sample's sex was not given and the score's chrX rows are not in its sum ([chrX and the sex](../25-prs.md#chrx-and-the-sex)). The breast cancer score is for women and the prostate cancer score for men: when you declared the other sex, `Sex_Check` says `not applicable to the declared sex` and the score has no percentile. The blood pressure and lipid scores rank a genetic tendency only; a measured blood pressure or lipid panel says far more. The Alzheimer's score includes APOE: read [Before you look](../interpreting-results.md#before-you-look-what-the-pipeline-can-tell-you) first.
