# Structural Variants, Copy Number and Repeats

Part of [Interpreting Your Results](../interpreting-results.md). Read [Before You Look](../interpreting-results.md#before-you-look-what-the-pipeline-can-tell-you) first.

## Structural Variants (Steps 4, 5, 15, 18, 19, 22)

### What Are Structural Variants?

Unlike SNPs (single letter changes), structural variants are large rearrangements:
- **Deletions (DEL):** A chunk of DNA is missing
- **Duplications (DUP):** A chunk is copied extra times
- **Inversions (INV):** A chunk is flipped backwards
- **Breakends (BND):** One side of a new join between two distant parts of the genome. It can be part of a translocation between chromosomes, an inversion or another rearrangement within one chromosome
- **Insertions (INS):** New DNA inserted

### A Note About BND (Breakend) Calls

If you run Manta or Delly, you will see many **BND** calls — often hundreds or thousands. BND indicates a "breakend": one side of a new join, seen when one end of a read pair maps to a different chromosome or a distant location. This sounds alarming ("translocation!") but:

- **Most BND calls are artifacts** of repetitive regions, segmental duplications, or mobile elements
- A typical genome has 1,000-3,000 BND calls from Manta and 5,000+ from Delly
- **Most genomes carry no real translocation.** A balanced translocation is found in about 1 in 500 people
- Support from both Manta and Delly at overlapping breakpoints makes a BND more credible. A BND from one caller only is lower confidence, not proof that nothing is there
- A lone BND is low priority unless it fits your symptoms or family history. A real rearrangement can matter without breaking a gene: it can disturb the region that controls a nearby disease gene, and a balanced translocation can cause miscarriage or an unbalanced rearrangement in a child. If a BND near a disease gene fits your symptoms, or you have had repeated miscarriages, show it to a genetics service, which can confirm it with a karyotype or another independent test. A balanced event changes no read depth, and a pair of BND records alone cannot show that it is balanced

### How Many Is Normal?

These figures come from gnomAD's short-read SV calls, not from ranges OwnGenome measured. The counts depend on the callers you ran, read depth and your ancestry. A typical human genome has:
- About 7,000-12,000 structural variants in total. gnomAD v4 found a median of 11,844 per genome ([gnomAD v4 SVs](https://gnomad.broadinstitute.org/news/2023-11-v4-structural-variants/)).
- About 180-220 genes altered by an SV: about 180 in gnomAD-SV v2.1, and in v4 an average of 188 genes with a predicted loss of function plus 34 whole-gene duplications. Most of these are common SVs that healthy people also carry ([Collins et al. 2020](https://doi.org/10.1038/s41586-020-2287-8)).
- About 10 genes altered by a rare SV (below 1% in the population) ([Collins et al. 2020](https://doi.org/10.1038/s41586-020-2287-8)).
- Read the AnnotSV class 4 and 5 rows ([step 5](../05-annotsv.md)), not the totals: a count alone says nothing about your health.

### Which Callers to Trust?

If you ran multiple SV callers:
- **Called by 2+ callers (Manta + Delly, or Manta + CNVpytor):** less likely to be one caller's artefact, but not validated: Manta and Delly read the same split and paired reads, so an alignment artefact can reach both
- **Called by 1 caller only:** Lower confidence, may be false positive
- A deletion or duplication up to 300 bp with `DH_SMALL` has no depth verdict. Its ratios cannot confirm the call.
- **duphold DHFFC < 0.7 for deletions:** The read depth agrees with the call (it drops as expected)
- **duphold DHBFC > 1.3 for duplications:** The read depth agrees with the call (it rises as expected). In a man's pseudoautosomal regions the cut-off is 2.6

[Step 15](../15-duphold.md) already applies these cut-offs to Manta deletions and duplications over 300 bp. False calls can still pass.

### SV Consensus (Step 22)

`${SAMPLE}/sv_merged/${SAMPLE}_sv_consensus.vcf.gz` keeps the SVs that two or more callers found (Manta, Delly, CNVpytor and, when they ran, Sniffles2 and TIDDIT): SURVIVOR pairs two calls when both breakpoints lie within 1 kb of each other and their type and strands agree, and `og sv consensus-check` verifies the members against the prepared caller VCFs. It keeps groups of distinct callers in which each pair agrees on the same type and strands, and an overlap of at least half of the longer call (insertions: starts within 1 kb, the shorter at least half the longer). A record that fails is split by event, and a part that only one caller supports is dropped ([step 22](../22-survivor-merge.md#one-event-per-record)). `SUPP` says how many callers found each one and `SUPP_VEC` which. `SUPP` is caller agreement, not validation. GRIDSS is left out of the SV consensus: nothing here turns its breakend pairs into DEL, DUP or INV events. Its high-confidence calls are in `${SAMPLE}/sv_gridss/${SAMPLE}_gridss.high.vcf.gz` ([step 4b](../04b-gridss.md#quality-filtering)). The consensus is the short list to read first, but it drops real SVs that only one caller found; see [step 22](../22-survivor-merge.md#limitations). Never run AnnotSV on it: its sample columns are the callers and its positions are SURVIVOR's. The reports already join its support onto AnnotSV's class 4 and 5 SVs ([step 5](../05-annotsv.md)).

### AnnotSV Output

The AnnotSV TSV (step 5) adds clinical annotations to each SV:
- `ACMG_class`: 1 (benign) to 5 (pathogenic), AnnotSV's automatic score category from the call and its annotation data, without symptoms or family data. A class 4 or 5 calls for a review of the call and a clinical test, not a diagnosis ([step 5](../05-annotsv.md#acmg-classification))
- `Overlapped_CDS_percent`: How much of a gene is affected
- Focus on SVs with `ACMG_class` 4 or 5 that overlap known disease genes

**How the reports show a class 4 or 5 SV's frequency.** The benign-set AF is AnnotSV's aggregate: the highest AF of every benign record of the call's type it lists, larger SVs around the call included. It is not the SV's own frequency, and `common` is read from it (the `common` count in the reports' section head too). When step 05's checked table carries the per-record evidence (`Benign_match` and `Clinical_common`, [step 5](../05-annotsv.md)), both reports and the live person page say so beside the AF, add `benign records: ...` (one of about the same size, only larger SVs around it, none listed, no benign set for this SV type, or not checked) and `same-size record at 1% or more: yes`, `no` or `unknown`, and count the calls with a confirmed such record (`yes`), with the calls the evidence could not assess (`unknown`) counted apart as `not assessed`. The live finding of each SV also names its benign records and the same-size check. The secondary-findings screen also checks for a same-type common deletion or duplication with identical boundaries. Only an identical match can set a call aside as common. When AnnotSV gave no AF, the reports print `benign-set AF: no frequency data (unknown, not the same as rare)` instead of nothing, so a missing frequency never reads as rare. A table from before step 05 wrote these columns keeps the old lines.


---

## STR Expansions (Step 9)

### What Are Repeat Expansions?

Some regions of DNA have short sequences repeated many times (e.g., CAG CAG CAG...). When the number of repeats exceeds a threshold, it can cause disease.

### How to Read ExpansionHunter Output

The output VCF lists each tested locus with the number of repeats found. Key loci:

| Locus | Gene | Normal | Intermediate / Premutation | Pathogenic | Disease |
|---|---|---|---|---|---|
| HTT | HTT | <=26 | 27-35 (mutable normal); 36-39 (reduced penetrance) | >=40 (full penetrance) | Huntington's disease |
| FMR1 | FMR1 | <45 | 45-54 (intermediate); 55-200 (premutation) | >200 | Fragile X syndrome |
| ATXN1 | ATXN1 | Up to 35, or 36–44 with a benign CAT interruption pattern | 36–38 without CAT interruptions | From 39 without CAT interruptions | Spinocerebellar ataxia 1 |
| C9orf72 | C9orf72 | GeneReviews lists 2–24 | GeneReviews lists 25–60 as uncertain. Studies of 20–29 have conflicting results | GeneReviews lists 61 and above. Clinical testing is needed to interpret the result | ALS / Frontotemporal dementia |
| DMPK | DMPK | <35 | 35-49 (premutation) | >=50 | Myotonic dystrophy type 1 |

**HTT 36-39 repeats (reduced penetrance):** Individuals in this range may or may not develop Huntington's disease. The risk increases with repeat length but is not certain. GeneReviews classifies >=40 as full penetrance and 36-39 as reduced penetrance. Alleles of 27-35 ("mutable normal") with the usual CAA interruption after the CAG run do not cause disease but can expand into the disease range in children, mostly when passed on by the father. The screen does not check that interruption. When it is lost, a count of 34 or 35 can be 36 or 37 uninterrupted CAGs, so the report says so beside a 34-35 count, and a sequence-aware clinical test settles it when symptoms or family history fit.

**C9orf72 gray zone:** The ALS testing guidelines find no validated cutoff separating pathogenic and nonpathogenic alleles. The report marks smaller expansions and estimates that cross reference size ranges as uncertain. A supported lower bound of at least 61 repeats warrants clinical confirmation. The count cannot predict whether someone will develop symptoms. [ALS testing guidelines](https://doi.org/10.1002/acn3.51895), [C9orf72 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK268647/).

**FMR1 intermediate zone (45-54 repeats):** Not affected. Expansion to a full mutation (>200 repeats) happens only on maternal transmission, and the chance that a gray-zone allele expands to a full mutation in one generation is very low. A gray-zone or premutation allele can also lengthen slightly when a father passes it on (a 52 to 56 repeat paternal transmission is reported, [PMC2710706](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710706/)), and a father passes his X chromosome only to daughters. Carriers should receive genetic counseling. Premutation (55-200) carries risk of FXTAS (males >50) and FXPOI.

**ATXN1 36-38 repeats:** Normal when CAT interruptions are present. Without them, the allele is mutable normal: it does not cause disease but can expand when passed on. Short reads do not show the CAT pattern, so a sized allele of 36-38 is marked intermediate with that note, and 39-44 is marked uncertain. [SCA1 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1184/).

The report prints no all-clear verdict for these loci. It lists every locus in the ExpansionHunter output, the five above first, with its repeat count, Stranger's status and the catalog's normal maximum (`STR_NORMAL_MAX`), and, when step 9b (Stranger) ran, every locus Stranger marks `pre_mutation` or `full_mutation`; without step 9b, compare the counts with the table yourself. It also says:

- **Not sized.** A locus whose call rests on flanking reads only prints "size not determined (flanking reads only)"; one with in-repeat reads only (longer than a read) prints its count as at least the lower end of ExpansionHunter's interval. An allele counts as in-repeat when its `SO` says `INREPEAT`, or when ExpansionHunter found no spanning and no flanking read for it but at least one in-repeat read (`ADSP` and `ADFL` 0, `ADIR` above 0), whatever its `SO` says; one with fewer than 2 spanning reads, or an interval that reaches the catalog's pathogenic minimum, is marked low confidence, and so is every allele of a record ExpansionHunter did not pass (`LowDepth`: too little depth at the locus or too few reads across its edges), with the count kept and the filter in `summary.json` (`filter`). A record with FILTER `.` (no filter was applied) is not a passed call either: it reads "not assessed (no ExpansionHunter filter result, FILTER .; Stranger: ...)". A filtered call reads "not assessed (ExpansionHunter filter LowDepth; Stranger: ...)" in both reports and on the live page, under a locus rule too (the locus note stays beside it), with Stranger's raw grade beside it, and a Stranger expansion flag on it goes to review with advice to confirm the size, never to the act tier, and stays as private as an act result (`og mcp` keeps it closed until act results are opened). The reports then count the flagged loci as "Repeat results to review", never "Outside the normal range (Stranger)". Such a locus is listed apart and never shown as normal, because an unsized repeat can hide an expansion. When no read shows the length and the interval reaches the disease range, the row says "Not sized from short reads" and gives no count ([step 9](../09-str-expansions.md#a-usual-count-whose-interval-reaches-the-disease-range)).
- **Intermediate range.** A sized count inside the HTT, FMR1 or DMPK intermediate range of the table above prints the range, a note that it does not cause disease, how parent of origin affects expansion risk, and the GeneReviews chapter. The report reads these ranges from `bin/str_intermediate_ranges.tsv`, and `rust/crates/og-setup/tests/genome_str_ranges.rs` checks that the table above prints the same ones.
- **Other catalog intermediate bands.** The clinical meaning depends on the locus and repeat sequence. For example, ATXN2 33–34, ATXN3 45–59, ATXN7 34–36 and TBP 41–48 can have reduced penetrance. ATXN7 28–33 is mutable normal: such an allele has not been associated with SCA7 but can expand when passed to a child, and the report says so when the allele is sized and its interval stays within 28–33. At TBP 41–46 the report also says what is known about a second gene, STUB1. In one study of ill people with such a count, 30 of 31 also had a disease-causing STUB1 variant ([Magri et al. 2022](https://pubmed.ncbi.nlm.nih.gov/34906452/)). In another group, with 40–49 repeats, about half did ([Barbier et al. 2023](https://pubmed.ncbi.nlm.nih.gov/36422518/)). An ill person without one has been described ([De Winter et al. 2025](https://pubmed.ncbi.nlm.nih.gov/39950762/)). So a STUB1 test without a finding does not rule SCA17 out, and the repeat count alone cannot tell a person's own risk. FGF14 requires confirmation of size and the purity of the GAA tract: the report marks 200–249 GAA repeats as uncertain (some people with late-onset ataxia carry them, and the evidence is still emerging), and 250–300 as reduced penetrance. CACNA1A 19–20 CAG is graded for review: sources differ on whether it causes SCA6, and a second allele of 19–20 likely raises the risk ([Hatano et al. 2025](https://doi.org/10.1212/NXG.0000000000200245), [STRchive](https://strchive.org/loci/sca6_cacna1a/)). [SCA2 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1275/), [SCA3 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1196/), [SCA7 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1256/), [SCA17 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1438/), [FGF14 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK599589/).
- **ATXN8OS (SCA8).** The clinical reference ranges use the combined CTA and CTG length on each chromosome. The report shows both component counts. It estimates combined lengths when both tracts are adequately sized and one has equal counts on both chromosomes. When both tracts have different counts, ExpansionHunter's unphased output cannot identify the same-copy totals, so the report grades both possible pairings: review when both reach 54, normal when both stay within 15–50, uncertain otherwise. Expansions have variable penetrance. [SCA8 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1268/), [ExpansionHunter VCF format](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/06_OutputVcfFiles.md).
- **Reduced penetrance.** Stranger grades HTT with one pathogenic minimum, 36 on the STRchive catalog, so a count of 36 to 39 reads as plain `full_mutation`. It is the reduced-penetrance range of the table above. `summary.json` marks a sized HTT allele of 36 to 39 with `penetrance` (`36-39`), `penetrance_label` and `penetrance_citation` (the GeneReviews chapter) on the locus, and on its entry in the flagged list. The range comes from `assets/str_penetrance_ranges.tsv`. An allele that was not sized gets no such mark: its point estimate is not a count. Stranger's status stays as Stranger wrote it. Each sized allele is read on its own. Both reports print the allele in the range, the range and its label beside the locus (`38 repeats in 36-39: reduced penetrance (may or may not cause Huntington disease; full penetrance from 40)`), and under the locus in the list of flagged loci. The live person page puts it beside Stranger's status, under the locus's gauge (with or without Stranger thresholds), and in the finding. The finding's title follows the most severe allele: "HTT repeat in a reduced-penetrance range" when no allele is above the range, and Stranger's "full-mutation range" when the other allele is above it or was not sized, with the allele of reduced penetrance named in the text.
- **ATXN10 (SCA10).** The catalog grades 33 to 799 ATTCT repeats as `pre_mutation`. Alleles of 280 to 850 repeats have reduced penetrance, so `assets/str_penetrance_ranges.tsv` also holds an ATXN10 row (`280-850`), and a sized allele from 280 to 799 is marked for review with that range. A sized allele of 800 or more is in the disease range and asks for clinical confirmation, also beside a smaller expanded allele. A short-read size of an allele this long is at best a lower bound, and ATCCT or ATTCC interruptions, which change the risk, are not assessed. An allele that was not sized gets no penetrance mark; it is graded uncertain, with a note that it may be in or above that range. [SCA10 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1175/).
- **RFC1.** A `full_mutation` flag at RFC1 carries the motif verdict of step 9b ([RFC1 note](../09b-stranger.md#notes)).

A count under every threshold is not a guarantee: repeat-expansion calls from short reads can be wrong at some loci, and a long expansion cannot be sized. Where short reads are known to miss expansions, the reports do not grade a usual count and list the locus as not assessed ([which loci](../09-str-expansions.md#key-disease-thresholds)). Intermediate-range results should be discussed with a genetic counselor.

### Stranger Annotation (Step 9b)

Step 9b adds the raw Stranger `STR_STATUS` to the VCF. It reports a record-wide catalog size band:

| STR_STATUS | Meaning |
|---|---|
| `normal` | Stranger puts the record in the catalog’s normal size band. Check the genotype and repeat counts before reading the label |
| `pre_mutation` | Stranger puts the record between the catalog’s two cutoffs. Clinical meaning varies by locus |
| `full_mutation` | Stranger puts the record at or above the catalog’s upper cutoff |

The `Disease`, `InheritanceMode`, `SourceDisplay`, `STR_NORMAL_MAX`, and `STR_PATHOLOGIC_MIN` INFO fields describe the catalog entry. Check the sample's genotype (`GT`) and repeat counts (`REPCN`) beside the raw label. ExpansionHunter can write `ALT=.` for a missing genotype or a reference genotype. A missing genotype or missing repeat counts mean no call even when Stranger writes `normal`. [ExpansionHunter VCF writer](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/io/VcfWriter.cpp#L141-L169), [Stranger annotation code](https://github.com/Clinical-Genomics/stranger/blob/v0.10.2/stranger/utils.py#L141-L153).

```bash
bcftools query -f '%INFO/REPID\t%INFO/VARID\t%INFO/STR_STATUS\t%INFO/STR_NORMAL_MAX\t%INFO/STR_PATHOLOGIC_MIN[\t%GT\t%REPCN]\n' \
    expansion_hunter/<sample>_eh_stranger.vcf
```

Use the report's locus-specific interpretation to guide follow-up. It considers available sizing evidence and the clinical limits of catalog flags. Targeted clinical assays can confirm an expansion and assess sequence features where needed.

---

## CNVpytor Results (Step 18)

CNVpytor detects **copy number variants** using read depth analysis — complementary to Manta's paired-end/split-read approach.

**Where to look:** `${SAMPLE}/cnvpytor/${SAMPLE}_cnvs.txt`

**Format:** Each line has: type, region, size, normalized_RD, e-value1, e-value2, e-value3, e-value4, q0, pN, dG (all 11 columns are in [step 18](../18-cnvpytor.md#output))

**What to expect:**
- 3,000-4,000 total CNVs (mostly deletions)
- 1,500-2,000 significant (e-value < 0.01)
- A low-depth call that lies mostly over the N gap at a chromosome start has `pN` (column 10) near 1 and is an artifact. A call that starts at base 1 is not an artifact for that reason alone: a real terminal deletion can start there too. Check `pN`, `q0` and the size before you drop a call at a chromosome end

**Filtering:**
```bash
# Step 18 writes the calls here; the commands below read them from this folder
cd "${GENOME_DIR}/${SAMPLE}/cnvpytor"

# Significant CNVs that pass the read-quality filters (e-value < 0.01, q0 < 0.5, pN < 0.5)
awk -F'\t' '$5 < 0.01 && $9 < 0.5 && $10 < 0.5' ${SAMPLE}_cnvs.txt

# Deletions over 100 kb (an example size cut: a smaller deletion can be
# pathogenic when it removes exons of a disease gene)
awk -F'\t' '$1 == "deletion" && $3 > 100000 && $5 < 0.01 && $9 < 0.5 && $10 < 0.5' ${SAMPLE}_cnvs.txt

# Duplications over 100 kb (the same example cut)
awk -F'\t' '$1 == "duplication" && $3 > 100000 && $5 < 0.01 && $9 < 0.5 && $10 < 0.5' ${SAMPLE}_cnvs.txt

# Significant calls of any size that overlap a gene list. exons.bed holds
# chrom, start, end, gene (BED, 0-based start), for example the coding exons
# of the ACMG secondary-finding genes; the gene is added as the last column.
# The BED must be on GRCh38; its chromosome names may be chr1 or 1, as the
# leading chr is dropped from both names before they are compared. Give the
# BED's full path when it is in another folder.
awk -F'\t' 'NR == FNR {k = $1; sub(/^chr/, "", k); c[NR] = k; s[NR] = $2; e[NR] = $3; g[NR] = $4; n = NR; next}
  $5 < 0.01 && $9 < 0.5 && $10 < 0.5 {split($2, r, /[:-]/); sub(/^chr/, "", r[1])
    for (i = 1; i <= n; i++) if (r[1] == c[i] && r[2] <= e[i] && r[3] > s[i]) print $0 "\t" g[i]}' \
  exons.bed ${SAMPLE}_cnvs.txt
```
The reports also leave out calls that touch a centromere or heterochromatin band, and chrY calls when the declared sex is female. These commands do not, so check those regions by hand ([step 18](../18-cnvpytor.md#filtering) lists the rules).

Whether a CNV matters depends on the genes and exons it changes, not on its size. The ACMG/ClinGen CNV standard scores a call by its overlap with dosage-sensitive genes, and many pathogenic CNVs are a single exon or a few kilobases. A size cut is only a way to shorten the list.

**Multi-caller overlap:** CNVs found by both Manta AND CNVpytor have lower false-positive rates. Cross-reference by checking if the same genomic region appears in both output files.

---

## Delly Results (Step 19)

Delly is a third structural variant caller, detecting deletions, duplications, inversions, and translocations.

**Where to look:** `${SAMPLE}/delly/${SAMPLE}_sv.vcf.gz`

**Quick summary:**
```bash
# Count SVs by type
bcftools query -f '%INFO/SVTYPE\n' ${SAMPLE}_sv.vcf.gz | sort | uniq -c

# Filter PASS variants only
bcftools view -f PASS ${SAMPLE}_sv.vcf.gz | grep -cv '^#'
```

**What to expect:**
- 5,000-15,000 total SV calls
- Most are small deletions (<1kb)
- PASS filter reduces count significantly

**Multi-caller overlap:** SVs detected by Manta + Delly + CNVpytor (or any 2 of 3) have substantially lower false-positive rates. Single-caller calls, especially large ones, should be viewed with caution.

---

## SMN1 and SMN2 Copy Number (Step 35, opt-in)

**Where to look:** `${SAMPLE}/paralogs/${SAMPLE}_smn_copy_number.tsv`, one row per stretch of the SMN1/SMN2 locus with the copy number of the two genes together (agCN) and of each (psCN), each with a quality.

One SMN1 copy suggests SMA carrier status; two do not rule it out (two copies on one chromosome, none on the other). Trust a value only with quality 20 or more and filter `PASS`, and confirm anything that matters with a clinical SMN1 test. [Step 35](../35-paralogs.md#interpreting-results) explains the columns.

**The silent-carrier marker:** `${SAMPLE}/paralogs/${SAMPLE}_smn1_marker.tsv` reads SMN1 g.27134T>G (rs143838139), and both reports and the live person page print it right under the SMN1 copies: `present`, `uncertain`, `not seen`, `too little depth` or `not assessed`. These reads pool the SMN1 and SMN2 copies of the site, so neither `present` nor `not seen` says whether SMN1 carries the marker, and neither raises or lowers this person's chance of being a silent carrier (2+0, two SMN1 copies on one chromosome and none on the other). Only a test specific to SMN1 can do that, and it does not prove 2+0 either. A carrier test in a clinical laboratory confirms it. [The SMN1 silent-carrier marker](../35-paralogs.md#the-smn1-silent-carrier-marker) gives the thresholds.

## Lp(a) and the LPA KIV-2 Count (Step 46, opt-in)

**Where to look:** `${SAMPLE}/lpa/${SAMPLE}_lpa_kiv2.tsv`, the KIV-2 repeat count over both chromosomes with its 95% interval and class, and `${SAMPLE}/lpa/${SAMPLE}_lpa_kiv2_4925.tsv`, the KIV-2 4925G>A splice variant. Both reports put the count beside the two LPA markers of step 42 (rs10455872, rs3798220), and print the 4925G>A line right under the count: `present` or `uncertain` with the reads that carry it and the copies, `not seen`, `too little depth` or `not assessed`.

The interval covers read sampling only, unless the locus catalog gives an error measured against assembled genomes: both reports and the live person page label it "95% interval for read sampling only" (or "for read sampling and the error measured against assembled genomes"), as step 46's message says. With a custom catalog that sets another error, the label says "for read sampling and the locus catalog's systematic error". Aligner and library bias are not in it.

Fewer repeats, or a G allele at rs10455872 (in studies of people of European descent), point to a higher Lp(a). rs3798220 is shown without a direction, because its association with Lp(a) differs by population ([Lee et al. 2017](https://pubmed.ncbi.nlm.nih.gov/27831500/)). A 4925G>A copy lowers the Lp(a) made from the chromosome that carries it. Neither tells which chromosome carries what, and `not seen` is not proof of absence at low depth. The count is a research estimate: the Lp(a) blood test is the measure, once in every adult. [Step 46](../46-lpa.md) explains the columns.

## Mobile Element Insertions (Step 50, opt-in)

**Where to look:** `${SAMPLE}/mei/${SAMPLE}_mei_sites.tsv` for the three known disease insertions (SVA insertions in FKTN, TAF1 and BBS1), and `${SAMPLE}/mei/${SAMPLE}_mei.tsv` for the Alu, L1 and SVA insertion observations and their dosage estimates.

**Nearby call (unconfirmed)** means an insertion of the same element family passed MEGAnE's filters inside the site's window. The reported subfamily, breakpoints and dosage describe that observation. Carrier status or a diagnosis requires clinical confirmation of the specific allele and its genotype. **Not seen** is not proof of absence: short reads find an SVA's edges, not its body. **Call filtered out** (with MEGAnE's flags, such as `LC` for low confidence) means MEGAnE called one there but did not trust it: it is not a finding, and not proof of absence either; the `call` column names it, so a laboratory can check that site. **Not assessed** means the depth was under 10x over the window or over the 100 bases on either side of the site, including sites with zero reads. Both reports and the live person page show the status and the call. A passing call at a recessive site (FKTN, BBS1) also gets a reading of its dosage. One copy is a carrier state, unless the other copy of the gene also has a disease-causing change, which this step does not look for. Two copies, or a copy number MEGAnE could not resolve, must be confirmed in a clinical laboratory. TAF1 (X-linked) gets a reading only for one copy: a carrier state in a woman, and a few carriers have symptoms; in a man it is on his only X chromosome and can cause the condition. Confirm anything that matters in a clinical laboratory. [Step 50](../50-mei.md) explains the columns.
