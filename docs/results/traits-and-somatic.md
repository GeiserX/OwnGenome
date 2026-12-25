# Telomeres and Somatic Variants

Part of [Interpreting Your Results](../interpreting-results.md). Read [Before You Look](../interpreting-results.md#before-you-look-what-the-pipeline-can-tell-you) first.

<a id="telomere-length-step-10"></a>

## Relative Telomere Content (Step 10)

### What It Means

Telomeres are protective caps at the ends of chromosomes that shorten with cell division. TelomereHunter measures `tel_content`: intratelomeric reads per million reads with 48-52% GC. It is a relative telomere content, not a telomere length, and the report labels it "Telomere content (relative)".

### How to Interpret

- **Higher `tel_content` = more telomeric reads** (generally correlates with longer telomeres)
- **Lower `tel_content` = fewer telomeric reads** (generally correlates with shorter telomeres)
- There is no universal "normal" range — compare only with samples of a similar age from the same specimen type (saliva and blood differ), the same library preparation and the same sequencing batch; a shared platform alone is not enough

### Limitations

- **Not a clinical telomere length measurement.** TelomereHunter was developed for cancer genome analysis, not as a validated healthy-population aging assay
- **Not an age.** Telomere length follows age only across a population. For one person it is a rough estimate, and it is not an established standalone risk marker (Vaiserman and Krasnienkov 2021, Frontiers in Genetics 11:630186, https://doi.org/10.3389/fgene.2020.630186)
- `tel_content` is a relative content, not a length: it cannot be converted to kilobases or compared with a length from a dedicated assay (TRF, Flow-FISH)
- Step 10 does not measure telomere length. Short-read methods such as TelSeq or Computel estimate a mean length in kilobases, and dedicated assays (TRF, Flow-FISH) measure it; step 10 runs none of them
- Useful only for **relative comparisons** between samples of the same specimen type, library preparation and sequencing batch — not absolute measurements and not individual health predictions

---

## Somatic Variants (Step 29) [EXPERIMENTAL]

Mutect2 in tumor-only mode looks for somatic mutations -- variants acquired during your lifetime rather than inherited. Consumer WGS is usually made from saliva or a cheek swab, a mix of cheek cells and white blood cells; the main category of interest is **clonal hematopoiesis (CHIP)**, which lives in the blood cells.

**Where to look:** `${SAMPLE}/somatic/${SAMPLE}_somatic_filtered.vcf.gz`

**Key field:** `AF` (allele fraction) indicates the clone size:

| AF Range | Likely Source |
|---|---|
| 0.45-0.55 | Usually heterozygous germline (false positive); at a known CHIP hotspot it can be a large acquired clone, see the caveats below |
| ~1.0 | Usually homozygous germline (false positive); an acquired clone with loss of heterozygosity (JAK2 V617F) can also reach it, see the caveats below |
| 0.10-0.40 | Could be a large somatic clone, mosaic, or noisy germline |
| below 0.10 | At 30X this is one to three reads: mostly noise, see below |

These ranges assume two copies of the locus. At a single-copy locus (non-PAR chrX and non-PAR chrY in a typical XY sample) an inherited variant reads near 1.0, and the allele fraction of an acquired change is about the share of cells that carry it. There 0.45-0.55 is not a heterozygous germline call: it fits a clone in about half of the sampled cells. The two pseudoautosomal regions, PAR1 and PAR2, lie on both X and Y, so they keep two copies and the two-copy ranges. This reading also assumes a stable copy number and comparable read sampling; allele fraction alone cannot show that a call is acquired. The default CHIP genes include six such genes on chrX: ZRSR2, BCOR, KDM6A, STAG2, BCORL1 and BRCC3.

**What to expect:**
- Thousands of PASS calls in a healthy individual -- the vast majority are germline false positives
- At 30X a variant in 2% of the reads has less than one supporting read on average, and one in 10% about three on average. As an illustration at a fixed depth of 30X, a variant needs about 14% allele fraction to show 3 supporting reads 8 times in 10 (step 49's [read-support limit](../49-chip.md#the-read-support-limit)), and Mutect2's filters find fewer. That is an approximate rule about reads, not a clone size: a heterozygous variant at 10% allele fraction sits in about 20% of the sampled cells (on non-PAR chrX in a typical XY sample, a single-copy locus, an acquired change at 10% sits in about 10%), and copy number and the mix of cell types in the sample shift it. Most CHIP (defined from 2% allele fraction) is invisible here, and a clean result does not rule it out
- Without a matched normal sample, germline variants that are rare in gnomAD will often pass all filters

**CHIP genes to check:** DNMT3A, TET2, ASXL1, TP53, JAK2, SF3B1, SRSF2, PPM1D, CBL. CHIP prevalence increases with age and is associated with elevated cardiovascular risk and risk of hematologic malignancies.

**Important caveats:**
- This step has a much higher false positive rate than any other step in the pipeline
- Do not interpret PASS variants as confirmed somatic without cross-referencing with the germline VCF (step 3) and gnomAD frequencies (step 13)
- If a variant is also called at ~50% AF by DeepVariant in step 3, it is usually germline. DeepVariant reads the same sample, so at a known CHIP hotspot (JAK2 V617F, CALR, MPL, DNMT3A R882) a call near 50% or higher can still be a large acquired clone (loss of heterozygosity can push JAK2 V617F towards 100%). Clinical testing of a suitable specimen that is not blood or saliva (such as cultured skin cells) can help resolve where it came from

## Traits panel (Step 42)

The text and HTML reports and the live results card show the low-quality genotype call count when the panel flagged at least one call. A low-quality site appears as **not read**. The position had a call, but its quality was below the panel's floor or the caller filtered it. See [Genome Traits Panel](../42-traits.md) for the call rules.

## Blood groups (Step 41)

The predicted groups are not for transfusion, transplant or pregnancy (anti-D) decisions: those need a blood type from a clinical laboratory. The ABO markers cover common alleles. RhD always needs RHD read depth from the BAM, because the common RhD-negative allele deletes the whole RHD gene, which a VCF does not show. The Duffy prediction can depend on whether the VCF phases its markers together. The reports and live results show the ABO and RhD limits and the Duffy phase when the summary supplies those notes. The original notes are in the step's blood-group TSV. See [Blood Group Genotyping](../41-bloodtype.md).

## Clonal haematopoiesis (Step 49)

When the depth table supplies an assessable share, the report and live results show the share of each gene's assessed bases with enough read support at the stated variant allele fraction (VAF). The assessed bases are the gene's coding bases and splice sites, or only its hotspot codons' bases for a gene that is counted only at its hotspots, such as JAK2. A depth table from an older run, without the `hotspot_depth` column, gives the share of every gene, JAK2 included, over its coding bases and splice sites. The limit describes read support before the variant caller and its filters. Genes without a read-support limit can still have some assessable bases.

Read a call as possible clonal haematopoiesis. The call note labels it as non-diagnostic and says when the read counts also fit an inherited heterozygous variant. See [Clonal Haematopoiesis](../49-chip.md) for the limits of the screen.

## Viral DNA (Step 47)

A row marked **below threshold** has counted reads below the reporting minimum. The reports and live results show the reason when the row supplies it. A negative HHV-6 result in this context is limited to the reads examined. See [Viral DNA](../47-viral.md) for what a negative result covers. From saliva or a cheek swab, herpesvirus DNA can come from virus shed in the mouth, common in healthy adults; figures from blood studies do not apply to such a sample.
