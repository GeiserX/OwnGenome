# Whole Exome Sequencing (WES) Guide

If your data comes from whole exome sequencing instead of whole genome sequencing, most of this pipeline still works -- but some steps need different settings, and others should be skipped entirely. This guide explains what WES is, which pipeline steps apply, and how to run them: the Nextflow pipeline with `--model_type WES` sets them for you ([Run the Nextflow Pipeline](#run-the-nextflow-pipeline)), and the numbered scripts take them one by one.

---

## What WES Is (and How It Differs from WGS)

Whole exome sequencing targets the **exons** of your genome -- the ~22,000 protein-coding gene regions that make up roughly 2% of total DNA. A capture kit (set of probes) binds to these regions, pulling them out of a DNA sample for sequencing. Everything else is discarded before sequencing begins.

| | WGS (30X) | WES (100-150X) |
|---|---|---|
| **Genome covered** | ~100% | ~2% (exons only) |
| **Raw data size** | 60-90 GB FASTQ | 5-10 GB FASTQ |
| **BAM size** | 80-120 GB | 5-15 GB |
| **Variants called** | ~4-5 million | ~30,000-50,000 |
| **Mean depth (on-target)** | 30X | 100-150X |
| **Cost** | €330-2,000, by lab ([prices](vendor-guide.md#30x-wgs-lab-comparison)) | $100-500 |
| **Detects coding SNPs/indels** | Yes | Yes (higher depth) |
| **Detects intronic/intergenic variants** | Yes | No |
| **Detects structural variants** | Yes (large SVs) | Limited |
| **Detects repeat expansions** | Yes | Only within captured regions |
| **Relative telomere content** | Yes | No |
| **CNV calling (genome-wide)** | Yes | No |

**Bottom line:** WES is optimized for finding coding variants -- the mutations most likely to directly affect protein function. It has higher per-base depth in exonic regions than typical WGS, but the capture is uneven: some coding exons get little or no coverage, so an exome misses some coding variants that WGS finds. But it is completely blind to non-coding regions, structural variants, telomeres, and most repeat expansions.

---

## What You Need: The Capture BED File

WES data is only meaningful in the regions targeted by the capture kit. Outside those regions, coverage drops to near zero and any reads that map there are off-target noise.

You must provide a **BED file** defining the capture regions. This file tells the pipeline where your data actually has coverage. Without it, coverage statistics will be misleading (showing ~2X average across the whole genome instead of ~100-150X on-target) and some tools will waste time analyzing off-target regions.

### How to Set It

Pass the BED file path to the Nextflow pipeline as `--capture_bed`, or to the scripts via the `CAPTURE_BED` environment variable:

```bash
export CAPTURE_BED="${GENOME_DIR}/reference/capture_regions.bed"
```

### Where to Get Your BED File

Contact your sequencing provider or download from the capture kit vendor's website:

| Capture Kit | Vendor | Exonic Targets | BED Download |
|---|---|---|---|
| SureSelect Human All Exon V8 | Agilent | ~35 Mb | [Agilent SureDesign](https://earray.chem.agilent.com/suredesign/) (free account) |
| SureSelect Clinical Research Exome V3 | Agilent | ~54 Mb | Same portal |
| Twist Human Core Exome | Twist Bioscience | ~33 Mb | [Twist support](https://www.twistbioscience.com/resources/data-files) |
| xGen Exome Hyb Panel v2 | IDT | ~34 Mb | [IDT download page](https://www.idtdna.com/pages/products/next-generation-sequencing/hybridization-capture/lockdown-panels/xgen-exome-panel) |
| KAPA HyperExome | Roche | ~43 Mb | [Roche Sequencing Solutions](https://sequencing.roche.com/) |
| Nextera Rapid Capture Exome | Illumina | ~37 Mb | [Illumina support](https://support.illumina.com/) |

> **Build matters.** Make sure the BED file matches your reference genome build (GRCh38/hg38). If you only have an hg19/GRCh37 BED, convert it with UCSC liftOver, CrossMap, or Picard LiftOverIntervalList after BedToIntervalList (and IntervalListToBed after it) before using it. Adding or removing `chr` in the names does not convert a BED between builds. A BED on another build stops the run, by its coordinates and its contig names: every name must be one of GRCh38's 3,622 contigs, written as the reference writes it (`chr1`, not `1`). The list has the alternate, unplaced, decoy and HLA contigs of the 1000 Genomes GRCh38 reference and the patches of UCSC's hg38, so a name that only looks like one of them stops the run too. Then compare the lifted BED with the original: the number of targets and the bases they cover should be about the same, and the targets that failed to map, listed in liftOver's unmapped file or in the file Picard writes when you set `REJECT=<path>`, should be reviewed. Picard writes no such file without that option, and it exits with 1 when any target failed to map.

> **If you cannot find your BED file:** Ask your sequencing provider directly. The lab that performed your sequencing knows exactly which capture kit was used and can provide the target regions file. Without it, coverage QC and some variant-calling adjustments cannot be applied correctly.

---

## Per-Step WES Compatibility

### Works Unchanged

These steps work on exome data as they are: they read the variants or the reads of the captured regions, not genome-wide coverage. They run the same way for WES and WGS, but they see only what the exome captured and called: a variant in an exon the kit missed or covered poorly is not seen.

| Step | Name | Why It Works |
|---|---|---|
| **6** | ClinVar Screen | Checks your variants (whatever you have) against ClinVar |
| **8** | HLA Typing (T1K) | T1K reads the BAM, not the VCF, and the major exome kits capture the HLA exons. Capture probes can hold back reads of HLA alleles far from the probe sequence, so an allele call rests on the depth the kit gave each HLA gene |
| **12** | Mito Haplogroup | Most exome kits target no mitochondrial regions (see step 20 below). The haplogroup can still come from chrM reads captured off target; with few of them it rests on few sites |
| **13** | VEP Annotation | Annotates whatever variants you supply |
| **17** | CPSR | Cancer predisposition screening on your VCF. All ACMG SF v3.3 genes are protein-coding, but a variant outside the captured exons is not seen |

### Runs, but Some Answers Are Incomplete

These steps run as they are, but an exome does not cover every position they read. Read [Drug-Gene Answers on an Exome](#drug-gene-answers-on-an-exome) before you use their results.

| Step | Name | What Is Missing |
|---|---|---|
| **7** | PharmCAT | Some defining variants of CYP2C19, CYP3A5, CYP3A4, UGT1A1, DPYD, CYP2B6, VKORC1, IFNL3 and CFTR sit outside the coding exons, where a typical capture does not read |
| **27** | CPIC Recommendations | Reads PharmCAT's calls, so it carries the same gaps |

### Needs Adjustment

These steps require different parameters when processing WES data.

| Step | Name | What Changes | Why |
|---|---|---|---|
| **3** | DeepVariant | `MODEL_TYPE=WES CAPTURE_BED=${CAPTURE_BED} ./scripts/03-deepvariant.sh sample <sex>`, the sex being `male` or `female` | DeepVariant has separate trained models for WGS and WES. The WES model is calibrated for the higher depth, sharper coverage boundaries, and different error profiles of exome data. Using the WGS model on WES data inflates false positive rates at capture region boundaries. |
| **4** | Manta (SVs) | Add `--exome` flag to `configManta.py` (the pipeline does, with `--model_type WES`) | Without `--exome`, Manta applies its whole-genome depth filters, which drop calls in the deep coverage of the capture regions. The `--exome` flag turns those depth filters off. It does not restrict calls to the capture regions; `--manta_call_regions` does that, with a bgzipped, indexed BED, and `--model_type WES` does not set it. |
| **3c** | Strelka2 (`EXTRA_CALLERS=strelka2`, optional) | `MODEL_TYPE=WES CAPTURE_BED=... ./scripts/03c-strelka2-germline.sh sample`; `run-all.sh --model_type WES --capture_bed <bed>` passes both | Strelka2 runs with `--exome` and `--callRegions` on a bgzipped, indexed copy of the capture BED. Without `--exome`, its high-depth filter compares each site with the mean depth of the whole chromosome, which an exome keeps low, and fails calls in the deep capture regions. Without `CAPTURE_BED` the step stops. The caller comparison (`BENCHMARK=true`) is like-for-like only inside the capture regions: DeepVariant and Strelka2 call those regions, while GATK, FreeBayes and Octopus call the whole genome. |
| **9** | ExpansionHunter | Limited to captured loci only | ExpansionHunter estimates repeat lengths from reads spanning the repeat region. For WES, only loci that fall within capture regions have sufficient coverage. The Fragile X repeat (FMR1, 5' UTR) and the ALS repeat (C9orf72, intron 1) are **not captured** by standard exome kits. The Huntington's repeat (HTT) and the other polyglutamine repeats (ATXN1, ATXN2, ATXN3, CACNA1A, AR, ATN1) are in coding exons and can be captured, but exome coverage over these GC-rich repeats is uneven and depends on the kit. Expect few usable results, and confirm any exome repeat size with a clinical test. |
| **16b** | mosdepth | `--by ${CAPTURE_BED}` instead of genome-wide | Calculates on-target coverage (mean depth within capture regions) rather than genome-wide coverage. Without the BED file, mosdepth reports ~2X mean coverage across the whole genome, which is technically correct but completely misleading for WES. |

### Skip These Steps

These steps require genome-wide data and produce incorrect or meaningless results with WES.

| Step | Name | Why It Fails with WES |
|---|---|---|
| **4b** | GRIDSS | Assembly-based SV caller that needs genome-wide read pairs. Off-target WES regions have no coverage, causing GRIDSS to generate thousands of false positive breakpoints at capture boundaries. |
| **10** | TelomereHunter | Counts telomeric repeat reads (TTAGGG) as a relative telomere content, not a length. Exome capture kits do not target telomeres, so there are essentially zero telomeric reads. Output will show near-zero telomere content regardless of actual telomere length. |
| **11** | ROH Analysis | `bcftools roh` reads runs of homozygous genotypes. An exome leaves gaps of megabases between the captured exons, so each run and the share of the genome in runs rest on a few sites. Large runs (>5 Mb) may still show, but their edges and the totals are not reliable. |
| **15** | duphold (SV depth filter) | duphold weighs a deletion's depth against its 1 kb flanks (DHFFC) and a duplication's against GC-matched bins across the chromosome (DHBFC), and the filter's cutoffs (DHFFC < 0.7, DHBFC > 1.3) were set on whole genomes. An exome's depth stops at the capture edges and varies from probe to probe, so these ratios do not measure the call, and the filter can drop a real exonic deletion. With `--model_type WES`, AnnotSV takes Manta's calls without it, and their depth support reads "not checked". |
| **16** | indexcov (Coverage QC and sex check) | Designed for whole-genome BAMs. Reports normalized coverage across 16kb windows, which is meaningless when 98% of the genome has zero coverage by design. Use mosdepth with `--by ${CAPTURE_BED}` instead (step 16b), and take the sex check from somalier (step 33). |
| **18** | CNVpytor | Detects CNVs from read-depth signal across the genome. WES has coverage in ~2% of the genome, making genome-wide read-depth analysis impossible. For exome CNV calling, dedicated tools like ExomeDepth or XHMM are needed (not currently in this pipeline). |
| **19** | Delly | Relies on discordant read pairs and split reads across the genome. WES read pairs that span capture boundaries look like structural variant evidence to Delly, causing massive false positive rates. |
| **20** | Mito analysis (GATK Mutect2) | Mutect2 mitochondrial mode expects reads covering the full mtDNA circle. Most exome kits capture few or no mitochondrial regions, so heteroplasmy detection fails. If your kit does capture mtDNA, step 12 (haplogrep3) still works. The mtDNA copy number weighs chrM's reads against the autosomes', which an exome reads only inside its capture. |
| **21** | Cyrius (CYP2D6) | Cyrius is a whole-genome caller: it calls CYP2D6 copy number from the depth at CYP2D6 and CYP2D7 against the sample's depth elsewhere, and an exome's capture depth gives neither. A wrong call can reach the drug answers through the CYP2D6 consensus. |
| **25** | PRS | pgsc_calc scores a polygenic score only when at least 75% of its variants match the input (its default minimum overlap, which this pipeline keeps). Most scoring files are genome-wide, and an exome matches only about 5-15% of their variants, so the step writes no score for them. A score built from exome sites can still pass. |
| **26** | Ancestry projection | pgsc_calc places the sample on a reference panel's principal components from common SNVs spread over the whole genome. An exome covers few of them, and its coding variants are biased toward conserved regions, so the placement is unreliable. |
| **26b** | Fine-grained ancestry | Paints the genome against a reference panel from common SNVs spread over every chromosome. An exome covers few of them, so the painted shares rest on the few captured sites. |
| **32** | PyPGx | PyPGx calls copy number from depth with its whole-genome model; the pipeline runs it with no capture BED and no targeted normalization, so an exome's capture depth gives wrong copy numbers for the BAM genes (CYP2B6, G6PD, CYP4F2 and others). It also reads a defining site the capture did not read as reference, so a star allele defined there can be missed. Its CYP2C19 marker check reads the VCF alone, so step 27 makes it on an exome ([below](#drug-gene-answers-on-an-exome)). |
| **35** | Parascopy (SMN1/SMN2 and other paralogs) | Parascopy weighs the depth of each duplicated gene against background windows spread across GRCh38, which an exome does not read. The copy numbers, among them SMN1's for spinal muscular atrophy carrier status, would rest on that missing background. |
| **43** | Archaic ancestry (IBDmix) | IBDmix finds Neanderthal and Denisovan segments from runs of sites along the genome; an exome holds too few of them per segment. |
| **44** | Ancient populations | Projects the sample onto principal components built from about 1.15 million sites spread over the genome. An exome covers few of them, and a projection from few sites is less precise (step 44 uses smartpca's `lsqproject`, which projects from the sites the sample has), so the nearest ancient groups are not reliable. |
| **47** | Viral DNA | Reads the unmapped reads of a whole genome. An exome's capture keeps few reads that are not human, so a virus present in the blood can show as absent. |
| **50** | Mobile element insertions (MEGAnE) | MEGAnE is made for paired-end whole genomes and its own documentation says it does not support exomes: it calls insertions from reads anywhere in the genome and genotypes them against the genome's depth. |
| **51** | Mosaic alterations (MoChA) | Reads allele balance along whole chromosome arms, from heterozygous sites spread over the genome. An exome has too few of them to see a mosaic event. |
| **53** | Hard loci (Locityper) | Locityper is a whole-genome genotyper: `locityper preproc` models the read depth of a background region, and an exome reads the target genes only where the capture has probes. |

`run-all.sh` leaves out on an exome only the steps `workflows/exome.nf` lists. Delly (step 19), PRS (step 25) and the ancestry projection (step 26) are not among them: with `TOOLS` unset, `run-all.sh` runs them whenever their data and input are there. To leave them out, set `TOOLS` to the whole list of steps you want, without `delly`, `prs` and `ancestry`.

---

## Expected Variant Counts

If you have run WGS before, the variant counts from WES will look very different:

| Metric | WGS (30X) | WES (100-150X) |
|---|---|---|
| VCF records (PASS and filtered) | ~4-5 million | ~30,000-50,000 |
| PASS variants | ~4.5 million | ~25,000-40,000 |
| Coding variants | ~20,000-25,000 | ~20,000-25,000 |
| ClinVar hits (pathogenic + LP) | 0-10 typical | 0-10 typical |
| PharmCAT gene calls | 20+ genes | 20+ genes, some without a defining position ([see below](#drug-gene-answers-on-an-exome)) |
| VEP HIGH impact | 100-200 | 80-150 |

The coding variant counts are nearly identical because WES specifically targets those regions. Where WES differs is the total count: you are missing ~99% of variants, almost all of which are in non-coding regions. Inside well-covered exons the two agree closely. But an exome covers some coding exons poorly or not at all, so it misses some coding variants that WGS finds, indels more often than SNVs ([Belkadi et al., PNAS 2015](https://doi.org/10.1073/pnas.1418631112)). A negative result for a gene holds only where the capture covered its bases at adequate depth. Before you read a gene as clean, check it in step 16b's gene and coding-exon callability tables (`mosdepth/<sample>_callability.bed.gz` and `mosdepth/<sample>_callability_exons.bed.gz`).

---

## Quick Start for WES Data

### 1. Gather Your Files

You need:
- **BAM or FASTQ** from your WES provider
- **Capture BED file** from your provider or the kit vendor (see table above)
- The standard pipeline reference data ([step 00](00-reference-setup.md))

Place your BED file in the reference directory:
```bash
cp /path/to/your/capture_regions.bed "${GENOME_DIR}/reference/capture_regions.bed"
```

### 2. Set Environment Variables

```bash
export GENOME_DIR=/path/to/your/data
export SAMPLE=your_name
export CAPTURE_BED="${GENOME_DIR}/reference/capture_regions.bed"
```

### Run the Nextflow Pipeline

The pipeline runs an exome with `--model_type WES` and the capture BED. It needs `sample_qc` in `--tools`, with the data `scripts/setup.sh --sample-qc-data` installs, because the sex check of an exome comes from somalier:

```bash
nextflow run main.nf -profile docker \
  --input samplesheet.csv --reference /path/to/GRCh38_no_alt_analysis_set.fasta --outdir ./results \
  --model_type WES --capture_bed "$CAPTURE_BED" \
  --tools pharmcat,cpic,vcfanno,mito_haplogroup,mosdepth,mito_variants,sample_qc,traits,html_report,multiqc \
  --somalier_sites "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz" \
  --verifybamid2_panel "${GENOME_DIR}/reference/verifybamid2"
```

With `--model_type WES` the pipeline:

- calls with DeepVariant's exome model on the regions of `--capture_bed`. Step 03 with `MODEL_TYPE=WES` and `CAPTURE_BED` does the same, and without `CAPTURE_BED` it stops before calling;
- measures coverage over the capture regions, as step 16b with `CAPTURE_BED`;
- runs Manta with `--exome`;
- skips indexcov and takes the sex check from somalier (`sample_qc`, step 33). A sex that disagrees with the samplesheet stops the run, as on a whole genome, but DeepVariant does not wait for it;
- estimates contamination with VerifyBamID2's exome panel when `--verifybamid2_panel` holds it in an `exome/` subfolder, one panel per folder (below). Otherwise it uses the genome-wide panel. An exome reads few of that panel's 100,000 markers, so VerifyBamID2's marker check usually fails, the estimate is made again without it, and the report calls FREEMIX uncertain;
- does not run `cnvpytor`, `roh`, `telomere_hunter`, `archaic`, `mocha`, `viral`, `cyrius`, `parascopy`, `locityper`, `mei`, `duphold`, `pypgx`, `ancestry_fine` or `ancient` when they are in `--tools`, nor the mtDNA copy number and large deletions of `mito_variants`. The log says "not run: exome" and names them, and the report lists them as not run. `survivor_merge` goes too when CNVpytor was one of its two callers. `annotsv` then reads Manta's calls without duphold's depth filter. The NuMT filter of `mito_variants` gets the exome's median autosomal depth, 0 or close to it, so it marks little or nothing.
- reports the on-target mean depth: the `total_region` row of `<outdir>/<sample>/coverage/<sample>.mosdepth.summary.txt`, the mean over the capture regions, each base counted once (overlapping kit rows are merged first), not the genome-wide `total` row (a few X for an exome). mosdepth leaves a target on a contig with no reads (chrY in a woman, a contig a partial BAM lacks) out of that row, so the report spreads the mean over every target base of `<sample>.regions.bed.gz`, those with no reads included. The report's QC lines, the live page and the genome facts' depth floor all read it. The report takes the `total_region` row whenever it is under half as long as the `total` row (500 bp windows cover the whole genome, a capture kit 1-3% of it), so a report built again with `24-html-report.sh`, a run through `run-all.sh` and step 16b with `CAPTURE_BED` read it too.

The pipeline refuses `--model_type WES` without `--capture_bed`, `--capture_bed` without `--model_type WES`, `--intervals` with `--capture_bed` (both set DeepVariant's regions: cut the capture BED to your regions instead), and a capture BED none of whose contigs is in the reference, such as a kit BED named `1` instead of `chr1`: use the kit's GRCh38 BED. Adding `chr` to the names fixes only a GRCh38 BED named like `1`. It does not convert a GRCh37/hg19 BED, whose coordinates differ: lift that over first (see **Build matters** above). A GRCh37 BED that already has `chr` names stops too, here and in steps 03 and 16b, because its coordinates show the build. `og setup capture-bed` refuses a row that ends past the end of its GRCh38 contig. It also refuses a BED when fewer than 40% of its intervals inside known genes touch a GRCh38 coding exon (GRCh38 exome kits have 79% or more, GRCh37 ones about 20%). A BED with fewer than 50 such intervals is too small to judge: the run says so and goes on, so check that one yourself. Delly (step 19) and the ancestry projection (step 26) still run when you select them; leave them out, as the table above says. `run-all.sh` passes the options after the sex to Nextflow, so `run-all.sh <sample> <sex> --model_type WES --capture_bed <bed>` runs an exome under the same rules. It reads the list of steps an exome leaves out from `workflows/exome.nf`, does not pass them to Nextflow, and records them, with indexcov (step 16), as `skipped (not run: exome)` in `logs/run_status.tsv`, so the live page and the step table agree with the report. It selects `sample_qc` only when step 33's data is installed; without it the run stops. `run-all.sh` reads `--model_type` from its own command line only: a `--model_type WES` set in a `-c` config or a `-params-file` is not seen, so the steps an exome leaves out are not recorded as skipped. Give both options on the command line. With `INPUT=auto` (the default), an indexed BAM in `<sample>/aligned/` and an indexed VCF in `<sample>/vcf/` make `run-all.sh` start from that VCF, so DeepVariant does not call the exome again. A VCF in another folder, such as beside the BAM, is not seen. One exception: when the last run started from the BAM alone and did not finish, auto starts from the BAM again, so `-resume` goes on with that run. It does so only while the files that run named still exist and its BAM is the one this call reads (`<sample>/aligned/`, or the `ALIGN_DIR` you set); otherwise auto picks the BAM and VCF. The first line `run-all.sh` prints (`Starting from the existing BAM and VCF`, or `Starting from the existing BAM`) names the input it uses. Set `INPUT=bam` to call the exome again with the capture BED.

### Or Run the Scripts One by One

`MODEL_TYPE=WES` and `CAPTURE_BED` are the only settings the scripts read for exome data: step 03 calls only the regions of `CAPTURE_BED`, step 27 with `MODEL_TYPE=WES` checks CYP2C19 against the VCF, step 16b measures coverage over them, and step 33 reads either one to pick VerifyBamID2's exome panel when it is installed.

`scripts/setup.sh --sample-qc-data` installs only the genome-wide panel. VerifyBamID2 ships a GRCh38 exome panel of 10,000 markers in exons with its release ([`resource/exome`](https://github.com/Griffan/VerifyBamID/tree/v2.0.3/resource/exome), the `1000g.phase3.10k.b38.exome.vcf.gz.dat` files). Put its `.UD`, `.mu`, `.bed` and `.V` files in `${GENOME_DIR}/reference/verifybamid2/exome/`. Step 33 with `MODEL_TYPE=WES` or `CAPTURE_BED`, and the pipeline with `--model_type WES` and `--verifybamid2_panel "${GENOME_DIR}/reference/verifybamid2"`, then use it. `VERIFYBAMID2_PANEL` (the prefix) or `--verifybamid2_panel` (the folder) can also name it directly. FREEMIX from fewer than 5,000 markers is still called uncertain.

### 3. Align (if starting from FASTQ)

```bash
./scripts/02-alignment.sh $SAMPLE
```

Alignment works identically for WES and WGS data. minimap2 does not need different settings.

### 4. Call Variants

```bash
MODEL_TYPE=WES ./scripts/03-deepvariant.sh $SAMPLE male   # or female: sets the chrX/chrY ploidy; reads CAPTURE_BED from step 2

```

### 5. Run VCF-Based Analysis

These steps run with no exome setting, except step 27:

```bash
./scripts/06-clinvar-screen.sh $SAMPLE     # ClinVar pathogenic variants
./scripts/07-pharmacogenomics.sh $SAMPLE   # PharmCAT drug-gene interactions
./scripts/13-vep-annotation.sh $SAMPLE     # Functional annotation
./scripts/17-cpsr.sh $SAMPLE               # Cancer predisposition screening
MODEL_TYPE=WES ./scripts/27-cpic-lookup.sh $SAMPLE   # Drug recommendations, with the CYP2C19 check of an exome
```

Steps 7 and 27 run on an exome, but some of their answers are incomplete there: read [Drug-Gene Answers on an Exome](#drug-gene-answers-on-an-exome) first.

### 6. Run BAM-Based Steps (with Adjustments)

```bash
# Manta: scripts/04-manta.sh has no exome option; run configManta.py by hand with --exome
# mosdepth: pass capture BED for on-target coverage stats
CAPTURE_BED=${GENOME_DIR}/reference/your_capture.bed ./scripts/16b-mosdepth.sh $SAMPLE
```

### 7. Skip These Steps

Do **not** run: ROH (11), TelomereHunter (10), duphold (15), indexcov (16), CNVpytor (18), Delly (19), GRIDSS (4b), Mito analysis (20), Cyrius (21), Ancestry projection (26), Fine-grained ancestry (26b), PyPGx (32), Parascopy (35), Archaic ancestry (43), Ancient populations (44), Viral DNA (47), Mobile element insertions (50), MoChA (51), Locityper (53).

---

## Drug-Gene Answers on an Exome

PharmCAT (step 7) calls a gene from a fixed list of positions. Some of the variants that define a star allele sit in a promoter, an intron or a UTR, and a typical exome capture (the coding exons plus about 50 bases on each side) does not read them. PharmCAT drops a position it has no call for. It cannot call an allele whose defining variant sits there, and it calls the gene from the positions it did read. When those match the reference, the gene can come out as \*1/\*1 with normal function, even if you carry the allele. A few stray reads outside the capture can also give such a position a weak reference call, which PharmCAT reads like any other.

These are the PharmCAT 3.4.0 positions that a capture of the coding exons with 50 bases of padding does not read (exons of the RefSeq Select transcript, GRCh38):

| Gene | Position | Where | Alleles it defines | What a missed allele looks like |
|---|---|---|---|---|
| CYP2C19 | rs12248560 (c.-806C>T) | promoter | \*17 (and \*4, still called from its start-codon variant) | a rapid or ultrarapid metabolizer reads as normal |
| CYP3A5 | rs776746 (\*3, 6986A>G) | intron 3 | \*3 | the most common allele in Europeans, a non-expresser, reads as \*1 (expresser): this changes the tacrolimus dose |
| CYP3A4 | rs35599367 | intron 6 | \*22 and \*37 (a \*37 then matches \*3) | decreased function reads as normal |
| UGT1A1 | rs887829 (c.-364C>T) | promoter | \*80 and its combinations with \*28 and \*37 | decreased function reads as normal |
| UGT1A1 | rs3064744, the TA repeat | promoter, about 55 bases before the start codon | \*28, \*36, \*37 | decreased function reads as normal, unless the kit pads more than 55 bases and the repeat has depth at the capture edge |
| DPYD | rs75017182 (c.1129-5923C>G) | deep intron | HapB3 | HapB3 is called from c.1236G>A alone, the coding variant that nearly always travels with it; c.1129-5923C>G on its own is not seen. The two are not always together, so confirm c.1129-5923C>G with a clinical test before a fluoropyrimidine dose rests on a HapB3 call |
| CYP2B6 | rs34223104 (c.-82T>C) | promoter, 82 bases before the start codon | \*22 and four rarer alleles | increased function reads as normal, unless the kit pads more than 82 bases |
| VKORC1 | rs9923231 (c.-1639G>A) | promoter | the warfarin-sensitive allele (T) | the gene has no call, and step 27's single-position fallback reports the position as not callable |
| IFNL3 | rs12979860 | in IFNL4, about 3.2 kb from IFNL3's coding exons | the variant allele (T) | the gene has no call |
| CFTR | rs75039782 (3849+10kbC>T) | deep intron | an ivacaftor-responsive variant | a carrier of this variant reads as having none |
| none (CYP2C cluster) | rs12777823 (chr10:94645745) | between genes, about 290 kb from CYP2C9's coding exons | the A allele, which CPIC's warfarin guideline reads in African American patients whose CYP2C9 \*5, \*6, \*8 and \*11 genotypes are known | the warfarin recommendation loses this input: an A/G or A/A carrier, for whom CPIC advises a 10-25% lower calculated dose, is not seen |

Every position of ABCG2, CACNA1S, CYP2C9, CYP4F2, G6PD, NAT2, NUDT15, RYR1, SLCO1B1 and TPMT lies within 50 bases of a coding exon, so a capture reads them where it has depth. rs12777823, the one PharmCAT position of no gene, is not among them: warfarin dosing for an African American reader is incomplete on an exome even when CYP2C9, CYP4F2 and VKORC1 are called. CPIC reads this position in African American patients only, and the data behind it come from African Americans, who are largely of West African descent; whether the same association holds in people from other parts of Africa is not known, and CPIC says not to use the position in people who are not African American. CYP2D6, HLA-A, HLA-B and MT-RNR1 do not come from these positions: see [step 7's limitations](07-pharmacogenomics.md#limitations).

Your kit's BED file and the reads at its edges decide the exact list. PharmCAT writes the positions it had no call for to `${SAMPLE}.missing_pgx_var.vcf`. Check that file before you act on a call in one of the genes or positions above, and treat a normal-function call there as unconfirmed. [Step 7's limitations](07-pharmacogenomics.md#limitations) say what the reports show for these genes.

On a whole genome, PyPGx (step 32) gives a second reading of rs4244285, the variant of CYP2C19 \*2, and step 27 holds a PharmCAT result that this reading contradicts. PyPGx does not run on an exome, so step 27 reads the position from the VCF itself and holds the result by the same rule. When the VCF has no usable genotype there, the recommendations say that the check was not done. PyPGx's other calls have no replacement on an exome. See [step 27](27-cpic-lookup.md#what-the-script-does-internally).

---

## WES Coverage QC: What to Look For

With WGS, you check for ~30X mean genome-wide coverage. With WES, the key metrics are different:

| Metric | Good WES | Concerning | How to Check |
|---|---|---|---|
| **Mean on-target depth** | >80X | <50X | mosdepth with `--by` BED |
| **Fraction of targets at 20X** | >95% | <85% | mosdepth thresholds file |
| **Fraction of targets at 10X** | >98% | <90% | mosdepth thresholds file |
| **On-target rate** | >70% | <50% | On-target reads / total reads |
| **Duplication rate** | <20% | >30% | `samtools flagstat` on the step 2 BAM, whose duplicates `samtools markdup` flagged: the `primary duplicates` count divided by the `primary` count. A run that starts from a provider BAM has no step 2 BAM and skips `markdup`: check that the provider marked duplicates (a MarkDuplicates or `markdup` `@PG` line in `samtools view -H`) before you read this rate, because an unmarked BAM reports 0 duplicates |

Low on-target rates mean the capture was inefficient and many reads are wasted on non-target regions. This does not affect variant calling in captured regions but means you paid for sequencing that produced no usable data.

---

## WES Vendors and Capture Kits

Most clinical and research WES providers use one of a few standard capture kits. Knowing which kit was used helps you find the correct BED file:

| Provider | Typical Kit | Notes |
|---|---|---|
| Invitae, GeneDx (clinical) | Custom panels | Usually target specific gene lists, not the full exome |
| Ambry Genetics | Agilent SureSelect CRE | Clinical-grade exome |
| Blueprint Genetics | Twist or IDT | Research and clinical |
| Novogene, BGI (research) | Agilent SureSelect V6/V7/V8 | Common for research WES |
| Macrogen | IDT xGen or Agilent | Varies by order |
| Illumina (TruSeq/Nextera) | Nextera Rapid Capture or Illumina Exome Panel | Older kits; BED files on Illumina support site |

> **Clinical vs research WES:** Clinical exome labs often use curated gene panels that cover fewer regions than a full research exome kit. If your report says "clinical exome" or names specific gene panels, the target region may be smaller than a standard exome capture. The pipeline still works -- just expect fewer total variants.

---

## Limitations

1. **No structural variant calling.** WES cannot reliably detect deletions, duplications, inversions, or translocations. The exome SV callers that exist (ExomeDepth, XHMM, CoNIFER) detect exon-level CNVs from read depth, but they are not currently in this pipeline.

2. **No telomere or repeat expansion analysis.** These require reads from non-coding regions that WES does not capture.

3. **No polygenic scores from genome-wide scoring files.** Most polygenic risk scoring files include many non-coding variants. WES typically matches only 5-15% of a scoring file's variants, under pgsc_calc's minimum overlap of 75%, so step 25 writes no score for such a file. Imputation from exome data does not help much because the target regions are too sparse for accurate imputation of flanking non-coding variants.

4. **No runs of homozygosity.** Exome targets are spread across all chromosomes, but the gaps of megabases between them leave each run, and the share of the genome in runs, resting on a few sites. The pipeline does not run ROH on an exome.

5. **Some drug-gene answers are incomplete.** Defining variants of CYP2C19, CYP3A5, CYP3A4, UGT1A1, DPYD and other genes sit outside the coding exons, so PharmCAT can call a normal-function allele where you carry one it could not see. See [Drug-Gene Answers on an Exome](#drug-gene-answers-on-an-exome).

6. **Ancestry estimation does not work.** The projection onto a reference panel (step 26) needs common variants spread across the genome, which exome data cannot provide.

7. **Deep intronic and regulatory variants are invisible.** Some clinically significant variants are in deep intronic regions (e.g., splicing regulators) or promoters/enhancers. WES will not detect these. If you have a clinical suspicion that WES missed, WGS is the appropriate follow-up.

---

## Should You Get WES or WGS?

If you are choosing between the two:

| Factor | WES Advantage | WGS Advantage |
|---|---|---|
| **Cost** | Cheaper ($100-500) | More comprehensive (€330-2,000) |
| **Storage** | Smaller files (5-15 GB BAM) | Much larger (80-120 GB BAM) |
| **Coding variant detection** | Higher per-base depth in exons | More even coverage; finds some coding variants an exome misses |
| **Non-coding variants** | None | Full coverage |
| **Structural variants** | Very limited | Comprehensive |
| **Pharmacogenomics** | Misses defining variants in promoters and introns (CYP2C19 \*17, CYP3A5 \*3, UGT1A1 \*28 and others) | Reads them |
| **Repeat expansions** | Very limited | Full |
| **ClinVar screening** | ~90% of ClinVar pathogenic variants are coding | Catches the other ~10% too |
| **Future reanalysis value** | Limited to exons | Full genome for future discoveries |

**If you already have WES data:** This pipeline extracts substantial value from it. Run the compatible steps and you will get ClinVar screening, cancer predisposition and functional annotation that is comparable to WGS in the coding exons your kit covers well, and drug-gene answers with the gaps listed in [Drug-Gene Answers on an Exome](#drug-gene-answers-on-an-exome).

**If you are ordering new sequencing:** WGS is generally recommended because the price difference has shrunk dramatically while WGS captures everything WES does plus non-coding regions, structural variants, and repeat expansions. The extra data storage is the main downside.
