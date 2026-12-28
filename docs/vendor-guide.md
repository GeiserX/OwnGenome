# Vendor Compatibility Guide

Your genomics data can come from many different providers. This guide explains what format each vendor delivers, how to get it into the pipeline, and what to watch out for.

## 30x WGS Lab Comparison

Compare 30x whole-genome sequencing options by shipping region, sequencing platform, raw files, OwnGenome entry path, price and turnaround. The buttons need JavaScript; the table below them is complete without it.

The values come from each lab's own pages, read on 27 December 2026. "Not stated" means that we found no value there. Prices are in the currency the lab shows and are not converted. Turnaround counts from the day the lab has your sample.

<div class="wgs-matrix" data-wgs-matrix markdown="1">

| Lab | Region | Platform | Raw Data | Genome Build | OwnGenome Entry | Price (27 Dec 2026) | Turnaround |
|---|---|---|---|---|---|---|---|
| **[Dante Labs](https://dantelabs.com?via=owngenome)** <sub>(affiliate link)</sub> (**10% off** w/ `OWNGENOME` or `SERGIO`) | Worldwide | Not stated (older deliveries: Illumina, some BGI) | FASTQ + BAM + VCF | Not stated: [check the header](#how-to-check-your-build) (older deliveries GRCh37) | Path A (Path B for GRCh38 no-ALT BAM; Path C for GRCh38 VCF) | From €399 | 6-8 weeks |
| Nebula Genomics / DNA Complete | **No kit orders now:** sales are paused, waitlist only | Not stated (older Nebula data: MGI DNBSEQ) | CRAM + VCF (older orders also FASTQ) | Not stated: [check the header](#how-to-check-your-build) | FASTQ: Path A, with step 1b (fastp). CRAM: [decode it](#cram-files), back to FASTQ, then Path A. GRCh38 VCF: Path C | Not on sale | Not stated |
| Sequencing.com | Worldwide | Illumina or MGI DNBSEQ-T7 | FASTQ + gVCF (BAM on request) | GRCh38 | Path A (Path C after the [gVCF steps](vcf-first.md)) | From $399 | 7-8 weeks (faster kits cost more: 4-6 or 2-3 weeks) |
| Indaga AI | Europe, but not France; not the US | Not stated | FASTQ + BAM + VCF | GRCh38 | Path A (Path C for VCF; the BAM has ALT and decoy contigs, so not Path B) | From €749 | Not stated (the lab promises no date) |
| tellmeGen (Ultra WGS 30x) | EU / Spain, US and other countries | MGI DNBSEQ-T7 | FASTQ + CRAM + VCF | **GRCh37** | Path A, from the FASTQ only (the CRAM and VCF are on GRCh37) | €329.99 | 4-6 weeks |
| 24Genetics (30x WGS) | EU / Spain (from abroad, check your country's rules first) | Illumina | FASTQ | None: FASTQ only | Path A | €1,999 | Up to 16 weeks |
| YSEQ (WGS+, 30x) | Worldwide | Not stated | FASTQ + BAM + VCF (Y-chromosome variants) | Not stated: [check the header](#how-to-check-your-build) | Path A | €399 | 5-7 months |
| MyHeritage (DNA 360° 30x WGS) | US, UK and many EU countries | Not stated | CRAM + CSV/TXT | Not stated: [check the header](#how-to-check-your-build) | Not tried yet: [decode the CRAM](#cram-files), [move the sample folder aside and set `OLD`](realignment.md#step-by-step-one-sample) (step 2 there), back to FASTQ, then Path A if the reads are paired | Not stated (shown when you order) | 6-8 weeks |
| BGI | Worldwide (for researchers and companies, by quote) | MGI DNBSEQ | FASTQ | None: FASTQ only | Path A, with step 1b (fastp) | From $400 | 18 working days |
| Novogene | Worldwide (for researchers, by quote) | Illumina (also Ultima and PacBio) | FASTQ + BAM + VCF | Not stated: [check the header](#how-to-check-your-build) | Path A. Ask for Illumina: Ultima reads are single-end, and Path A needs pairs | Not stated (by quote) | Not stated |
| Full Genomes Corporation | Not stated (contact the lab to order) | Not stated | Not stated | Not stated | Depends on the files you get | Not stated | Not stated |
| Illumina DRAGEN (clinical labs) | Depends on the lab | Illumina | ORA / BAM + VCF | Depends on the lab | Path D / B / C | Depends on the lab | Depends on the lab |
| PacBio HiFi (long-read WGS) | Depends on the lab | PacBio | HiFi BAM | Depends on the lab | [Long-read guide](long-read-guide.md) | Depends on the lab | Depends on the lab |
| Oxford Nanopore (long-read WGS) | Depends on the lab | Oxford Nanopore | POD5 + BAM | Depends on the lab | [Long-read guide](long-read-guide.md) | Depends on the lab | Depends on the lab |

</div>

<sub>Prices and turnaround change, so check the lab's page before you order. Some links on this page may be affiliate links — if you use them, the author may earn a small commission at no extra cost to you, which helps keep OwnGenome maintained.</sub>

### Other Consumer DNA Tests

These tests are not 30x genomes. They read fixed positions, part of one chromosome, or the whole genome at low depth.

| Vendor | Data Type | Typical Format | Genome Build | Pipeline Entry | Price (27 Dec 2026) |
|---|---|---|---|---|---|
| 23andMe | Genotyping array | TSV (~640K SNPs) | GRCh37 | [Chip data guide](chip-data-guide.md) | International shop: $119 for Basic Ancestry ($99 on sale); $169 for each Premium kit ($109 on sale), then $99 a year. Other countries have other prices |
| AncestryDNA | Genotyping array | TSV (~700K SNPs) | GRCh37 | [Chip data guide](chip-data-guide.md) | $99 ($34 on sale); with Traits $119 ($44 on sale) |
| MyHeritage (standard / Health) | ~2x low-pass WGS or GSA array | CSV/TXT (+ ~2 GB CRAM on 2x kits) | GRCh37 (CSV/TXT); not stated for the CRAM | [Chip data guide](chip-data-guide.md) | Standard kit €89 (€19.90 on sale); Health kit: not stated |
| [FamilyTreeDNA Big Y-700](https://click.linksynergy.com/deeplink?id=a4Fs7tNNShk&mid=53717&murl=https%3A%2F%2Fwww.familytreedna.com%2F) <sub>(affiliate link)</sub> | Sequencing of part of the Y chromosome (Illumina) | VCF + BED (the BAM costs extra) | GRCh38 | None: it has no data for the other chromosomes | $449 ($399 on sale), 6-10 weeks |

---

## Illumina Short-Read WGS (Most Vendors)

Most consumer WGS vendors use Illumina sequencing platforms (NovaSeq 6000, NovaSeq X Plus). The data comes in standard formats that this pipeline handles directly.

### What You'll Receive

- **FASTQ files** (`.fastq.gz`): Raw sequencing reads, paired-end (R1 + R2). Typically 60-90 GB compressed per sample.
- **BAM file** (`.bam`): Aligned reads. 80-120 GB per sample. Already aligned to GRCh38.
- **VCF file** (`.vcf.gz`): Variant calls. 80-200 MB per sample. ~4.5-5.5 million variants.

### Getting Started

1. **If you have FASTQ:** Copy R1 and R2 files to `${GENOME_DIR}/${SAMPLE}/fastq/`. Start with step 2 (alignment).
2. **If you have BAM:** Copy to `${GENOME_DIR}/${SAMPLE}/aligned/${SAMPLE}_sorted.bam`. Make sure the BAM index (`.bai`) is present. A vendor BAM is usually aligned to another GRCh38 file (with ALT contigs, decoys or a different contig list), and `validate-setup.sh` then stops with "this BAM was aligned to a different reference". Turn it back into FASTQ and start with step 2, as [Realigning after a reference change](realignment.md#from-an-existing-bam) shows. Only a BAM aligned to the GRCh38 no-ALT analysis set starts at step 3 (variant calling).
3. **If you have VCF:** Copy to `${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz`. Make sure the index (`.tbi`) is present. Start with step 6 (ClinVar screen). Check its build first: `zcat your.vcf.gz | grep -m1 -E '^##contig=<ID=(chr)?1,'` should show `length=248956422` (GRCh38). `249250621` is GRCh37 (hg19), and every position in that file would be read on the wrong build: start from the FASTQ instead. If the VCF has no `##contig` lengths, confirm the build with your provider or ask for a confirmed GRCh38 VCF. A BAM of the same sample shows the VCF's build only if the VCF was called from that BAM (see [Genome Build](#genome-build-grch37-hg19-vs-grch38-hg38)).

A provider's VCF often needs fixing before the pipeline can read it: contigs named the Ensembl way (`1`, `MT` instead of `chr1`, `chrM`), gVCF reference blocks (PharmCAT refuses a gVCF, and any file named `.g.vcf`), and header lines that name you. The Nextflow pipeline renames primary Ensembl contigs (`1`, `X`, `MT`) to the `chr` names in a working copy, and stops with the fix on a file with two names for one chromosome or with contig lengths that are not GRCh38's. Bash steps 06, 07, 14, 25, 26b, 38, 40, 42, 43 and 44 rename the primary aliases in a working copy and stop when two names for one chromosome collide. Step 11 does so only when it can write in the sample's `vcf/` folder. When it cannot, it stops and prints how to take the folder back. Step 41 does so only when it reads the sample's indexed VCF with its companion gVCF. Given a VCF as its second argument, or a VCF with no companion gVCF or no index, it reads the file as it is, as the other bash steps always do. On those paths, give the step a copy with one chr-named contig per chromosome ([step 2 of Starting from a Vendor VCF](vcf-first.md#2-rename-contigs-manually-optional)). A gVCF is the better PharmCAT input: when the provider sends a VCF and a gVCF from the same call run, give the gVCF in the samplesheet's `gvcf` column with a call-pair record, and the pipeline expands its blocks. A variants-only VCF leaves about half of PharmCAT's genes Unknown. [Starting from a Vendor VCF](vcf-first.md) has the commands for all three.

---

## Nebula Genomics / DNA Complete

Nebula was acquired by ProPhase Labs and rebranded as DNA Complete. Its kit sales were paused on 27 December 2026: the site offers only a waitlist. This section is for people who already have their data. Nebula used **MGI/DNBSEQ** sequencing (BGI technology), not Illumina.

### What's Different

- **Read names** follow BGI format instead of Illumina format. This is purely cosmetic -- all alignment tools handle it correctly.
- **Quality scores** are the same encoding (Phred+33). No conversion needed.
- **Adapter sequences** differ from Illumina, and adapter contamination is more common in BGI/MGI libraries. Run [step 1b (fastp)](01b-fastp-qc.md) before alignment: it detects and trims MGI adapters automatically, and step 2 then uses the trimmed reads.

### Data Access

Download your data from the DNA Complete portal. The site now lists CRAM and VCF files. Older orders also had FASTQ.

> **Download Window Warning:** Data access requires an active subscription. If your subscription lapses, you may lose access to your raw data. **Download everything immediately after receiving results.** Do not assume you can come back later.

### Entry Point

Use Path A (FASTQ) for the most complete analysis, or Path C (a GRCh38 VCF) if you only want annotation. If you have only the CRAM, [decode it](#cram-files), turn it [back into FASTQ](realignment.md#from-an-existing-bam) and start at Path A with [step 1b (fastp)](01b-fastp-qc.md).

---

## Dante Labs

[Dante Labs](https://dantelabs.com?via=owngenome) is an Italian company. The deliveries we know of are standard Illumina NovaSeq output; its order page does not name the sequencer. If you are ordering a 30X WGS kit, codes `OWNGENOME` and `SERGIO` take **10% off** at checkout <sub>(affiliate link — may earn the author a small commission at no extra cost to you)</sub>.

### Known Issues

- Delivery times have historically been unpredictable (weeks to months).
- Data download portal can be unreliable. Try different browsers or times of day.
- Some older samples were sequenced on BGI platforms. Check your delivery email for platform details.

> **Download Window Warning:** Dante's support page says that a download link lasts **7 days** and that you can make a new one at any time (read on 27 December 2026). Earlier customers had only 30 days, and several on Reddit reported losing access to their raw data. **Download everything within 30 days of your results.** If a file is gone, contact support.
>
> **Off-site archival:** A 30x FASTQ + BAM bundle runs 140–210 GB. After downloading, encrypt the files locally first (for example with `age` or `gpg`) before keeping an off-site backup copy on encrypted cloud storage such as [pCloud](https://partner.pcloud.com/r/159820) <sub>(affiliate link — may earn the author a small commission at no extra cost to you)</sub>.

### Entry Point

All three formats (FASTQ, BAM, VCF) are typically provided. Older Dante deliveries are often aligned and called on GRCh37 (hg19), newer ones on GRCh38, so check the build of the BAM and the VCF before you use them ([Genome Build](#genome-build-grch37-hg19-vs-grch38-hg38): chr1 is 248,956,422 bases on GRCh38 and 249,250,621 on GRCh37). Start from the FASTQ (Path A) unless you have a GRCh38 VCF (Path C) or a BAM aligned to the GRCh38 no-ALT analysis set (Path B). A GRCh37 file, or a GRCh38 BAM with ALT or extra contigs, cannot be used as it is: start from FASTQ or realign the BAM's reads to GRCh38.

---

## Sequencing.com

US-based service offering 30X WGS with a web-based analysis marketplace.

### Known Issues

- Data may need to be **unarchived** before download. This can take **24-72 hours** from the time you request it. Plan ahead.
- The standard files are paired FASTQ and a small-variant gVCF (`snp-indel.genome.vcf.gz`). There is no variant-only VCF. The BAM and its index come only on request.
- The BAM is aligned to the provider's own reference (`1065.fa`): GRCh38 plus extra contigs. Its contig list differs from the no-ALT analysis set, so `validate-setup.sh` stops on it.
- Analysis marketplace reports are proprietary and not directly usable by this pipeline — you need the raw FASTQ or BAM.

> **Download Window Warning:** If you do not download your data for an extended period, Sequencing.com may archive it to cold storage. Retrieval from cold storage can take **1-3 business days**. If you are planning to run this pipeline, request data unarchiving immediately after receiving results.

### Entry Point

Path A: start from the FASTQ and align with step 2. A requested BAM has to go back to FASTQ first ([realignment](realignment.md#from-an-existing-bam)). The gVCF works for Path C after the steps in [Starting from a Vendor VCF](vcf-first.md), which take out its reference blocks. That loses the reference evidence the blocks hold, so PharmCAT then leaves more genes Unknown.

---

## Novogene / BGI Direct

Sequencing services for researchers and companies. Both work by quote. BGI advertises human whole genomes from $400 per sample (read on 27 December 2026); Novogene shows no price.

### What You'll Receive

Typically FASTQ only (paired-end, gzipped). BAM and VCF may be available at extra cost or on request.

> **Download Window Warning:** Novogene provides data via their cloud portal for a limited time (typically **90 days**). After that, data may be permanently deleted. BGI Direct has similar policies. Download your FASTQ files as soon as they are available.

### BGI/MGI FASTQ Quirks

BGI read names look different from Illumina:
```
# Illumina:
@A00123:456:HXXXXXXX:1:1101:12345:67890 1:N:0:ATCGATCG

# BGI/DNBSEQ:
@V350012345L1C001R00100000001/1
```

This does **not** affect any pipeline step. BWA, minimap2, DeepVariant, and all other tools only use the sequence and quality lines.

### Entry Point

Path A (FASTQ). You'll need to run the full pipeline from alignment.

---

## Illumina DRAGEN (Clinical/Hospital)

If your WGS was done through a clinical lab or hospital, they likely used Illumina's DRAGEN pipeline for processing.

### ORA Format

Some labs deliver FASTQ files compressed in Illumina's proprietary **ORA format** (~5x smaller than gzipped FASTQ). You need the `orad` decompressor and its ORA reference directory, the `oradata/` folder that comes with `orad` (it holds the human reference; your lab does not supply one). Step 1 decompresses one ORA file per call, so run it once for R1 and once for R2, then give the outputs the names step 1b and step 2 read:

```bash
export GENOME_DIR=/path/to/your/data
export SAMPLE=your_name

# Arguments: <sample> <ora_reference_dir> <ora_file>
./scripts/01-ora-to-fastq.sh $SAMPLE /path/to/oradata /path/to/${SAMPLE}_S1_L001_R1_001.fastq.ora
./scripts/01-ora-to-fastq.sh $SAMPLE /path/to/oradata /path/to/${SAMPLE}_S1_L001_R2_001.fastq.ora

# orad keeps the original file name; steps 1b and 2 read ${SAMPLE}_R1/_R2.fastq.gz
cd ${GENOME_DIR}/${SAMPLE}/fastq
mv ${SAMPLE}_S1_L001_R1_001.fastq.gz ${SAMPLE}_R1.fastq.gz
mv ${SAMPLE}_S1_L001_R2_001.fastq.gz ${SAMPLE}_R2.fastq.gz
```

See [docs/01-ora-to-fastq.md](01-ora-to-fastq.md) for details on obtaining the `orad` binary and for samples split across several lanes.

### DRAGEN VCF Notes

DRAGEN VCFs include non-standard annotations (e.g., `DRAGEN:` prefixed INFO fields). These are ignored by standard tools but may cause warnings. This is harmless.

If your lab provided a DRAGEN-called VCF, you can skip steps 2-3 and go directly to analysis (Path C). However, re-calling variants with DeepVariant (step 3) from the BAM may find additional variants that DRAGEN missed, especially in difficult regions. Step 3 does not replace a vendor VCF in `vcf/`: it stops, and `VCF_OUT_DIR=vcf_deepvariant ./scripts/03-deepvariant.sh $SAMPLE` writes its own beside it.

### Entry Point

- **ORA files:** Path D (decompress first)
- **BAM:** Path B (variant calling + analysis) when it was aligned to the no-ALT analysis set; otherwise back to FASTQ and Path A ([realignment](realignment.md#from-an-existing-bam))
- **VCF:** Path C (analysis only)

---

## CRAM Files

Some providers deliver CRAM instead of BAM (40-60% smaller). Convert to BAM first. If `aligned/` already holds a BAM named `${SAMPLE}_sorted.bam`, move it and its `.bai` to another folder first, because this command writes over it. If the two names are links, delete the links, or the command writes over the files they point to:

```bash
source versions.env   # from the repository root
REF_FASTA=reference/GRCh38_no_alt_analysis_set.fasta   # see 00-reference-setup.md#the-reference-path-on-every-page
docker run --rm \
  -v ${GENOME_DIR}:/genome \
  "${SAMTOOLS_IMAGE}" \
  bash -c "samtools view -b \
    -T '/genome/${REF_FASTA}' \
    -o /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.new.bam \
    /genome/${SAMPLE}/aligned/${SAMPLE}.cram &&
    mv -f /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.new.bam /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam"

# Index the BAM
docker run --rm \
  -v ${GENOME_DIR}:/genome \
  "${SAMTOOLS_IMAGE}" \
  samtools index /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam
```

**Important:** CRAM decoding needs the reference the CRAM was encoded against, sequence for sequence. The pipeline's own reference (the GRCh38 no-ALT analysis set) decodes only a CRAM written against an analysis-set FASTA. It is not the same sequence as every GRCh38 file: NCBI hard-masks the chrY pseudoautosomal regions and duplicate centromere copies on chr5, 14, 19, 21 and 22 to N, and `setup.sh --masked-reference` masks more. A CRAM written against another GRCh38 file (GenBank, Ensembl or UCSC `hg38.fa`) fails its checksum on those chromosomes, because their sequence differs there. Extra ALT, HLA or decoy contigs alone do not: each sequence is checked by its own `M5` digest. The `M5` tags in the CRAM header (`samtools view -H`) show which sequences it was written against. For such a CRAM, decode it with the provider's reference (point `-T` at it) and then realign: the BAM keeps the provider's contig list, which `validate-setup.sh` refuses. After you decode it, do step 2 of [Step by step, one sample](realignment.md#step-by-step-one-sample): it moves the sample folder aside and sets `OLD`. Then [turn the BAM back into FASTQ](realignment.md#from-an-existing-bam); the commands there read the BAM from the folder that `OLD` names.

---

## Long-Read Sequencing

Oxford Nanopore and PacBio HiFi data run on a separate long-read path. The short-read steps (step 2 alignment, step 3 DeepVariant with the WGS model, step 4 Manta) are tuned for 150 bp Illumina reads and give wrong results on long reads, so do not feed long reads into them.

The long-read path has three scripts:
- `scripts/02b-alignment-longread.sh`: minimap2 with the `map-ont` or `map-hifi` preset
- `scripts/03e-clair3.sh`: Clair3 small-variant calling
- `scripts/04c-sniffles2.sh`: Sniffles2 structural-variant calling

Basecalling from raw POD5/FAST5 signal (Dorado) happens before the pipeline. See the **[long-read guide](long-read-guide.md)** for the commands, the input formats each script accepts, and which downstream steps work on the resulting VCF.

---

## Genotyping Arrays (Partial Support)

### 23andMe, AncestryDNA, MyHeritage

These services use genotyping chips that test ~600,000-700,000 specific positions. This is **not whole genome sequencing** -- it covers ~0.02% of your genome.

> **MyHeritage kits from January 2026:** MyHeritage processes every new standard DNA kit with low-coverage whole genome sequencing (about 2x) instead of the array. DNA Health kits stay on the GSA array, and older kits are not reprocessed. The DNA 360° kit is a different test: 30x whole genome sequencing, so the 2x limits below do not apply to it. A WGS kit can download the usual raw data file (CSV/TXT) and a separate CRAM of aligned reads (about 2 GB). The CRAM of a standard kit is not a 30x input: at 2x most positions are covered by zero to a few reads, too few for the pipeline's callers, and it has not been tried with this pipeline. MyHeritage does not say how the raw data file's genotypes are derived from 2x reads; most are likely imputed, not read directly. Treat them as predictions, with at least the limits of the [chip data guide](chip-data-guide.md).

For detailed conversion instructions, which pipeline steps work, imputation guidance, and what to realistically expect from chip data, see the **[chip data guide](chip-data-guide.md)**.

---

## Genome Build: GRCh37 (hg19) vs GRCh38 (hg38)

This pipeline uses **GRCh38 (hg38)** exclusively. If your data is on an older build:

### How to Check Your Build

```bash
# For BAM files -- look at the reference in the header:
samtools view -H your_file.bam | grep "^@SQ" | head -3

# GRCh38 uses "chr" prefix: SN:chr1, SN:chr2, etc.
# GRCh37 may lack "chr" prefix: SN:1, SN:2, etc.
# (Some GRCh37 builds do use chr prefix -- check chromosome lengths to be sure)
# chr1 length: GRCh38 = 248,956,422; GRCh37 = 249,250,621
```

For a VCF with no `##contig` lengths, confirm the build with your provider or obtain a confirmed GRCh38 VCF before running annotation steps. A companion BAM settles the VCF's build only when the VCF was called from it.

### Converting from GRCh37 to GRCh38

**Best approach (recommended):** Extract FASTQ from BAM and re-align to GRCh38. `samtools collate` groups the two reads of each pair, and `samtools fastq` writes them, skipping secondary and supplementary records; reads whose mate is missing go to `/dev/null`, so R1 and R2 stay in step ([Realigning from an existing BAM](realignment.md#from-an-existing-bam) has the details). If `fastq/` already holds `${SAMPLE}_R1.fastq.gz` or `${SAMPLE}_R2.fastq.gz`, move the file to another folder first, or delete it if it is a link, because this command writes over it or over the file it points to:
```bash
source versions.env   # from the repository root
# Extract paired-end FASTQ from BAM
docker run --rm --user "$(id -u):$(id -g)" --cpus 4 --memory 8g \
  -v "${GENOME_DIR}:/genome" \
  "${SAMTOOLS_IMAGE}" \
  bash -c "set -euo pipefail
    samtools collate -u -O -@ 4 /genome/${SAMPLE}/old_hg19.bam /genome/${SAMPLE}/fastq/collate \
    | samtools fastq -n -@ 4 \
        -1 /genome/${SAMPLE}/fastq/${SAMPLE}_R1.fastq.gz \
        -2 /genome/${SAMPLE}/fastq/${SAMPLE}_R2.fastq.gz \
        -0 /dev/null -s /dev/null -"

# Check that no pair was lost: the two numbers must be equal (read pairs in
# the BAM, then reads in R1). A filtered BAM can give a slightly smaller second
# number: a read whose mate is not in the BAM is left out.
docker run --rm --user "$(id -u):$(id -g)" -v "${GENOME_DIR}:/genome" "${SAMTOOLS_IMAGE}" \
  samtools view -c -f 0x40 -F 0x900 /genome/${SAMPLE}/old_hg19.bam
echo $(( $(gzip -dc "${GENOME_DIR}/${SAMPLE}/fastq/${SAMPLE}_R1.fastq.gz" | wc -l) / 4 ))

# Then run the pipeline from step 2 (alignment to GRCh38)
./scripts/02-alignment.sh $SAMPLE
```

**Otherwise:** ask your provider for a GRCh38 VCF. Lifting a GRCh37 VCF over to GRCh38 is not a substitute, and a lifted VCF is incomplete: do not use it for the clinical steps (ClinVar, PharmCAT, CPSR). A vendor VCF lists only the sites where you differ from the GRCh37 reference. Where GRCh38 changed the reference base, you match the old base, so the GRCh37 file has no record there, and nothing can recover your genotype on GRCh38: the lifted file has no record, and the site reads as missing or as the GRCh38 reference. Sites in gaps, segmental duplications and regions that moved between builds are lost or misplaced too. The pipeline's build check cannot catch this, because a lifted file carries GRCh38 `##contig` lengths. If you lift a VCF over anyway, for a look at common variants only, run Picard `LiftoverVcf` with `RECOVER_SWAPPED_REF_ALT=true` (by default a record whose REF changed goes to the reject file), and count and read the records in the `REJECT` file.

---

## Download Checklist

Regardless of vendor, follow this checklist before starting the pipeline:

### 1. Download Everything Available

Even if you only plan to use VCF, download FASTQ and BAM too. Storage is cheap; re-sequencing is not.

| Priority | File | Why |
|---|---|---|
| **Critical** | FASTQ (R1 + R2) | Raw data. Can regenerate everything else. |
| **High** | BAM + BAI | Skip fastp and alignment (saves 4 to 5.7 hours, measured). Needed for SV calling. |
| **Medium** | VCF + TBI | Quick start for annotation steps. |
| **Low** | Lab report PDF | Reference for comparing your pipeline results |
| **Low** | QC metrics | Coverage stats, insert size distribution |

### 2. Verify Download Integrity

Large files can be silently truncated during download:

```bash
source versions.env   # from the repository root
# Check FASTQ integrity
gzip -t ${SAMPLE}_R1.fastq.gz && echo "R1 OK" || echo "R1 CORRUPT"
gzip -t ${SAMPLE}_R2.fastq.gz && echo "R2 OK" || echo "R2 CORRUPT"

# Check BAM integrity
docker run --rm -v ${GENOME_DIR}:/genome "${SAMTOOLS_IMAGE}" \
  samtools quickcheck /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam \
  && echo "BAM OK" || echo "BAM CORRUPT"

# Check VCF integrity. When the vendor gives a checksum, compare it first
# (for example: sha256sum -c the_vendor_file.sha256). Otherwise read the whole
# file: gzip -t inflates every block, a complete bgzipped (BGZF) file ends with
# the 28-byte BGZF end-of-file block, and bcftools view -H parses every record.
# A plain-gzip VCF has no such block and step 41 still reads it, so the block is
# required only of a BGZF file (gzip header 1f8b0804 with the BC extra field).
# (bcftools view -h would read the header only, which a cut download keeps.)
V="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
EOF_OK=yes
case "$(head -c 14 "$V" | od -An -v -tx1 | tr -d ' \n')" in
  1f8b0804????????????????4243)
    [ "$(tail -c 28 "$V" | od -An -v -tx1 | tr -d ' \n')" = 1f8b08040000000000ff0600424302001b0003000000000000000000 ] \
      || EOF_OK=no ;;
esac
gzip -t "$V" && [ "$EOF_OK" = yes ] \
  && docker run --rm -v ${GENOME_DIR}:/genome "${BCFTOOLS_IMAGE}" \
       bcftools view -H /genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz > /dev/null \
  && echo "VCF readable to the end" || echo "VCF CORRUPT"
```

If any file is corrupt, re-download with `wget -c` (supports resume).

### 3. Check Expected File Sizes

If a file is suspiciously small, the download likely failed:

| File | Expected Size (30X WGS) | Suspicious If |
|---|---|---|
| FASTQ (each, gzipped) | 30-45 GB | < 10 GB |
| BAM | 80-120 GB | < 40 GB |
| VCF (bgzipped) | 80-200 MB | < 10 MB |

### 4. Back Up Before Running

The pipeline creates output alongside your input data. Before running anything, copy your raw FASTQ/BAM/VCF to a separate backup location. If something goes wrong, you want to avoid re-downloading from a vendor whose download window may have expired.

---

## File Size Reference

Know what to expect before downloading:

| File Type | Typical Size (30X WGS) | Notes |
|---|---|---|
| FASTQ (gzipped, paired) | 60-90 GB | Two files: R1 + R2 |
| ORA (Illumina compressed) | 15-20 GB | Same data as gzipped FASTQ, ~5x smaller |
| BAM (aligned) | 80-120 GB | Largest single file |
| CRAM (compressed aligned) | 40-60 GB | 40-60% smaller than BAM |
| VCF (variants) | 80-200 MB | Relatively small |
| gVCF (with reference blocks) | 3-10 GB | Much larger than VCF |
