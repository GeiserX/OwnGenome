# Using This Pipeline with Genotyping Array Data (23andMe, MyHeritage, AncestryDNA)

If you have raw data from a consumer genotyping service instead of whole genome sequencing, you can still run a meaningful subset of this pipeline. This guide explains what works, what doesn't, and how to get the most out of ~600K SNPs.

## What Genotyping Arrays Are (and Are Not)

| | WGS (30X) | Genotyping Array |
|---|---|---|
| **Positions tested** | ~3 billion (entire genome) | ~600,000-700,000 (preselected SNPs) |
| **Coverage** | 100% of sequenceable genome | ~0.02% |
| **Can detect** | SNPs, indels, SVs, CNVs, repeats, mito | Common SNPs reliably and a few selected indels; some rare clinical probes, whose calls are often wrong |
| **Cannot detect** | — | Rare variants reliably (most are not tested, and a rare call is often a false positive), most indels, SVs, STR expansions, CNVs. A chip tests a few indels, written as I/D calls, but `chip-to-vcf.sh` cannot convert them ([indel probes](#indel-probes-are-not-assessed)) |
| **Raw data format** | FASTQ (reads) or BAM (aligned reads) | Text file of genotypes (no reads) |
| **Typical file size** | 60-120 GB | 10-30 MB |
| **Cost** | $200-1,000 | $79-229 |

**Bottom line:** Arrays test positions that were preselected because they are common in human populations and useful for ancestry or trait prediction. They miss the rare variants that are most likely to be clinically significant. Common variants carry most of a polygenic risk score. Pharmacogenomics gets only the drug-response positions your chip version tests: rare no-function alleles and CYP2D6 copy-number changes are often missed.

---

## Step 1: Download Your Raw Data

### 23andMe
1. Go to **Settings > 23andMe Data** (or the "Your DNA" section)
2. Click **Download Raw Data**
3. You get a `.txt` file (tab-separated, ~25 MB zipped)

### MyHeritage
1. Go to **DNA > Manage DNA Kits**
2. Click **Download Raw DNA data**
3. You get a `.csv` file (~15 MB zipped)
4. Standard MyHeritage DNA kits processed from January 2026 are low-coverage (about 2x) whole genome sequencing, not an array. Their raw data file's genotypes are likely mostly imputed, and the separate CRAM is not a 30x input. DNA Health kits stay on the array, and the DNA 360° kit is 30x sequencing, so neither is a 2x kit: see the [vendor guide](vendor-guide.md#23andme-ancestrydna-myheritage)

### AncestryDNA
1. Go to **Settings > DNA Membership Details**
2. Click **Download DNA Data**
3. You get a `.txt` file (tab-separated, ~15 MB zipped). Its layout differs from 23andMe's: a column header row, **five** columns (`rsid chromosome position allele1 allele2`) and chromosome **numbers** for the sex chromosomes and the mitochondrion (23 = X, 24 = Y, 25 = the X pseudoautosomal regions, 26 = MT). A no-call is `0`.

> **Important:** Current downloads from all three services use **GRCh37 (hg19)** coordinates. This pipeline requires **GRCh38**. The conversion steps below handle this.
>
> `chip-to-vcf.sh` does not take the build from the vendor's name. It checks it twice and stops, with nothing written, when a file is not on GRCh37:
>
> - **The header.** A comment line that names another build (`build 36`, `build 38`, `NCBI36`, `GRCh38`, `hg18`, `hg38`) stops the conversion before it starts. An old 23andMe download says `build 36`. A line that also names build 37, such as `lifted from GRCh38 to GRCh37`, does not stop it; the data check below still runs.
> - **The data.** On GRCh37 almost every heterozygous call carries the reference base at its position. Positions from another build land on unrelated bases, so about half of their heterozygous calls carry neither allele of the reference. When more than 10% of at least 200 heterozygous calls miss the reference base, the conversion stops, whatever the header says.
> - **A small file.** With fewer than 200 heterozygous calls the homozygous calls decide. At chip sites most people carry the reference allele, so on GRCh37 most homozygous calls are the reference base; on another build about one in four is. When at least half of at least 200 homozygous calls are the reference base, the positions fit GRCh37. Under a third stops the conversion, whatever the header says. Otherwise the data cannot settle the build: the conversion goes on only when the header names build 37, or when you set `CHIP_BUILD=GRCh37` because you know the positions are on GRCh37. The log then says the build was not checked.
>
> OwnGenome does not convert a file from another build to GRCh37. For an old 23andMe file on build 36 (NCBI36, hg18), the simplest route is to download your raw data again: current 23andMe downloads are on GRCh37. If you cannot download it again, the file has to be lifted from build 36 to GRCh37 with another tool before `chip-to-vcf.sh` reads it. UCSC publishes a build 36 to GRCh37 chain, [`hg18ToHg19.over.chain.gz`](https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/), under the same terms as the GRCh37 to GRCh38 chain below. This guide gives no command for that step, because OwnGenome has no tested one. A raw file is not a VCF: its positions have to go to an interval format and back, and a site that the chain moves to the other strand needs its alleles complemented. After a liftover, the data check above still runs as a build-level check and stops files whose positions are on the wrong build, though it does not validate every individual lifted position.

---

## Step 2: Convert Raw Data to GRCh38 VCF

### Why This Is Non-Trivial

Consumer chip raw data files contain genotype calls (e.g., "AG" at a position) but do **not** tell you which allele is the reference allele on the human genome. To create a valid VCF, every position needs its REF allele looked up from a reference FASTA. Without this step, homozygous ALT calls get written as REF/REF and heterozygous calls can have ref/alt swapped — silently corrupting all downstream analysis.

The conversion requires two stages:
1. **Import + fix ref/alt** in a single step using `bcftools convert --tsv2vcf` with a GRCh37 reference FASTA
2. **Liftover** coordinates from GRCh37 to GRCh38

> **Why not plink?** An earlier version of this guide used plink 1.9 (`--23file`) + plink2 (`--ref-from-fa`). That pipeline silently corrupts homozygous ALT genotypes in single-sample data. The cause is the import, not the format: `--23file` sees only one allele at a homozygous site, so it writes the second allele as missing, and `--ref-from-fa` does not fill in a missing allele. A homozygous ALT call `AA` where the reference base is T came out as `REF=A ALT=. GT=0/0`. A PLINK set that declares both alleles is fixed correctly by `--ref-from-fa`. `bcftools convert --tsv2vcf` reads the reference FASTA itself, needs no second allele and handles every SNP genotype class correctly. It does not read I/D indel calls ([below](#indel-probes-are-not-assessed)).

### Prerequisites

UCSC allows free non-commercial use of its hg19ToHg38 chain by independent researchers and nonprofit organisations. Other uses require a commercial licence. See the [UCSC chain download terms](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/).

One-time downloads (~3.5 GB total, plus the GRCh38 reference from [step 00](00-reference-setup.md)):

```bash
source versions.env   # from the repository root
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
mkdir -p "${GENOME_DIR}/liftover" "${GENOME_DIR}/reference_hg19"

# GRCh37 reference FASTA (needed for ref/alt resolution, ~3 GB)
wget -q -O "${GENOME_DIR}/reference_hg19/human_g1k_v37.fasta.gz" \
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/human_g1k_v37.fasta.gz"
gunzip "${GENOME_DIR}/reference_hg19/human_g1k_v37.fasta.gz"

# Index the reference
docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${SAMTOOLS_IMAGE}" \
  samtools faidx /genome/reference_hg19/human_g1k_v37.fasta

# GRCh37-to-GRCh38 liftover chain file (~220 KB)
wget -q -O "${GENOME_DIR}/liftover/hg19ToHg38.over.chain.gz" \
  "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
```

> **GRCh38 reference required:** The liftover step (stage 3) needs the pipeline's reference, `GRCh38_no_alt_analysis_set.fasta` in `${GENOME_DIR}/reference/`, and its sequence dictionary `GRCh38_no_alt_analysis_set.dict`, which Picard LiftoverVcf reads. `setup.sh` creates both; `chip-to-vcf.sh` checks for them before it converts anything. If you haven't set up the pipeline's reference data yet, follow [step 00 — reference setup](00-reference-setup.md) first.

### Conversion Workflow

All three vendor formats need to be converted to a tab-separated file with columns: `rsID  chromosome  position  genotype`, sorted by chromosome and position. 23andMe files are already in this layout; MyHeritage (CSV) and AncestryDNA (two allele columns, numeric chromosome codes) need a pre-step. Then `bcftools convert --tsv2vcf` creates a proper VCF by looking up each position's reference allele from the FASTA.

A ready-to-use script is provided at `scripts/chip-to-vcf.sh`. It detects the format (or takes it as its second argument: `23andme`, `ancestrydna` or `myheritage`), runs the pre-step and writes the TSV to `raw/${SAMPLE}_tsv2vcf.tsv`, so your raw file is never changed:

```bash
export GENOME_DIR=/path/to/your/data
./scripts/chip-to-vcf.sh your_name            # auto-detect
./scripts/chip-to-vcf.sh your_name ancestrydna
./scripts/chip-to-vcf.sh your_name auto male  # read as XY: one copy of X outside the PARs
```

You can also run the steps manually:

```bash
source versions.env   # from the repository root
REF_FASTA=reference/GRCh38_no_alt_analysis_set.fasta   # see 00-reference-setup.md#the-reference-path-on-every-page
SAMPLE=your_name
GENOME_DIR=/path/to/your/data
mkdir -p "${GENOME_DIR}/${SAMPLE}/vcf"

RAW="${GENOME_DIR}/${SAMPLE}/raw"
TSV="${RAW}/${SAMPLE}_tsv2vcf.tsv"

# --- Pre-step: one TSV of rsid, chromosome, position, genotype ---
# 23andMe: drop the comment header. Its MT positions are on hg19's chrM, not
# the rCRS: chip-to-vcf.sh moves them through the chain's chrM block; here,
# simply drop them (the awk filter below).
grep -v '^#' "${RAW}/${SAMPLE}_raw.txt" | awk -F'\t' '$2 != "MT"' > "$TSV"

# MyHeritage instead: quoted CSV fields, its own header and often Windows
# (CRLF) line endings; drop the carriage returns first.
tr -d '\r' < "${RAW}/MyHeritage_raw_dna_data.csv" | sed 's/"//g' | \
  awk -F',' -v OFS='\t' '/^#/ || NF == 0 || tolower($1) == "rsid" {next} {print $1, $2, $3, $4}' \
  > "$TSV"

# AncestryDNA instead: skip the header row, join the two allele columns,
# map 23 and 25 to X, 24 to Y, 26 to MT, and a no-call (0) to "--".
# A row without five columns or with an empty allele stops here with its line
# number (a cut file); fix or re-download the file before you go on.
tr -d '\r' < "${RAW}/${SAMPLE}_raw.txt" | awk -F'\t' -v OFS='\t' '/^#/ || NF == 0 || tolower($1) == "rsid" {next}
  NF != 5 || $4 == "" || $5 == "" {printf "ERROR: line %d: want five columns with both alleles: %s\n", NR, $0 > "/dev/stderr"; exit 1}
  {c = $2; if (c == "23" || c == "25") c = "X"; else if (c == "24") c = "Y"; else if (c == "26") c = "MT"
   a = $4; b = $5; if (a == "0" || b == "0") {a = "-"; b = "-"}; print $1, c, $3, a b}' \
  > "$TSV" || { echo "Stopped: fix the AncestryDNA file first."; rm -f "$TSV"; }

# All formats: sort by chromosome, then position. bcftools writes rows in
# input order, and the index needs each chromosome in one block (AncestryDNA
# lists its X pseudoautosomal rows after Y).
LC_ALL=C sort -t "$(printf '\t')" -k2,2 -k3,3n "$TSV" -o "$TSV"

# Autosomes only. bcftools convert --tsv2vcf writes two letters as a two-copy
# GT, which is wrong for MT, Y and a male's X outside the PARs, and it does
# not join a locus given on both X and Y. chip-to-vcf.sh applies those copy
# number and PAR rules: run it for X, Y and MT.
awk -F'\t' '$2 ~ /^([1-9]|1[0-9]|2[0-2])$/' "$TSV" > "${TSV}.autosomes" && mv "${TSV}.autosomes" "$TSV"

# --- Stage 1: Import genotypes + fix ref/alt (single step) ---
#
# bcftools convert --tsv2vcf reads the TSV and looks up the REF allele
# from the FASTA at each position. This correctly handles:
#   - Homozygous reference (e.g., AA where REF=A → GT 0/0)
#   - Heterozygous (e.g., AG where REF=A → GT 0/1)
#   - Homozygous ALT (e.g., AA where REF=T → GT 1/1)
# The -c flag maps columns: ID=rsid, CHROM=chromosome, POS=position, AA=genotype

docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${BCFTOOLS_IMAGE}" \
  bcftools convert --tsv2vcf "/genome/${SAMPLE}/raw/${SAMPLE}_tsv2vcf.tsv" \
    -f /genome/reference_hg19/human_g1k_v37.fasta \
    -s "${SAMPLE}" \
    -c ID,CHROM,POS,AA \
    -Oz -o "/genome/${SAMPLE}/raw/${SAMPLE}_hg19.vcf.gz"

# Add "chr" prefix (required by the liftover chain file)
# Build chr-prefix rename map (MT -> chrM to match GRCh38)
{
  seq 1 22 | awk '{print $1" chr"$1}'
  echo "X chrX"
  echo "Y chrY"
  echo "MT chrM"
} > "${GENOME_DIR}/reference_hg19/chr_rename.txt"

docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${BCFTOOLS_IMAGE}" \
  bcftools annotate \
    --rename-chrs /genome/reference_hg19/chr_rename.txt \
    "/genome/${SAMPLE}/raw/${SAMPLE}_hg19.vcf.gz" \
    -Oz -o "/genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz"

docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${BCFTOOLS_IMAGE}" \
  bcftools index -t "/genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz"

# --- Stage 2: Liftover to GRCh38, chrM kept in place ---
#
# GRCh37's MT and GRCh38's chrM are the same sequence (the rCRS), so chrM is
# not lifted: the UCSC chain maps hg19's chrM (the Yoruba sequence, two bases
# longer) and would move rCRS positions, m.1555 to 1553. Split it off, give it
# GRCh38's contig lines and merge it back after the liftover.

docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${BCFTOOLS_IMAGE}" \
  sh -c "bcftools view -t ^chrM /genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz -Oz -o /genome/${SAMPLE}/raw/${SAMPLE}_hg19_nuclear.vcf.gz &&
    bcftools view -t chrM /genome/${SAMPLE}/raw/${SAMPLE}_hg19_chr.vcf.gz -Oz -o /genome/${SAMPLE}/raw/${SAMPLE}_chrM_unlifted.vcf.gz &&
    bcftools reheader --fai /genome/${REF_FASTA}.fai -o /genome/${SAMPLE}/raw/${SAMPLE}_chrM.vcf.gz /genome/${SAMPLE}/raw/${SAMPLE}_chrM_unlifted.vcf.gz"

docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${PICARD_IMAGE}" \
  java -jar /usr/picard/picard.jar LiftoverVcf \
    I="/genome/${SAMPLE}/raw/${SAMPLE}_hg19_nuclear.vcf.gz" \
    O="/genome/${SAMPLE}/raw/${SAMPLE}_lifted.vcf.gz" \
    CHAIN=/genome/liftover/hg19ToHg38.over.chain.gz \
    R="/genome/${REF_FASTA}" \
    REJECT="/genome/${SAMPLE}/raw/${SAMPLE}_liftover_rejected.vcf.gz" \
    WARN_ON_MISSING_CONTIG=true \
    RECOVER_SWAPPED_REF_ALT=true

# The lifted records and chrM in one file, in the GRCh38 contig order
docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${BCFTOOLS_IMAGE}" \
  bash -eo pipefail -c "bcftools concat /genome/${SAMPLE}/raw/${SAMPLE}_lifted.vcf.gz /genome/${SAMPLE}/raw/${SAMPLE}_chrM.vcf.gz -Ou |
    bcftools annotate -x FILTER --header-line '##source=OwnGenome-chip-to-vcf' -Ou - |
    bcftools sort -Oz -o /genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz -"

# Index the final VCF
docker run --rm --user root \
  -v "${GENOME_DIR}:/genome" \
  "${BCFTOOLS_IMAGE}" \
  bcftools index -t -f "/genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"

echo "Done. VCF at: ${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
```

**Expected output:** A bgzipped, tabix-indexed VCF on GRCh38 coordinates with ~600,000 SNPs. Some variants (~0.3%) are rejected during liftover. Some of them sit where GRCh38 has another reference base than GRCh37; how many depends on the chip and the reference pair.

At those sites Picard rejects a record as a reference mismatch unless `RECOVER_SWAPPED_REF_ALT=true`. With it, a biallelic SNP whose ALT is the GRCh38 base is kept with REF and ALT swapped and its genotype recoded. Picard recovers biallelic SNPs only. A reference call of the GRCh37 base (homozygous, or haploid on X or Y) has no ALT to swap: on GRCh38 it is non-reference. `chip-to-vcf.sh` lifts each such record a second time with every other base as ALT; the copy whose ALT is the GRCh38 base lifts and is kept as 1/1, or 1 for a haploid call. The manual commands above leave these records in the reject file. A no-call at such a site has no genotype to keep and stays out. Every other reference mismatch stays rejected too, such as a multiallelic record (even when its call carries the GRCh38 base) or a call with no allele equal to the GRCh38 base. The script's summary counts each kind.

The VCF identifies the converter in its header and leaves both nuclear and mitochondrial probes unfiltered (FILTER `.`). The ClinVar screen can check both sets of probes. Confirm array findings with clinical testing before using them to make health decisions.

Some chips test one base with two or more probes (the 23andMe v5 list has about 2,400 such positions). `chip-to-vcf.sh` writes one record per position. When the called probes agree, the record has their genotype and their IDs joined with `;`. When they disagree, for example one says the reference base and the other an ALT, the record has no genotype: one of the probes failed, and the ALT call alone would look surer than it is. The log counts both kinds.

> **X/Y/MT chromosomes:** `chip-to-vcf.sh` converts all chromosomes; the manual steps above keep the autosomes only. MT is renamed to chrM to match GRCh38 convention and keeps its positions: GRCh37's MT and GRCh38's chrM are both the rCRS, so it is not lifted (the hg19 chain maps hg19's own chrM, the Yoruba sequence, and would move m.1555 to 1553). MyHeritage and AncestryDNA MT positions are read as rCRS positions, as the GRCh37 build they name. 23andMe numbers its MT sites on hg19's chrM instead (its v5 site list puts m.3243 at 3244), so for a 23andMe file `chip-to-vcf.sh` first moves each MT position to the rCRS through the chrM block of `hg19ToHg38.over.chain.gz`, and drops a site that falls in one of that chain's gaps, printing how many it moved and dropped. The 23andMe-layout file of [step 40](40-export-consumer.md) writes rCRS MT positions, unlike 23andMe: `chip-to-vcf.sh` knows it by its first line (`# This data file was generated by OwnGenome`) and keeps those positions. Chip arrays cover very few mtDNA positions, so for mitochondrial haplogroup estimation, dedicated tools like [HaploGrep](https://haplogrep.i-med.ac.at/) that accept raw 23andMe files directly will give better results.

> **23andMe / AncestryDNA:** Place your file at `${GENOME_DIR}/${SAMPLE}/raw/${SAMPLE}_raw.txt`. Both are tab-separated but not in the same layout: AncestryDNA needs its own pre-step above (two allele columns, numeric chromosome codes), which `chip-to-vcf.sh` runs for you. AncestryDNA (and MyHeritage) write two allele letters on X, Y and MT even where there is one copy; 23andMe writes one letter there for a male. Two letters are not two copies, so `chip-to-vcf.sh` writes two equal letters on Y and MT as one copy, and two different letters there as a no-call. X outside the pseudoautosomal regions (PARs) is one copy in an XY sample, but the file does not say the sex: give it as the third argument (`male` or `female`). The script reads the sex as a ploidy assumption, `male` as XY and `female` as XX. Sex alone does not establish the chromosomes: a female can be 46,XY ([Rocha et al. 2011](https://pubmed.ncbi.nlm.nih.gov/21982289/) found 10 of 29 females with complete gonadal dysgenesis to be 46,XY), and the sex given or the sample can be wrong. With `male`, X outside the PARs is read like Y; without a sex, X calls outside the PARs stay as the file gives them and the log says so (X PAR rows are still joined with their Y rows and checked). With `female`, a call on Y outside the PARs conflicts with the XX assumption: it is written as a no-call, not assessed, and the log warns. To keep those Y calls, run the script again without the sex argument: Y outside the PARs is then written as one-copy calls, and X as the file gives it. The PARs are two copies in typical XX and XY samples. GRCh37 holds their sequence on both X and Y, so a row on a Y PAR is read at its X position. When the file also has that X row, the locus is written once: with the call when the other row is a no-call, and as a no-call when the two calls differ. A PAR row with one letter cannot say which two bases are there, so it is a no-call (not assessed).

#### Indel probes are not assessed

23andMe and AncestryDNA test some short insertions and deletions and write the call as I and D letters (`II`, `DI`, `DD`), not as bases. Some of them are clinically important, such as the BRCA1 and BRCA2 founder deletions and CFTR p.Phe508del. The letters do not say which bases were inserted or deleted, or whether I or D is the reference state of that probe, so `chip-to-vcf.sh` cannot put them in the VCF. It writes every I/D row to `raw/${SAMPLE}_unsupported_indels.tsv` with the vendor's own rsid, chromosome, position and call (an MT probe keeps the vendor's position), prints a warning with their count, and the summary says how many were not assessed. No later step sees these calls: a clean ClinVar screen of the chip VCF says nothing about them. Read them in the vendor's own report, or confirm with a clinical test.

### Optional: Imputation

Imputation predicts untyped genotypes from a population reference panel, so far more sites than your 600K chip variants come back. This significantly improves PRS variant matching. The panel sizes differ: HRC r1.1 has about 39 million sites, TOPMed r2 about 300 million. How many sites a job returns, and how many are left after the R2 filter, depends on the panel version, the chromosomes, the job options and the filter. Most TOPMed sites are rare, and one array imputes them poorly.

1. Prepare per-chromosome VCFs from the hg19 data
2. Upload to the [TOPMed Imputation Server](https://imputation.biodatacatalyst.nhlbi.nih.gov/) — accepts single-sample submissions and outputs GRCh38 natively. This sends your genotypes off your machine: read the server's data policy first (see [step 14](14-imputation-prep.md#your-data-leaves-the-machine-here))
3. Download the imputed VCF, filter to R2 > 0.3, and use it as the input of [step 25](25-prs.md) (PRS) only. Do not use it for the ClinVar screen or other clinical steps: R2 is an estimate of how well a marker imputes across the whole batch, not the chance that your own predicted genotype is right, and it can overstate accuracy for ancestries the reference panel covers poorly. An imputed rare allele needs clinical confirmation before it guides anything (Limitation 4 below). Keep running PharmCAT (step 7) on the chip VCF: imputed genotypes at drug-response positions are predictions, and PharmCAT reads them as if they were measured

> **Note on Michigan Imputation Server:** MIS may require multiple samples per job (see [step 14 docs](14-imputation-prep.md)). TOPMed is generally more accessible for single-sample chip data. Check each server's current policies before uploading.

---

## Which Pipeline Steps Work with Chip Data

### Works Well

| Step | Name | Why It Works | Notes |
|---|---|---|---|
| **11** | ROH analysis | Runs of homozygosity from SNP genotypes | Works, but requires the `-G30` flag (chip VCFs lack PL tags). The report lists autosomal runs of 5 Mb or more outside the centromere and heterochromatin bands; shorter runs are only in `vcf/${SAMPLE}_roh.txt` (bash) or `roh/${SAMPLE}_roh.txt` (Nextflow). |

### Works with Limitations

| Step | Name | Limitation |
|---|---|---|
| **6** | ClinVar screen | Only sites on the chip can match, and a rare pathogenic match can be a chip error. In Weedon et al., sequencing confirmed only 16% of chip heterozygous calls of very rare variants (frequency below 0.001%), and 20 of 21 people with consumer chip data had at least one false-positive rare pathogenic variant. Array matches need clinical confirmation and stay outside the confident ClinVar and ACMG counts. Live Review shows up to 50 ClinVar hits. See `clinvar/${SAMPLE}_clinvar_hits.tsv` for the full list. |
| **7** | PharmCAT | Star alleles only from the drug-response positions your chip tested. It calls many genes (CYP2B6, CYP4F2, DPYD, NUDT15, TPMT, SLCO1B1, UGT1A1) but **misses key genes** like CYP2C19 and VKORC1 on some chip versions. Expect 888+ missing PGx positions. A gene whose tested positions match the reference can come out normal (\*1/\*1) while an untested allele is present (limitation 3 below). CYP2D6 cannot be called: it needs copy-number evidence from reads. In the Nextflow pipeline a `chip-to-vcf.sh` VCF reaches PharmCAT only with `--allow_unfiltered true`. Always compare with WGS results if available. |
| **13** | VEP annotation | Runs, but annotating 600K variants is much less useful than annotating 5M. The rare, potentially significant variants are the ones arrays miss. |
| **17** | CPSR | Runs, but cancer predisposition screening on chip data has very low sensitivity. Most pathogenic variants in cancer genes are rare and not on the chip. A negative CPSR result from chip data does NOT rule out cancer predisposition. |
| **25** | PRS | pgsc_calc gives a score a sum only when at least 75% of its variants are in your genotypes. A chip holds about 12% of the variants of the large scores (millions of variants), so those get no sum; the small ones (a few hundred variants or fewer, such as PGS000004, PGS000334 and PGS000055) can pass. Imputation (step 14) first gives the large scores a chance. A chip VCF already has your reference calls, so no gVCF is needed. |
| **26** | Ancestry | Works with the panel installed (`setup.sh --ancestry-panel`): a chip types common SNPs, reference calls included, which is what the projection onto the 1000 Genomes panel uses. Step 26 runs inside step 25's pgsc_calc run, so it also needs a PRS scoring file, and it gives a result only when at least one score passes the 75% match minimum. When every score falls under it, the run writes no ancestry table. Only five continental groups; for anything finer use the provider's own ancestry tools. A third-party service such as [DNA Painter](https://dnapainter.com/) means sending your genotypes out of your machine; read its terms first. |
| **27** | CPIC lookup | Drug-gene recommendations, only as good as step 7. A gene called with unread defining positions gets `[incomplete: positions not read: ...]` after its phenotype. A non-normal call keeps its non-normal status and its drug list. Any other call, such as a normal-looking \*1/\*1, gets the status `incomplete` and no drug guidance. Confirm any result in a clinical lab before it changes a prescription. |

### Does Not Work

| Step | Name | Why |
|---|---|---|
| **2** | Alignment | No reads to align |
| **3** | DeepVariant | No BAM file |
| **4, 18, 19** | SV callers (Manta, CNVpytor, Delly) | Need read-level evidence |
| **5, 15** | SV annotation (AnnotSV, duphold) | No SV calls to annotate |
| **8** | HLA typing (T1K) | Needs reads spanning HLA region |
| **9** | ExpansionHunter | Needs reads spanning repeat regions |
| **10** | TelomereHunter | Needs telomeric reads |
| **12** | Mito haplogroup | Chip arrays cover very few mtDNA positions. For mt haplogroup from chip data, use [HaploGrep](https://haplogrep.i-med.ac.at/) directly with your raw file — it accepts raw 23andMe/AncestryDNA format. |
| **16** | Coverage QC (indexcov) | No BAM to assess coverage |
| **20** | Mito variant calling (Mutect2) | Needs BAM |
| **21** | CYP2D6 (Cyrius) | Needs BAM |
| **22** | SV consensus merge | No SV calls |
| **23** | Clinical filter | Requires VEP-annotated VCF with gnomAD. As a bash step it reads only FILTER `PASS` records, and a chip VCF has none, so it finds nothing; under Nextflow it runs, see below. It sees only the chip's sites, so it misses most rare variants. |

**Under Nextflow** (`run-all.sh` or `nextflow run`) the step numbers above are not the whole story. The precheck sees the `##source=OwnGenome-chip-to-vcf` line and sends the VCF to array review. The ClinVar screen runs on the original calls. Clinical filter and slivar, when selected (`run-all.sh` selects them when the VEP cache is there), run on a working copy in which FILTER `.` counts as PASS. PharmCAT and the CPIC lookup do **not** run unless you add `--allow_unfiltered true`, and the log says so. That opt-in accepts drug-response calls from an array that misses defining positions in some genes (step 7's row), so confirm any result in a clinical lab before it changes a prescription ([FILTER=PASS required](nextflow.md#filterpass-required)).

---

## What You Can Realistically Learn

### From chip data alone (no imputation)

| Analysis | Usefulness | Confidence |
|---|---|---|
| **Pharmacogenomics** | Moderate (screening) | Calls many genes, but misses some critical ones (e.g., CYP2C19, VKORC1) depending on chip version and cannot call CYP2D6. A gene can come out normal while an untested allele is present (e.g., CYP3A5). Confirm in a clinical lab before any prescribing decision. |
| **Carrier screening** | Low | Only finds carriers for variants on the chip, and a rare carrier call can be a chip error: confirm it in a clinical lab |
| **Cancer predisposition** | Very low | Most pathogenic variants are rare and NOT on the chip |
| **Polygenic risk scores** | Low-Moderate | Matches a small share of large scoring files. Raw scores differ substantially from WGS and are not comparable without a matched reference cohort. |
| **Ancestry** | Limited | Step 26 works with the ancestry panel installed and at least one PRS score that passes the match minimum (see the table above). It places you among five continental groups only. For regional ancestry locally, opt-in [step 26b](26b-ancestry-fine.md) runs on a chip VCF with enough reference calls and its own installed panel, without needing a passing PRS score; otherwise use your provider's tools, and for the mt haplogroup use HaploGrep. |

### From chip data + imputation

| Analysis | Usefulness | Confidence |
|---|---|---|
| **PRS** | High | Comparable to WGS for well-imputed regions |
| **ClinVar screening** | Not recommended | Imputed rare variants are predictions that impute poorly, and an R2 score cannot confirm one person's genotype (limitation 4 below): confirm any hit in a clinical lab |
| **PharmCAT** | Not improved | Run it on the chip VCF, not the imputed one. Imputed genotypes at drug-response positions are predictions, and PharmCAT reads them as if they were measured. |

### What you cannot learn regardless of imputation

- Structural variants (deletions, duplications, inversions)
- Repeat expansions (Huntington's, Fragile X, ALS)
- Novel rare variants not in the imputation reference panel
- Telomere length
- Mitochondrial heteroplasmy levels

---

## Recommended Workflow for Chip Data

```
Download raw data from 23andMe / MyHeritage / AncestryDNA
         |
         v
Convert to GRCh38 VCF (bcftools + liftover, see above)
         |
         +---> Step 7:  PharmCAT -----> Step 27: CPIC drug-gene report
         |
         +---> Step 25: PRS (polygenic risk scores)
         |
         +---> Step 6:  ClinVar screen (limited; confirm any rare hit)
         |
         +---> Step 11: ROH analysis
         |
    (optional)
         |
         v
Impute via TOPMed server
         |
         +---> Re-run step 25 with imputed VCF (better PRS)
```

**Minimum useful run** (takes ~15 minutes): Steps 7 + 27 (pharmacogenomics + drug recommendations). Read it as a screen: it covers only the positions on your chip, and a result needs clinical confirmation before it changes a prescription. In the Nextflow pipeline, add `--allow_unfiltered true` so PharmCAT reads the chip VCF.

---

## Limitations to Keep in Mind

A rare pathogenic allele reported by a chip needs confirmation in a clinical laboratory before it guides care. Weedon and colleagues found a 4.2% positive predictive value for pathogenic BRCA1/BRCA2 chip calls in their UK Biobank comparison. [Weedon et al., BMJ 2021](https://www.bmj.com/content/372/bmj.n214)

The converter writes `##source=OwnGenome-chip-to-vcf`. For older conversions, the pipeline recognizes the converter command header when the file retains it. A VCF with no source tag and no genotype quality or read depth is also shown for confirmation. The original calls remain in the ClinVar hits VCF and TSV. Refresh reports made with earlier versions to see the updated evidence labels.

1. **A clean ClinVar screen does NOT mean you have no pathogenic variants.** The chip only tests ~600K positions out of 3 billion. The vast majority of known pathogenic variants are rare and not on the chip.

2. **PRS from chip data is reasonable but less precise** than PRS from WGS. The scoring files may reference variants that aren't on your chip and can't be imputed.

3. **PharmCAT coverage depends on chip version.** With MyHeritage GSA chip data, PharmCAT called CYP2B6, CYP4F2, DPYD, NUDT15, TPMT, and UGT1A1 — but **failed to call CYP2C19** (25 missing positions) and **VKORC1** (1 missing position), and can **miscall CYP3A5** as the reference diplotype (4 of its defining positions are missing from the chip). 23andMe v5 may cover more PGx positions. PharmCAT does not stop when positions are missing: it calls each gene from the positions it has. An allele defined only at a missing position cannot be called, so a gene can come out as a normal call such as \*1/\*1 when it is not. Step 27 adds `[incomplete: positions not read: ...]` to the phenotype of a gene called with unread defining positions. A non-normal call keeps its non-normal status and its drug list, though its true result can differ. Any other call, such as a normal-looking \*1/\*1, gets the status `incomplete` and no drug guidance. Step 7's `${SAMPLE}.missing_pgx_var.vcf` lists the positions it could not read. The bash step writes it to `${GENOME_DIR}/${SAMPLE}/vcf/`. The Nextflow pipeline does not publish it: the `PHARMCAT_PREPROCESS` task leaves it in its work directory (`<sample>/nextflow/work` with `run-all.sh`), so find it with `find <work directory> -name '<sample>.missing_pgx_var.vcf'` before you delete that directory. The published PharmCAT HTML report also lists the missing positions. CYP2D6 cannot be called from a chip at all.

4. **Imputed genotypes are predictions, not observations.** Imputation accuracy varies by ancestry and local linkage disequilibrium. Common variants (MAF > 5%) impute well. Rare variants (MAF < 1%) impute poorly and should not be used for clinical decisions.

5. **If you find something concerning, get a clinical confirmatory test.** Chip data is a screening tool. Any significant finding must be confirmed by a clinically accredited laboratory (CLIA/CAP or ISO 15189), usually targeted sequencing of that variant, ordered through a doctor or genetic counsellor. Consumer WGS run through this pipeline is a research result and does not confirm or rule out a chip finding.

---

## Cost Comparison: Getting More from Your Data

These options are for broader personal exploration, not clinical confirmation: none of them confirms a chip finding (see limitation 5 above).

| Approach | Cost | Variants | Best For |
|---|---|---|---|
| Chip alone | $0 (already have data) | ~600K | PharmCAT, basic PRS |
| Chip + imputation | $0 (free servers) | Millions imputed (depends on panel and R2 filter) | Better PRS |
| Budget WGS (Novogene) | $200-400 | ~5M (observed) | Full pipeline |
| Standard WGS (Nebula, Dante) | $300-600 | ~5M (observed) | Full pipeline + data retention |

If you are serious about genomic analysis, WGS is worth the investment. But if you already have chip data and want to start exploring, the pharmacogenomics and PRS steps deliver real value today.
