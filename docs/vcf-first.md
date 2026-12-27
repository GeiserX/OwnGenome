# Starting from a Vendor VCF

<!-- Every bash block on this page after the Setup block runs in CI, in order, as pasted
     (tests/e2e/vendor-vcf-intake-5-docs.sh). Keep them runnable; use ```text for anything else. -->

Many providers send a VCF, the file that lists where your DNA differs from the reference genome, and nothing else. You can start the pipeline from that file. This page says what runs without reads, what the pipeline checks before it starts, how to fix the three things vendor files most often get wrong, and how to take your name out of the file before you share any result.

## What runs on a VCF alone

With only `sample`, `vcf` and `vcf_index` in the [samplesheet](nextflow.md#samplesheet-format), these tools run: `pharmcat`, `cpic`, `clinvar`, `vep`, `vcfanno`, `slivar`, `clinical_filter`, `cpsr`, `roh`, `prs`, `ancestry`, `mito_haplogroup` and `html_report`. The blood groups run too when `--tools` names `bloodtype` (it is opt-in), with RhD not determined. Without reads, a site the VCF does not list may be the reference allele or a site the file does not cover, so a blood group system with no record at any of its sites reads "not assessed" ([Step 41](41-bloodtype.md#without-the-bam)).

Everything that reads the aligned reads has nothing to work on, so it does not run: coverage (`mosdepth`, and `multiqc`, which reads it), structural variants and copy-number changes (`manta`, `delly`, `cnvpytor`, `duphold`, `annotsv`, `survivor_merge`), HLA typing, repeat expansions, relative telomere content, mitochondrial heteroplasmy and the read-depth CYP2D6 calls (`cyrius`, `pypgx`). If your provider can send the BAM or FASTQ, get it. The [Vendor Compatibility Guide](vendor-guide.md) says what each provider delivers.

The calls at the HLA genes, CYP2D6, KIR and other regions that GRCh38 also holds as ALT contigs depend on how the provider aligned the reads. On a reference with ALT contigs, an aligner that does not handle them gives most reads there mapping quality 0, and the caller ignores them ([measured loss](realignment.md#how-much-depth-alt-contigs-cost)). The pipeline cannot tell from a VCF which alignment was used, so no finding at those loci can mean the sites were not tested. Ask the provider whether its alignment was ALT-aware, or get the reads.

## What the pipeline checks first

Before any analysis, `VCF_PRECHECK` reads each VCF once. It stops the run, naming the sample and the fix, when:

- **the file holds more than one sample.** One samplesheet row is one person, and a joint-called family VCF has a genotype column per person, so the steps would mix them. The message gives the sample count, the first five names and the command that keeps one person's column: `bcftools view -s <name> -a -c 1 -Oz -o <name>.vcf.gz <file>`, then `bcftools index -t <name>.vcf.gz`. If `<file>` itself is named `<name>.vcf.gz`, give the output another name, because the command would write over the file it reads. `-c 1` keeps only the sites where that person carries an ALT allele, which suits a joint-called file. A file that lists every site for every sample, such as a chip or array export, holds 0/0 calls that PRS, fine-scale ancestry and blood groups read: split it with `-s <name>` alone, which the message also prints, so they stay. Give each person their own row.
- **contig aliases collide.** Nextflow normalizes primary aliases, including `1`, `X` and `MT`. A file with two names for the same chromosome, such as `chr1` and `1`, stops at precheck.
- **records sit on PLINK's numeric contigs.** PLINK, and tools that convert AncestryDNA files, write chrX, chrY, the X pseudoautosomal region and chrM as `23`, `24`, `25` (or `XY`) and `26`. No step reads those names, so every X, Y and mitochondrial call would be lost. A file with records on `23` to `26`, `chr23` to `chr26` or `XY` stops at precheck. Rename them with `bcftools annotate --rename-chrs` (`23` to `chrX`, `24` to `chrY`, `26` to `chrM`). Merge `25`/`XY` into `chrX` by hand, after checking that its positions are GRCh38 chrX positions. PLINK 1.9 with `--output-chr 0M` writes chr1 to chr9 as `01` to `09` and chrX, chrY and chrM as `0X`, `0Y` and `0M`, while chr10 to chr22 keep their numbers. A file with records on those codes stops at precheck too. Otherwise chr10 to chr22 would pass while chr1 to chr9, X, Y and chrM were left out. Export it again with `plink --output-chr chrM`, or rename `01` to `09` to `chr1` to `chr9`, `0X` to `chrX`, `0Y` to `chrY` and `0M` to `chrM`.
- **the file is a gVCF and `pharmcat` is selected.** PharmCAT refuses a gVCF. A gVCF also lists the stretches where you match the reference ("reference blocks": ALT `<*>`, `<NON_REF>` or `.` with `INFO/END`, or ALT `<*>` or `<NON_REF>` with `FORMAT/LEN`). PharmCAT also refuses any file whose name contains `.g.vcf` or `.genomic.vcf`, even a plain one, so the check stops on the name too. Step 3 below removes the blocks.
- **the `##contig` lengths are not GRCh38's.** A `##contig` line for chr1 to chr22, chrX or chrY (or 1 to 22, X, Y) gives a length GRCh38 does not have, for example `chr1 length 249250621 (GRCh38: 248956422)`: that file is GRCh37 (hg19), and every position would be read on the wrong build. Renaming the contigs does not fix it. Get a GRCh38 VCF from your provider, or start from the FASTQ: [Genome Build](vendor-guide.md#genome-build-grch37-hg19-vs-grch38-hg38). A VCF lifted over from GRCh37 passes this check, because it carries GRCh38 lengths, but it is incomplete (sites where the reference base changed between builds are lost): do not use it for the clinical steps.

- **the REF bases are not the reference's.** The header only says which build the file claims. So the check also compares the REF bases of its records with the reference, as `validate-setup.sh` does: the first 1000 that can tell the builds apart, and one from each 100 kb window every 5 Mb. Records that lie where GRCh37 and GRCh38 have the same positions are left out. More than 5% different stops the run, with the count and the rate: the file is on another build. When the header gives GRCh38's lengths, it takes at least three such records. The same fix applies.
- **the file holds no sample.** A sites-only VCF has no genotype column, so no step can say what the person carries.
- **GT appears after another FORMAT key.** A record with `DP:GT:GQ` could make a reader take depth as the genotype. The check exits 2 and names the first offending `CHROM:POS` and its FORMAT field. Ask the provider for a corrected VCF, or move GT and its sample value to the front together, on every affected record. Then compress the corrected text with `bcftools view -Oz -o corrected.vcf.gz corrected.vcf` and index it with `bcftools index -t corrected.vcf.gz`. `bcftools norm` alone leaves the order unchanged. Records without GT are allowed by this ordering check.
- **no record has FILTER=PASS.** See [FILTER=PASS required](nextflow.md#filterpass-required).
- **the declared sex disagrees with the VCF.** When the row gives a `sex`, the check counts the PASS (or `.`) SNV calls that carry an ALT allele on chrX outside the pseudoautosomal regions (GRCh38 chrX:2,781,480-155,701,382). One X gives almost no heterozygous call there, and two X give about half or more, as in PLINK `--check-sex` and peddy. Below 15% heterozygous reads male, above 35% female, and between the two nothing is decided. A disagreement stops the run, with both sexes, the counts and the chrY call count in the message, because the declared sex picks the sex-specific PRS percentiles and the chrX and chrY ploidy of the consumer export. Correct the `sex` column, or rerun with `--sex_check warn` to log the disagreement in the `VCF_PRECHECK` task log and go on with the declared sex. For a row with a BAM, INDEXCOV checks the sex too.

What the check cannot catch:

- **The build, when the REF bases cannot be compared.** Fewer than 20 records that can tell the builds apart prove no build. They still stop the run when more than 5% of them differ from the reference, and at least three when the header gives GRCh38's lengths. Otherwise, or when `bcftools norm` fails, the run goes on and warns that nothing proves the build, with the count. Check the build yourself then: [Genome Build](vendor-guide.md#genome-build-grch37-hg19-vs-grch38-hg38).
- **The sex of a sparse VCF.** Fewer than 100 such chrX calls, as in some chip VCFs, is too few to read the sex, and the task log of `VCF_PRECHECK` says "sex not checked". A row with no `sex` is not checked either.
- **Unplaced scaffolds.** Records on contigs outside the 25 main ones (`GL000195.1`, `KI270706.1`), other than PLINK's numeric codes above, keep their names after the rename. The ClinVar screen leaves out records on contigs that ClinVar or the reference lacks and says how many. Nothing else reads them.

### Names that belong to OwnGenome

OwnGenome's steps write INFO keys and header lines that start with `PGP_`, and later steps trust them. A VCF you supply can already carry such names, for example when it is one of OwnGenome's own result files. They are left out where the file enters, so they never read as results of this run: every INFO key that starts with `PGP_`, its `##INFO` line, and every `##PGP_` header line. One line stays: `##PGP_SOURCE=genotyping_array`, which marks a file from a genotyping array. Your file does not change; the steps read a private copy.

| Who reads your VCF | How |
|---|---|
| Nextflow, every module | `VCF_PRECHECK` leaves the names out first |
| Steps 06, 07, 12, 13, 14, 17, 25, 26b, 32, 38, 40 to 44, 48 and the genome lookup | each leaves the names out before it reads the file |
| Steps 11, 33, 37 and 51 | use no INFO key |
| Step 27 | compares the file's date only |
| `benchmark-variants.sh` and the genome viewer | compare or show the calls; no step reads their output |

A companion gVCF keeps its INFO, because no step takes a `PGP_` key from it. `tests/test_own_info_entry.sh` fails when a step reads a sample's VCF in another way.

`run-all.sh` starts this pipeline, so it runs the check too. The chr-named variant-only file below works for standalone scripts that accept a VCF alone. Steps 40, 42, 43 and 44 require a [validated companion gVCF](nextflow.md#contig-names-and-gvcf-input).

## Setup

Every command below runs in the folder that holds your VCF, writes its new files there, and runs bcftools from the image the pipeline pins. Set these four lines first:

```bash
# Setup: change these four lines to your own paths.
OWNGENOME=/path/to/OwnGenome                 # this repository
REF=/path/to/GRCh38_no_alt_analysis_set.fasta   # with its .fai beside it
VCF=/path/to/your_vendor_file.vcf.gz         # with its .tbi beside it
LABEL=sample1                                # a neutral name for the samplesheet and the outputs
```

Choose a `LABEL` that no file name in that folder starts with, in capitals or small letters. The commands below write `$LABEL.vcf.gz`, `$LABEL.chr.vcf.gz`, `$LABEL.variants.vcf.gz` and `$LABEL.g.vcf.gz` there, and a VCF or gVCF of yours with one of these names would be written over while it is read. The files of an earlier run of this page with the same `LABEL` can stay, but never set `VCF` or `GVCF` to one of them: step 4 would write over the file it reads.

The commands also write `chr_map.txt`, `header.txt`, `names.txt`, `gvcf-header.txt` and `samplesheet.csv` in that folder, and replace a file that has one of these names. Move your own file with such a name to another folder first.

```bash
cd "$(dirname "$VCF")"
source "$OWNGENOME/versions.env"
bcftools() { docker run --rm -i -u "$(id -u):$(id -g)" -v "$PWD:$PWD" -w "$PWD" "$BCFTOOLS_IMAGE" bcftools "$@"; }
IN=$(basename "$VCF")
```

Each step reads `IN` and points it at the file it wrote, so skip a step your file does not need and the next one still works.

## 1. Look at the file

```bash
bcftools index -s "$IN" | cut -f1 | paste -sd' ' -
bcftools query -f '%ALT\n' "$IN" | grep -cE '^(<\*>|<NON_REF>|\.)$' || true
bcftools view --no-version -h "$IN" | grep -vE '^(##(fileformat|FILTER|INFO|FORMAT|ALT|contig)=|#CHROM)' || true
```

The first line lists the contigs that hold records. Nextflow accepts `chr1 chr2 ...` and normalizes primary aliases such as `1 2 ...` in an indexed working copy. If both names for a chromosome appear, precheck stops. The second counts reference-only records, and anything above 0 means a gVCF that needs step 3. The third prints the header lines step 4 removes. Those often hold your name, your sample id, a file name or the provider's command lines.

## 2. Rename contigs manually (optional)

For a separate tool that needs canonical names, you can make your own copy. Check that the proposed map will leave a single name per chromosome.

```bash
for c in $(seq 1 22) X Y; do echo "$c chr$c"; done > chr_map.txt
echo "MT chrM" >> chr_map.txt
bcftools annotate --rename-chrs chr_map.txt -Oz -o "$LABEL.chr.vcf.gz" "$IN"
bcftools index -f -t "$LABEL.chr.vcf.gz"
IN="$LABEL.chr.vcf.gz"
```

The map covers the 25 primary chromosomes. Scaffolds keep their Ensembl names, which no GRCh38 reference here has. The ClinVar screen leaves them out, and nothing else reads them, so dropping them is fine too.

## 3. Remove the reference blocks (gVCF only)

If your provider sent a VCF and a gVCF from the same call run, skip this step and keep both files: [A VCF and its gVCF from the same call run](#a-vcf-and-its-gvcf-from-the-same-call-run) gives them to the pipeline as a pair, which checks them and reads the reference blocks for PharmCAT. Use this step only when the gVCF is the only file you have.

```bash
bcftools view --no-version "$IN" \
  | awk -F'\t' '/^##INFO=<ID=END,/ {e=1} /^##FORMAT=<ID=LEN,/ {l=1} /^#/ {print; next}
      !((e && $8 ~ /(^|;)END=[0-9]+(;|$)/ && ($5=="<*>" || $5=="<NON_REF>" || $5==".")) ||
        (l && NF>=9 && $9 ~ /(^|:)LEN(:|$)/ && ($5=="<*>" || $5=="<NON_REF>")))' \
  | bcftools view --trim-unseen-allele -Oz -o "$LABEL.variants.vcf.gz"
bcftools index -f -t "$LABEL.variants.vcf.gz"
IN="$LABEL.variants.vcf.gz"
```

The `awk` pass drops the reference blocks by the same rule the precheck uses: records whose only ALT is `<*>`, `<NON_REF>` or `.` with `INFO/END`, or whose only ALT is `<*>` or `<NON_REF>` with `FORMAT/LEN`. A variant record that also carries `END` or `LEN`, such as a called `<DEL>`, stays. `--trim-unseen-allele` removes the `<*>` or `<NON_REF>` allele that gVCF callers add to every variant record. The new name has no `.g.vcf` in it, so PharmCAT accepts it.

This is a workaround, and it costs PharmCAT calls. Without the blocks, PharmCAT cannot tell "you match the reference here" from "this position was not covered", so a variants-only VCF leaves about half of its genes Unknown. Keep the original gVCF. A gVCF is the better PharmCAT input. Step 7 run as a script expands the blocks of the gVCF that step 3 writes from FASTQ. The Nextflow pipeline expands a vendor gVCF given in the `gvcf` column beside its VCF, with a call-pair record, as [the paired route](#a-vcf-and-its-gvcf-from-the-same-call-run) does.

## 4. Take your name out of the file

```bash
bcftools view --no-version -h "$IN" | grep -E '^(##(fileformat|FILTER|INFO|FORMAT|ALT|contig)=|#CHROM)' > header.txt
echo "$LABEL" > names.txt
bcftools reheader -h header.txt -s names.txt -o "$LABEL.vcf.gz" "$IN"
bcftools index -f -t "$LABEL.vcf.gz"
```

This keeps only the header lines the tools need and renames the sample column to `LABEL`. It lists what to keep rather than what to delete, because providers name their command lines differently (`##bcftoolsCommand`, `##commandline`, `##cmdline`, `##GATKCommandLine`). `bcftools annotate -x` cannot remove these lines. Run it before the pipeline, so no output repeats the old name. [Before you share outputs](nextflow.md#before-you-share-outputs) lists what else in the outputs can identify you.

## 5. Run the pipeline

```bash
printf 'sample,vcf,vcf_index\n%s,%s,%s\n' "$LABEL" "$PWD/$LABEL.vcf.gz" "$PWD/$LABEL.vcf.gz.tbi" > samplesheet.csv
nextflow run "$OWNGENOME/main.nf" -profile docker --input samplesheet.csv --reference "$REF" \
    --tools pharmcat,cpic,roh,mito_haplogroup,html_report --outdir results
```

`results/sample1/sample1_report.html` (with your `LABEL`) shows PharmCAT, the CPIC lookup, runs of homozygosity and the mitochondrial haplogroup. Add `clinvar` with `--clinvar` and `--clinvar_index` pointing at `clinvar_pathogenic_chr.vcf.gz` from [Step 0](00-reference-setup.md) for the ClinVar screen; the other tools and their databases are in [Nextflow Execution](nextflow.md).

## A VCF and its gVCF from the same call run

<!-- tests/test_vcf_pair_doc_claims.sh runs this section's text blocks, in order, on a small pair. -->

The pipeline checks a VCF and gVCF pair before it reads the gVCF. Both files must name the same sample, and the call-pair record must hold the SHA-256 digest of each file and each index as they are when the pipeline runs ([Samplesheet Format](nextflow.md#samplesheet-format)). So change both files the same way, and write the record last.

1. Do steps 1 and 4 above on the VCF. Skip step 3: the gVCF keeps the reference blocks. Skip step 2, or run it on the gVCF too; the pipeline renames the primary aliases of both files itself.
2. Take your name out of the gVCF the same way, so both sample columns read `LABEL`. The gVCF sits in the same folder as the VCF, with its `.tbi` beside it:

    ```text
    GVCF=/path/to/your_vendor_file.g.vcf.gz
    G=$(basename "$GVCF")
    bcftools view --no-version -h "$G" | grep -E '^(##(fileformat|FILTER|INFO|FORMAT|ALT|contig)=|#CHROM)' > gvcf-header.txt
    bcftools reheader -h gvcf-header.txt -s names.txt -o "$LABEL.g.vcf.gz" "$G"
    bcftools index -f -t "$LABEL.g.vcf.gz"
    ```

3. Check the pair and write its record from the four final files. Put in the caller, the run identifier and the evidence from your provider's records: sample names and file dates do not prove that two files came from one call run. If you change a file or an index after this, write the record again. The validator runs in its own shell, so the block exports the Setup block's `bcftools` function and the `BCFTOOLS_IMAGE` it uses.

    ```text
    export BCFTOOLS_IMAGE
    export -f bcftools
    bash "$OWNGENOME/scripts/lib/input-validation.sh" bind-pair "$REF.fai" DeepVariant RUN_ID \
      'Provider manifest RUN_ID lists both outputs from the same GRCh38 calling job' \
      "$LABEL.vcf.gz" "$LABEL.vcf.gz.tbi" "$LABEL.g.vcf.gz" "$LABEL.g.vcf.gz.tbi" > "$LABEL.g.vcf.gz.pair.tsv"
    ```

4. Write the samplesheet with the gVCF columns, then run the `nextflow run` command of step 5:

    ```text
    printf 'sample,vcf,vcf_index,gvcf,gvcf_index,gvcf_provenance\n%s,%s,%s,%s,%s,%s\n' "$LABEL" \
      "$PWD/$LABEL.vcf.gz" "$PWD/$LABEL.vcf.gz.tbi" "$PWD/$LABEL.g.vcf.gz" "$PWD/$LABEL.g.vcf.gz.tbi" \
      "$PWD/$LABEL.g.vcf.gz.pair.tsv" > samplesheet.csv
    ```

The variants-only route of steps 3 to 5 still works when the gVCF is the only file you have.
