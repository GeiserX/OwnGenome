# Common issues and FAQ

## Common Issues

| Problem | Cause | Fix |
|---|---|---|
| Container exits silently with code 137 | SIGKILL, usually a kill for memory | Give Docker more memory, or run fewer or smaller tasks. 137 alone does not prove a kill for memory: [troubleshooting](troubleshooting.md#container-exits-immediately-with-no-output) says how to confirm it. |
| "Permission denied" writing output | The container's user cannot write to the mounted folder | The step scripts run each container as you, and so do Nextflow's `docker` profile tasks. The exceptions run as root: `benchmark-variants.sh` and step 20's shifted-reference pass among the steps (`--root`), `CNVPYTOR` and `MITO_VARIANTS` among the Nextflow tasks. A sample folder written by an older version holds root-owned files: take it back with `sudo chown -R "$(id -u):$(id -g)" "${GENOME_DIR:?Set GENOME_DIR to your data directory}/<sample>"`. See [troubleshooting](troubleshooting.md#permission-denied-writing-to-mounted-volumes). |
| VEP cache download fails/times out | 26 GB download over unreliable connection | Use `wget -c` (supports resume). See [docs/13-vep-annotation.md](13-vep-annotation.md) |
| DeepVariant crashes on Mac | amd64 emulation + memory pressure | `THREADS=2 DV_MEM=12g ./scripts/03-deepvariant.sh <sample> <sex>`, the sex being `male` or `female`. Will be slow. See [troubleshooting](troubleshooting.md#step-3-deepvariant-crashes-on-mac-amd64-emulation). |
| Wrong number of variants (too few) | Genome build mismatch | Ensure your BAM is aligned to GRCh38 (hg38), not hg19/GRCh37. Check the BAM header with the command under this table |
| 0-byte output files | Missing input or wrong path | Check that all input files exist. Run the script with `bash -x` for debug output. |
| "No such image" on `docker pull` | Image name/tag changed | Images and tags live in `versions.env` ([Image versions](versions.md)); pull the latest checkout and run `./scripts/setup.sh --pull-only`. |
| Very slow on macOS | Rosetta 2 emulation overhead | Expected. Consider running on a Linux machine or cloud instance for heavy steps. |

To check the genome build of a BAM, print the chromosome 1 line of its header and read its length, not its name. The reference picks the name: `chr1`, `1` or an accession such as `NC_000001.11`, on either build. `LN:248956422` is GRCh38, and `LN:249250621` is GRCh37 (hg19). Another length, or no line at all (a partial BAM can lack chromosome 1), leaves the build undetermined by this check; see [troubleshooting](troubleshooting.md#wrong-genome-build-hg19-vs-hg38):

```bash
samtools view -H your.bam | grep -E 'SN:(chr1|1|NC_000001\.[0-9]+)([[:space:]]|$)'
```

For detailed solutions, see:
- [docs/chip-data-guide.md](chip-data-guide.md) — using 23andMe/MyHeritage/AncestryDNA data with this pipeline
- [docs/troubleshooting.md](troubleshooting.md) — comprehensive troubleshooting guide organized by symptom
- [docs/lessons-learned.md](lessons-learned.md) — every failure encountered during development
- [docs/glossary.md](glossary.md) — alphabetical glossary of genomics terms

## FAQ

**Q: How much does WGS cost?**
On 27 December 2026, a 30x genome cost from €329.99 to €1,999 at the consumer labs that show a price. The [lab comparison](vendor-guide.md#30x-wgs-lab-comparison) lists each lab. The pipeline itself is free.

**Q: I only have 23andMe/AncestryDNA data. Can I use this?**
Yes, partially. You can convert chip data to VCF and run pharmacogenomics (step 7), PRS (step 25), ClinVar screening (step 6), and ROH analysis (step 11). A rare pathogenic ClinVar hit from chip data is often a false positive: in a UK Biobank comparison, only 4.2% of the pathogenic BRCA1/BRCA2 calls made by the chip were confirmed by sequencing ([Weedon et al., BMJ 2021](https://www.bmj.com/content/372/bmj.n214)). Confirm such a hit with a clinical test before you act on it. A clean ClinVar screen is not a negative result either: sites the chip did not test are not assessed ([limitations](chip-data-guide.md#limitations-to-keep-in-mind)). You cannot run alignment, variant calling, structural variants, repeat expansions, or ancestry analysis. See the **[chip data guide](chip-data-guide.md)** for conversion instructions, which steps work, and what to expect.

**Q: How long does the full pipeline take?**
A default run from FASTQ took about 20-21 hours on a 16-thread server, measured on 30-40x genomes; on 8 CPUs plan for more than a day (not measured). DeepVariant is most of it: 8 h 50 min to 13 h 30 min with 8 shards. The Nextflow pipeline that `run-all.sh` starts runs independent steps in parallel as far as the CPUs and memory allow. Run it again after a failure or an interruption and it reuses every step that finished; the step that was running starts over. [Hardware and storage requirements](hardware-requirements.md#runtime-per-step) has the time of each step, and the [pipeline overview](pipeline-overview.md#what-a-default-run-covers) lists which steps a default run includes and which are opt-in.

**Q: Do I need Java and Nextflow?**
For `run-all.sh`, yes: it starts the Nextflow pipeline, which needs Java 17 or later and Nextflow (CI validates the release `versions.env` pins, `NEXTFLOW_VERSION`); without them it stops and prints the install line. Each step also runs as a script with Docker alone. [Full run](getting-started.md#full-run) has both.

**Q: Can I run this on a Raspberry Pi?**
No. Most bioinformatics Docker images are amd64 only, and a Pi doesn't have enough RAM. Minimum is a desktop/server with 16 GB RAM and an x86_64 CPU.

**Q: My data is aligned to hg19/GRCh37. What do I?**
Extract FASTQ from your BAM (`samtools fastq`) and re-align to GRCh38 using step 2. LiftOver is an alternative but introduces artifacts. Re-alignment is cleaner.

**Q: My BAM is GRCh38, but `validate-setup.sh` says it "was aligned to a different reference". Why?**
The pipeline aligns to the GRCh38 no-ALT analysis set (195 sequences). A BAM aligned to another GRCh38 file, such as one with ALT, HLA or decoy contigs (most vendor BAMs, and this pipeline's own BAMs from before the switch), has a different contig list, and reads at CYP2D6, the MHC and KIR were placed with mapping quality 0 where the reference holds two copies. Realign it: [Realigning after a reference change](realignment.md) has the commands and the checks.

**Q: I found a pathogenic variant. Should I be worried?**
Often not, but it depends on the gene. A handful of pathogenic/likely pathogenic ClinVar hits is typical; this is a rough guide, and the count depends on your ancestry, the ClinVar release and the sequencing. Most are heterozygous (one copy) for recessive conditions. One copy usually means you're a **carrier**, not affected; this screen can miss a second variant, and a carrier result matters for a partner and a pregnancy. Follow up with a clinician or genetic counsellor if, for example: (1) the variant is in a **dominant** gene, (2) you have **two** pathogenic variants for the same recessive condition (on different copies of the gene they are evidence for the condition that needs clinical confirmation; on the same copy the screen can still miss a variant on the other copy; when the phase is not known, ask for help to establish it, since step 31 phases only some close pairs), (3) it is on the **X chromosome** (one copy can cause disease in a man, and some conditions in a woman), (4) it is a **mitochondrial** variant, (5) it is in a cancer predisposition gene (BRCA1/2, MLH1, CHEK2, etc.; MUTYH needs two copies), or (6) you have symptoms or a family history that fit the condition. See [ClinVar results](results/clinvar.md#clinvar-screen-step-6) for details.

**Q: What are VUS? Should I worry about them?**
VUS (Variants of Uncertain Significance) mean there is not enough evidence to classify the variant as pathogenic or benign. Most stay VUS for years; of those later reclassified, most move to benign or likely benign. They are **not actionable** — do not change your medical care based on a VUS. Check back in 1-2 years with an updated ClinVar database.

**Q: How often should I re-run the analysis?**
ClinVar and other databases are updated monthly. Every 6-12 months, refresh ClinVar with `./scripts/setup.sh --refresh clinvar <genome_dir>` and run the same `run-all.sh` command again (or `bin/og recheck --sample your_sample --genome-dir <genome_dir> --rerun`): it reruns the steps of your run that read the ClinVar file and rebuilds the reports, so newly classified variants reach them. If you set `TOOLS`, it must name `clinvar` and every other step you want on the new release, such as `vep` and `clinical_filter`. A step it leaves out does not run again ([When to rerun](delta-report.md#when-to-rerun)). Without `clinvar`, `vep` and `clinical_filter` do not read the new file: `run-all.sh` passes it to them only when `clinvar` runs. `og recheck --rerun` repeats the `TOOLS` of the recorded run. If a step is missing there, run `run-all.sh` yourself with the longer list. Rerunning step 6 alone leaves the reports on the old release. A database refresh reads your existing calls again; it cannot find a variant the caller missed or miscalled. The compute-heavy steps (alignment, variant calling) do not need to be re-run unless you get new sequencing data, the pipeline changes its reference ([realignment](realignment.md)), or a new DeepVariant release or model with accuracy fixes comes out. Step 3 runs the DeepVariant image pinned in your checkout's `versions.env`, so first update the checkout to the newest release ([get the code](getting-started.md#get-the-code)) and check that `DEEPVARIANT_IMAGE` there names the new DeepVariant release. A checkout that still pins the old image calls again with it and gives the old calls, with no error. Then call again from the existing BAM: rerun `run-all.sh` with `INPUT=bam`, and realign only for a reference change. DeepVariant then calls inside the pipeline with the new image, and the ClinVar screen, CPSR and the reports read the VCF and gVCF it writes. With `INPUT=bam` or `INPUT=fastq` the pipeline does not read a VCF from a separate [step 3](03-variant-calling.md) run, so a step 3 call alone leaves those results on the old calls. Do this before you use the new results.

**Q: I ran the pipeline on two people (me and my partner). How do I compare?**
See [docs/multi-sample.md](multi-sample.md) for carrier cross-screening, pharmacogenomics comparison, and family analysis.

**Q: Is this clinically validated?**
No. This is a research/educational pipeline. It uses well-known open-source tools (DeepVariant, VEP, ClinVar, PharmCAT) but has not been through clinical validation. The tools themselves are research-grade and their results should not be treated as clinical diagnoses. Always discuss findings with a healthcare provider.

**Q: What about long-read sequencing (Nanopore, PacBio)?**
Supported since v0.3.0. See the [long-read guide](long-read-guide.md) for ONT and PacBio HiFi workflows using minimap2, Clair3, and Sniffles2. Most downstream VCF-based steps work as-is.

**Q: My vendor's download link expired. Can I still get my data?**
It depends on the vendor. Dante Labs' download links last 7 days, and you can make a new one; still download within 30 days, because earlier customers lost access after that. Sequencing.com archives to cold storage (1-3 day retrieval). DNA Complete requires an active subscription. Novogene/BGI keep data for ~90 days. **Always download your raw data immediately.** See [docs/vendor-guide.md](vendor-guide.md) for vendor-specific details.

