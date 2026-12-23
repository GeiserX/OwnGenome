# Tool Selection Rationale

This document explains why each default tool was chosen and what alternatives are available. For pipeline steps where only one reasonable tool exists (e.g., PharmCAT for pharmacogenomics, haplogrep3 for mitochondrial haplogroups), there is no entry here -- the choice is self-evident.

For hands-on benchmarking instructions, see [benchmarking.md](benchmarking.md).

---

## 1. Alignment: minimap2 vs BWA-MEM2

| Property | minimap2 | BWA-MEM2 |
|---|---|---|
| **Script** | `scripts/02-alignment.sh` | `scripts/02a-alignment-bwamem2.sh` |
| **Output directory** | `aligned/` | `aligned_bwamem2/` |
| **Docker image** | `MINIMAP2_IMAGE` | set in the script |
| **Speed (30X WGS)** | 3 h 51 min - 5 h 21 min with duplicate marking, measured on 30-40x ([runtime](hardware-requirements.md#runtime-per-step)) | not measured here |
| **Index build time** | 1-3 minutes, measured | not measured here |
| **Index size** | ~7 GB (.mmi) | ~17 GB (five files) |
| **XS tag** | Not produced | Produced |
| **Germline SNP/indel accuracy** | Measured with DeepVariant on HG002 ([accuracy](accuracy.md)) | Not measured here |
| **Somatic calling accuracy** | Slightly lower (no XS tag) | Slightly higher |

### Default: minimap2

minimap2 is the default because:

1. **Speed.** For Illumina reads longer than 100 bp, minimap2's authors measured it at about three times the speed of BWA-MEM ([minimap2 README](https://github.com/lh3/minimap2#readme)), and BWA-MEM2's authors report 1.3-3.1x the speed of BWA-MEM ([BWA-MEM2 README](https://github.com/bwa-mem2/bwa-mem2#readme)). Neither compares minimap2 with BWA-MEM2 directly, and BWA-MEM2 has not been timed here. Speed matters on consumer hardware, where the alignment is the second longest step.
2. **Measured germline accuracy.** minimap2 with DeepVariant reaches the HG002 scores in [accuracy.md](accuracy.md). We have not compared it with BWA-MEM2 and DeepVariant on the same reads. The [UMCCR post](https://umccr.org/blog/bwa-mem-vs-minimap2/) compares BWA-MEM (not BWA-MEM2) with minimap2, mainly for the somatic callers Strelka2, VarDict and Mutect2. On the GIAB NA12878 germline calls it reports only that Strelka2's SNP precision was a bit lower with minimap2. It did not test DeepVariant.
3. **Simpler index.** A single `.mmi` file (~7 GB) vs five BWA-MEM2 index files (about 17 GB total).

### When to use BWA-MEM2 instead

- **Strelka2 compatibility.** Strelka2's SNP calling relies on the XS (suboptimal alignment score) SAM tag to distinguish true variants from alignment artifacts. minimap2 does not produce XS tags. With minimap2 alignments, Strelka2's SNP precision drops measurably while its indel calling is unaffected. If you plan to run Strelka2, align with BWA-MEM2.
- **Somatic calling.** Somatic variant callers (Mutect2, Strelka2 somatic mode) benefit from the XS tag for artifact filtering. If you are doing tumor-normal analysis (not the default pipeline path), use BWA-MEM2.
- **Reproducibility with clinical pipelines.** Most GATK Best Practices workflows and clinical lab pipelines use BWA-MEM2. If you need your BAM to be directly comparable to a clinical lab's output, align with BWA-MEM2.

### Key tradeoffs

The alignment is the second longest step from FASTQ, after DeepVariant. How much time minimap2 saves over BWA-MEM2 has not been measured here; upstream compares each with BWA-MEM only (see Speed above). Its germline accuracy with DeepVariant is measured ([accuracy](accuracy.md)), but not compared with BWA-MEM2 here. The only known functional downside is incompatibility with Strelka2's SNP mode, which is not part of the default pipeline.

**References:**
- [UMCCR: BWA-MEM vs minimap2 for short reads](https://umccr.org/blog/bwa-mem-vs-minimap2/)
- [Li, H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics (2018)](https://doi.org/10.1093/bioinformatics/bty191)

---

## 2. SNP/Indel Calling: DeepVariant vs GATK HaplotypeCaller vs FreeBayes

| Property | DeepVariant | GATK HaplotypeCaller | FreeBayes |
|---|---|---|---|
| **Script** | `scripts/03-deepvariant.sh` | `scripts/03a-gatk-haplotypecaller.sh` | `scripts/03b-freebayes.sh` |
| **Output directory** | `vcf/` | `vcf_gatk/` | `vcf_freebayes/` |
| **Docker image** | `DEEPVARIANT_IMAGE` | `GATK_IMAGE` | set in the script |
| **Algorithm** | Deep learning (CNN) | Local haplotype assembly + PairHMM | Bayesian haplotype-based |
| **SNP F1, HG002** | 0.9956 in GIAB v4.2.1 regions, 0.9896 in Q100 v5.0q regions (1.10, [accuracy](accuracy.md)) | Not measured here | Not measured here |
| **Indel F1, HG002** | 0.9908 in GIAB v4.2.1 regions, 0.9202 in Q100 v5.0q regions (1.10, [accuracy](accuracy.md)) | Not measured here | Not measured here |
| **Runtime (30X)** | 8 h 50 min - 13 h 30 min with 8 shards (1.10, three measured runs) | 8.6 h on 8 threads (4.6.1, one historical run) | 9.3 h single-threaded (1.3.6, one historical run) |
| **GPU support** | `call_variants` only, in DeepVariant's `-gpu` image (`DV_GPU=1`, `--deepvariant_gpu`; opt-in) | No | No |
| **Multi-threading** | Yes (`--num_shards`) | Yes (`--native-pair-hmm-threads`) | No: one thread per process, but parallel by region (`freebayes-parallel`; step 03b scatters by chromosome) |
| **GVCF output** | Yes | Yes (script uses normal VCF; switch to `-ERC GVCF` for cohort workflows) | Yes (`--gvcf`; step 03b writes a plain VCF) |
| **Region restriction** | Yes (`INTERVALS` env var; on Nextflow `--intervals`, or the WES capture BED) | Yes (`INTERVALS` env var) | Yes (`INTERVALS` env var) |
| **Extra reference files** | FASTA + FAI | FASTA + FAI + .dict | FASTA + FAI |

### Strelka2: a fourth small variant caller

Strelka2 (`scripts/03c-strelka2-germline.sh`, output to `vcf_strelka2/`) is a fourth option for SNV and indel calling. Despite sometimes being grouped with SV tools because it ships alongside Manta, Strelka2's germline mode is a **small variant caller** — it calls SNVs and indels up to ~49 bp, not structural variants. See [Kim et al. 2018](https://doi.org/10.1038/s41592-018-0051-x).

Key characteristics:
- **Fast:** 72 min on 30X WGS with 8 threads in one historical run, the fastest of the four callers
- **Good accuracy:** Comparable to GATK for SNPs and indels
- **BWA-MEM2 recommended:** Strelka2's scoring model relies on XS (suboptimal alignment score) tags. minimap2 does not produce these, causing reduced SNP precision. Use BWA-MEM2 alignments for best results.
- **Complements Manta:** In Illumina's intended workflow, Manta detects SVs and Strelka2 detects small variants — they are complementary, not alternatives to each other

### Default: DeepVariant

DeepVariant is the default because:

1. **Measured accuracy.** On HG002 (PCR-free Illumina WGS, GRCh38), DeepVariant 1.10 in this pipeline scored SNV F1 0.9956 and indel F1 0.9908 in GIAB v4.2.1's benchmark regions, and 0.9896 and 0.9202 in the Q100 v5.0q regions, which add harder parts of the genome ([accuracy](accuracy.md)). GATK and FreeBayes have not been scored on this input. No caller wins everywhere: in the precisionFDA Truth Challenge V2 ([Olson et al. 2022](https://doi.org/10.1016/j.xgen.2022.100129), Table 2), the top Illumina entries were DRAGEN (all benchmark regions and difficult-to-map regions) and Seven Bridges (MHC).
2. **Low false positive rate.** Its deep learning model was trained on real sequencing data and recognizes systematic artifacts (strand bias, mapping artifacts) that rule-based callers miss.
3. **No extra reference files.** Only needs the FASTA and FAI -- no sequence dictionary (.dict) required.

The cost is time. With 8 shards DeepVariant 1.10 took 8 h 50 min to 13 h 30 min in three measured 30-40x runs, most of a default run ([runtime](hardware-requirements.md#runtime-per-step)). The GATK and FreeBayes figures in the table come from one historical run on other versions and hardware, so they do not compare directly.

### GATK HaplotypeCaller: when to use it

- **Closer to a clinical lab's calls.** Many clinical genetics labs and CLIA-certified pipelines call with GATK HaplotypeCaller. If you need to compare your calls with a clinical lab report, running GATK alongside DeepVariant helps identify discrepancies. `scripts/03a-gatk-haplotypecaller.sh` is not the full GATK Best Practices germline workflow, though: it calls the duplicate-marked step-02 BAM directly, without base quality score recalibration (BQSR), and writes a plain VCF (`-ERC NONE`). Its calls can differ from a lab's GATK calls for that reason alone.
- **Cohort calling.** GATK's GVCF mode (`-ERC GVCF`) produces per-sample genomic VCFs that can be joint-genotyped across a cohort with `GenomicsDBImport` + `GenotypeGVCFs`. This is GATK's standard workflow for family studies and population-scale projects, but the pipeline does not run it: its family path joint-calls DeepVariant gVCFs with GLnexus (step 38), and GLnexus's DeepVariant presets do not read GATK gVCFs. Step 03a writes a plain VCF (`-ERC NONE`), so change that argument to `-ERC GVCF` before you use it this way outside the pipeline.
- **Balanced performance.** GATK sits between DeepVariant (highest precision) and FreeBayes (highest sensitivity), offering a different precision/recall tradeoff that can complement either tool.

### FreeBayes: when to use it

- **Maximum sensitivity.** FreeBayes calls more variants than either DeepVariant or GATK. Some of these extra calls are real variants in difficult regions that the other callers missed. Many are false positives.
- **Second-opinion caller.** Running FreeBayes as a complement to DeepVariant is useful for research exploration. Use the overlap to flag calls for review, not to confirm them: both tools read the same BAM, so a mapping artefact in a segmental duplication or a paralog is often called by both. Calls the two tools disagree on deserve manual inspection.
- **No GATK dependency.** FreeBayes does not require a sequence dictionary (.dict) file or Java.

### FreeBayes: caveats

- **Single-threaded.** One FreeBayes process uses one thread, so full-genome calling in one process on 30X data takes 8-20+ hours. It runs in parallel by region instead (`freebayes-parallel` upstream): step 03b scatters the genome by chromosome and runs several processes at a time. `SCATTER_JOBS` is the upper limit: step 03b never runs more than half of `THREADS` (at least one), and fewer when the container engine has too little memory for them. `SCATTER=false` runs one process over everything; for a male whole genome that is two in turn, one for the haploid parts of chrX and chrY and one for the rest. Use the `INTERVALS` variable to restrict to a chromosome or region for faster results.
- **Requires post-filtering.** Raw FreeBayes output includes many low-quality calls. Always filter to PASS variants or apply quality thresholds (`QUAL > 20`, `DP > 10`) before downstream analysis.
- **Highest false positive rate.** Among the three callers, FreeBayes has the lowest precision. Its extra sensitivity comes at the cost of more false positives, particularly for indels.

### Key tradeoffs

| Priority | Recommended Caller |
|---|---|
| Highest accuracy (single sample) | DeepVariant |
| Closest to a clinical lab's calls | GATK HaplotypeCaller (without BQSR here, so not identical to a lab's GATK Best Practices calls) |
| Maximum sensitivity (research) | FreeBayes (with quality filtering) |
| Fastest runtime | Strelka2 (72 min on 8 threads in one historical run; align with BWA-MEM2 for it) |
| Cohort / family joint calling | DeepVariant gVCFs + GLnexus (step 38 with `GLNEXUS_PRESET`, or Nextflow `--pedigree` with `--glnexus_preset`; see [family analysis](multi-sample.md#family-analysis-step-38-opt-in)). GATK GVCF joint genotyping is an alternative outside the pipeline |
| Review of discordant calls | DeepVariant, with GATK (or GATK and FreeBayes) to flag the calls they disagree on; agreement is not confirmation |

**References:**
- [PLOS ONE variant caller comparison (2024)](https://doi.org/10.1371/journal.pone.0339891)
- [Poplin et al. A universal SNP and small-indel variant caller using deep neural networks. Nature Biotechnology (2018)](https://doi.org/10.1038/nbt.4235)
- [Van der Auwera & O'Connor. Genomics in the Cloud: Using Docker, GATK, and WDL in Terra. O'Reilly (2020)](https://www.oreilly.com/library/view/genomics-in-the/9781491975183/)

---

## 3. Structural Variant Calling: Manta vs Delly vs CNVpytor

The pipeline runs up to three SV callers and merges their output (step 22). Each uses a different detection strategy.

| Property | Manta | Delly | CNVpytor |
|---|---|---|---|
| **Script** | `scripts/04-manta.sh` | `scripts/19-delly.sh` | `scripts/18-cnvpytor.sh` |
| **Output directory** | `manta/` | `delly/` | `cnvpytor/` |
| **Docker image** | `MANTA_IMAGE` | `DELLY_IMAGE` | `CNVPYTOR_IMAGE` |
| **Signal types** | Paired-end + split-read | Paired-end + split-read + read-depth | Read-depth only |
| **Best for** | DEL, DUP, INV, small indels | INV, BND (translocations) | Large CNVs (spanning many 1,000 bp bins) |
| **Runtime (30-40x, measured)** | 22-41 min on 8 CPUs | 21 min - 3 h 19 min, on about one core | 14-20 min on 4 CPUs |
| **Typical call count** | Not measured | 5,000-15,000 SVs | 500-2,000 CNVs |

### Default: Manta (with optional Delly + CNVpytor for consensus)

Manta is the primary SV caller because:

1. **Speed.** 22-41 minutes, measured, against up to 3 h 19 min for Delly; CNVpytor (14-20 minutes) is quicker but reads depth only ([runtime](hardware-requirements.md#runtime-per-step)).
2. **Balanced accuracy.** Good detection of deletions, duplications, inversions, and insertions with reasonable false positive rates.
3. **Well-maintained.** Illumina's Manta is widely used in clinical SV pipelines.

Manta also writes `candidateSmallIndels.vcf.gz`. It holds unscored, ungenotyped indel candidates (8-49 bp at Manta's default settings), meant as input to a small-variant caller such as Strelka2 (`--indelCandidates`). They are not variant calls, and no step of this pipeline reads them.

### Delly: strengths and role

- **Calls inversions and translocations.** Delly finds inversions (INV), breakend events (BND), deletions and duplications from paired-end and split-read evidence, then adds read depth to each call it found. A default run uses it alongside Manta. TIDDIT and GRIDSS are opt-in (`TIDDIT=true`, `GRIDSS=true`), so a default run has no TIDDIT calls. No benchmark here ranks Delly first for these types.
- **Sensitivity not compared.** Only Manta is scored against a truth set here (HG002, all PASS SVs of at least 50 bp: recall 0.23, [accuracy](accuracy.md)). There is no matching recall for Delly, and a larger call count alone does not show that a caller finds more real events.
- **Higher false positive rate.** More calls can mean more false calls. Step 22 marks the calls that two or more callers agree on, and the reports show that support. Agreement with Manta is not independent proof: both callers read split and paired reads.

### CNVpytor: strengths and role

- **Large CNV specialist.** CNVpytor is the maintained Python successor to CNVnator, using the same read-depth signal approach and making it the best tool for large copy number variants (spanning many of its 1,000 bp bins, so tens of kb and more; a CNV of a few kb is found weakly) including deletions, duplications, and aneuploidies.
- **Complementary signal.** Because it uses a completely different detection method (depth binning) than Manta or Delly (paired-end and split-read), CNVpytor's calls provide independent confirmation.
- **Limited SV types.** Only detects deletions and duplications. Does not call inversions, translocations, or insertions.

### Additional SV caller: TIDDIT

| Tool | Strength | Limitation | Status |
|---|---|---|---|
| **TIDDIT** | Large inversions, translocations; low memory usage | Lower sensitivity for small SVs; needs BWA index for assembly mode | Available (v0.2.0) |

**Note:** Strelka2 was previously listed here but is a **small variant caller** (SNVs + indels up to ~49 bp), not a structural variant caller. It has been reclassified under section 2 (SNP/Indel Calling) as `scripts/03c-strelka2-germline.sh`. See [Kim et al. 2018](https://doi.org/10.1038/s41592-018-0051-x).

### Key tradeoffs

| Priority | Recommended Approach |
|---|---|
| Quick SV scan | Manta only (22-41 min, measured) |
| Balanced analysis | Manta + Delly with consensus merge (the pipeline runs them side by side: up to 3 h 19 min, Delly's time, measured) |
| Fewest missed calls | All three callers, not the consensus merge (which keeps only calls two callers agree on): read AnnotSV (step 5), which takes Manta plus eligible Delly and CNVpytor deletions and duplications, and each caller's own files for calls AnnotSV leaves out, such as Delly inversions, breakends and insertions (side by side, so about the same time as Manta + Delly, measured) |
| Large CNV focus | CNVpytor alone or CNVpytor + Manta |
| Inversions / translocations | Manta + Delly (both call INV and BND; neither alone is ranked best here) |

The consensus merge (step 22) keeps only SVs called by two or more callers, which removes many single-caller artefacts at the cost of losing some real single-caller-only events. It reports caller agreement, not validation. AnnotSV (step 5) annotates the callers' own calls, and the reports join the consensus support onto them; never run AnnotSV on the consensus VCF, whose sample columns are the callers.

---

## 4. When to Run Multiple Callers

### Research and exploration

Run all available callers and compare. This gives you the broadest view of your variant landscape and lets you identify caller-specific artifacts vs real variants. Use the benchmarking workflow described in [benchmarking.md](benchmarking.md) to measure concordance.

**Recommended configuration:**
- Alignment: minimap2 (speed)
- SNP/indel: DeepVariant + GATK HaplotypeCaller + FreeBayes
- SV: Manta + Delly + CNVpytor with consensus merge (step 22)

**Time estimate:** longer than a default run, which took about 20-21 hours from FASTQ on a 16-thread server (measured) and more on 8 CPUs; each extra caller adds its own time ([runtime](hardware-requirements.md#runtime-per-step)).

### High-confidence analysis

Use DeepVariant alone for single-sample accuracy. A second caller finds calls to review; it does not confirm them. Every caller here reads the same BAM from the same aligner, so agreement between them is not independent confirmation: a mapping artefact in a segmental duplication or a paralog is often called by both. Keeping only the calls both make drops every real variant the weaker caller misses, pathogenic indels included. Step 03a also runs GATK without BQSR and without variant filtering.

**Recommended configuration:**
- Alignment: BWA-MEM2 (clinical compatibility, XS tags)
- SNP/indel: DeepVariant, plus GATK HaplotypeCaller to review discordant calls
- SV: Manta + Delly with consensus merge

**Time estimate:** more than a default run, which took about 20-21 hours from FASTQ on a 16-thread server (measured); DeepVariant alone took 8 h 50 min to 13 h 30 min.

### Quick personal analysis

Stick with the defaults. The default tools were chosen for the best single-tool accuracy, and running one caller per step is sufficient for personal exploration.

**Recommended configuration:**
- Alignment: minimap2 (speed)
- SNP/indel: DeepVariant
- SV: Manta

**Time estimate:** about 20-21 hours from FASTQ on a 16-thread server, measured on 30-40x genomes, and more than a day on 8 CPUs (not measured); DeepVariant alone took 8 h 50 min to 13 h 30 min ([runtime](hardware-requirements.md#runtime-per-step)).

### Decision matrix

| Question | Answer | Action |
|---|---|---|
| Do I need to match a clinical lab? | Yes | Use BWA-MEM2 + GATK HC; it still runs without BQSR, so expect some differences |
| Do I want maximum accuracy for a specific variant? | Yes | Run DeepVariant + GATK, keep shared calls |
| Am I exploring broadly and can tolerate false positives? | Yes | Run all three SNP callers |
| Do I plan to use Strelka2? | Yes | Align with BWA-MEM2 (XS tag required) |
| Do I have a GPU? | Yes | An NVIDIA GPU with Docker: `DV_GPU=1` runs DeepVariant's `call_variants` on it ([DeepVariant and a GPU](troubleshooting.md#step-3-deepvariant-and-a-gpu)) |
| Am I analyzing a family/cohort? | Yes | Use GATK HC in GVCF mode for joint genotyping (step 03a writes `-ERC NONE`; switch it to `-ERC GVCF`) |
| Am I only looking at structural variants? | Yes | Manta + Delly + CNVpytor with consensus merge |
| Do I want results as fast as possible? | Yes | minimap2 + DeepVariant + Manta (defaults) |
