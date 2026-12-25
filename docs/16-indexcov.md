# Step 16: Coverage QC and Sex Chromosome Verification

## What This Does
Ultra-fast whole-genome coverage profiling directly from the BAM index file. Infers sex chromosome copy number (CNchrX, CNchrY) and detects sex chromosome aneuploidies (XXY, XYY, X0). Produces per-chromosome depth uniformity plots.

## Why
Coverage QC catches alignment problems, sample swaps, and sequencing artifacts early — before spending hours on variant calling. Comparing the sex inferred from X/Y coverage with the sex you declare is a cheap sample-identity check: a swapped sample usually shows up as a mismatch. It can also reveal sex-chromosome aneuploidies like Klinefelter syndrome (XXY). It cannot tell two samples of the same sex apart; [step 33](33-sample-qc.md) checks the sex again from the reads, compares the samples of a run with each other, and estimates contamination.

## Tool
- **goleft indexcov** (Brent Pedersen)

## Docker Image
- `GOLEFT_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Command
```bash
./scripts/16-indexcov.sh your_name male     # or female; run-all.sh passes the sex you give it
./scripts/16-indexcov.sh your_name          # no declared sex: report only, no check
ALIGN_DIR=aligned_longread ./scripts/16-indexcov.sh your_name male
```

The default alignment directory is `aligned/`. Use `ALIGN_DIR=aligned_longread` for a BAM from [step 2b](long-read-guide.md#step-2-align-reads).

The expanded command uses the same alignment directory. Set `ALIGN_DIR=aligned_longread` before running it on a long-read BAM.
```bash
source versions.env   # from the repository root
ALIGN_DIR=${ALIGN_DIR:-aligned}
docker run --rm \
  --cpus 1 --memory 1g \
  -v ${GENOME_DIR}:/genome \
  "${GOLEFT_IMAGE}" \
  goleft indexcov \
  --directory /genome/${SAMPLE}/indexcov \
  "/genome/${SAMPLE}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
```

### Sex check

goleft writes the copy numbers to `indexcov-indexcov.ped`, whose columns are `#family_id sample_id paternal_id maternal_id sex phenotype CNchrX CNchrY ...`. `og qc infer-sex` finds them by header name and reads the sex from them:

| Inferred sex | CNchrX | CNchrY |
|---|---|---|
| `male` | 1 | 1 or 2, or between 0.3 and 0.7 |
| `female` | 2 | 0 |
| `unknown` | anything else, such as 45,X, 47,XXY or 48,XXYY | |

Each number must lie within 0.3 of the whole number. A chrY between 0.3 and 0.7 beside one chrX is still male: with age, some blood cells of many men lose the Y. A 45,X/46,XY mosaic gives the same numbers and is not excluded. The reports say so in the quality section, and [step 33](33-sample-qc.md) measures the loss. One chrX and about two chrY fit 47,XYY, and only a karyotype can confirm it. That is male too, so the steps that use the sex go on, and the reports say so. A chrY between 1.3 and 1.7 fits neither one copy nor two, and is `unknown`. goleft's own `sex` column is not used: it is CNchrX rounded, so it calls a 45,X sample male and a 47,XXY sample female.

The copy numbers count only for a whole genome with even coverage: at least 100,000 autosome bins of 16 kb with reads, and no more bins off the median depth (`bins.out`) than on it (`bins.in`). A slice, a panel or an exome does not pass, and a very shallow genome may not. Its sex is `unknown` too, and the `assessed` column of `<sample>_sex_check.tsv` says `no`.

Everything after this step reads the same sex: both reports, the live page and its map, the couple screen, the lookup, the repeats on chrX and the OwnHealth export. They keep the two kinds of `unknown` apart:

- **Assessed, and neither sex** (45,X, 47,XXY, a chrX number between 1 and 2): a finding. The reports show it as a mismatch with the declared sex, chrX repeats are not graded unless the named karyotype has as many X chromosomes as step 9 was told, X-linked couple results stay unresolved, and no call is exported as hemizygous. The declared sex or step 33's sex does not replace it.
- **Not assessed:** no information about the sex. The reports say "not checked" with the reason and show no mismatch, and no karyotype is named from these numbers. A heterozygous X call keeps its genotype and its place, because its number of X copies is not known. One exception: a whole genome with no chrY number still gives its chrX copy number to these calls and to the chrX repeats. A chrX number above 1.3 also still stops the hemizygous export. The lookup and the map go on to step 33's or the declared sex.

A `summary.json` from before this field was there still reads as it did. Run `og summary collect` again to give it the new sex.

The script prints the raw row, CNchrX, CNchrY, the inferred sex and the reason, and then compares the sex with the one you declared:

- **Match:** prints `Sex check: OK`.
- **Mismatch:** prints both values and exits non-zero, also when the copy numbers fit neither sex. A mismatch means a sample swap, a wrong declared sex, or a sex-chromosome aneuploidy. Steps that take the declared sex (DeepVariant's chrX and chrY ploidy, step 3; ExpansionHunter, step 9; Delly, step 19) would otherwise use a wrong value without warning.
- **Not a whole genome:** warns that the declared sex is not checked, and goes on.
- `SEX_CHECK=warn ./scripts/16-indexcov.sh your_name female` prints the mismatch and exits 0, for when you know why they differ (for example 47,XXY).

## Output Files
| File | Description |
|---|---|
| `indexcov-indexcov.ped` | PED file with CN values for chrX, chrY, and autosomes |
| `indexcov-indexcov.roc` | ROC-like data for each chromosome |
| `indexcov-indexcov.bed.gz` | Per-16KB-bin normalized depth across all chromosomes |
| `index.html` | Interactive HTML report with all plots |

## Interpretation
### Sex Chromosome Copy Number
| Karyotype | CNchrX | CNchrY | Meaning |
|---|---|---|---|
| 46,XY (male) | ~1.0 | ~1.0 | Normal male |
| 46,XX (female) | ~2.0 | ~0.0 | Normal female |
| 47,XXY (Klinefelter) | ~2.0 | ~1.0 | Male with extra X |
| 47,XYY | ~1.0 | ~2.0 | Male with extra Y |
| 45,X (Turner) | ~1.0 | ~0.0 | Female with single X |

### Coverage Uniformity
- Flat depth across a chromosome = good sequencing
- Dips or spikes = possible CNVs, GC bias, or capture artifacts
- Systematic deviations across all chromosomes = library prep or sequencing problems

## Runtime
1 to 3 seconds per sample, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)).

## Notes
- The sex check runs `og`: install it with `./scripts/setup.sh --og`.
- Should be run as an early QC step after alignment (step 2). It only reads the `.bai` index, not the full BAM.
- Requires the BAM index (`.bai`) to exist alongside the BAM file.
- Works on any number of samples simultaneously — useful for batch QC.
- The HTML report opens in any browser, but it loads Chart.js and jQuery from public CDNs; offline, the page opens without its plots.
- For single-sample runs, the sex chromosome plot is still useful but the population-level clustering view is less informative.
