# Step 16: Coverage QC and Sex Chromosome Verification

## What This Does
Ultra-fast whole-genome coverage profiling directly from the BAM index file. Estimates the sex-chromosome copy numbers (CNchrX, CNchrY) and warns when the two together look like a sex-chromosome aneuploidy (XXY, XYY, X0). Produces per-chromosome depth uniformity plots.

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

goleft writes the inferred sex to `indexcov-indexcov.ped`, whose columns are `#family_id sample_id paternal_id maternal_id sex phenotype CNchrX CNchrY ...`. The `sex` column uses PED coding: `1` male, `2` female, anything else unknown. The `phenotype` column is always `-9`. The script finds the columns by header name, prints the raw row, CNchrX, CNchrY and the inferred sex, and then compares it with the sex you declared:

- **Match:** prints `Sex check: OK`.
- **Mismatch:** prints both values and exits non-zero. A mismatch means a sample swap, a wrong declared sex, or a sex-chromosome aneuploidy. Steps that take the declared sex (DeepVariant's chrX and chrY ploidy, step 3; ExpansionHunter, step 9; Delly, step 19) would otherwise use a wrong value without warning.
- `SEX_CHECK=warn ./scripts/16-indexcov.sh your_name female` prints the mismatch and exits 0, for when you know why they differ (for example 47,XXY).

goleft's `sex` column is CNchrX rounded to a whole number. It does not look at CNchrY, so a 47,XYY man (CNchrX about 1, CNchrY about 2) and a 45,X person (CNchrX about 1, CNchrY about 0) both read as male. The script and the Nextflow pipeline therefore also read both copy numbers with the rule of the report's karyotype line: each within 0.3 of a whole number, and the pair one of the aneuploidies in the table below (or 48,XXXX, 48,XXXY, 48,XXYY, 49,XXXXY, 49,XXXXX). When they name one, the step prints a warning with its name and says `Sex check: the chrX-based sex agrees, but the copy numbers read as ...` instead of `Sex check: OK`. The warning does not stop the run, and the steps that take the declared sex still use its usual chrX and chrY ploidy. Depth from the index is a screen, not a karyotype: a clinical test confirms or rules it out.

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
- Should be run as an early QC step after alignment (step 2). It only reads the `.bai` index, not the full BAM.
- Requires the BAM index (`.bai`) to exist alongside the BAM file.
- Works on any number of samples simultaneously — useful for batch QC.
- The HTML report opens in any browser, but it loads Chart.js and jQuery from public CDNs; offline, the page opens without its plots.
- For single-sample runs, the sex chromosome plot is still useful but the population-level clustering view is less informative.
