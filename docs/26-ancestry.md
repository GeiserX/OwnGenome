# Step 26: Ancestry (projection onto a reference panel)

## What This Does

Places your genome among the samples of a reference panel whose populations are known, and names the panel population your genetic ancestry is most similar to. It uses pgsc_calc's ancestry projection: the panel's principal components are computed from the panel's own samples, and your genotypes are projected onto them, so one sample is enough. The same pgsc_calc run gives step 25 its percentiles.

Without the panel the step prints one line and exits 0:

```
Step 26 skipped: no ancestry reference panel at <genome_dir>/reference/pgsc_calc/pgsc_1000G_v1.tar.zst; install it with scripts/setup.sh --ancestry-panel <genome_dir>
```

## Why

1. **PRS interpretation**: a polygenic score (step 25) only means something next to people of similar genetic ancestry. The population found here is the group step 25 compares your score with.
2. **Context for other results**: population frequencies and some risk estimates differ between ancestries.

A principal component analysis of one genome alone cannot work, since the axes come from the variation between many people. Projection onto axes that a reference panel defines is the method that works on one sample.

## Tool

- **pgsc_calc** (`PGSC_CALC_VERSION` in `versions.env`), run by step 25: FRAPOSA's online augmentation, decomposition and Procrustes projection (`--projection_method oadp`), then a random forest on the first principal components to assign the most similar population.
- **Reference panel**: pgsc_calc's 1000 Genomes database `pgsc_1000G_v1` (`PGSC_PANEL` in `versions.env`), 3,202 samples (2,583 founders) of the five 1000 Genomes super-populations (AFR, AMR, EAS, EUR, SAS), published by the PGS Catalog.

## Docker Images

The images of step 25, all pinned in `versions.env`: `PGSC_UTILS_IMAGE`, `PLINK2_IMAGE`, `PGSC_FRAPOSA_IMAGE`, `PGSC_ZSTD_IMAGE`, `PGSC_PYYAML_IMAGE`, `PGSC_REPORT_IMAGE`, with `OG_IMAGE` and `BCFTOOLS_IMAGE`. [Image versions](versions.md) lists the tags.

## Input

- VCF from DeepVariant (step 3), and its gVCF beside it: the panel's SNVs are genotyped from the gVCF, so the sites where you match the reference count in the projection. Without a gVCF only your variant sites are projected: the panel sites where you match the reference are missing, and which ones are missing depends on your genotypes, so the projection is biased, by an amount not measured. `og prs table` then writes `population_low_confidence` `True` and a `variants_only` `True` row to the ancestry table, step 26 prints a warning, and step 11 (ROH) picks no allele-frequency group from it.
- The panel and its site list, installed once (7.4 GB, and about 23 GB of disk while pgsc_calc runs): `./scripts/setup.sh --ancestry-panel <genome_dir>`. It is opt-in for that reason; see the measured numbers in [step 25](25-prs.md#the-reference-panel-on-a-github-hosted-runner).
- Java 17+ and Nextflow, as for step 25.

## Command

```bash
./scripts/setup.sh --ancestry-panel /path/to/genome_dir   # once
./scripts/26-ancestry.sh your_name <male|female>
```

Step 26 reruns step 25, which rewrites the PRS summary the report reads, so give it the same sex as step 25. Without one it takes the sex `run-all.sh` recorded, else the sex the existing PRS summary was made with; with none of these, step 25 leaves out the chrX rows and the sex check. If step 25 fails, the summary it had is kept.

`run-all.sh` runs it inside the pipeline's PRS run (step 25) whenever the panel and a PRS scoring file (`prs_scores/`, step 25) are installed, so a plain run includes it; without a scoring file, PRS is skipped and step 26 is listed as `skipped (needs PRS)`:

```bash
./scripts/run-all.sh your_name <male|female>
```

`ANCESTRY_PANEL=/path/to/panel.tar.zst` points at another pgsc_calc panel (its `_GRCh38_sites.tsv` must be beside it); `ANCESTRY_PANEL=none` skips the step.

## What the Script Does Internally

1. Without the panel: prints the one line above and exits 0.
2. Runs step 25, which uses the panel when it is installed: the score and panel positions are genotyped from the gVCF, and pgsc_calc runs with `--run_ancestry`. pgsc_calc intersects your genotypes with the panel, keeps unrelated panel samples and common, LD-thinned SNVs, computes the panel's principal components, projects you onto them, and assigns the population with a random forest trained on the panel's labels.
3. Prints the population and checks that the ancestry table was written.

In the Nextflow pipeline the same happens inside `prs` when `--ancestry_ref` is set; `ancestry` in `--tools` needs `prs` and `--ancestry_ref`.

## Output

| File | Contents |
|---|---|
| `${SAMPLE}_ancestry.tsv` | `key` and `value` rows: `sample`, `reference_panel`, `population` (the most similar panel population), `population_low_confidence`, `reference_group_size` (the unrelated reference samples of `population`, the people the step 25 percentile ranks the sample among; absent when pgsc_calc's file does not mark them), `probability_<POP>` for each panel population, and `PC1` to `PC10` |

Written to `${GENOME_DIR}/${SAMPLE}/ancestry/`. pgsc_calc's own files, including the principal components of every panel sample, are in `${GENOME_DIR}/${SAMPLE}/prs/pgsc_calc/results/sample/score/` (`sample_popsimilarity.txt.gz`).

## Runtime

The panel's extraction, QC and PCA come on top of step 25's run; see the measured numbers in [step 25](25-prs.md#the-reference-panel-on-a-github-hosted-runner).

## Interpreting Results

- **population** is the reference group whose genetic ancestry is most similar to yours. It is a statement about similarity to the five 1000 Genomes super-populations (AFR, AMR = admixed American, EAS, EUR, SAS), not about identity, nationality or ethnicity. AMR is not a continental group: it is made of admixed Latin American samples (MXL, PUR, CLM, PEL).
- **probability_<POP>** are the random forest's probabilities: how its trees split their vote between the groups, not how close you are to each group. A low top probability (`population_low_confidence` is `True`) means a split vote, usually because you sit between groups; the step 25 percentile is then less reliable. A genome unlike every panel group (from a population the 1000 Genomes Project did not sample) can still get a top probability near 1 and read `False`, so `False` does not show that the panel represents you well, and the percentile can be off with no flag.
- When the two most probable groups each have a probability of 0.2 or more, the random forest split its vote between them. That can mean you lie between the two groups, or that no group of the panel matches you well (a population the panel does not sample, or few variants to place you); it does not say which. pgsc_calc sets `population_low_confidence` only when the top probability is under 0.5, so a sample at 0.55 and 0.45 reads `False` there. In either case step 26's own last lines add "Low-confidence match" with the two most probable groups and their probabilities, under the label. Step 25 then prints a note that names both groups and says each percentile ranks you among `population` only. In `summary.json`, the PRS section's `ancestry` says `mixed` (`True` or `False`) and `second_population` (the most probable group other than `population`), and its `low_confidence` is `True` for such a sample. The reports and the live site then say the match is low-confidence and name both groups, as step 25's note does.
- **PC1 to PC10** are your coordinates on the panel's principal components. They can be plotted against the panel samples in `sample_popsimilarity.txt.gz`.

## Limitations

- Five 1000 Genomes super-populations only. Mixed ancestry is shown as the single most similar group, with its probabilities; this step does not estimate admixture fractions or local ancestry. The probabilities say how the random forest split its vote, not what share of your genome comes from each group.
- The panel has no Middle Eastern, North African, Central Asian, Oceanian or unadmixed Indigenous American reference population. A person from such a group is assigned the closest modelled super-population, which can be far from them; that label says which modelled group is nearest, not that the person belongs to it.
- Fractions, regional groups and a chromosome painting are [step 26b](26b-ancestry-fine.md), against an open panel of 80 populations. It has limits of its own: a regional name is a cluster we name, splits within Iberia are weak for every method, Greek and Southern Italian ancestry overlap, and what it supports well is continental, and in places country-level, similarity.

## Notes

- The panel is one file kept as downloaded; pgsc_calc unpacks the GRCh38 part into its work folder on each run. The site list beside it (`pgsc_1000G_v1_GRCh38_sites.tsv`) is made by `setup.sh` with plink2 from the panel's own genotypes: the biallelic autosomal SNVs with a panel frequency of 5% or more, the threshold pgsc_calc's projection applies (`maf_ref`): 6,966,553 of the 1000 Genomes panel's 61.6 million.
- pgsc_calc's synthetic HAPNEST panel (`GRCh38_HAPNEST_reference`, 268 MB) is what the pull-request tests project onto; `ANCESTRY_PANEL_NAME=GRCh38_HAPNEST_reference ./scripts/setup.sh --ancestry-panel <genome_dir>` installs it, but its populations are simulated and say nothing about you.

## Links

- [pgsc_calc ancestry documentation](https://pgsc-calc.readthedocs.io/en/latest/explanation/geneticancestry.html)
- [1000 Genomes Project](https://www.internationalgenome.org/)
- [FRAPOSA](https://github.com/daviddaiweizhang/fraposa) and the [fork pgsc_calc runs](https://github.com/PGScatalog/fraposa_pgsc)
