# Ancestry engine benchmark

Step 26b uses OwnGenome's two-level painter in place of the academic-only RFMix. We tune the painter on one set of simulated genomes and judge it once on a second set that no tuning step saw. On the judge seeds, og scored higher than RFMix in base-pair accuracy in every admixed scenario. The scores were 0.9811 against 0.9743 in S1, 0.9119 against 0.8858 in S2, 0.7320 against 0.6221 in S3, and 0.8204 against 0.7030 in S4. RFMix scored slightly higher on unadmixed genomes (S0, 0.9983 against 0.9978). For the three benchmark chromosomes, og painted a genome in 4 to 9 seconds with about 100 MiB. RFMix took 6 to 8 minutes and 1.2 to 1.3 GB. On a public whole genome, the painting took 43 to 66 seconds on a host under other load and peaked at 658 to 662 MiB.

## How we tune and judge

The benchmark builds 10 genomes per scenario. Genome n of scenario Sk uses seed 100k + n.

- The tuning seeds are genomes 1 to 10 (seeds 1 to 10, 101 to 110, and so on). We make every choice of the painter on these: its model, its evidence weight, its map floor, and the gate's floors.
- The judge seeds are genomes 11 to 20. We paint them once, with the painter fixed, and report what they score. A judge result does not change the painter or the floors.
- Each floor is og's score on the tuning seeds minus three standard errors of the 10-genome pool, rounded down. A bootstrap over the genomes gives the error. The margin is at least 0.01. S0 accuracy must also be at least 0.98.
- The judge run must pass the same floors. If it does not, the drop is reported, and the painter goes back to tuning with new judge seeds.
- RFMix paints the same phased genomes of both seed sets, with the same references.

`BENCH_FIRST=11` selects the judge seeds. `BENCH_GENOMES` sets the count, which is 10 by default.

## Results on the judge seeds

Both painters used the same phased inputs and the same 816 public references after hold-out, from a panel capped at 200 people per continental group. Each row pools 10 simulated genomes across chromosomes 9, 15, and 21.

| Scenario | og accuracy | RFMix accuracy | og dosage R² | RFMix dosage R² | og seconds | RFMix seconds | og peak MiB | RFMix peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| S0 | 0.9978 | 0.9983 | 0.9986 | 0.9989 | 4 | 491 | 98 | 1245 |
| S1 | 0.9811 | 0.9743 | 0.9851 | 0.9799 | 4 | 490 | 97 | 1274 |
| S2 | 0.9119 | 0.8858 | 0.9143 | 0.8917 | 4 | 491 | 98 | 1263 |
| S3 | 0.7320 | 0.6221 | 0.7645 | 0.6596 | 8 | 439 | 100 | 1223 |
| S4 | 0.8204 | 0.7030 | 0.8315 | 0.7141 | 8 | 438 | 98 | 1242 |

| Scenario | Haplotype accuracy (og / RFMix) | Stretches per genome (truth / og / RFMix) | Missed breakpoints (og / RFMix / true) | False breakpoints (og / RFMix) | Fitted T (og) | Fraction mean absolute error (og / ADMIXTURE) |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 0.9989 / 0.9991 | 6 / 6 / 6 | 0 / 0 / 0 | 8 / 4 | 10.1 | 0.002 / 0.002 |
| S1 | 0.8973 / 0.9053 | 21 / 41 / 28 | 25 / 56 / 151 | 185 / 72 | 14.9 | 0.020 / 0.020 |
| S2 | 0.7744 / 0.7821 | 56 / 75 / 52 | 123 / 191 / 509 | 271 / 107 | 17.7 | 0.030 / 0.030 |
| S3 | 0.7771 / 0.7322 | 78 / 53 / 22 | 455 / 621 / 722 | 241 / 77 | 15.6 | 0.021 / 0.021 |
| S4 | 0.7701 / 0.7318 | 187 / 121 / 55 | 644 / 1211 / 1811 | 200 / 73 | 32.8 | 0.018 / 0.018 |

The judge run passed every floor. Between the two seed sets, og's accuracy differed by 0.0000 in S0, 0.018 in S1, 0.007 in S2, 0.020 in S3 and 0.029 in S4. The columns are as in the tuning tables below.

## Results on the tuning seeds

| Scenario | og accuracy | RFMix accuracy | og dosage R² | RFMix dosage R² | og seconds | RFMix seconds | og peak MiB | RFMix peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| S0 | 0.9978 | 0.9964 | 0.9986 | 0.9977 | 8 | 381 | 97 | 1251 |
| S1 | 0.9631 | 0.9563 | 0.9715 | 0.9644 | 9 | 384 | 99 | 1250 |
| S2 | 0.9184 | 0.8837 | 0.9218 | 0.8868 | 9 | 383 | 96 | 1265 |
| S3 | 0.7520 | 0.6239 | 0.7727 | 0.6626 | 9 | 358 | 97 | 1219 |
| S4 | 0.7912 | 0.6811 | 0.8050 | 0.7052 | 9 | 362 | 98 | 1261 |

Accuracy is the fraction of bases where both ancestry copies are correct in either order. Dosage R² is the squared correlation of predicted and true copy counts, pooled over bases and groups. Time is the wall time per genome for painting. RFMix paints all 10 genomes of a scenario in one run per chromosome, and its time is that run's time divided by 10. On two genomes, one run per genome and one run for both gave the same probabilities, byte for byte. Memory is the highest container peak. The runs used 4 threads on a shared Linux host.

| Scenario | Ancestry used to simulate each genome | T |
|---|---|---:|
| S0 | 100% one group, two genomes for each of AFR, WEA, CSA, EAS, and AMR | 0 |
| S1 | 80% AFR, 20% WEA | 6 |
| S2 | 50% WEA, 40% AMR, 10% AFR | 12 |
| S3 | 50% WEA, 50% CSA | 20 |
| S4 | 50% EAS, 50% WEA | 50 |

T is the ancestry switch rate used by the simulator, in events per Morgan. It roughly tracks generations since admixture. The groups are African (AFR), West Eurasian (WEA), Central and South Asian (CSA), East Asian (EAS), and Native American (AMR).

| Scenario | Haplotype accuracy (og / RFMix) | Stretches per genome (truth / og / RFMix) | Missed breakpoints (og / RFMix / true) | False breakpoints (og / RFMix) | Fitted T (og) | Fraction mean absolute error (og / ADMIXTURE) |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 0.9989 / 0.9982 | 6 / 7 / 6 | 0 / 0 / 0 | 10 / 5 | 10.4 | 0.002 / 0.002 |
| S1 | 0.9102 / 0.9131 | 23 / 41 / 28 | 33 / 54 / 173 | 194 / 48 | 14.7 | 0.014 / 0.014 |
| S2 | 0.7796 / 0.7707 | 59 / 77 / 54 | 106 / 189 / 531 | 274 / 108 | 18.2 | 0.024 / 0.024 |
| S3 | 0.7544 / 0.7250 | 78 / 60 / 24 | 451 / 612 / 727 | 277 / 70 | 16.2 | 0.018 / 0.018 |
| S4 | 0.7489 / 0.7197 | 184 / 125 / 51 | 624 / 1211 / 1786 | 219 / 63 | 34.0 | 0.014 / 0.014 |

Haplotype accuracy uses the better of the two phase alignments on each chromosome. Breakpoints count changes in the pair of groups. A true breakpoint is missed when no call is within 1 cM. A called breakpoint is false when no true one is within 1 cM. The continental fractions from og and ADMIXTURE `-P` had the same mean absolute error in all five scenarios.

## Where RFMix still wins

- On unadmixed genomes (S0) of the judge seeds, RFMix scored 0.9983 against og's 0.9978 in accuracy, and 0.9989 against 0.9986 in dosage R². On the tuning seeds og scored higher (0.9978 against 0.9964). Over the 20 S0 genomes, every error og made was on one of the four Native American genomes, which scored 0.9861 to 0.9917. RFMix painted those four without an error. Its errors were on African, Central and South Asian, and East Asian genomes, which scored 0.9803 to 0.9939.
- RFMix had the higher haplotype accuracy in S0, S1 and S2 on the judge seeds, and in S1 on the tuning seeds. Haplotype accuracy scores each copy's own group, with the better phase alignment on each chromosome. So in those scenarios og's lead in base-pair accuracy is in the pair of groups at each base. It is not in which copy carries which group.
- RFMix called two to three times fewer false breakpoints in every scenario on both seed sets. Its stretch counts are nearer the truth in S1 and S2. og misses fewer true breakpoints in S1 to S4.

## Native American genomes painted East Asian

The painter as it first shipped was tuned on genomes 1 to 5. On genomes 6 to 10 it scored 0.9718 in S0, below the floor of 0.98, where RFMix scored 1.0000. Genome 10, an unadmixed Native American genome, scored 0.8723: one of its copies was painted East Asian on 13% of its bases. The cause had two parts.

- A group with more references wins by chance. The first level scores each group by how well that group's haplotypes copy the target. The benchmark leaves out the three Karitiana and Surui references that its Native American genomes are built from. So AMR keeps 32 references (64 haplotypes), mostly Maya, Pima and Colombian. Each other group keeps 196 references (392 haplotypes). Among six times more haplotypes, East Asia finds a close match by chance more often. Its evidence was higher where AMR's own references did not cover the target. Capping every group at 64 haplotypes raised that genome from 0.8723 to 0.9866. A different recombination rate per group did not help (0.869 and 0.870).
- A flat map lets one call decide a whole block. Most of the error was 26 Mb of chromosome 9, from 38.6 to 65 Mb, around the centromere. The genetic map is flat there: it gives the whole block the same cM. Neither level can change group inside the block, so one whole-block match decides all of it.

The fix has two parts, and both are general. No genome, seed or group is treated differently.

- Balanced evidence. Each group's reference haplotypes are dealt in turn into subsets the size of the smallest group (`local_evidence` in `rust/crates/og-admix/src/paint/split.rs`). The copying model runs on each subset, with the recombination rate of a group of that size. A group's evidence is the mean over its subsets, so every group is measured on equal reference counts. On the genome above, this gave 0.9866, the same as the cap, and kept every reference. The mean of the subsets' likelihoods, in place of the mean of their logs, gave 0.8729 and fixed nothing.
- A floor on the painting map. For painting only, each step between two sites counts at least 0.1 cM per Mb (`painting_cm` in `rust/crates/og-admix/src/paint.rs`). A flat block of 26 Mb is then 2.6 cM long, so both levels can switch inside it. Floors from 0.05 to 0.2 scored within 0.01 of each other on the tuning seeds. The painting's output keeps the map's own cM.

The evidence weight stays 0.2. With the fix, weights 0.25 and 0.3 painted S3 and S4 up to 0.03 better on the tuning seeds. But they called about three times the false breakpoints in S0. Weight 0.25 also paints the unit test's few-references person as the larger group on 7% of its sites. Weight 0.15 was worse in every scenario.

The painter before the fix, on the tuning seeds:

| Scenario | Accuracy (before / after) | Dosage R² (before / after) |
|---|---:|---:|
| S0 | 0.9849 / 0.9978 | 0.9906 / 0.9986 |
| S1 | 0.9533 / 0.9631 | 0.9640 / 0.9715 |
| S2 | 0.8712 / 0.9184 | 0.8793 / 0.9218 |
| S3 | 0.7182 / 0.7520 | 0.7486 / 0.7727 |
| S4 | 0.7971 / 0.7912 | 0.8138 / 0.8050 |

S4 fell by 0.006 in accuracy and 0.009 in dosage R². The standard error of S4's pool is 0.018 in accuracy and 0.022 in dosage R², so that change is inside the noise.

## Simulation and hold-outs

The benchmark starts from a gnomAD HGDP + 1000 Genomes panel installed with `scripts/setup.sh --ancestry-fine-panel`. It uses a fixed list of 19 painting references. Each has a projected own-group fraction of at least 0.99 against the full-panel frequencies, with four people per group except for three Karitiana and Surui references for AMR. Restricting AMR to those populations avoids using people whose own-group score is inflated when the panel's AMR frequencies are dominated by Maya references.

The benchmark removes the held-out people from the phasing panel, the painting map, and the allele frequency model. Simulated genomes copy haplotypes only from the held-out people, with fixed seeds. The benchmark phases the same genome once with Beagle and sends those phased genotypes to both painters. It compares og projection with ADMIXTURE `-P` at 10,567 model SNVs, with bootstrap disabled.

## Regression check

Run the benchmark with the default chromosomes and 10 genomes per scenario, on the tuning seeds or on the judge seeds.

```bash
THREADS=4 OG=<og-linux-binary> tests/bench/ancestry-engines.sh <panel_dir> <work_dir>
BENCH_FIRST=11 THREADS=4 OG=<og-linux-binary> tests/bench/ancestry-engines.sh <panel_dir> <work_dir>
```

The gate applies to the benchmark panel and model at the default chromosome list, genome count, scenario list, and thread count, on either seed set. Each scenario's og accuracy and dosage R² must reach its floor:

| Scenario | Accuracy floor | Dosage R² floor | Standard error (accuracy / dosage R²) |
|---|---:|---:|---:|
| S0 | 0.9878 | 0.9886 | 0.0015 / 0.0009 |
| S1 | 0.9418 | 0.9541 | 0.0071 / 0.0058 |
| S2 | 0.8908 | 0.8948 | 0.0092 / 0.0090 |
| S3 | 0.7130 | 0.7406 | 0.0130 / 0.0107 |
| S4 | 0.7360 | 0.7390 | 0.0184 / 0.0220 |

Other configurations print `floors not applicable, ungated run` and report scores for both engines. Use a fresh work directory when you change the panel, binary, or chromosomes. Reusing a work directory keeps finished runs and scores their outputs again.

Three runs show that the gate fails when it should.

- We gated the painter from before balanced evidence and the map floor on the tuning seeds. It failed S0 (accuracy 0.9849 against 0.9878) and S2 (accuracy 0.8712 against 0.8908, dosage R² 0.8793 against 0.8948).
- The same painter, gated on the judge seeds, failed S2 (accuracy 0.8566, dosage R² 0.8413) and S3 (accuracy 0.6854, dosage R² 0.7228). It passed S0 (0.9966), S1 (0.9815) and S4 (0.8233). In S1 and S4 it scored 0.0004 and 0.0029 above the current painter, inside those rows' standard errors.
- With `BENCH_SHIFT=1`, scoring advances each og label by one group, and all five rows fail.

The floors check og's code on 20 fixed genomes per scenario. They do not bound og's accuracy on other genomes. The S3 and S4 floors are wide, because 10 genomes with many switches vary a lot.

## Exploratory run with 400 references per group

This run used the painter from before balanced evidence, on the first five genomes per scenario. Repainting the same phased inputs at a cap of 400 raised S2 accuracy from 0.8764 to 0.9060, and dosage R² from 0.8829 to 0.9081. S4 accuracy rose from 0.7817 to 0.8070 while dosage R² fell from 0.8049 to 0.7822. The tables and the gate use the shipping cap of 200 for both engines.

## Known limits

- The Native American references are few: 70 haplotypes in the full panel and 64 in the benchmark, against 392 for each other group. Balanced evidence takes away the advantage of the larger groups, but not the gap of a population with no reference of its own. The four Native American S0 genomes still score 0.986 to 0.992.
- The S3 and S4 floors are 0.039 and 0.055 below their tuning scores, because ten genomes with many switches vary a lot. A drop smaller than that in S3 or S4 does not fail the gate.
- The judge seeds have now been looked at. A later change tuned after reading genomes 11 to 20 must be judged on new seeds.
- RFMix's time per genome is its 10-genome run divided by 10. The runs shared their host with other work, so the times compare the two painters with each other, not with another machine.
