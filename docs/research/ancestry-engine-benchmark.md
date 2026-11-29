# Ancestry engine benchmark

Step 26b paints the chromosomes with OwnGenome's two-level painter, in place of the academic-only RFMix. We tune the painter on one set of simulated genomes. Then we judge it once on a second set that no tuning step saw. On the judge seeds og passed nine of its ten floors and failed one: S3 accuracy scored 0.7048 against a floor of 0.7067. In base-pair accuracy, og scored higher than RFMix in every admixed scenario. It scored 0.9693 against 0.9648 in S1 and 0.9072 against 0.8764 in S2. In S3 it scored 0.7048 against 0.6533, and in S4 0.8289 against 0.7228. RFMix scored higher on unadmixed genomes (S0, 0.9962 against 0.9880). For the four benchmark chromosomes, og painted a genome in 13 to 84 seconds with 120 to 186 MiB, depending on the host's load. RFMix took 4 to 9 minutes and 1.2 to 1.3 GB. On a public whole genome, the painting took 27 to 114 seconds on a host under light load and peaked at 659 to 665 MiB.

## How we tune and judge

The benchmark simulates genomes in five scenarios. Genome n of scenario Sk uses seed 100k + n.

- The tuning seeds are genomes 1 to 20. We make every choice of the painter on these: its model, its evidence weight, its map floor, and the gate's floors. Genomes 11 to 20 were the judge seeds of an earlier painter. We have read their results since, so they now count as tuning seeds.
- The judge seeds are genomes 21 to 30. We fixed the painter and the floors in one commit. Then one run painted the judge seeds from an empty work folder, with no result reused. A judge result changes neither the painter nor the floors.
- Each floor is og's pooled score on the tuning seeds less three jackknife standard errors (one genome left out at a time), rounded down. The margin is at least 0.01. S0 accuracy must also be at least 0.98.
- The judge run must pass the same floors. If it fails one, we report the drop. A later painter is then tuned again on genomes 1 to 30 and judged on new seeds.
- RFMix paints the same phased genomes of both seed sets, with the same references.

The bench reuses a finished step only when the step was made under the same key. The key is the sha256 of the og binary, of every panel file the bench reads, of the tool images and of the settings that change the genomes. A new og binary or a changed panel file therefore runs every step again. The log of each run starts with these sha256 sums and the key. It ends with how many genomes the run painted itself and how many it reused. `runs.tsv` in the work folder records every tool run, with its UTC start and end. A run on the judge seeds is gated only when it painted every genome and ran every RFMix batch itself. Otherwise it prints `GATE: REFUSED`. After the judge run, the bench script got four fixes to its cache and inputs. They change no score, floor or painter code: on a clean work folder, the old and the new script gave the same scores, byte for byte.

## Results on the judge seeds

The judge run painted all 50 genomes and ran all 20 RFMix batches itself. An earlier attempt stopped before it scored any genome, because Beagle exited with an error while it phased one S3 genome on a heavily loaded host. We discarded that attempt and ran the judge again from an empty work folder. Each row pools 10 genomes on the same four chromosomes as the tuning seeds. The columns are as in the tuning tables below.

| Scenario | og accuracy | RFMix accuracy | og dosage R² | RFMix dosage R² | og seconds | RFMix seconds | og peak MiB | RFMix peak MiB | Gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| S0 | 0.9880 | 0.9962 | 0.9919 | 0.9976 | 18 | 541 | 186 | 1231 | pass |
| S1 | 0.9693 | 0.9648 | 0.9771 | 0.9738 | 13 | 540 | 150 | 1265 | pass |
| S2 | 0.9072 | 0.8764 | 0.9090 | 0.8807 | 20 | 540 | 151 | 1254 | pass |
| S3 | 0.7048 | 0.6533 | 0.7410 | 0.6742 | 13 | 540 | 120 | 1250 | **fail: accuracy** |
| S4 | 0.8289 | 0.7228 | 0.8421 | 0.7376 | 14 | 540 | 122 | 1287 | pass |

| Scenario | Haplotype accuracy (og / RFMix) | Stretches per genome (truth / og / RFMix) | Missed breakpoints (og / RFMix / true) | False breakpoints (og / RFMix) | Fitted T (og) | Fraction mean absolute error (og / ADMIXTURE) |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 0.9938 / 0.9981 | 8 / 11 / 9 | 0 / 0 / 0 | 31 / 10 | 10.9 | 0.002 / 0.002 |
| S1 | 0.9037 / 0.9062 | 26 / 56 / 38 | 15 / 43 / 183 | 297 / 99 | 15.4 | 0.016 / 0.016 |
| S2 | 0.7722 / 0.7697 | 76 / 103 / 75 | 174 / 274 / 689 | 418 / 183 | 17.6 | 0.029 / 0.029 |
| S3 | 0.7480 / 0.7348 | 106 / 73 / 34 | 679 / 841 / 980 | 351 / 117 | 15.6 | 0.019 / 0.019 |
| S4 | 0.7609 / 0.7234 | 259 / 171 / 78 | 1237 / 1953 / 2515 | 340 / 94 | 34.0 | 0.012 / 0.012 |

**The judge run failed one floor.** S3 accuracy scored 0.7048 against a floor of 0.7067, 0.0019 short. S3 dosage R² passed (0.7410 against 0.7396), and so did every other row. og's S3 accuracy fell 0.039 from the tuning seeds, more than the three standard errors (0.037) the floor allows. The ten judge genomes of S3 scored from 0.6303 to 0.7541 each. We did not change the painter or the floors after this result.

S0 passed with no margin: 0.9880 against a floor of 0.9879. Nine of its ten genomes scored 0.984 or more. Genome 24, an unadmixed East Asian genome, scored 0.9081, and RFMix painted it right. og painted one of its copies Central and South Asian across chr9:38.6-66.9 Mb. That stretch is the flat map around chromosome 9's centromere: 28 Mb long, but only 2.1 cM and 965 panel SNVs. Base-pair accuracy weighs the stretch by its length in bases, so that one call cost the genome about 8% of its accuracy.

RFMix's time per genome is its batch time divided by the genome count. It trains once per batch, so its time per genome is higher with the 10 judge genomes than with the 20 tuning genomes.

## Results on the tuning seeds

Both painters used the same phased inputs and the same 816 public references after hold-out, from a panel capped at 200 people per continental group. Each row pools 20 simulated genomes across chromosomes 9, 15, 16 and 21: 114,129 panel SNVs, about 5.0 Morgans.

| Scenario | og accuracy | RFMix accuracy | og dosage R² | RFMix dosage R² | og seconds | RFMix seconds | og peak MiB | RFMix peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| S0 | 0.9979 | 0.9976 | 0.9986 | 0.9985 | 84 | 256 | 142 | 1246 |
| S1 | 0.9751 | 0.9649 | 0.9806 | 0.9721 | 82 | 256 | 155 | 1274 |
| S2 | 0.9208 | 0.8916 | 0.9233 | 0.8957 | 84 | 256 | 137 | 1253 |
| S3 | 0.7434 | 0.6366 | 0.7688 | 0.6785 | 77 | 240 | 136 | 1249 |
| S4 | 0.8139 | 0.7155 | 0.8319 | 0.7309 | 82 | 241 | 152 | 1257 |

Accuracy is the share of bases where both ancestry copies are right, in either order. Dosage R² is the squared correlation of the predicted and true copy counts, pooled over bases and groups. Time is the wall time to paint one genome. RFMix paints all the genomes of a scenario in one run per chromosome, so its time is that run's time divided by the genome count. Memory is the highest peak of one container. The runs used 4 threads each, on a shared Linux host that other work loaded heavily. So the times compare the two painters with each other, not with another machine.

| Scenario | Ancestry used to simulate each genome | T |
|---|---|---:|
| S0 | 100% one group, the groups AFR, WEA, CSA, EAS and AMR in turn | 0 |
| S1 | 80% AFR, 20% WEA | 6 |
| S2 | 50% WEA, 40% AMR, 10% AFR | 12 |
| S3 | 50% WEA, 50% CSA | 20 |
| S4 | 50% EAS, 50% WEA | 50 |

T is the simulator's ancestry switch rate, in events per Morgan. It roughly tracks the generations since the mix. The groups are African (AFR), West Eurasian (WEA), Central and South Asian (CSA), East Asian (EAS) and Native American (AMR).

| Scenario | Haplotype accuracy (og / RFMix) | Stretches per genome (truth / og / RFMix) | Missed breakpoints (og / RFMix / true) | False breakpoints (og / RFMix) | Fitted T (og) | Fraction mean absolute error (og / ADMIXTURE) |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 0.9989 / 0.9988 | 8 / 9 / 8 | 0 / 0 / 0 | 33 / 12 | 10.3 | 0.002 / 0.002 |
| S1 | 0.9051 / 0.9076 | 28 / 55 / 38 | 67 / 136 / 412 | 532 / 181 | 14.5 | 0.014 / 0.014 |
| S2 | 0.7843 / 0.7830 | 78 / 103 / 74 | 360 / 557 / 1413 | 803 / 331 | 17.4 | 0.030 / 0.030 |
| S3 | 0.7701 / 0.7406 | 108 / 75 / 34 | 1335 / 1720 / 2001 | 682 / 234 | 15.8 | 0.020 / 0.020 |
| S4 | 0.7667 / 0.7368 | 252 / 167 / 75 | 2474 / 3791 / 4893 | 733 / 189 | 33.3 | 0.013 / 0.013 |

Haplotype accuracy scores each copy's own group, with the better of the two phase alignments on each chromosome. Breakpoints are the places where the pair of groups changes. Calls and true breakpoints are matched one to one: in cM order, each true breakpoint takes the nearest call within 1 cM that no other true breakpoint took. A true breakpoint left over is missed, and a call left over is false. So three calls around one true breakpoint count as one match and two false calls. The continental fractions of og and of ADMIXTURE `-P` had the same mean absolute error in every scenario.

## Where RFMix still wins

- Unadmixed genomes on the judge seeds (S0): RFMix scored 0.9962 against og's 0.9880 in accuracy, and 0.9976 against 0.9919 in dosage R². On the tuning seeds og scored slightly higher (0.9979 against 0.9976). Over the 30 S0 genomes, og erred on the six Native American genomes (0.9843 to 0.9950). It also erred on judge genome 24 (0.9081) and on one East Asian tuning genome (0.9950). RFMix scored 0.9939 to 1.0000 on the Native American genomes, and erred on 10 of the other 24 genomes (0.9843 to 0.9973).
- Haplotype accuracy: RFMix scored higher in S0 and S1 on the judge seeds (S1: 0.9062 against 0.9037), and in S1 on the tuning seeds (0.9076 against 0.9051). Haplotype accuracy scores each copy's own group. So in S1, og's lead in base-pair accuracy is in the pair of groups at each base, not in which copy carries which group.
- False breakpoints: RFMix called about 2 to 4 times fewer in every scenario. The ratio was 2.3 to 3.6 on the judge seeds and 2.4 to 3.9 on the tuning seeds. Its stretch counts are nearer the truth in S0 to S2. og misses fewer true breakpoints in S1 to S4.

## The order of the references

The first level measures each group on about equal reference counts. It deals a group's haplotypes into k subsets, with k the group's haplotype count divided by the smallest group's, rounded down. Before this change, the deal followed the order of the haplotypes in the panel. So the order of the panel, the names of its people and which copy of a person came first chose the subsets. Those choices could change the painting, with the same references and the same genome.

Now each group's haplotypes are sorted by their alleles, first site first, and then dealt in turn (`content_order` and `local_evidence` in `rust/crates/og-admix/src/paint/split.rs`). The subsets depend only on which haplotypes the group holds. The groups past the model's own also come in name order. A property test paints a person against one panel, then against the same panel with the people reordered, renamed and their two copies swapped. The two paintings must be the same at every site. The test failed on the painter before the change and passes now.

With 392 haplotypes in a group and 64 in the smallest, the deal gives six subsets of about 65 haplotypes each (65 or 66).

## Why the painter measures groups on about equal counts

The painter as it first shipped painted one copy of an unadmixed Native American genome East Asian on 13% of its bases. The cause had two parts.

- A group with more references wins by chance. The first level scores each group by how well that group's haplotypes copy the target. The benchmark leaves out the three Karitiana and Surui references that its Native American genomes are built from. So AMR keeps 32 references (64 haplotypes), mostly Maya, Pima and Colombian. Each other group keeps 196 references (392 haplotypes). Among six times more haplotypes, East Asia finds a close match by chance more often.
- A flat map lets one call decide a whole block. The genetic map gives 26 Mb of chromosome 9 around the centromere about the same cM. Neither level can change group inside such a block, so one whole-block match decides all of it.

Both fixes are general. No genome, seed or group is treated differently.

- Balanced evidence. The copying model runs on each subset of a group (see the section above), with the recombination rate of a group of that size. A group's evidence is the mean over its subsets, so every group is measured on about equal counts, and no reference is dropped.
- A floor on the painting map. For painting only, each step between two sites counts at least 0.1 cM per Mb (`painting_cm` in `rust/crates/og-admix/src/paint.rs`). A flat block of 26 Mb is then at least 2.6 cM long, so both levels can switch inside it. The painting's output keeps the map's own cM.

The evidence weight stays 0.2, and no setting changed for this benchmark.

## Simulation and hold-outs

The benchmark starts from a gnomAD HGDP + 1000 Genomes panel installed with `scripts/setup.sh --ancestry-fine-panel`. It holds out a fixed list of 19 people. Each projects at least 0.99 to their own continental group against the full-panel frequencies. Each group gives four people, except AMR, which gives three Karitiana and Surui people. Restricting AMR to those populations avoids people whose own-group score is inflated, because Maya references dominate the panel's AMR frequencies.

The benchmark removes the held-out people from the phasing panel, the painting map and the frequency model. The simulated genomes copy haplotypes only from the held-out people, with fixed seeds. Beagle phases each genome once, and both painters paint those phased genotypes. The bench compares og's projection with ADMIXTURE `-P` at the model's 14,384 SNVs on these chromosomes, with no bootstrap.

## Regression check

Run the benchmark on the tuning seeds or on the judge seeds, with the default chromosomes:

```bash
THREADS=4 OG=<og-linux-binary> tests/bench/ancestry-engines.sh <panel_dir> <work_dir>
BENCH_FIRST=31 BENCH_GENOMES=10 THREADS=4 OG=<og-linux-binary> tests/bench/ancestry-engines.sh <panel_dir> <new_work_dir>
```

`BENCH_JOBS=5` runs the five scenarios at once. It changes no score, only the wall times.

The gate applies to the benchmark panel and model, at the default chromosomes, scenarios and threads, on either seed set. Each scenario's og accuracy and dosage R² must reach its floor:

| Scenario | Accuracy floor | Dosage R² floor | Standard error (accuracy / dosage R²) |
|---|---:|---:|---:|
| S0 | 0.9845 | 0.9864 | 0.0031 / 0.0020 |
| S1 | 0.9617 | 0.9694 | 0.0038 / 0.0029 |
| S2 | 0.9008 | 0.9033 | 0.0051 / 0.0050 |
| S3 | 0.7012 | 0.7364 | 0.0097 / 0.0077 |
| S4 | 0.7980 | 0.8188 | 0.0069 / 0.0055 |

Other settings print `floors not applicable, ungated run` and report the scores of both engines.

With `BENCH_SHIFT=1`, scoring moves each og label one group. On the tuning seeds, all five rows then fail. The same scores without the shift pass.

The floors check og's code on 30 fixed genomes per scenario. They do not bound og's accuracy on other genomes.

## Known limits

- The Native American references are few: 70 haplotypes in the full panel and 64 in the benchmark, against 392 for each other group. Balanced evidence takes away the advantage of the larger groups. It does not close the gap for a population with no reference of its own. The six Native American S0 genomes score 0.9843 to 0.9950.
- The map floor lets the painter switch inside a flat block of the map, but one call can still decide most of the block. Base-pair accuracy counts such a block by its bases. So one wrong call there costs much more accuracy than its few SNVs and cM suggest, as in judge genome 24 of S0.
- The S3 floor is 0.037 below its tuning score, and the S4 floor 0.029, because genomes with many switches vary a lot. A smaller drop in S3 or S4 does not fail the gate.
- The judge seeds have now been read. A later change must be tuned on genomes 1 to 30 and judged on new seeds.
- og calls about 2 to 4 times the false breakpoints RFMix calls. A short stretch of a second group is weak evidence on its own.
