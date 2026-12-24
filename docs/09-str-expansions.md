# Step 9: Short Tandem Repeat (STR) Expansion Screening

## What This Does
Screens for pathogenic repeat expansions — a class of mutations invisible to both DeepVariant and Manta. In these diseases, a short DNA sequence gets repeated too many times. The repeated unit is most often 3 to 6 bases, but some loci of the catalog below have longer units: 12 bases at CSTB and VWA1, 24 at PRNP and 60 at MUC1.

## Why
Tandem-repeat expansions cause several dozen known diseases ([Hiatt et al. 2025](https://pubmed.ncbi.nlm.nih.gov/40140942/)), among them Huntington's, Fragile X, Friedreich's ataxia, ALS/FTD, myotonic dystrophy, and multiple spinocerebellar ataxias. Most are neurological or neuromuscular, but some affect the kidney (MUC1), the eye (TCF4, Fuchs corneal dystrophy) or the hands, feet and genital tract (HOXA13).

## Tool
- **ExpansionHunter** v5.0.0 (Illumina): multithreaded, with a bundled GRCh38 variant catalog of 31 pathogenic loci
- **The catalog: STRchive's 82 disease loci.** STRchive ([Hiatt et al. 2025](https://pubmed.ncbi.nlm.nih.gov/40140942/)) publishes every known disease repeat as an ExpansionHunter catalog, with the benign, intermediate and pathogenic sizes and the motifs of each locus in a second file. `setup.sh` downloads both files of `STRCHIVE_VERSION` (`versions.env`, checked against their sha256) and joins them with `og str catalog` (the `og` binary, `docs/rust.md`) into `reference/strchive-<version>/catalog.json`. A full setup installs it; `./scripts/setup.sh --strchive-data <genome_dir>` installs only it (about 0.5 MB). Without that file the step runs on the 31 bundled loci and says so in its log.

## Docker Image
- `EXPANSIONHUNTER_IMAGE`
- `OG_IMAGE` (setup only) runs the converter, `og str catalog`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

- Binary: `ExpansionHunter` (on PATH)
- Bundled GRCh38 catalog: `/usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json` (31 pathogenic loci)

## Which Catalog Runs

| `EH_CATALOG` | Catalog |
|---|---|
| unset | `reference/strchive-<version>/catalog.json` when `setup.sh` built it, else the 31 bundled loci |
| `bundled` | the 31 bundled loci |
| a file under `GENOME_DIR` | that file |

The step copies the catalog that ran to `expansion_hunter/<sample>_eh_catalog.json`; with the bundled catalog it writes none and removes an older copy. Step 9b grades with that copy when it carries Stranger's thresholds, as STRchive's does, so both steps read the same loci and thresholds; otherwise step 9b uses Stranger's bundled GRCh38 catalog ([step 9b](09b-stranger.md)). `run-all.sh` passes the same file to the pipeline as `--expansion_catalog`, and the pipeline's `EXPANSION_HUNTER` publishes it under the same name. With the bundled catalog, `run-all.sh` first copies it out of the ExpansionHunter image to `reference/expansionhunter_variant_catalog-<image tag>.json`, once per tag, so a new image brings its own catalog and never reuses the copy an older image left.

What the converter writes for each locus:

- **The name** is the gene in capitals (`HTT`, `FMR1`, `C9ORF72`, `RFC1`), the names the bundled catalog uses. Where one gene has two loci the name is STRchive's id (`EIEE1_ARX`, `PRTS_ARX`, `HFG_HOXA13-I` to `-III`). At a locus of several repeats (HTT's CAG and CCG, RFC1's AAAAG and AAGGG) the pathogenic repeat carries the locus name and the others `<name>_<motif>`.
- **Stranger's thresholds** (`NormalMax`, `PathologicMin`) come from STRchive's `benign_max` and `pathogenic_min`. If STRchive gives no benign maximum, the converter leaves both thresholds out and records the reason in `NoThresholds` and `str_ranges.tsv`. The reference allele alone cannot establish a benign maximum. For example, the [v2.30.0 interval for FAME8](https://github.com/dashnowlab/STRchive/pull/548) includes TTTTA repeats, while the threshold counts TTTCA insertions.
- **A weak disease link is named.** STRchive rates some links only Limited (few reports) or Provisional (proposed, not yet evaluated), such as ZIC3, TBX1, SOX3 and CSNK1E. The catalog records the tier in `Evidence` and keeps the size thresholds when both bounds are available. When Stranger flags such a locus, the summary marks it uncertain with a note that the count is not an established diagnosis, and the live view shows it for review, never as an action. [STRchive evidence levels](https://strchive.org/critria/).
- **Twenty loci get no thresholds in v2.28.0.** STRchive gives no benign maximum for seven FAME loci (SAMD12, STARD7, YEATS2, MARCHF6, RAPGEF2, TNRC6A and RAI1) and SCA31 (BEAN1). Step 9b leaves MUC1, CEL, TYMS and PLIN4 ungraded because their reference repeats are longer than 300 bases. STRchive gives no pathogenic size for VWA1 and POLG, and the disease association at MIR7-2 involves a contraction. DMD, DIP2B, NIPA1 and GOLGA8A are ungraded because STRchive classifies their repeat association as refuted, disputed or a risk association. The TAF1 reference repeat is outside the disease-associated SVA insertion. ExpansionHunter still writes these records. [STRchive evidence curation](https://strchive.org/loci/), [TAF1 SVA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5754783/).
- **Eleven loci have thresholds but get no grade.** STRchive's ExpansionHunter export gives some loci a region that is not a whole number of repeats, or that takes in DNA beside the repeat. ExpansionHunter then counts wrong. The report lists these loci without the count and says why. See [Counts that are not graded](#counts-that-are-not-graded).
- **Motif definitions** help interpret a repeat-size flag at RFC1 and SCA37 (DAB1). For the seven FAME loci and SCA31, `MotifOnly` tells [step 9b](09b-stranger.md) to count motifs in the reads without a size flag. GOLGA8A retains its motif definition for research and stays outside this count.

## Counts That Are Not Graded

We compared ExpansionHunter's counts on this catalog with the reads themselves, in seven public genomes (HG001 to HG007, 30x). We also simulated 132 carriers of an expansion at every graded locus.

| Locus | What goes wrong |
|---|---|
| COMP, FOXL2, PABPN1, PHOX2B, ZIC2 | The region is one or two bases too long, so the count is one or two too high. All seven genomes read COMP 6 and FOXL2 15, the disease thresholds, where the reads show 5 and 14. PHOX2B also missed the expansion in 1 of 120 simulated carriers. |
| AR, AFF2 | The region takes in DNA beside the repeat, so the count is much too high. AR read 32 to 40 where the reads show 19 to 26. |
| RUNX2 | Two different repeats lie side by side. One genome read 17/50 where the reads show 17. |
| PRDM12, FAM193B | The longer allele can be missed. PRDM12 read as normal in 7 of 120 simulated carriers of 19 repeats. FAM193B read 14/15 in two genomes where the reads show 14/17. |
| XYLT1 | The reference genome lacks most of the repeat, so short reads cannot size it here. |

The report shows no count at these loci. A wrong count helps nobody, and a true expansion must not stand open on a page that keeps such results closed. ExpansionHunter's own files keep the count. "Not graded" is not "normal". With symptoms or a family history of one of these diseases, ask for a clinical test of that repeat. Step 9b's VCF still has Stranger's raw label for these loci (`STR_STATUS`); do not use it. The bundled catalog of 31 loci has other regions for AR, AFF2, PABPN1 and PHOX2B, and those are graded.

**At 30 more loci, treat the count with care.** ABCD3, AFF3, ATN1, ATXN1, ATXN2, ATXN7, ATXN8OS, C9ORF72, CACNA1A, CBL, CSNK1E, CSTB, DMPK, FGF14, FMR1, GIPC1, GLS, JPH3, LRP12, NAXE, NOP56, NOTCH2NLC, NUTM2B-AS1, PPP2R2B, RILPL1, TBP, TCF4, THAP11, ZFHX3 and ZNF713 have a region with the same fault. The count can be a little too high, and in rare cases a longer allele can be missed. Two counts are further off:

- **C9ORF72 is about 8 repeats too high.** Healthy genomes read 10 where the usual count is 2. A true count of 12 to 19 can read as uncertain.
- **JPH3 is about 3 repeats too high.** A true count of 26 to 28 can read as above normal.

A normal result at these loci does not rule out an expansion. With symptoms or a family history, ask for a clinical test. They keep their grade, because a hold would also hide a true expansion, and this fault gave no wrong grade in the seven genomes. It can still hide an expansion: in a second simulation, 1 of 102 THAP11 carriers read as sized and normal (29/30 where one copy had 46).

**Not sized is not normal.** Some repeats of a disease size are longer than a short read, so ExpansionHunter cannot measure them. The report then says "not sized".

**This step does not find the FGF14 expansion (SCA27B).** It found none of our 132 simulated carriers. If SCA27B is a question for you, ask for a clinical or a long-read test of FGF14, whatever this report says.

These are the simulated carriers that the report called "not sized". Every other one of these 132 carriers at a graded locus was found.

| Locus | Just past the disease threshold (120 carriers) | About a quarter past it (12 carriers) |
|---|---|---|
| FGF14 | 120 | 12 |
| EIF4A3 | 79 | 7 |
| TBC1D7 | 57 | 0 |
| DAB1 | 17 | 0 |
| CBL | 4 | 0 |

The simulation has limits: women only, one expanded copy beside a usual one, and 150-base reads at 30x. A man with an X-linked repeat, a lower depth or an interrupted repeat can give another result. If the report says "not sized" and you have symptoms or a family history, ask for a clinical test.

A report made before this change can still show a result at the eleven loci. Make both reports again: first `./scripts/24-html-report.sh <sample>`, which writes the HTML report, then `./scripts/generate-report.sh <sample>`, which writes the text report. The live page, the search and `og mcp` read the saved `summary.json` and need nothing. No step has to run again.

## Repeats STRchive Leaves Out (opt-in)

Two short repeats that change how other findings read are not disease expansions, so STRchive does not list them. `assets/str_extra_loci.json` holds them in ExpansionHunter's form, and `STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>` appends them to the STRchive catalog (`og str catalog --extra`). Without the opt-in the catalog stays STRchive's 82 loci; the stamp names the file's sha256, so turning it on or off converts again. Both the bash step and the pipeline then size them, since both read that catalog.

| Locus | Repeats (GRCh38) | What the counts mean | Source |
|---|---|---|---|
| `CFTR` | `CFTR_TG` and `CFTR_T`: the intron 9 (legacy IVS8) TG and poly-T tract, chr7:117548606-117548635, GRCh38 TG11 T7 | a splicing modifier: 5T with TG12 or TG13 is a variable-penetrance allele, read beside R117H and CBAVD findings | [Deignan et al. 2020](https://pubmed.ncbi.nlm.nih.gov/32404922/) |
| `UGT1A1` | the promoter TA repeat, chr2:233760234-233760248, GRCh38 A(TA)6TAA | ExpansionHunter counts TA units from the first T, so 7 units is TA6 (`*1`), 6 is TA5 (`*36`), 8 is TA7 (`*28`) and 9 is TA8 (`*37`); `*28` and `*37` are decreased function | [Gammal et al. 2016](https://pubmed.ncbi.nlm.nih.gov/26417955/) |

Each entry has a `NoThresholds` reason and no Stranger thresholds: step 9b gives them no status, and the step 09 log prints them as "Not graded" with that reason. The counts are in the VCF (`REPCN`) and the JSON, one record per repeat: the report names the two CFTR records by their `VARID`, `CFTR_TG` and `CFTR_T`.

The reports read the counts (`og summary collect`, under the repeat expansions section, `readings` in `summary.json`):

- **CFTR**: the TG and poly-T counts of both copies, such as `TG11-7T/TG11-7T`. ExpansionHunter writes the two tracts as two records, so when both the TG and the poly-T counts differ between the copies, which TG sits with which poly-T is not known: the line says `TG11/TG12 5T/7T` and names both pairings. A 5T copy gets the 5T line: 5T is a variable-penetrance allele, more often disease-causing with TG12 or TG13 on the same copy, and it matters when the other copy carries a CF-causing variant. The line then reads R117H (rs78655421), a row of step 42's traits table: no R117H copy; R117H and 5T in cis when one of them is on both copies; otherwise phase unknown, because R117H lies 17.6 kb from the tract, farther than a read pair spans. No 5T copy gives no 5T line, but the poly-T still matters beside R117H (milder on a 7T or 9T copy, CF-causing with 5T in cis), so the line still reads R117H and says which poly-T copy it sits on. A traits table from an earlier run is read and said to be so; one of a failed or unreadable step 42 is not read.
- **UGT1A1**: the TA length of both copies, such as `TA6/TA7`, with the promoter allele each length stands for (`*36`, `*1`, `*28`, `*37`), and the number of decreased-function copies (`*28`, `*37`) compared with PharmCAT's UGT1A1 call of step 27, which reads `*28` from the small-variant calls with the reference-block fill of `og pgx refblock-fill`. The repeat does not read coding alleles such as `*6`, so a TA6 copy is `*1` at the promoter only, not proof of a whole-gene `*1`. The line says whether the two agree on the number of `*28` and `*37` copies, and only on that; when they differ, read the reads before using either. A TA length outside TA5 to TA8 has no named allele, so the line makes no function claim and does not compare it. A step 27 table from an earlier run is compared and said to be so; one of a failed or unreadable step is not compared. PharmCAT's call is still the one step 27's drug guidance uses.
- Without the opt-in, both lines say the repeat was not sized and give the command that adds it: `STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>`.

`rust/crates/og-setup/tests/strchive_catalog.rs` checks each region against the GRCh38 sequence, `rust/crates/og-summary/tests/port_tests_summary.rs` checks the readings on made-up counts (a TG11-7T/TG11-7T sample is the red control of the 5T line), the e2e case `genotype-rule-rows-1-str-extra` sizes both tracts on made-up reads with ExpansionHunter 5.0.0, and the e2e case `str-extra-repeats-1-readings` runs step 09 and both reports on made-up reads and checks the lines.

The opt-in stays off by default: turning it on changes the catalog every run sizes, and the CFTR and UGT1A1 lines are readings of a modifier and of a PGx allele PharmCAT already calls, not expansions.

SLC6A4 5-HTTLPR, the serotonin transporter promoter length polymorphism, is not tested by any step, and both reports print a line that says so. CPIC's 2023 SSRI guideline ([Bousman et al. 2023](https://pubmed.ncbi.nlm.nih.gov/37032427/)) found that the data on SLC6A4 do not support its clinical use in antidepressant prescribing, so a result would carry no recommendation.

## Key Disease Thresholds

The thresholds step 9b grades with on the STRchive v2.28.0 catalog, in repeat units: Stranger calls a count up to the normal maximum `normal`, one in the pre-mutation band `pre_mutation`, and one from the full-mutation minimum `full_mutation`. `rust/crates/og-setup/tests/genome_str_ranges.rs` checks every row against the catalog. With `EH_CATALOG=bundled`, step 9b uses Stranger's bundled catalog, whose thresholds differ at some loci.

| Disease | Gene | Repeat Unit | Normal | Pre-mutation | Full mutation |
|---|---|---|---|---|---|
| Huntington's | HTT | CAG | ≤26 | 27-35 | ≥36 |
| Fragile X | FMR1 | CGG | ≤44 | 45-200 | ≥201 |
| Friedreich's Ataxia | FXN | GAA | ≤33 | 34-55 | ≥56 |
| ALS/FTD | C9ORF72 | GGGGCC (GGCCCC on the reference plus strand) | ≤23 | 24-30 | ≥31 |
| Myotonic Dystrophy 1 | DMPK | CTG | ≤34 | 35-49 | ≥50 |
| SCA1 | ATXN1 | CAG | ≤35 | 36-38 | ≥39 |
| SCA2 | ATXN2 | CAG | ≤28 | 29-34 | ≥35 |

The C9ORF72 expansion is a GGGGCC hexanucleotide repeat in the first intron of the gene ([DeJesus-Hernandez et al. 2011](https://pubmed.ncbi.nlm.nih.gov/21944778/); [Renton et al. 2011](https://pubmed.ncbi.nlm.nih.gov/21944779/)). C9ORF72 lies on the minus strand of chr9 ([NCBI Gene 203228](https://www.ncbi.nlm.nih.gov/gene/203228)), so the GRCh38 plus strand reads the same repeat as GGCCCC.

Stranger's pre-mutation band is everything between the two thresholds; it is wider than a clinical intermediate range at some loci. At FMR1 it covers both the gray zone and the premutation below. At HTT, Stranger's full mutation starts at 36, but 36 to 39 is the reduced-penetrance range of GeneReviews: such a count can cause Huntington disease, but not in everyone who carries it. `og summary collect` marks a sized HTT count of 36 to 39 as reduced penetrance in `summary.json`, from `assets/str_penetrance_ranges.tsv`. Both step 24 and the Nextflow report read the same table ([how to read it](results/structural-and-repeats.md#how-to-read-expansionhunter-output)). `setup.sh` also writes `reference/strchive-<version>/str_ranges.tsv`, one row per locus with these two thresholds and STRchive's own intermediate range.

At AR (spinal and bulbar muscular atrophy, SBMA), the STRchive catalog's normal maximum is 34 and its pathogenic minimum 38, so Stranger reads 35 to 37 CAG as `pre_mutation`. GeneReviews calls 36 to 37 the reduced-penetrance range and 38 the start of full penetrance ([SBMA GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1333/)). `og summary collect` marks a sized AR count of 36 or 37 with that range and a review note. AR is on the X, so the note follows the number of copies ExpansionHunter sized: one copy (as in a male) may or may not cause SBMA; with two copies (as in a female) the allele is carried, and carrier females are usually not affected. A count of 35 keeps Stranger's grade alone.

At ATN1 (dentatorubral-pallidoluysian atrophy, DRPLA), the STRchive catalog has Stranger read 36 to 47 CAG as `pre_mutation`. GeneReviews calls these counts reduced in penetrance and usually milder, and they can expand when passed on ([DRPLA GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1491/)). `og summary collect` marks a sized ATN1 count of 36 to 47 with that range and a review note; 48 or more gets a note to confirm the expansion clinically.

At PPP2R2B (spinocerebellar ataxia type 12), the STRchive catalog has Stranger read 33 to 50 CAG as `pre_mutation`. Counts of 43 to 50 have been reported in people with SCA12, with reduced penetrance and no agreed diagnostic cutoff ([Srivastava et al. 2017](https://academic.oup.com/brain/article/140/1/27/2670174)). `og summary collect` marks a sized PPP2R2B count of 43 to 50 with that range and a review note; 51 or more gets a note to confirm the expansion clinically.

## FMR1 Clinical Zones

FMR1 (Fragile X) has four distinct clinical zones — the intermediate zone (45-54 repeats) is often omitted but clinically relevant:

| Zone | Repeats | Clinical Significance |
|---|---|---|
| Normal | <45 | In the normal CGG repeat size range. |
| Intermediate (gray zone) | 45-54 | Not affected. Expansion to a full mutation (>200 repeats) happens only on maternal transmission, and the chance from a gray-zone allele in one generation is very low. A gray-zone or premutation allele can also lengthen slightly when passed on by a father (who passes his X only to daughters). Genetic counseling recommended for carriers. |
| Premutation | 55-200 | Risk of FXTAS (tremor/ataxia, males >50), FXPOI (premature ovarian insufficiency). Offspring at risk of full expansion. |
| Full-mutation size range | >200 | Clinical testing can confirm the size and assess methylation, interruption patterns and mosaicism. |

## Command

```bash
./scripts/09-expansion-hunter.sh your_name male
# or: ./scripts/09-expansion-hunter.sh your_name female
```

The second argument (`male`/`female`) is **required** — it affects X-linked loci (FMR1, AR): males have one allele, females have two.

## Notes
- **Short reads only.** ExpansionHunter sizes a repeat from short reads of one length (spanning, flanking and in-repeat reads). On PacBio or Oxford Nanopore reads its sizes are not valid. So the step reads the BAM's read groups first (`og longread platform`). When one says `PL:PACBIO` or `PL:ONT`, the step does not run, removes the earlier results and writes `expansion_hunter/<sample>_eh_not_run.txt`. Step 9b then does not run either, and the report lists the step as not run, with the reason. TRGT (PacBio) and Straglr (ONT) size repeats from long reads ([long-read guide](long-read-guide.md)).
- Uses ExpansionHunter **v5.0.0** (`EXPANSIONHUNTER_IMAGE`)
- v5 CLI: `--reads`, `--reference`, `--variant-catalog` (JSON file), `--output-prefix` (auto-generates .vcf, .json)
- **Why STRchive, not a larger catalog.** STRchive lists the loci with a published disease link, each with the sources of its thresholds. Larger catalogs (tens of thousands of loci) are for research, have no thresholds, and would make step 9b's grades meaningless. Illumina has published no newer catalog than the bundled one (2021).
- **What the STRchive catalog cannot do.** The ungraded loci above still have repeat counts in the VCF. For a repeat longer than a read, the report may use a lower bound to identify a size range that warrants clinical confirmation. The motif count of step 9b reads the motif, never the size.
- **Read length limits what a read can span.** Fifty CAG units or 25 GGGGCC units fill a 150 bp read. These are theoretical ceilings. A spanning read needs flanking sequence on both sides, so the repeat must be shorter.
- **What the estimate means.** For an ordinary `Repeat`, treat an ExpansionHunter estimate near the library's fragment length as a lower bound. With a suitable custom catalog that defines FMR1 as a [`RareRepeat`](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/04_VariantCatalogFiles.md), ExpansionHunter can use additional reads to estimate a length beyond the fragment length. For an allele supported only by in-repeat reads, the OwnGenome report uses the lower end of the estimated interval as a lower bound.
- **Detecting a large C9ORF72 expansion.** Repeat-primed PCR can detect the expansion. It does not measure its size. A clinical laboratory can estimate the size with Southern blotting ([GeneReviews](https://www.ncbi.nlm.nih.gov/sites/books/NBK268647/)).
- **How well each allele was sized.** The VCF's `SO` field says which reads support each allele: `SPANNING` (reads cross the whole repeat, so it is sized), `FLANKING` (reads reach into the repeat from one side only, so the size is not determined) or `INREPEAT` (reads made only of repeat, so the allele is longer than a read). `ADSP`, `ADFL` and `ADIR` count the spanning, flanking and in-repeat reads, and `REPCI` gives the interval. An allele with no spanning and no flanking read but at least one in-repeat read rests on in-repeat reads only, so it is longer than a read and is read as `INREPEAT`, whatever its `SO` says. The report uses them: a `FLANKING` or `INREPEAT` allele, one with fewer than 2 spanning reads, or one whose interval reaches the pathogenic minimum is listed as not sized and never as normal ([how the report reads them](results/structural-and-repeats.md#str-expansions-step-9))
