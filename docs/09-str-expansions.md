# Step 9: Short Tandem Repeat (STR) Expansion Screening

## What This Does
Screens for pathogenic repeat expansions — a class of mutations invisible to both DeepVariant and Manta. In these diseases, a short DNA sequence gets repeated too many times. The repeated unit is most often 3 to 6 bases, but some loci of the catalog below have longer units: 12 bases at CSTB and VWA1, 24 at PRNP and 60 at MUC1.

## Why
Tandem-repeat expansions cause several dozen known diseases ([Hiatt et al. 2025](https://pubmed.ncbi.nlm.nih.gov/40140942/)), among them Huntington's, Fragile X, Friedreich's ataxia, ALS/FTD, myotonic dystrophy, and multiple spinocerebellar ataxias. Most are neurological or neuromuscular, but some affect the kidney (MUC1), the eye (TCF4, Fuchs corneal dystrophy) or the hands, feet and genital tract (HOXA13).

## Tool
- **ExpansionHunter** v5.0.0 (Illumina): multithreaded, with a bundled GRCh38 variant catalog of 31 pathogenic loci
- **The catalog: STRchive's 82 disease loci.** STRchive ([Hiatt et al. 2025](https://pubmed.ncbi.nlm.nih.gov/40140942/)) publishes every known disease repeat as an ExpansionHunter catalog, with the benign, intermediate and pathogenic sizes and the motifs of each locus in a second file. `setup.sh` downloads both files of `STRCHIVE_VERSION` (`versions.env`, checked against their sha256) and joins them with `og str catalog` (the `og` binary, `docs/rust.md`) into `reference/strchive-<version>/catalog.json`. A full setup installs it; `./scripts/setup.sh --strchive-data <genome_dir>` installs only it (about 0.5 MB). A new catalog takes the place of the installed one only after it has passed its checks. Without that file the step runs on the 31 bundled loci and says so in its log.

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
- **39 wrong regions are corrected.** STRchive's ExpansionHunter export gives these loci a region that makes ExpansionHunter count wrong. The converter replaces it with a published one and names the source in `RegionSource`. Two loci with thresholds still get no grade, RUNX2 and XYLT1. See [Counts that are not graded](#counts-that-are-not-graded).
- **Motif definitions** help interpret a repeat-size flag at RFC1 and SCA37 (DAB1). For the seven FAME loci and SCA31, `MotifOnly` tells [step 9b](09b-stranger.md) to count motifs in the reads without a size flag. GOLGA8A retains its motif definition for research and stays outside this count.

## Counts That Are Not Graded

STRchive's ExpansionHunter export gives 39 loci a wrong region. The region is not a whole number of repeats, starts inside a repeat, or takes in DNA beside it. ExpansionHunter then counts too many repeats, or misses the longer of the two copies. `og str catalog` corrects these regions when it builds the catalog. The catalog names the published source of each new region in `RegionSource`. When a later STRchive release corrects a region itself, the converter leaves that region alone.

**Two loci are still not graded: RUNX2 and XYLT1.**

| Locus | Why |
|---|---|
| RUNX2 | Two different repeats lie side by side. One public genome read 17/50 where its reads show 17. |
| XYLT1 | The reference genome lacks most of the repeat, so short reads cannot size it here. The catalog has a second record of the same repeat, `XYLT1_GCC`, which is not graded either. |

The report shows no count at these loci. A wrong count helps nobody, and a true expansion must not stand open on a page that keeps such results closed. ExpansionHunter's own files keep the count. "Not graded" is not "normal". With symptoms or a family history of one of these diseases, ask for a clinical test of that repeat. Step 9b's VCF still has Stranger's raw label for these loci (`STR_STATUS`); do not use it.

### If You Installed the Catalog Before This Correction

Step 09 and `run-all.sh` print a note when they run on an old catalog. A report made from an old count says so too. Do these steps in this order:

1. `./scripts/setup.sh --strchive-data <genome_dir>` builds the corrected catalog. It does not download the STRchive files again.
2. Run steps 09 and 9b again for each sample.
3. Make both reports again: first `./scripts/24-html-report.sh <sample>`, which writes the HTML report, then `./scripts/generate-report.sh <sample>`, which writes the text report.

Until then, the reports, the live page, the search and `og mcp` treat a count from an old catalog like this:

- **Not graded, no count shown:** AFF2, AR, COMP, FAM193B, FOXL2, PABPN1, PHOX2B, PRDM12 and ZIC2. All seven public genomes that we checked read COMP 6 and FOXL2 15, the disease thresholds, where their reads show 5 and 14. PRDM12 read as normal in 7 of 120 simulated carriers.
- **Graded, with a warning beside the results:** the other 30 loci. C9ORF72 is about 8 repeats too high there and JPH3 about 3. A longer copy can be missed: THAP11 read as normal in 1 of 102 simulated carriers.

The bundled catalog of 31 loci has its own regions, so this does not concern it.

### Where the Corrected Regions Come From

- **21 regions** are those of ExpansionHunter v5.0.0's own GRCh38 catalog.
- **16 regions** are those of the Broad Institute's [str-analysis](https://github.com/broadinstitute/str-analysis) catalog.
- **PABPN1 and PRDM12** follow the published way to count. The disease sizes count every alanine codon, GCN with any last base. GRCh38 has 10 at PABPN1 ([GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1126/)) and 12 at PRDM12 ([Chen et al. 2015](https://pubmed.ncbi.nlm.nih.gov/26005867/)). STRchive's PABPN1 region is one base longer, so a usual copy read 11, above the normal maximum of 10.

At TCF4, published regions differ in how many bases beside the repeat they take in. The disease sizes count CTG units only. The corrected region is the 24 CTG units of GRCh38, and STRchive's region has two more bases on each side.

Four more graded loci have a region that is not a whole number of repeats, and no published region fits their thresholds. GRCh38 lacks the disease motif at DAB1 and RFC1. The published sizes of TBC1D7 count its whole mixed repeat. The unit of EIF4A3 varies in length. These four keep STRchive's region.

### What We Checked

We ran ExpansionHunter on the corrected catalog in seven public genomes (HG001 to HG007, 30x). None of the nine loci above read higher than normal. COMP read 5, FOXL2 14, PABPN1 10 and ZIC2 15 in all seven. We also simulated 126 women with one expanded copy at every graded locus, and 48 men with an expanded copy at the X-linked loci. The two ARX loci lie close together, so each carrier has only one of them expanded. The same goes for the three HOXA13 loci.

**Not sized is not normal.** Some repeats of a disease size are longer than a short read, so ExpansionHunter cannot measure them. The report then says "not sized".

**This step does not find the FGF14 expansion (SCA27B).** It found none of our simulated carriers. If SCA27B is a question for you, ask for a clinical or a long-read test of FGF14, whatever this report says.

These are the simulated carriers that the report called "not sized". Every other carrier at a graded locus was found, and none read as sized and normal.

| Locus | Just past the disease threshold (102 women) | Far past it, longer than a read (24 women) |
|---|---|---|
| FGF14 | 102 | 24 |
| EIF4A3 | 73 | 14 |
| TBC1D7 | 45 | 0 |
| DAB1 | 15 | 0 |
| CBL | 2 | 0 |

The simulation has limits: 150-base reads at 30x and pure repeats. A lower depth or an interrupted repeat can give another result. A normal result does not rule out an expansion. If you have symptoms or a family history, ask for a clinical test.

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
- **Both lines need two exactly sized copies.** They say what a genotype does not hold ("no 5T copy", "no decreased-function copy"), so a count alone is not enough. Each line reads a record only when it has two copies, spanning reads sized both (`SO` is `SPANNING` for each), the record gives a count of spanning reads for each copy and each count is 2 or more (`ADSP`), and ExpansionHunter's interval for each copy is exactly its count (`7-7` for 7). A record with one copy, with no support type or one support type for two copies, with a spanning count missing for a copy (`8/.`), with no interval, or with an interval wider than the count (`5-7` for 7) reads "not sized" and gives that reason. One copy is never read as two copies of that length.
- Without the opt-in, both lines say the repeat was not sized and give the command that adds it: `STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>`.

`rust/crates/og-setup/tests/strchive_catalog.rs` checks each region against the GRCh38 sequence, `rust/crates/og-summary/tests/port_tests_summary.rs` checks the readings on made-up counts (a TG11-7T/TG11-7T sample is the red control of the 5T line), the e2e case `genotype-rule-rows-1-str-extra` sizes both tracts on made-up reads with ExpansionHunter 5.0.0, and the e2e case `str-extra-repeats-1-readings` runs step 09 and both reports on made-up reads and checks the lines.

The opt-in stays off by default: turning it on changes the catalog every run sizes, and the CFTR and UGT1A1 lines are readings of a modifier and of a PGx allele PharmCAT already calls, not expansions.

SLC6A4 5-HTTLPR, the serotonin transporter promoter length polymorphism, is not tested by any step, and both reports print a line that says so. CPIC's 2023 SSRI guideline ([Bousman et al. 2023](https://pubmed.ncbi.nlm.nih.gov/37032427/)) found that the data on SLC6A4 do not support its clinical use in antidepressant prescribing, so a result would carry no recommendation.

## Key Disease Thresholds

The thresholds step 9b grades with on the STRchive v2.28.0 catalog, in repeat units: Stranger calls a count up to the normal maximum `normal`, one in the pre-mutation band `pre_mutation`, and one from the full-mutation minimum `full_mutation`. `rust/crates/og-setup/tests/genome_str_ranges.rs` checks every row against the catalog. With `EH_CATALOG=bundled`, step 9b uses Stranger's bundled catalog, whose thresholds differ at some loci. ExpansionHunter's bundled catalog also counts two repeats only in part. At PABPN1 it counts the GCG run, 6 units on the reference, while the thresholds count all 10 units of (GCG)6(GCA)3GCG. In a series of 30 people with oculopharyngeal muscular dystrophy, four had (GCG)6 and an insertion after it ([PMID 16619122](https://pubmed.ncbi.nlm.nih.gov/16619122/)), which this count reads as the usual 6. So a PABPN1 count of 6 is not graded. Any other count is graded with the 4 missing units added: 7 is the allele now called 11, and 8 to 13 is the dominant range now called 12 to 17 ([Brais et al. 1998](https://pubmed.ncbi.nlm.nih.gov/9462747/)). At ATXN3 it leaves out the first 3 of 14 units ([PMID 41155132](https://pubmed.ncbi.nlm.nih.gov/41155132/)). The published ranges count them, so they are added too: 57 is graded as 60. The reports keep the count as it was measured and say what was added. `og summary collect` sees which catalog sized a record from its `RU` and `REF`. The STRchive catalog counts both repeats whole.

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

At JPH3 (Huntington disease-like 2, HDL2), the STRchive catalog has Stranger read 29 to 39 repeats as `pre_mutation`. The meaning of such a count is not known. GeneReviews lists these alleles as "of questionable significance": they might grow when passed on, or might cause HDL2 in some people, and HDL2 has not been reported in a person with fewer than 40 ([HDL2 GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1529/)). `og summary collect` marks a sized JPH3 count of 29 to 39 as `uncertain` with that note, and gives it no reduced-penetrance range. A count of 40 or more gets a note to confirm it with a clinical test.

Stranger's pre-mutation band is everything between the two thresholds; it is wider than a clinical intermediate range at some loci. At FMR1 it covers both the gray zone and the premutation below. At HTT, Stranger's full mutation starts at 36, but 36 to 39 is the reduced-penetrance range of GeneReviews: such a count can cause Huntington disease, but not in everyone who carries it. `og summary collect` marks a sized HTT count of 36 to 39 as reduced penetrance in `summary.json`, from `assets/str_penetrance_ranges.tsv`. Both step 24 and the Nextflow report read the same table ([how to read it](results/structural-and-repeats.md#how-to-read-expansionhunter-output)). `setup.sh` also writes `reference/strchive-<version>/str_ranges.tsv`, one row per locus with these two thresholds and STRchive's own intermediate range.

At AR (spinal and bulbar muscular atrophy, SBMA), the STRchive catalog's normal maximum is 34 and its pathogenic minimum 38, so Stranger reads 35 to 37 CAG as `pre_mutation`. GeneReviews calls 36 to 37 the reduced-penetrance range and 38 the start of full penetrance ([SBMA GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1333/)). `og summary collect` marks a sized AR count of 36 or 37 with that range and a review note. AR is on the X, so the note follows the number of copies ExpansionHunter sized: one copy (as in a male) may or may not cause SBMA; with two copies (as in a female) the allele is carried, and carrier females are usually not affected. A count of 35 keeps Stranger's grade alone.

At ATN1 (dentatorubral-pallidoluysian atrophy, DRPLA), the STRchive catalog has Stranger read 36 to 47 CAG as `pre_mutation`. GeneReviews calls these counts reduced in penetrance and usually milder, and they can expand when passed on ([DRPLA GeneReviews](https://www.ncbi.nlm.nih.gov/books/NBK1491/)). `og summary collect` marks a sized ATN1 count of 36 to 47 with that range and a review note; 48 or more gets a note to confirm the expansion clinically.

At PPP2R2B (spinocerebellar ataxia type 12), the STRchive catalog has Stranger read 33 to 50 CAG as `pre_mutation`. Counts of 43 to 50 have been reported in people with SCA12, with reduced penetrance and no agreed diagnostic cutoff ([Srivastava et al. 2017](https://academic.oup.com/brain/article/140/1/27/2670174)). `og summary collect` marks a sized PPP2R2B count of 43 to 50 with that range and a review note; 51 or more gets a note to confirm the expansion clinically.

At some loci, short reads can miss an expansion. The expanded copy then gives no usable reads, and ExpansionHunter reports the usual copy twice. So with either catalog, `og summary collect` does not grade a usual count at these loci: ATXN7 ([SCA7](https://www.ncbi.nlm.nih.gov/books/NBK1256/)), CSTB ([EPM1](https://www.ncbi.nlm.nih.gov/books/NBK1142/)), DAB1 ([SCA37](https://www.ncbi.nlm.nih.gov/books/NBK541729/)), EIF4A3 ([Richieri-Costa-Pereira syndrome](https://pubmed.ncbi.nlm.nih.gov/29112243/)), FGF14 ([SCA27B](https://www.ncbi.nlm.nih.gov/books/NBK599589/)), GIPC1 ([OPDM2](https://pubmed.ncbi.nlm.nih.gov/32413282/)), HOXA13, three tracts ([hand-foot-genital syndrome](https://www.ncbi.nlm.nih.gov/books/NBK1423/)), LRP12 ([OPDM1](https://pubmed.ncbi.nlm.nih.gov/40858832/)), PHOX2B ([CCHS](https://www.ncbi.nlm.nih.gov/books/NBK1427/)) and TCF4 ([FECD3](https://pubmed.ncbi.nlm.nih.gov/32735996/)). The list follows the `detection` texts of [STRchive](https://strchive.org/) v2.28.0 and the sources they cite. The reports keep the count, name these loci in one line and say that a clinical test made for the repeat can find an expansion. An expansion that was seen keeps its grade.

### A Usual Count Whose Interval Reaches the Disease Range

ExpansionHunter gives each count an interval. The count can be usual while the interval still reaches the pathogenic minimum. What the reports do then depends on the reads of that copy:

- **A read spans it.** The reports ask for a review of the size.
- **No read spans it, but the reads show more than the usual length.** That is the case when the count is above the normal maximum, or when one flanking or in-repeat read holds more units than that. The reports ask for a review here too.
- **The reads show nothing.** For example, DAB1 often has a count of 0 on both copies with an interval of `0-714`. The row then says "Not sized from short reads" and shows no count and no interval. It is not a normal result. ExpansionHunter's own files keep the numbers.

The live page and `og mcp` keep the first two closed until act results are opened. One long copy of a recessive repeat beside a clearly normal one makes no such finding. The units in each read come from `expansion_hunter/<sample>_eh.json`. Without that file, any flanking or in-repeat read of the copy counts as a sign of length.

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

The second argument (`male`/`female`) is **required** — it affects X-linked loci (FMR1, AR): males have one allele, females have two. ExpansionHunter takes this number from the argument, not from the reads. So `og summary collect` compares it with the sample's own sex checks (step 33's table and step 16's indexcov). When one of them reads another number of X chromosomes, for example a woman run as `male` or a 47,XXY sample, a count can hide a copy or join two into one. The repeats on chrX outside the pseudoautosomal regions are then not graded, and `chrx_not_assessed` gives the reason and what to run again. The same holds when step 16 read a whole genome and its copy numbers fit neither sex, for example a chrX number of 1.5. A slice or a panel, where step 16 reads no sex, holds nothing. A count that looked expanded stays in the list to review, as `uncertain`. Both reports and the live page show this. Without a sex check, the grades stay.

## Notes
- **Short reads only.** ExpansionHunter sizes a repeat from short reads of one length (spanning, flanking and in-repeat reads). On PacBio or Oxford Nanopore reads its sizes are not valid. So the step reads the BAM's header first (`og longread platform`). When a read group names a long-read platform (`PL:PACBIO`, `PL:ONT` and their other spellings), or an `@PG` line names a long-read aligner or basecaller (pbmm2, Dorado, Guppy, minimap2 with a long-read preset), the step does not run, removes the earlier results and writes `expansion_hunter/<sample>_eh_not_run.txt`. Step 9b then does not run either, and the report lists the step as not run, with the reason. TRGT (PacBio) and Straglr (ONT) size repeats from long reads ([long-read guide](long-read-guide.md)).
- Uses ExpansionHunter **v5.0.0** (`EXPANSIONHUNTER_IMAGE`)
- v5 CLI: `--reads`, `--reference`, `--variant-catalog` (JSON file), `--output-prefix` (auto-generates .vcf, .json)
- **Why STRchive, not a larger catalog.** STRchive lists the loci with a published disease link, each with the sources of its thresholds. Larger catalogs (tens of thousands of loci) are for research, have no thresholds, and would make step 9b's grades meaningless. Illumina has published no newer catalog than the bundled one (2021).
- **What the STRchive catalog cannot do.** The ungraded loci above still have repeat counts in the VCF. For a repeat longer than a read, the report may use a lower bound to identify a size range that warrants clinical confirmation. The motif count of step 9b reads the motif, never the size.
- **Read length limits what a read can span.** Fifty CAG units or 25 GGGGCC units fill a 150 bp read. These are theoretical ceilings. A spanning read needs flanking sequence on both sides, so the repeat must be shorter.
- **FMR1 and C9ORF72 are sized past the fragment.** STRchive lists every locus as a plain `Repeat`. ExpansionHunter sizes a plain repeat only up to the fragment length (about 300-500 bases), so a large expansion at either locus could appear smaller. For example, an FMR1 full mutation (>200 CGG) could appear to fall in the FMR1 premutation range. `og str catalog` gives these two loci the `RareRepeat` type and the off-target regions of ExpansionHunter v5.0.0's bundled catalog, so ExpansionHunter also counts the in-repeat read pairs the aligner put elsewhere and sizes them past the fragment ([ExpansionHunter's catalog format](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/04_VariantCatalogFiles.md)). Setup checks those regions against the reference `.fai`. A catalog written before this change, or an `EH_CATALOG` without them, still caps the two loci. For an allele that ExpansionHunter did not size from reads that span it, the report then says that a larger expansion cannot be excluded, even when Stranger did not run. It never calls the estimate a lower bound: the pipeline does not measure the fragment length, so it cannot tell whether an estimate sits at the cap. Re-run `setup.sh --strchive-data`, then steps 09 and 9b.
- **Detecting a large C9ORF72 expansion.** Repeat-primed PCR can detect the expansion. It does not measure its size. A clinical laboratory can estimate the size with Southern blotting ([GeneReviews](https://www.ncbi.nlm.nih.gov/sites/books/NBK268647/)).
- **How well each allele was sized.** The VCF's `SO` field says which reads support each allele: `SPANNING` (reads cross the whole repeat, so it is sized), `FLANKING` (reads reach into the repeat from one side only, so the size is not determined) or `INREPEAT` (reads made only of repeat, so the allele is longer than a read). `ADSP`, `ADFL` and `ADIR` count the spanning, flanking and in-repeat reads, and `REPCI` gives the interval. An allele with no spanning and no flanking read but at least one in-repeat read rests on in-repeat reads only, so it is longer than a read and is read as `INREPEAT`, whatever its `SO` says. At the 18 loci that the report grades with its own disease ranges (AR, ATN1, ATXN1, ATXN2, ATXN3, ATXN7, C9ORF72, CACNA1A, FGF14, FMR1, JPH3, LRP12, PABPN1, PHOX2B, PPP2R2B, PRNP, TBP and ZFHX3), an `INREPEAT` allele whose record gives fewer than 2 in-repeat reads (`ADIR`) contradicts its own support type: it is read as low confidence, not as an expansion and not as normal. The other loci, such as HTT and DMPK, keep Stranger's grade, and this count is not checked there. The report uses them: a `FLANKING` or `INREPEAT` allele, one with fewer than 2 spanning reads, or one whose interval reaches the pathogenic minimum is listed as not sized and never as normal ([how the report reads them](results/structural-and-repeats.md#str-expansions-step-9))
