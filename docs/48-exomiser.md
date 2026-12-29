# Step 48: Symptom-Driven Variant Ranking (Exomiser)

## What This Does

Ranks the genes and variants of one person's genome by how well they could explain a list of symptoms. You give the symptoms as Human Phenotype Ontology (HPO) terms; [Exomiser](https://github.com/exomiser/Exomiser) scores each rare coding or splice variant, and each variant on its [ClinVar whitelist](#what-the-clinvar-whitelist-keeps), by how damaging it looks, scores each gene by how closely its known diseases and animal models match the terms, and ranks the genes under each mode of inheritance. The step reports the top 10 ranks: gene, score, mode of inheritance, the variants behind the score, Exomiser's automated ACMG-style class for each (which counts the symptom match, see Output), and the same in plain words.

Opt-in: it runs only when you give HPO terms.

**This is a ranking to bring to a clinical geneticist, not a diagnosis.** A high score means the gene ranks high on the symptoms you gave together with its variants' scores. The analysis keeps variants whatever their predicted damage (`keepNonPathogenic`), so a strong symptom match can lift a gene whose variant looks harmless. Neither the variant score nor Exomiser's ACMG-style class classifies the variant: a clinical geneticist or laboratory does that. A high score does not show that the variant causes the symptoms. A low score or an empty list does not rule a genetic cause out.

## Why

The other steps report what is known to be pathogenic (ClinVar, CPSR) or what looks damaging (steps 23 and 31), with no idea why you are looking. When there is a question, such as a child with a set of symptoms or a condition that runs in the family, the useful order is the one that puts the genes that match those symptoms first. That is what Exomiser was built for: it combines the variant evidence with phenotype matching against human disease annotations and model organisms ([Smedley et al. 2015, Nature Protocols](https://doi.org/10.1038/nprot.2015.124); the cross-species matching, hiPHIVE, is [Robinson et al. 2014, Genome Research](https://doi.org/10.1101/gr.160325.113)). Its documentation reports that on 742 solved cases of the 100,000 Genomes Project the diagnosis was among the top 5 candidates in 94% of them, but only about 15% of the candidates in those top-5 lists were the diagnosis ([Exomiser 15.1.0, ACMG Assignment](https://exomiser.readthedocs.io/en/15.1.0/acmg_assignment.html)). Those were patients with a rare disease and a clinician's choice of terms; a healthy person's genome with self-chosen terms is a different setting.

## Tool

- Exomiser 15.1.0 (AGPL-3.0), command `exomiser analyse`, with Exomiser's exome preset: calls whose FILTER is `PASS` or `.` (no filter applied); variants with a UTR, intronic or intergenic effect removed (canonical splice-site variants stay); a 2% ceiling on the highest frequency in the populations searched (UK10K, and the AFR, AMR, EAS, NFE and SAS populations of gnomAD exomes and genomes; as in the preset, gnomAD's ASJ, FIN, AMI, MID and remaining groups are not searched, so a variant common only in one of them can pass as rare); REVEL, MVP, AlphaMissense and SpliceAI for pathogenicity; the inheritance filter, whose configured maximum frequency is lower for most modes: at most 0.1% under a dominant mode or for a homozygous variant under a recessive mode, at most 0.2% under the mitochondrial mode, and up to 2% only for each variant of a compound-heterozygous pair (a variant on the [ClinVar whitelist](#what-the-clinvar-whitelist-keeps) passes the effect filter and these frequency ceilings whatever its effect and frequency, but still has to fit the inheritance pattern of the mode); then the OMIM and hiPHIVE prioritisers.
- `og exomiser prepare` and `og exomiser report` (OwnGenome's Rust binary, [og](rust.md)): check the terms against the HPO release inside Exomiser's data, write the analysis file, and read Exomiser's variants table into the report.

The genome preset of Exomiser also scores non-coding variants, but it needs the separate REMM data and its regulatory features; this step does not install them.

A FILTER of `.` means no filter was applied, not that the call passed one. The pipeline's own VCF marks each call `PASS` or names the filter it failed. An imported VCF can hold `.` records: the bash step reads the VCF as given, and in Nextflow a VCF with some `PASS` records keeps its `.` records ([`--allow_unfiltered`](parameters.md) covers a VCF with none). Exomiser ranks such calls without a site filter from the caller, so check a candidate's call quality before trusting it.

## Docker Image

- `EXOMISER_IMAGE` (the `-bash` build of Exomiser 15.1.0), plus `OG_IMAGE` for the terms and the report

The `-bash` build is used because the plain `15.1.0` tag is distroless: it has no shell, and Nextflow needs one in the task container. Pinned in `versions.env`; [Image versions](versions.md) lists the current tags. The image is optional: `setup.sh --exomiser-data` pulls it.

## Data

Exomiser's hg38 and phenotype bundles include third-party data with their own terms. Review Exomiser's [data source notes](https://exomiser.readthedocs.io/en/15.1.0/advanced_analysis.html#pathogenicitysources) before installing, including the terms for REVEL and SpliceAI.

Exomiser's data release `EXOMISER_DATA_VERSION` (2602, from 13 May 2026), installed by

```bash
./scripts/setup.sh --exomiser-data ${GENOME_DIR}
```

into `${GENOME_DIR}/reference/exomiser-2602/`, with `2602_hg38/` (variant frequencies, pathogenicity scores, transcripts) and `2602_phenotype/` (HPO, disease and model organism annotations). The two zip files are 37 GB together (23.6 GB and 13.5 GB) and unpack to 58 GB (32.7 GB and 25.7 GB). Setup downloads and unpacks one at a time and deletes each zip once it is unpacked, so it needs about 72 GB free while it runs. Exomiser publishes no checksums, so `versions.env` pins the sha256 of each zip as we measured it on 25 October 2026 (`EXOMISER_HG38_SHA256`, `EXOMISER_PHENOTYPE_SHA256`). A broken download resumes when setup runs again. The 2602 release notes list Exomiser 14.0.0 to 15.0.0 as compatible; the 15.1.0 release notes name no change to the data format.

## Input

- `${SAMPLE}/vcf/${SAMPLE}.vcf.gz`: one sample, GRCh38
- the HPO terms, in `HPO` (bash) or `--hpo` (Nextflow)
- for the family mode, a step 38 folder (see below)

## Command

```bash
HPO=HP:0001250,HP:0001263 ./scripts/48-exomiser.sh your_name
```

With `run-all.sh`: set `HPO=...` and the run adds step 48, also when `TOOLS` lists other steps and leaves `exomiser` out (it is reported as skipped when the data is not installed, or when `TOOLS` names `exomiser` and `HPO` is not set). In the Nextflow pipeline: `--hpo HP:0001250,HP:0001263 --exomiser_data ${GENOME_DIR}/reference/exomiser-2602` (processes `EXOMISER_PREPARE`, `EXOMISER` and `EXOMISER_REPORT`). `--hpo` turns the tool on; `exomiser` in `--tools` without `--hpo` stops the run. With more than one sample in the samplesheet, name the person the terms describe with `--exomiser_proband`.

Exomiser gets 16 GB of memory by default (`EXOMISER_MEM`, in GB; Java's heap gets three quarters of it less 256 MiB, 11.75 GiB at the default; the smallest value, 4, gives 2.75 GiB).

## How to pick the HPO terms

An HPO term is an id like `HP:0001250` (Seizure) for one clinical feature. Find them in the [HPO browser](https://hpo.jax.org): search for the feature in plain words, open the term, and copy its id. The ontology is described in [Gargano et al. 2024, Nucleic Acids Research](https://doi.org/10.1093/nar/gkad1005).

- **Use the most specific term that is true.** `HP:0011304` (Broad thumb) matches better than `HP:0001172` (Abnormal thumb morphology). Exomiser gives credit for a near match, but a precise term separates genes better.
- **Give the features that stand out, usually 3 to 10.** A feature most people have, or one with an obvious other cause, adds noise rather than signal.
- **Leave out what is not there.** The step searches the terms you give; it does not read absent features.
- **Clinical notes help.** If a doctor has written the features down, the words in the notes are the ones to search the browser for. A clinical geneticist can choose the terms with you.

The step checks every term against the HPO release inside Exomiser's data. A term that is not HP: and seven digits, that the release does not know, or that it marks obsolete stops the step and says which (with the replacement the release names, if any). A term given by an old id that the release lists as an alternative is used under its current id, and the terms file keeps the id you gave. `${SAMPLE}_exomiser_terms.tsv` lists each term with its name, so you can check that the ids say what you meant.

## Family mode

With the genotypes of relatives Exomiser can tell which variants fit the way the condition runs in the family: a variant shared by an unaffected parent is less likely to cause a dominant condition, and a de novo one is more likely. Run step 38 on the family first, then:

```bash
HPO=HP:0001156,HP:0001363 EXOMISER_FAMILY=my_family EXOMISER_UNAFFECTED=mother,father ./scripts/48-exomiser.sh child
```

`EXOMISER_FAMILY` is the step 38 folder (`family.vcf.gz` and `pedigree.tsv`); the sample on the command line is the person the terms describe, marked affected. `EXOMISER_AFFECTED` names other members who have the condition, `EXOMISER_UNAFFECTED` those who do not, and everyone else is unknown, which Exomiser does not filter on. The pedigree of step 38 has no affected column, so the step asks rather than guesses. The PED file it writes is `${SAMPLE}_exomiser.ped`.

Before it ranks, the step runs step 38's relationship check again on that joint call. It stops when the data disagree with the pedigree, when the joint call was never checked, or when the pedigree of the sequenced members changed since. It also stops when the joint call holds other samples than the ones the last run of step 38 named, and after a run of step 38 that did not finish. An earlier ranking stays in place then. While step 38 or 39 runs on the family, the step waits for it. When the check refuses the family, a ranking that came from an earlier family run is moved to `<sample>/exomiser.refused-family/` (it replaces one moved there before), so a new report does not show it. What a run left that stopped before its ranking was complete goes to `<sample>/exomiser.refused-family.unfinished/`, and the complete ranking moved before stays. A move that was interrupted is finished by the next run of the step. A ranking of the person's own VCF stays, and so does any ranking when the check could not be made or when the pedigree changed. A run that passes the check removes the files of the earlier ranking before it prepares its own, so when the preparation fails, the folder holds no ranking. The Nextflow pipeline does not move anything here: a refused family ends the run, and a ranking published by an earlier run stays in `--outdir`. A `family.vcf.gz` that step 38 did not make is used with a warning.

In the Nextflow pipeline the family workflow of `--pedigree` makes the joint call, so one run does both:

```bash
nextflow run main.nf --input samples.csv --reference /path/to/GRCh38.fasta --pedigree pedigree.tsv --somalier_sites ... \
  --hpo HP:0001156,HP:0001363 --exomiser_data ${GENOME_DIR}/reference/exomiser-2602 \
  --exomiser_proband child --exomiser_family --exomiser_unaffected mother,father -profile docker
```

`--exomiser_family` ranks on the family's `family.vcf.gz` instead of the proband's VCF; `--exomiser_proband` must be a member of the pedigree, and `--exomiser_affected` and `--exomiser_unaffected` name the others, as above. The run stops at launch, before the joint call, if a name is not a member of the family, if one is both affected and unaffected, if the proband is unaffected, if `--exomiser_affected` or `--exomiser_unaffected` is given without `--exomiser_family`, or if `--exomiser_family` is given without a pedigree that holds the proband. These checks belong to step 48, which runs when `--hpo` names the symptoms: without `--hpo` the three options only draw a warning and change nothing. The PED is published beside the ranking as `exomiser/${SAMPLE}_exomiser.ped`, as in the bash step. Without `--exomiser_family` the run is the one on the proband's VCF, as before, and it publishes an empty `${SAMPLE}_exomiser.ped`: Nextflow never deletes a published file, so the empty one is what replaces the PED of an earlier family run in the same `--outdir`. An empty PED means no family.

### In the reports

The ranking table keeps Exomiser's `genotype` as it wrote it. In a family run the text and HTML reports say so in a "Family" line (the proband, who was taken as affected, who as unaffected, who was left without a status, and the order of the genotypes), and show each variant's genotype by member: `S1 0/0, SIB 0/1, DAD 0/1`. They take the members from `${SAMPLE}_exomiser.ped` beside the ranking. The step writes that file one line per sample of the VCF, in the VCF's order, and Exomiser 15.1.0 writes the genotypes in the same order (one per sample, as its VCF reader reads the `#CHROM` columns), so the names always match, whatever order the pedigree lists the members in. A genotype with another count than the PED's members is shown as Exomiser wrote it. A run on one person's VCF (or an empty PED) has no Family line and no names.

## Output

| File | Contents |
|---|---|
| `exomiser/${SAMPLE}_exomiser_top.tsv` | the top 10 ranks, one row per contributing variant: `rank`, `gene`, `moi` (AD, AR, XD, XR, MT), `exomiser_score`, `phenotype_score`, `variant_score`, `p_value`, `variant` (contig:position REF>ALT), `genotype`, `consequence`, `hgvs`, `acmg`, `acmg_evidence`, `disease`, `clinvar`, `max_frequency` (the highest frequency in the populations searched, with its source, or `none in the sources searched`; for a deletion of 50 bp or more, see Notes) |
| `exomiser/${SAMPLE}_exomiser.txt` | the same in words, with the terms searched and the note on what the ranking is; in the family mode each variant's genotype is given per member, by name (the `genotype` column of the table keeps Exomiser's value, one genotype per member joined by `:` in the order of `family.vcf.gz`) |
| `exomiser/${SAMPLE}_exomiser_terms.tsv` | the terms searched: `hpo_id`, `label`, `given_as` |
| `exomiser/${SAMPLE}_exomiser.ped` | the family mode's PED: one line per member of `family.vcf.gz`, in its order (family, id, father, mother, sex, status: 2 affected, 1 unaffected, 0 unknown). The Nextflow run on one person's VCF writes it empty; the bash step writes none |
| `exomiser/${SAMPLE}_exomiser.variants.tsv`, `.genes.tsv`, `.html`, `.jsonl` | Exomiser's own files, for the top 50 genes (`.jsonl`: one gene per line, with every disease match and its score) |

The scores run from 0 to 1. The phenotype score is how well the gene's known diseases and models match the terms; the variant score is how rare and damaging its variants look, for the gene as a whole: `variant_score` holds Exomiser's `EXOMISER_GENE_VARIANT_SCORE`, which repeats on each of the gene's rows, and one variant's own score is `EXOMISER_VARIANT_SCORE` in `.variants.tsv`; the Exomiser score combines three inputs, the phenotype score, the variant score and a probability of pathogenicity, with a model trained on solved cases of the 100,000 Genomes Project ([Exomiser 15.1.0, Interpreting the Results](https://exomiser.readthedocs.io/en/15.1.0/result_interpretation.html)). That probability comes from the ACMG evidence behind Exomiser's automatic class below, not from the class it reports: Exomiser computes it again without PP4 (the phenotype match, already in the phenotype score) and BS4, and averages it over the variants that contribute to the gene ([RawScoreGeneScorer](https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/analysis/score/RawScoreGeneScorer.java)). So a high rank and a pathogenic ACMG class share evidence: they are not two independent checks. A gene can appear once per mode of inheritance. A recessive rank (AR, XR) can rest on two heterozygous variants: in a run on one person, Exomiser counts any two such variants of a gene as compound heterozygous; in a family run with a parent of the affected person, it asks for one variant that can come from each parent. It reads no phase from the reads ([Jannovar's compound-heterozygous check](https://github.com/charite/jannovar/blob/master/jannovar-core/src/main/java/de/charite/compbio/jannovar/mendel/impl/MendelianCheckerARCompoundHet.java), which Exomiser uses). Two variants on the same copy (in cis) leave one working copy and do not explain a recessive condition. The words file marks such a rank, and both reports show its inheritance as "phase not read"; both parents' genotypes or long reads can show the phase. [Step 31](31-slivar.md) reads the phase of its own pairs from the reads where one read pair spans both. The p-value is Exomiser's estimate against random scores it draws afresh on every run ([CombinedScorePvalueCalculator](https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/analysis/score/CombinedScorePvalueCalculator.java)), so it changes slightly between two runs of the same VCF and terms; the scores and the ranks do not. Exomiser's table gives it to four decimals, so `p_value` reads `<0.0001` where that table writes 0.0000: the estimate is never zero. The `disease` column ("linked disease" in the words) is the gene's disease that matches the terms best under that mode of inheritance. When several match with the same top score, the report names the first by id: OMIM ids before ORPHA ids, and the lowest number first. It reads those matches from Exomiser's JSON file, so two runs of the same input name the same disease. The order says nothing about which of the tied diseases is more likely. Exomiser's own files can name another of them on each run ([AcmgAssignmentCalculator](https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/analysis/acmg/AcmgAssignmentCalculator.java) sorts on the score alone).

The ACMG class is Exomiser's automatic, partial use of the ACMG/AMP variant classification standard ([Richards et al. 2015, Genetics in Medicine](https://doi.org/10.1038/gim.2015.30)): it applies the criteria its data can decide, and Exomiser's documentation says it is not a substitute for a clinical geneticist's classification ([ACMG Assignment](https://exomiser.readthedocs.io/en/15.1.0/acmg_assignment.html)). Two of its criteria are not evidence about the variant itself. It adds PP4 at Moderate strength to a variant in any gene whose phenotype match to the terms given is above 0.6, and PP5 from a ClinVar pathogenic or likely pathogenic record (Strong at 2 stars or more) ([ACMG Assignment](https://exomiser.readthedocs.io/en/15.1.0/acmg_assignment.html)). ACMG/AMP gives PP4 only Supporting strength, and only for a phenotype a clinician finds highly specific for one genetic disease ([Biesecker et al. 2024, AJHG](https://doi.org/10.1016/j.ajhg.2023.11.009)); ClinGen advises against PP5 ([Biesecker and Harrison 2018, Genetics in Medicine](https://doi.org/10.1038/gim.2018.42)). So the same variant can read as uncertain significance with one set of terms and as likely pathogenic with another, and the symptom match is counted twice, in the score and in the class. The text file calls it Exomiser's automated ACMG-style class, keeps the criteria beside it (the table's `acmg_evidence`) and says this in its note. The text and HTML summary reports and the live page head the class "Exomiser automated ACMG-style class (includes your symptom match)", show the criteria Exomiser applied in brackets beside it (for example `LIKELY_PATHOGENIC (PM2, PP4)`), and say the same in their note, so you can see whether PP4 or PP5 raised a class. A summary collected from a ranking table written before the `acmg_evidence` column existed shows the class alone.

Both reports show the top ranks as their "Symptom-Driven Ranking (Exomiser)" section, with the terms and the note.

## What the ClinVar whitelist keeps

Exomiser has a whitelist of ClinVar variants, and the default settings of its image switch it on. OwnGenome does not change them. A variant is on the list when the ClinVar data of Exomiser's own release has it as pathogenic or likely pathogenic with 1 star or more. Pathogenic records with 0 stars and records with conflicting classifications are not on it.

A listed variant passes the effect filter, the 2% frequency ceiling and the lower ceiling of each mode of inheritance. It still has to fit the inheritance pattern: Exomiser checks the genotypes against the pedigree first and lifts only the ceiling of the mode ([InheritanceModeAnnotator](https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/analysis/score/InheritanceModeAnnotator.java)). So a deep-intronic, UTR or intergenic variant can appear in the ranking, and so can one above the frequency maxima. Its own variant score is 1. It is still removed when its FILTER is a failed one, or when its allele balance does not fit its genotype.

This was tested with Exomiser 15.1.0 and the ClinVar data of release 2602: ABCA4 chr1:94018445 C>T (deep intronic, pathogenic, 3 stars) is ranked, and C>A at the same position (pathogenic, 0 stars) is removed. Another image version can differ.

## Runtime

Not measured on a whole genome here. In CI (a 4-core GitHub runner, `EXOMISER_MEM=6`), one run of step 48 on Exomiser's test release took 24 to 30 seconds, for the Pfeiffer exome alone and for its family of four alike (see Notes). The full hg38 release reads far more data, so expect longer.

## Notes

- A VCF made from consumer-chip data ([chip data guide](chip-data-guide.md)) is ranked too: its calls have FILTER `.`, which the preset keeps, and no read depths. A rare variant called on a genotyping array is often a false positive ([Weedon et al. 2021, BMJ](https://doi.org/10.1136/bmj.n214)). On such a VCF `prepare` adds a `call_evidence` column to the terms file, `report` adds a `call_evidence` column to the top table with "Genotyping array call. Confirm with clinical testing" on every row, and the text and both reports add a note that the calls need clinical confirmation.
- What it does not see: structural variants, repeat expansions, mitochondrial heteroplasmy, and variants outside coding and splice regions. Variants with an intronic effect (including deep-intronic splice changes, whatever their SpliceAI score), in UTRs and between genes are removed before scoring, unless Exomiser's ClinVar data lists the variant as pathogenic or likely pathogenic with 1 star or more; those at the canonical splice sites, such as c.10+1G>A, stay. Steps 4, 9 and 20 cover the first three.
- A variant whose reference allele is 50 bp or longer, such as a coding deletion of that size, has another frequency source. Exomiser looks it up in its structural-variant database (gnomAD-SV, dbVar, DGV, GoNL and DECIPHER) and does not read the populations listed above for it ([VariantDataServiceImpl](https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/genome/VariantDataServiceImpl.java)). The frequency is that of the best match there. Exomiser weighs how alike the two are and how many people were typed, so the match can differ from the variant in its exact ends ([SvFrequencyDao](https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/genome/dao/SvFrequencyDao.java)). `max_frequency` then names that source (`GNOMAD_SV`, `DBVAR`, `DGV`, `GONL`, `DECIPHER`, or `UNKNOWN` when Exomiser does not name it), or reads `none in the structural-variant sources`, and the words say the same. The 2% ceiling and the limits per mode apply to this frequency too. An insertion written as its sequence has a short reference allele, so a long one is still looked up in the populations. A symbolic allele, such as `<INS>` or `<DEL>`, counts as structural whatever its reference allele: without a frequency it also reads `none in the structural-variant sources`. This rule is only about the frequency. It does not make this step a search for structural variants: the step ranks only what its input VCF holds, and a long deletion can be missing there. Step 4 looks for them.
- The result depends on the terms. Different terms give a different ranking; try a second set if the first is unsure.
- The bash step runs Exomiser with no network: the terms and the results stay on your computer.
- CI runs Exomiser for real, on Exomiser's own test release (hg19, 2.8 GB) and the Pfeiffer syndrome exome from its repository, with the four terms its documentation gives for it (`EXOMISER_DATA` and `EXOMISER_ASSEMBLY=hg19` point the step at that release; only CI sets them). The full hg38 release is too large for a CI runner. The case checks that FGFR2 ranks first with the planted variant, that unrelated terms lower FGFR2's symptom match, that in the family run marking the sibling without the variant as affected removes FGFR2 from the dominant ranks, and that the Nextflow modules write the same files as the bash step.
