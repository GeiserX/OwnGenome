# Bring Your Results into OwnHealth

## What This Does

[OwnHealth](https://github.com/GeiserX/OwnHealth) is a self-hosted health record for a household. It keeps lab results, documents, wearables and, for a genome, a short list of findings next to the rest of a person's record. OwnHealth runs no genome analysis. It reads one file that OwnGenome writes:

```text
${GENOME_DIR}/${SAMPLE}/facts/${SAMPLE}_genome_facts.json
```

`run-all.sh` writes it at the end of every run, after the reports. If step 24 (the HTML report) fails, it skips the file, because `summary.json` may then be an earlier run's. If `bin/og facts` fails, there is no file. `run-all.sh` removes an earlier run's file before the pipeline starts, so a failed or interrupted run never leaves a stale one to import by mistake. A run that stops at its own checks, for example on an unknown step in `TOOLS`, changes nothing: the earlier file stays, and it still matches the earlier run's results. The run's output says why the file was not written. A plain `nextflow run main.nf` does not write it yet: run the `bin/og facts` command under [Write the file by hand](#write-the-file-by-hand) on the folder the run published. The format is `ownhealth.genome-facts/v1`. OwnHealth owns that format and checks every file against it when you import. A file it refuses is not stored at all.

## Bring the file into OwnHealth

1. In OwnHealth, open **Import & review** and pick the person in the household list.
2. Click **Upload**, then **Choose files**, and select these files from the sample folder:
   - `facts/${SAMPLE}_genome_facts.json`
   - `vcf/${SAMPLE}.vcf.gz` and `vcf/${SAMPLE}.vcf.gz.tbi`
   - optional: `vcf/${SAMPLE}.g.vcf.gz` and `vcf/${SAMPLE}.g.vcf.gz.tbi`
   - for a chip file only: `vcf/${SAMPLE}_chip_sites.vcf.gz` and `vcf/${SAMPLE}_chip_sites.vcf.gz.tbi`

   **Choose an OwnGenome folder** does the same in one step: pick a folder that holds only these files, and OwnHealth sends every `.json`, `.vcf.gz` and `.tbi` in it.
3. Wait until the facts file shows **Imported** and the VCF files show **Attached**.
4. Open **Genome**.

The facts file names each VCF by its SHA-256, and OwnHealth keeps a copy that matches. With the VCF, OwnHealth can answer a variant lookup at any position. With the gVCF too, it can also tell "you match the reference here" from "this position was not read". For a chip, the site list lets it tell "your chip does not test this position" from "your chip tests it, but there is no call". `chip-to-vcf.sh` writes that list, so convert an older chip file again to get it. Without these files the import still works, but a lookup can only answer the positions the findings cite.

With secondary findings off, import the newly generated facts JSON on its own. It contains the filtered findings and omits the raw VCF links. A VCF you attach separately still permits raw variant lookups. See [Turn off secondary findings](results/secondary-findings.md#turn-off-secondary-findings).

OwnHealth 1.0.6 and earlier refuse the whole file when it holds a finding in a gene such as `C9orf72` or `C19orf12`, with the message "not an HGNC gene symbol". Update OwnHealth to a later version, then import the file again.

When you run the pipeline again on the same sample, import the new file. It replaces the older one for that sample. OwnHealth refuses a facts file that is already imported for another person.

## What the file holds

| Kind | From | What OwnHealth shows |
|---|---|---|
| PGx | PharmCAT ([step 7](07-pharmacogenomics.md)) and the CPIC lookup ([step 27](27-cpic-lookup.md)), CYP2D6 from the consensus of [step 36](36-pgx-consensus.md) | diplotype, phenotype, the drugs with a CPIC or DPWG guideline, each recommendation with PharmCAT's notes on its drug (such as the HLA-B\*15:02 prerequisite of the phenytoin dose). A DPWG recommendation text comes from PharmGKB (ClinPGx) annotations under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/): credit PharmGKB when you share it. CPIC text is [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) |
| HLA | the drug-related alleles of [step 8](08-hla-typing.md) | present, or not found in the WGS typing: never a clinical negative. Each finding says that short-read HLA typing is approximate and that a clinical HLA test is needed before the drug. A negative that OptiType did not confirm has low confidence |
| Monogenic, ACMG SF, carrier | the Pathogenic and Likely pathogenic hits of the ClinVar screen ([step 6](06-clinvar-screen.md)); a hit is filed under the gene the ACMG SF list reports it for. A hypomorph or pseudodeficiency allele of the carrier list is not a carrier or disease finding on its own, on one copy or on both, so it is left out and its gene is partly assessed. CYP21A2 Q318X (c.955C>T) is left out the same way, as the couple screen sets it aside: it often sits on a chromosome with a duplicated, working CYP21A2 copy, and carrier status needs CYP21A2 copy assignment that short reads cannot give. A carrier fact names the autosomal-recessive condition when ClinVar identifies one on the panel. If ClinVar's condition is unspecified, the export labels the panel hit as a possible carrier finding and leaves the disease unnamed. Explicit dominant conditions go to clinical review. X-linked heterozygous findings describe personal health and transmission implications. The export combines exactly two distinct variants from the autosomal-recessive carrier panel into one finding for clinical follow-up. Both variants must pass the export checks, belong to the same export category, and appear in the same saved carrier assessment that supports them on separate copies. Two pathogenic variants on separate copies of a recessive gene is the pattern seen in people who have the condition, so the combined finding says it can matter for the person's own health, not only for their children. The combined finding leaves the condition unnamed when either export record lacks a condition name, the names refer to different conditions, or inheritance differs. | the variants, their ClinVar review stars, and "a clinical test confirms this before any decision" |
| Structural variants and copy numbers | the same genes: class 4 and 5 deletions of [step 5](05-annotsv.md), the SMN1 and CYP21A2 copy counts and the named carrier deletions and recurrent regions of [step 35](35-paralogs.md), SMN1 from long reads (step 35b, on the same page). See [Structural findings](#structural-findings) | the position, the copies left, and "confirm it with a clinical test that measures copy number" |
| PRS | the polygenic scores of [step 25](25-prs.md) | the percentile, the PGS Catalog id, the share of the score's variants found. `value.effect_evaluated_in` lists the groups whose published odds or hazard ratio the report shows; `value.evaluated_in` holds the same list under its v1 name. Neither is every group the PGS Catalog evaluated the score in: a score evaluated by R2 or AUC alone lists none. Confidence is medium when 90% or more of the variants matched, the person's group has a published OR/HR shown and the match to the reference group is not low confidence, else low, and its basis says which |
| Risk markers | APOE from the traits panel ([step 42](42-traits.md)), Lp(a) from [step 46](46-lpa.md) | the genotype or the estimate |

Every finding carries where it came from (the tool and the database version), an evidence level and a confidence level:

- **Evidence:** E1 is a CPIC guideline gene or a ClinVar hit with 2 or more review stars. E2 is a ClinVar hit with 1 star or a replicated association. E2 also covers a PharmCAT call in a gene without a CPIC guideline (CYP3A4, for example). E3 is a ClinVar hit with 0 review stars (no assertion criteria provided, ClinVar's weakest review status), a single study, or a polygenic score.
- **Confidence:** high when the call passed its quality checks, medium or low when it did not, with the reason. A PGx call drops to medium when a site that defines it has a low genotype quality. CYP2D6 is high only when two callers agree. When Cyrius and PyPGx disagree, or agree on another diplotype than the one PharmCAT read, CYP2D6 and its drug guidance, also the guidance PharmCAT tied to it under another gene, are left out and the gene is partial. A polygenic score is at most medium, and low when its match to the reference group is low confidence. A run that started from a VCF, with no reads, caps a ClinVar hit and every other PGx call at medium and CYP2D6 at low. A ClinVar hit that the cDNA read check of step 6 flags is low, with the flag in its basis, and is never a carrier fact or part of a combined finding. A hit at a known lab-construct site keeps its level, with a note to check the reads, and a combined finding keeps that note. A ClinVar hit in a gene the coverage map marks `paralog` (step 16b could not read it, and it has a near-identical copy elsewhere in the genome) is at most medium, and its basis and summary say short reads may place the variant in the wrong copy. GQ and DP do not measure that. The check is per gene, not per position.
- **From a genotyping chip:** a disease, ACMG SF or carrier finding always has confidence `unconfirmed`, because a genotyping chip is often wrong about rare variants. The finding stays in the file, and a clinical test must confirm it. An HLA result is at most low, CYP2D6 low and every other PGx call at most medium. OwnHealth asks for these levels when `assay.type` is `chip`, and refuses the whole file without them. A run with reads has type `wgs` or `wes`, also when its VCF came from a chip, and follows the rules of that type.
- **Read check:** a ClinVar finding says in `read_check` whether the cDNA read check of step 6 looked at its reads: `clear`, `flagged` or `not_checked`, with the reason when it is not `clear`. A combined finding takes the more doubtful state of its two variants. `not_checked` lowers no level and removes no finding. The field is optional in version 1 of the format: a reader that does not know it can ignore it.
- **Files of an earlier run:** when a section's own file is new but another file it reads is from an earlier run, each fact of that section names the file in `limitations`. A value that comes from that file alone is left out: an exome's mean depth and callable shares, the two LPA genotypes, the KIV-2 splice variant, a ClinVar VariationID. The coverage rows that need such a number say `not_assessed` and why. An old file never raises the confidence of a fact: an old `clear` read check counts as `not_checked`. A warning in an old file stays, and so does a pypgx call that differs from PharmCAT's.
- **A PharmCAT report of an earlier run:** when step 07 did not finish in the last run, its old report stays on disk, and a step 27 made after it reads that report again. No PharmCAT or CPIC genotype, phenotype, drug guidance or data version is exported then. The coverage row of each such gene says `not_assessed` and why. A CYP2D6 call of steps 32 and 36 is left out too, and stays in the reports. Run steps 07 and 27 again to export them. The HLA facts come from step 08 and stay.
- **Call state:** a variant finding, a PGx call and an HLA result say whether they rest on the reference (`ref`) or on a variant (`alt`). A PGx call with an allele PharmCAT could not call, such as `*1/Unknown`, is `no_call`. A polygenic score has no call state. A male's ClinVar hit on chrX or chrY outside the pseudoautosomal regions (`assets/par_grch38.bed`) that the caller wrote as GT 1/1 is exported as hemizygous, GT `1`: he has one copy there. That needs every source that names a sex (the declared sex, step 16's and step 33's inferred sex) to say male, and neither to name an XXY or other sex-chromosome karyotype; otherwise, and for a heterozygous call, the caller's genotype stands. A PGx call is `ref` when both alleles are the gene's reference allele as PharmCAT 3.4.0 names it (`*1`, `Reference`, CYP2C19 `*38`, CFTR `ivacaftor non-responsive CFTR sequence`). NAT2 `*4` and CYP2C19 `*1` are variant alleles there, so they are `alt`. ABCG2, IFNL3 and VKORC1 also cite their one site with its genotype.

The file also holds a coverage map. It lists every gene of the ACMG SF list, the CPIC genes and the carrier panel, and any other gene with a PGx or HLA call (CYP3A4, for example). Each gene is marked as assessed, partly assessed or not assessed. A gene that is not fully assessed has a reason, for example low depth or a near copy of the region elsewhere in the genome. OwnHealth shows the map under the findings, so the reader can tell "no finding" from "not looked at".

The ClinVar screen counts a gene as assessed only when the run shows its reads were there: gene callability ([step 16b](16b-mosdepth.md)) ran and the genome's mean depth reached its floor of 10 reads. Without that, for example on a run from a VCF, its genes are not assessed. At a mean from 10 to 15 reads a gene keeps its state, and its row has a note that small-variant calls are less accurate there, so a negative result is weaker. Step 16b checks one by one only the hard-to-read genes of `assets/callability_genes.tsv`. A gene outside that catalog, such as TP53, is assessed on the mean depth only, and its row has a note that says it was not necessarily read well. On a genotyping array's calls (the summary marks the ClinVar screen `partial: genotyping array`), a gene the screen read is partly assessed, with reason `not_on_array`: the array typed only its preselected sites in the gene. On an exome the screen read only the capture targets (the summary marks it `partial: exome, limited to the capture targets`), so a gene it would count as assessed is partly assessed instead, whatever the depth, with the mark in its note. Each ClinVar finding of the file carries the same mark in its limitations. An HLA gene is assessed when T1K typed it, and not assessed when T1K did not; step 16b and the mean depth do not apply to it. A call that the file leaves out (see below) marks its gene as partly assessed, with a note that names the call. A gene with a PGx or HLA call is never marked not assessed: when the ClinVar screen cannot show the gene was read, the gene is partly assessed, because the call stands on the sites that define it. A PGx call where PharmCAT could not call one allele also marks its gene as partly assessed. So does a PGx call that step 27 marks ambiguous (possible diplotypes with different phenotypes): it is left out, because it is no single result. An MT-RNR1 result that step 27 marks unclear also marks its gene as partly assessed. It is not left out: the file has a fact with no call (`call_state` `no_call`), confidence `unconfirmed`, no phenotype and no drug guidance, whose summary says what was called and why it is unclear. So does a PGx call that step 27 marks incomplete (its phenotype names no changed function, and PharmCAT never read a position that defines one of its alleles): it is left out, because a normal call there is not proven. A non-normal call with such a position stays, with its phenotype and drug guidance, at medium confidence, and its gene is partly assessed with a note naming the positions. A VKORC1 call whose `-1639` genotype step 27 derived from the called rs9923231 alleles (PharmCAT 3.3 and later give VKORC1 no phenotype) keeps that genotype as its phenotype, spelled as a term the importer reads (`-1639 G/A`), and its limitations say that step 27 derived it. A PGx call can stand on its sites while step 16b or the carrier screen cannot show the rest of the gene was read. The gene is then partly assessed, and its row keeps their reason and callable share, for example "paralog" and 41%.

The file also says where the raw data is. `inputs` lists the files the run started from, each with its kind (`fastq`, `bam`, `cram`, `vcf`, `gvcf` or `chip_raw`), its absolute path on the machine that ran OwnGenome and, when the file can be read, its size. These are pointers: the file holds no hash and no content of them, and nothing is copied. OwnHealth shows the paths only in a version newer than 1.0.6. Version 1.0.6 imports the rest of the file and ignores `inputs`.

- The paths come from the samplesheet `run-all.sh` writes, `nextflow/samplesheet.csv` in the sample folder. They name what the last run read. A second run that reuses the BAM and VCF of the first names those, not the FASTQ files.
- A run from a chip VCF also names the vendor's raw file in `raw/`. When both `MyHeritage_raw_dna_data.csv` and `${SAMPLE}_raw.txt` are there, neither is named, because nothing records which one the VCF was made from.
- A path that is not absolute is left out, and the step log says so.
- With secondary findings off, the file has no `inputs`.
- A path can hold a name you gave a folder or a file. Look at `inputs` before you share the facts file with another person.

## Structural findings

A deletion in a gene of the carrier panel or the ACMG SF list goes into `structural_facts`, a list apart from `facts`. The file has that list only when it holds such a finding. An OwnHealth version older than the list ignores it, so the coverage row of the gene also says that a deletion or copy loss was found.

Each finding has a symbolic allele: `<DEL>` when a caller read the breakpoints, `<CN1>` or `<CN0>` when the run only counted copies. It also has the last base (`end`), the copies left (`copy_number`), the genotype, and a GA4GH VRS `ga4gh:CN.` identifier. For a counted gene, the position is where the copies were counted, not the ends of the deletion.

- **From step 5:** a class 4 or 5 deletion that cuts the gene, passed its caller's filter, has a full genotype and has no common look-alike in the population. Confidence is medium when two or more callers support it, else low.
- **SMN1:** one copy at exon 7 is a carrier finding, none is a personal one. Confidence is high when Parascopy and Paraphase agree, medium with one of them. When they disagree, there is no finding. With two or more copies there is no finding either, and the coverage row says that a carrier with both copies on one chromosome (2+0) is not ruled out.
- **CYP21A2, the named CFTR, HBB and GJB6 deletions, and the recurrent regions:** these come from read depth, so their confidence is `unconfirmed`. OwnHealth lists them, but gives a couple no 1-in-4 figure from them.

One changed copy of a recessive gene is a `carrier` finding. Two changed copies, an X-linked gene, or a second disease-causing change in the same gene makes it `monogenic_pathogenic`. An ACMG SF gene whose rule counts deletions (BRCA1, BRCA2, MLH1, MSH2 and LDLR) is `acmg_sf`. For any other ACMG SF gene a deletion is a finding only when the gene is also on the carrier panel.

Some calls cannot be stated as a finding. A duplication, an inversion, a CYP21A2 gene conversion, a deletion with a partial genotype and a common deletion are left out by name. So is a count of fewer than four alpha-globin genes, because it does not say whether HBA1 or HBA2 is missing. The coverage map then marks the gene as partly assessed, with the reason `sv_not_callable` and a note that names the call.

The same reason marks a gene whose structural variants the run did not read. When step 5 has no usable result, that is every gene of the two lists that would otherwise be assessed. An exome and a genotyping array get the same mark. SMN1, CYP21A2, HBA1 and HBA2 depend on step 35 instead, and get it when their copies were not counted. A result file from an earlier run counts as not read: its findings stay, with a limitation that says so.

## What OwnHealth does not show

- **The rest of the reports.** Structural variants and copy numbers of other genes, repeat expansions, mitochondria, runs of homozygosity, ancestry, haplogroups and the plain traits stay in the [HTML report](24-html-report.md). OwnHealth's format has no place for them yet.
- **Sensitive results, by default.** APOE, the ACMG SF cancer and cardiac genes and predictive neurological repeats are tagged as sensitive or adult onset. OwnHealth shows them as a locked row until the person chooses to reveal each one. A separate setting decides whether an agent may see them.
- **Adult-onset results for children.** For a person under 18, OwnHealth stores some results but does not show them. These are adult-onset and sensitive results, carrier status, and scores for adult-onset conditions. At 18 the person decides.
- **Words outside OwnHealth's terms.** A PGx phenotype or diplotype that OwnHealth's word list does not hold (for example "Uncertain Susceptibility") is left out of the finding; the call and its call state stay. PharmCAT's placeholders for "no phenotype" (`n/a`, `No Result`, `Indeterminate`) are left out the same way. The file keeps each call's `value.call_state`, but OwnHealth today takes the call state only from the sites a call cites or from a `*1` diplotype. Until it reads `value.call_state`, it can show a reference call such as CACNA1S `Reference/Reference` as `alt` and actionable.
- **Findings the file cannot place.** `og facts` leaves out a ClinVar hit without a gene name OwnHealth accepts, a variant whose reference base does not match the reference FASTA, a variant whose reference bases or neighbours fall in a masked stretch of the reference, and an HLA marker whose sample typing is unresolved. The HLA export checks the run's step 36 decision and any OptiType comparison. If T1K confidently observes a marker and the second allele is the only unresolved part of the call, OwnHealth keeps the positive observation and marks coverage partial. PharmCAT needs a complete diplotype for drug guidance. The coverage map and the step log `logs/ownhealth-facts.log` record incomplete or discordant results.

The findings are information for a personal record, not a diagnosis. A ClinVar hit is a lead to confirm with a clinical test, never a result to act on alone.

## Write the file by hand

`run-all.sh` runs this for you. To write the file again after a single step, first run step 24 again, because `og facts` reads the results from `summary.json` and only step 24 (or `generate-report.sh`) writes it fresh. Remove the earlier file first, so a failed step 24 leaves no file to import:

```bash
rm -f "${GENOME_DIR}/${SAMPLE}/facts/${SAMPLE}_genome_facts.json"
./scripts/24-html-report.sh "${SAMPLE}" && ./scripts/ownhealth-facts.sh "${SAMPLE}"
```

It needs `summary.json` (step 24 or `generate-report.sh` writes it), `og` (`./scripts/setup.sh --og` builds it, see [The Rust core](rust.md)) and the GRCh38 reference FASTA the run used, with its `.fai`. The script runs `og` in Docker, in the image `OG_IMAGE` of `versions.env`. It takes a few seconds for a whole genome: it reads `summary.json`, the PharmCAT report and the ClinVar hits, a few reference bases per variant, and hashes the VCF, the gVCF and a chip's site list.

The variant identifiers in the file are [GA4GH VRS](https://vrs.ga4gh.org/) 2.0 identifiers worked out on that reference. `og facts` refuses a reference that names none of GRCh38's chromosomes (`chr1` to `chrM`) or has one of a length other than GRCh38's. It cannot check every base, so give it the reference the run used.

The same command without the script, on the host. Give `--reference` the FASTA the run used: the default below, or the file `REF_FASTA` named for the run:

```bash
bin/og facts --sample "${SAMPLE}" --sample-dir "${GENOME_DIR}/${SAMPLE}" \
  --reference "${REF_FASTA:-${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta}"
```

A folder that `nextflow run main.nf` published has no samplesheet in it. Add `--samplesheet` with the file you gave to `--input`, and the facts file names that run's inputs too. A path there must be absolute to be named. When `og` runs in a container, `--host-dir` gives the sample folder's absolute path on the host, as `ownhealth-facts.sh` does.

Exit code 0 means the file was written, 1 a missing or unreadable input, 2 a wrong argument. The file is readable by its owner only.

## Files

| File | What it is |
|---|---|
| `assets/ownhealth/genome-facts.v1.json` | OwnHealth's schema for the file, copied unchanged |
| `assets/ownhealth/sensitive_genes.tsv` | OwnHealth's list of sensitive genes and their positions, copied unchanged |
| `assets/ownhealth/VENDORED.tsv` | the OwnHealth commit and SHA-256 of each copied file. A test fails when a copy changes |
| `assets/ownhealth/cpic_genes.tsv` | the genes with a CPIC guideline, for the coverage map |
| `assets/ownhealth/grch38_refget.tsv` | the GA4GH refget identifier of each GRCh38 chromosome, for the VRS identifiers. `scripts/ci/build-refget-table.sh` rebuilds it |
