# Multi-Sample Comparison Guide

Ran the pipeline on two or more people? This guide explains how to compare their results for carrier screening, family planning, and inherited disease investigation.

> **Privacy between the samples of one data directory.** The container of every step script gets the whole `GENOME_DIR` read-only at `/genome` (the references, the databases, and every sample's folder), and only its own sample's folder writable. So a container is not a confidentiality boundary between the samples of one data directory: any tool run for one person can read the other people's files. To keep two people's data apart, give each their own `GENOME_DIR`.

---

## Family analysis (step 38, opt-in)

When two or more related people are processed, step 38 analyses them together: one joint call, a check that the samples are the people the pedigree says, and for a child with a sequenced parent, which allele came from which parent. It runs only when you give it a pedigree; a single-sample run is not changed.

### The pedigree

A tab-separated file with a header line and one row per person ([`assets/pedigree.example.tsv`](https://github.com/GeiserX/OwnGenome/blob/main/assets/pedigree.example.tsv)):

```text
sample	sex	father	mother	partner
child_a	female	father_a	mother_a	.
father_a	male	.	.	mother_a
mother_a	female	.	.	father_a
```

`sample` is the sample name the pipeline uses. One row per sample you sequence, or will. `sex` is `male`, `female` or `unknown`. `father`, `mother` and `partner` name another person, or `.` (or empty) for none. A parent or partner named without a row of their own is a person who was not sequenced: a child's unsequenced father can still be named. Name every parent you know: two children who share a named mother and have no father named are checked as half siblings, so full siblings stop the step until their father is named for both. The step stops, before any work, when a column name is unknown, a person has two rows, a father is female or a mother male, someone is their own parent or ancestor, two people name different partners, the samplesheet's sex contradicts the pedigree's, a gVCF holds another sample name than its own, or fewer than two named people have a gVCF.

### Several families in one file

A families file is the same table with a leading `family` column, so one file says who is related to whom across all your samples ([`assets/families.example.tsv`](https://github.com/GeiserX/OwnGenome/blob/main/assets/families.example.tsv)):

```text
family	sample	sex	father	mother	partner
family_a	child_a	female	father_a	mother_a	.
family_a	father_a	male	.	.	mother_a
family_a	mother_a	female	.	.	father_a
family_b	partner_x	male	.	.	partner_y
family_b	partner_y	female	.	.	partner_x
```

A child is a row whose `father` or `mother` is filled; partners name each other. Each family gets its own folder, `$GENOME_DIR/<family>/` (or `<outdir>/<family>/` with `--family_name`), so a family name follows the sample-name rule, does not start with a dot (that would hide the folder) and is nobody's name. A file without the column is one family and reads exactly as before. On top of the pedigree checks, a families file stops before any work, naming the file and line, when the column is filled on some rows only, a person is in two families, a family name breaks one of these rules (also that of a family you do not run), a column is in the header twice, or a row names a parent or partner who has a row in another family. A person therefore belongs to one family: a child who has a family of their own appears in only one of the two.

### Running it

With a families file, `run-all.sh` runs the family steps for you:

```bash
export GENOME_DIR=/path/to/data FAMILIES=families.tsv GLNEXUS_PRESET=DeepVariantWGS
./scripts/run-all.sh partner_x male
./scripts/run-all.sh partner_y female
```

Use `GLNEXUS_PRESET=DeepVariantWGS` when all members have WGS gVCFs, as in this example. For verified exome or targeted capture gVCFs, use `GLNEXUS_PRESET=DeepVariantWES`. Step 38 requires the setting for a joint call because a gVCF path and the current sample's model do not identify every member's assay. `FAMILY_IBD_ONLY=true` uses an existing family callset and skips preset validation.

Each call processes its own sample only; the other members are never run as part of it. Before the pipeline starts, the sex given must be the one the file gives the sample (exit 2 otherwise). After the pipeline and before the reports, `og family plan` looks at what the family has under `GENOME_DIR` (each member's gVCF with its index, step 06's ClinVar hits, step 26b's panel) and writes `$GENOME_DIR/<family>/family_plan.tsv`, one row per analysis: `joint_call`, `trio_phasing`, `inheritance_map`, `shared_segments` (step 38) and `couple_carrier` per couple (step 39), each `runs`, `skipped` or `waiting`, with the reason in words. Step 38 runs when two or more members have a gVCF (a member still without one is left out and named); step 39 runs when both partners have ClinVar hits, with or without a gVCF (it never reads one). Otherwise the step is recorded in `logs/run_status.tsv` as `skipped (waiting: partner_y has no gVCF yet: run run-all.sh partner_y first)` for step 38, `skipped (waiting: partner_y has no ClinVar hits yet (step 06 writes clinvar/partner_y_clinvar_hits.vcf): run run-all.sh partner_y first)` for step 39, or `skipped (<reason>)`, so the first member's run waits and the last member's run does the family. When step 38 fails, step 39 does not run, and `run-all.sh` ends with an error. A step that ran is recorded `ok` or `failed`, with its log in `logs/38-family.log` and `logs/39-couple.log`. Run step 38 again by hand after a later member is processed if it ran without them.

By hand, from the scripts, once each member has a gVCF from step 03 (`<sample>/vcf/<sample>.g.vcf.gz`) and somalier's sites are installed (`setup.sh --sample-qc-data`):

```bash
GENOME_DIR=/path/to/data GLNEXUS_PRESET=DeepVariantWGS ./scripts/38-family.sh my_family pedigree.tsv
```

The results go to `$GENOME_DIR/my_family/`, a folder of its own: the family name follows the sample-name rule and may not be a sample's name. Without the second argument the step reads `$GENOME_DIR/my_family/pedigree.tsv`. The second argument may also be a families file: the step then copies it to `$GENOME_DIR/my_family/families.tsv` and reads the rows of family `my_family`, written out as `$GENOME_DIR/my_family/pedigree.tsv`. Step 39 takes the same two arguments.

In the Nextflow pipeline, give each member a samplesheet row and add `--pedigree pedigree.tsv --somalier_sites <sites.hg38.vcf.gz>`. A person processed earlier is a VCF row with the `gvcf` and `gvcf_index` columns; a row from FASTQ or a BAM is called in the same run and its gVCF is used. The family results go to `<outdir>/family/`, or to `<outdir>/<name>/` with `--family_name <name>`. `--pedigree` may be a families file: with one family it runs that family, with more `--family_name` names the one to run, and without it the run stops before any task and lists the families. `FAMILY_PREPARE` writes the same `family_plan.tsv` as `run-all.sh` does, for the members of the samplesheet.

When Nextflow calls every member in the same run, `--model_type WES --capture_bed` selects `DeepVariantWES`, and a whole-genome run selects `DeepVariantWGS`. If any family row supplies a gVCF, or the run sets `--intervals`, set `--glnexus_preset DeepVariantWES` or `--glnexus_preset DeepVariantWGS` from the input assay. Use WGS for a region sampled from WGS data. Verify the provenance of all gVCFs before choosing a preset. The two presets are tuned for separate assays, so use inputs from one assay per call.

The shared segments (item 6 below) need the phased reference panel and genetic maps of [step 26b](26b-ancestry-fine.md) (`setup.sh --ancestry-fine-panel`). Step 38 reads them from `ANCESTRY_FINE_DIR` (default `reference/ancestry_fine/<ANCESTRY_FINE_PANEL>`) and skips the segments with one line when they are not there; the Nextflow family workflow runs them when `--ancestry_fine_panel` is given. To add the segments to a family analysed before the panel was installed, without joint-calling again:

```bash
GENOME_DIR=/path/to/data FAMILY_IBD_ONLY=true ./scripts/38-family.sh my_family
```

`FAMILY_IBD_ONLY=true` first runs the relationship check again, from `members.tsv` and the somalier tables of the run that made the joint call. It stops, and leaves the earlier results as they are, when the check fails, when that run never got as far as somalier, or when the sex or a parent of a sequenced member or of an ancestor changed in the pedigree since: run the whole step again then. When the check fails, `relationships.tsv`, `sex_check.tsv` and `family_report.md` say so. When the pedigree changed, the check compares nothing: only `family_report.md` says so, and nobody's couple table or ranking is moved. Your own version of these three files goes to `previous/<time>/` before the check replaces it. A `family.vcf.gz` that step 38 did not make (no `members.tsv` beside it) is used with a warning that its samples were not checked.

If a family run was interrupted with an earlier version, run the family step again in full before you use a shared-segments-only run. An earlier version could leave the member list of the interrupted run beside the joint call of the run before, and the check cannot always tell. It warns when the samples in `family.vcf.gz` are not the sequenced members of `members.tsv`.

It reads the `family.vcf.gz` and `pedigree.tsv` the earlier run left in `$GENOME_DIR/my_family/`.

### What it does

1. **Joint call.** GLnexus (`GLNEXUS_IMAGE`) merges the members' DeepVariant gVCFs into `family.vcf.gz`. The VCF header records the preset in `##GLnexusConfigName`. It uses the other members' reference blocks to distinguish a reference genotype from a missing call. Step 38 gives the container 32 GiB by default. Set `GLNEXUS_MEM` in GiB to change it. The Nextflow `GLNEXUS` task also requests 32 GiB and can retry once at 64 GiB, up to `--max_memory`. Both pass a quarter of the effective container memory to `--mem-gbytes`, rounded down to a whole GiB with a minimum of 1. This gives RocksDB 8 GiB at the default limit and leaves the rest for GLnexus's allele and site tables.
2. **Relationship check.** somalier extracts each member's genotypes at its sites from the gVCF. Only reference blocks and records with a site's own two alleles reach it (`scripts/lib/somalier-gvcf-sites.awk`): somalier reads the first two allele depths of any record with `<*>` at a site, and DeepVariant writes `<*>` on its calls of another ALT too, so a call of another ALT at a site would count as reads of the site's ALT. Such a site is left unknown for that member. A reference block that starts one base after a site is dropped as well: somalier also looks one base past a site and would read the block as reference reads of it. A gVCF or sites file that does not decompress whole fails the step. `somalier relate` measures the relatedness of every pair: twice the kinship coefficient, where at each autosomal position one copy two people share from a common ancestor counts half and two shared copies count in full (1 the same person, 0.5 parent and child, who share one copy everywhere, or full siblings, 0.25 second degree, 0 unrelated). The pedigree gives the expected value. A pair must fall in the same degree as declared (bins at 0.707, 0.354, 0.177 and 0.0884); a declared parent and child must also be opposite homozygotes at under 1% of the sites, which siblings are not; a pair declared unrelated or distant must not measure first degree. somalier does not count a stretch that a child of related parents holds twice, so it measures less for that child than the pedigree says: about 0.32 instead of 0.375 for a child of first cousins and a grandparent of the shared line, about 0.57 instead of 0.75 for a child of full siblings and a parent. When that puts somalier's number in another degree, or beside a limit, the pair is judged by its distance from the number somalier should give. The same holds for a pair whose expected value is within 0.07 of a limit, such as three-quarter siblings (0.375). Up to 0.12 away, plus a third of the two people's summed inbreeding coefficients, a value in another degree gets a `WARNING:` line and the verdict `warn`, and the step goes on. Farther away it stops the step, and so does a value that reads as unrelated: below 0.0884, which is 0.088 or less in the three decimals somalier writes. This check cannot rule out that a close relative's sample is in such a place: a brother or sister of the right person often gives the same number, and when only two members are sequenced so can a grandparent, an aunt or an uncle. The warning says so, here and in `family_report.md`: check the samples. A pair declared third degree or more distant that measures in a more distant bin than declared gets a warning, not a stop, because relatedness at that distance varies widely. A pair that disagrees stops the step with exit 1, before any phasing, and `relationships.tsv` says which pair and why: two samples were swapped, or a pedigree line is wrong. A pair compared at fewer than 1,000 sites is reported as not checked. So is a pair somalier gave no relatedness for (`nan` or `inf`), a pair with no heterozygous call in either sample at the shared sites (`hets_ab` 0, where somalier writes a relatedness of 0 from no information), or counts that cannot be counts (negative, or more opposite homozygotes or more identical genotypes than sites): the reason names the value, a `WARNING:` line says it, and the step goes on. Under 1,000 sites the reason stays the number of sites, unless a count is negative. Declared full siblings who are opposite homozygotes at 1% of the sites or fewer, the pattern of a parent and child, get a `WARNING:` line and the verdict `warn`, and the step goes on. Opposite homozygotes are evidence, but the 1% cut has not been validated for siblings on somalier's sites across ancestries, marker coverage and parents who are related to each other (which lowers siblings' share), so it does not stop the run. Check that pedigree line.

   Relatedness alone cannot catch a swap that keeps every relationship: a father's and a mother's samples swapped, or a brother's and a sister's. So the check also reads somalier's `family.samples.tsv` and calls each sequenced member's sex from the reads by somalier's own rule: more than 10 chrX sites, with heterozygous over homozygous-ALT under 0.05 for male and over 0.4 for female, and then twice the chrY depth over the depth at its sites, at least 0.4 for male and at most 0.4 for female. A sex that differs from the pedigree's also stops the step with exit 1. The message names the likely swap: the other parent, or a sibling of the other sex. A member with no pedigree sex, too few chrX sites, or chrY depth that does not confirm the chrX reading (no chrY depth, a loss of chrY, a sex-chromosome aneuploidy or a mixed sample) is not checked: a `WARNING:` line says why, and the step goes on. The step's output lists each member's sex check.
3. **Phasing by inheritance.** For each child whose two parents are sequenced, WhatsHap (`WHATSHAP_IMAGE`, `whatshap phase --ped`) phases the family by inheritance alone; no reads are given. A site where the child and both parents are heterozygous stays unphased, because no genotype tells it. WhatsHap 2.8 also leaves every record with two or more ALTs unphased, even where the parents' genotypes tell (a `1/2` child of a `1/1` father and a `2/2` mother), so `family.phased.vcf.gz` and the report's count of phased sites cover sites with one ALT only. At a site with two ALTs, the inheritance table (item 4) still gives the allele from each parent where the genotypes tell it; a `1/2` child of two `1/2` parents stays `ambiguous`. WhatsHap writes the child's phased calls with the father's allele first. `family_report.md` counts the sites where the genotypes also give the origin and the first allele is the father's: a consistency check of the phase against the genotypes.
4. **The report.** For each child with a sequenced parent, `<child>_inheritance.tsv.gz` gives, at every site of the joint VCF where the child and a sequenced parent have a genotype, the allele from the father and the allele from the mother when the genotypes tell (`how` is `genotype`), or `ambiguous` (the available genotypes do not tell: both parents heterozygous like the child, or one parent heterozygous and the other not sequenced or not called) or `inconsistent` (a genotype error, a deletion or a new mutation). On chrX and chrY outside the pseudoautosomal regions a son's X comes from his mother and his Y from his father; the child's sex must be known there. The step passes `assets/par_grch38.bed`; `og family report` run by hand uses the same GRCh38 regions when no `--par-bed` is given, and stops on a BED that names none. A father has one X and one Y, so a call of his with two different alleles there is an artifact: on a son's Y the site is left out, and on a daughter's X the father's allele is not read from it (her mother's still is) and no de novo call is made there. chrM is left out. With one parent sequenced, the allele the other parent passed on is known wherever the sequenced parent is homozygous or differs from the child: that is the half of the unsequenced parent's genome the child carries, and `family_report.md` gives its share of the sites. The half the child did not inherit is not seen.

   De novo candidates (`de_novo.tsv`, a child allele neither parent has) are called only when both parents are sequenced. On chrX and chrY outside the pseudoautosomal regions a son's candidate needs only the parent who passes that chromosome on: the mother for his X, the father for his Y. The other parent may have no call there. A candidate is `pass` when all of these hold; otherwise it is `low`:

   - GQ 20 or more and depth 10 or more in the child and in each parent who passes the site on (both parents, except on a son's X and Y);
   - in each such parent, fewer than 2 reads and under 5% of the reads on the new allele (the parent's `AD`; a parent with no `AD` is not checked). A parent called homozygous reference with reads on the new allele can be mosaic for it;
   - when the child is heterozygous, 25% to 75% of the child's reads on the new allele;
   - the VCF does not mark the site failed: its FILTER is `PASS`, `.` (no filter applied, as GLnexus writes) or GLnexus's `MONOALLELIC`. Any other FILTER, such as `LowQual` in a VCF run by hand, keeps the candidate `low`, and `family_report.md` counts such candidates.

   Most candidates of a whole genome are genotype errors: confirm one that matters by another method.

   When step 23 (the clinical filter) ran for a child, every pair of its candidate variants the child carries heterozygous in one gene is listed in `compound_het.tsv`. A call with two different ALTs (`1/2`, as GLnexus writes a site with two ALTs) is heterozygous too: each of its ALTs that is a candidate counts on its own. Its two ALTs sit on different copies, so they are a pair in trans even when the parents do not tell which came from whom. The pairs are `in trans` when one came from each parent (both copies of the gene are hit), `in cis` when both came from one parent, `unknown` when the genotypes do not tell. An ALT that the only genotyped parent lacks is given to the other parent (not sequenced, or no call at the site) by exclusion, and its origin reads `mother (inferred)` or `father (inferred)`: it may also be new in the child, on either copy. So a pair that rests on an inferred origin is `unknown (other parent not genotyped)`, never `in cis`. It stays `in trans` only when the genotyped parent carries one of the two ALTs.

5. **The chromosome map.** For each child with a sequenced parent, `og family report` maps the stretches of each chromosome the child got from that parent. The joint VCF must be sorted by position: an unsorted one stops the report with exit 2, naming the two records. It reads the joint VCF's genotypes at the sites where the parent is heterozygous and the genotypes give the allele passed on. A genotype counts only with GQ 20 or more, depth 10 or more (DP, else MIN_DP) and no failed FT, the floors of a `pass` de novo candidate; a weaker call counts as no call, so a stretch where one member has few or no reads does not read as a crossover. When one of that parent's own parents is sequenced too, each such site also says which of the parent's two copies was passed on, the grandfather's or the grandmother's, and a switch from one to the other along a chromosome is a crossover. Without a sequenced grandparent the stretches say only "from this parent". With one, a stretch where too few sites tell the grandparents' copies apart for a segment still gets a row that says only "from this parent" (basis `parent`) when the parent's own sites make one. With one parent sequenced, the child's other copy is written over the same stretches as the copy that did not come from the sequenced parent.

   Isolated sites that point to the other copy are genotype errors or short gene conversions: a run of them becomes a segment of its own only with 20 sites or more over 500 kb or more; a shorter run is absorbed and counted in the segment's `discordant` column. A stretch with no informative site for 5 Mb (a centromere, a gap of the reference) is split there, and a stretch with fewer than 20 informative sites is left out. A segment starts and ends at its first and last informative site, so a crossover lies somewhere in the space between two segments. Autosomes are mapped, and chrX outside the pseudoautosomal regions from the mother only (a father passes his single X whole to a daughter, and none to a son). A child whose sex is `unknown` has no chrX mapped outside the pseudoautosomal regions, as in the report: one X or two decides what each parent passed on there. A section of `family_report.md` counts each child's segments, Mb and crossovers per parent.

   `<child>_dnapainter.csv` holds the same segments in the import format of [DNA Painter](https://dnapainter.com/help/import) (`Chr,Start,End,cM,SNPs,Match,Confidence,Group,Side,Notes,Colour,Ancestor`; `Side` is `paternal` or `maternal`; `Group` is the grandparent the segment came from, or the parent when no grandparent is sequenced, so each grandparent is painted as a group of its own; `Ancestor` is `1` when the group names a parent or grandparent, sequenced or not, as DNA Painter's format asks). Positions are GRCh38. DNA Painter's import page names no genome build, but DNA Painter itself works on build 37 (GRCh37): its chromosome lengths, centromeres and cM estimator use build 37 positions. So the segments land in the wrong place there, against its chromosome map and against matches imported from testing companies, which usually carry build 37 positions, unless they are lifted over to GRCh37 first. After the liftover, replace `Start` and `End` in the CSV, and change `GRCh38 positions` to `GRCh37 positions` in each row's `Notes`, so the note names the build the row is on. `cM` is left empty: no genetic map is used. Importing needs a DNA Painter subscription.

6. **Shared segments.** On each autosome the panel covers, the joint call's genotypes at the panel's SNVs (same position and alleles; the panel keeps at most one common SNV per 2 kb) are phased by Beagle 5.5 (`BEAGLE_IMAGE`; Browning, Zhou and Browning 2018, https://doi.org/10.1016/j.ajhg.2018.07.015) against the panel's phased genotypes. hap-ibd (`HAP_IBD_IMAGE`; Zhou, Browning and Browning 2020, https://doi.org/10.1016/j.ajhg.2020.02.010) then finds the segments each pair of members shares identical by descent, haplotype by haplotype, with its defaults: a segment of 2 cM or more on Beagle's GRCh38 genetic map. `og family ibd` merges a pair's segments into the stretches the two share, one copy or both, as consumer DNA sites show them. A phasing error breaks hap-ibd's segments, and a piece shorter than its 2 cM seed between two breaks is lost. Two people who share a copy are never opposite homozygotes (one 0/0, the other 1/1) bar a genotype error, so two stretches of a pair are joined when the markers between them hold at most one opposite homozygote, and a pair's first and last stretch reach the chromosome's first and last marker on the same test. The Browning lab, which wrote hap-ibd, joins segments by the same test with its `merge-ibd-segments` tool, in gaps under 0.6 cM (https://faculty.washington.edu/browning/refined-ibd.html). Here the gap has no length limit: two unrelated people are opposite homozygotes at several percent of the panel's common SNVs, and the panel holds about 200 of them per cM, so a gap of 1 cM or more with at most one is almost always a stretch they share. A shorter gap passes by chance more easily, but it is only ever a gap between stretches hap-ibd already found, or between one of them and the end of the chromosome. Per pair it gives the number of stretches, the total and longest cM, the cM where both copies are shared (IBD2), and the share of the analysed map (the cM between the first and last phased marker of each chromosome). The relatedness is (IBD1 / 4 + IBD2 / 2) / analysed cM, times 2, binned as KING bins it (0.707, 0.354, 0.177, 0.088, plus 0.044 for a fourth degree). Below 0.044 a pair reads `below the fourth-degree threshold` when its longest stretch is 7 cM or more, which is not the same as unrelated: second cousins (relatedness about 0.031) land there. Only a pair whose stretches are all shorter than 7 cM reads `distant or unrelated (short segments only)`. A first-degree pair sharing both copies over 10% or more reads as full siblings, otherwise as parent and child. Beagle fills in every genotype the joint call left missing, so the stretches of a pair with few real calls come mostly from the panel. A pair with a call in both members at under 80% of the markers kept for phasing gets no relatedness, and its `degree` says `not assessed` with the share. Unlike the relationship check this estimate does not stop the step and is never compared with the pedigree: compare its `degree` with the `declared` column. The live family page shows it as "IBD estimate" in each cell, and its ⚑ comes from the relationship check alone.

Two members marked as partners also get the couple carrier screen of [step 39](39-couple.md): `scripts/39-couple.sh`, or in the Nextflow pipeline the `COUPLE_CARRIER` process of the family workflow (with `clinvar` in `--tools`).

### Outputs

The Nextflow pipeline writes them to `<outdir>/family/` (`<outdir>/<name>/` with `--family_name`), step 38 to `$GENOME_DIR/<family_name>/` (with the `pedigree.tsv` it read, and `families.tsv` when it was given a families file).

| File | Content |
|---|---|
| `family.vcf.gz` (+ `.tbi`) | the joint call |
| `members.tsv`, `family.ped`, `trios.ped` | the pedigree as read, somalier's pedigree (every person, sequenced or not, with the parents the pedigree names, so somalier expects siblings or cousins whose shared parents were not sequenced to be related), WhatsHap's trios |
| `family_plan.tsv` | family, analysis, members, decision (`runs`, `skipped`, `waiting`) and reason, for each analysis of steps 38 and 39 |
| `pedigree.tsv` | the family's own rows (from a families file, without the family column). Steps 38 and 39 first move a `pedigree.tsv` or `families.tsv` with other content to `previous/<time>/`, and never replace one there. Nothing reads the files in `previous/`. The Nextflow pipeline started directly writes over it |
| `somalier/family.pairs.tsv`, `family.samples.tsv`, `family.html` | somalier relate's own tables and plot |
| `relationships.tsv` | each pair: declared relationship, expected and measured relatedness, opposite homozygotes, sites, verdict, reason and `run`, the mark of the run the check belongs to (the SHA-256 of the `members.tsv` it read). A run that stops on a pair writes it too; a run that ends before the check leaves none |
| `sex_check.tsv` | each sequenced member: the verdict (`ok`, `mismatch` or `not_checked`) of the sex the reads show against the pedigree's, the reason and `run`, as above. A run that the check stops writes it too; a run that ends before the check leaves none. Step 48 with `EXOMISER_FAMILY` runs the check again and writes this file and `relationships.tsv` anew, so it needs write access to the family's folder |
| `previous/` | the joint call, the phased call, the tables, chromosome maps, shared segments and reports that an earlier run left in this folder. A new run moves them here before it writes its own, so a run that is refused or stops leaves none of them as its own. Each run makes a folder of its own, `previous/<UTC time>/`, and replaces nothing there. The Nextflow pipeline never deletes these folders: delete the ones you do not need. Step 38 also moves `members.tsv` and somalier's tables. When it finishes, it deletes the files in its folder that it can prove it wrote and that nobody has changed since (their sha256 is in `.og-written.sha256`). A file you wrote or edited stays there, also when it has the name of one of the step's files (`family.ped`, `mum_segments.tsv`, a note in `ibd/`). The same holds for the couple tables of step 39. An earlier `pedigree.tsv` or `families.tsv` with other content always stays there. The couple screen stays in place, because it reads each partner's own calls |
| `family.phased.vcf.gz` (+ `.tbi`) | WhatsHap's phasing (only when a child has both parents sequenced) |
| `<child>_inheritance.tsv.gz` | allele from each parent, site by site |
| `<child>_segments.tsv` | the chromosome map: child, side, parent, chrom, start, end, length_bp, sites, discordant, ancestor (the grandparent, or `.`), basis (`parent and grandparents`, `parent`, or `other copy`) |
| `<child>_dnapainter.csv` | the same segments for DNA Painter's import (GRCh38 positions; DNA Painter uses build 37, so lift them over first and update `Start`, `End` and `Notes`) |
| `<child>_segments.svg` | the map drawn: per chromosome, the copy from the father above the copy from the mother |
| `de_novo.tsv`, `compound_het.tsv` | as above |
| `trio_sites.tsv` | each child: de_novo_sites, the child's variants where each parent who passes the site on has a call (`.` without both parents sequenced). `family_report.md`, written last, ends with the SHA-256 of this file and of `de_novo.tsv`, so a count of another report is not used |
| `family_report.md` | all of it in words, pair by pair and child by child. When the check refuses the family it holds only the pairs and the sexes that disagree. When the pedigree changed since the joint call, it says only that nothing was checked |
| `ibd_pairs.tsv` | each pair: declared relationship, expected relatedness, stretches, shared_cm, ibd2_cm, longest_cm, analysed_cm, shared_fraction, relatedness, degree (with the panel only) |
| `ibd_segments.tsv` | each shared stretch: the pair, chrom, start, end (GRCh38), cm, ibd2_cm |
| `ibd_report.md` | the shared segments in words |
| `ibd/` | step 38 only: the genotypes at the panel's SNVs, Beagle's phased VCF and hap-ibd's own output, per chromosome |

A verdict counts only for the run it belongs to. `og family prepare` writes a new `run` into `members.tsv`, and the live page, `family_report.md` and `ibd_report.md` use a verdict only when its mark fits that file. In a folder without the mark (written by an older version), or after a run that ended before its check, the page says that the check must be run again (step 38). When the check refuses a family, step 38 moves each member's couple table to `<sample>/couple.refused-family/` and the family ranking of step 48 to `<sample>/exomiser.refused-family/`. Only a complete result replaces one moved there before; the files of an unfinished one go to the same name with `.unfinished`. The sample's page, a new report and `og mcp` then say that these results are not shown, and why.

The couple screen and the family ranking show only while the family's folder holds one whole check that passed: `members.tsv`, a row in `relationships.tsv` for each pair of sequenced members and a row in `sex_check.tsv` for each of them, all with the mark of that `members.tsv`.

- **A new run of step 38 hides them until it ends,** also when the check before had passed, because the run first moves the old check to `previous/`. The files there are not read. When the run stops early, run step 38 again.
- **A folder of version 1.0.1** has no marks and no `sex_check.tsv`. Its results show when it has `members.tsv` and every pair, and no pair disagrees. Without `members.tsv`, run step 38 again.
- **A family that was never checked** shows its results. Step 39 can run alone.
- **Who is held.** Everyone whom the folder names, in every other family too, because the sample itself may be another person's. The ranking of step 48 is also hidden for everyone who shares a family folder with one of them, and so is a ranking of the person's own VCF: its files do not always say with whom it was made.
- **When a folder cannot be read** by the user that runs `og`, these results are hidden for everyone in the results folder. The terminal output of `og` names that folder. A folder whose name starts with a dot does not count here, because a disk can have hidden folders of its own with such a name.
- **The saved HTML report** of a person who is held: an older one stays closed on the live site until the check has passed. A new one, made with `./scripts/24-html-report.sh your_name`, has no family part at all, so it opens. It has no couple screen and no ranking of any family, also not one that the live page still shows, because the check of another family can hold it later. After the check has passed, that report says that a new one shows the family results. The text report stays closed until then.

### On the live site

The live site (`og live serve`) lists each family folder under `GENOME_DIR` as a run of its own, of kind `family`: any folder holding `members.tsv` or `pedigree.tsv`. The home page lists everyone by family, with a small pedigree and one tile per person. The family plugin (`rust/crates/og-live/src/family.rs`) serves the family page (`assets/live/family.html`, drawn by `assets/live/family-page.js` from `/runs/<family>/family.json`), a family report in five chapters opened by a lead ([Watch a run live](live-site.md)), and after them the plan and the family's reports:

- **I, the pedigree and members.** `og live family svg` (og-pedigree's layout) draws it from `members.tsv`, or from `pedigree.tsv` when step 38 has not run, each time the page asks. A square is a male, a circle a female, a diamond a sex not known. No symbol is shaded, because in a clinical pedigree a shaded symbol means an affected person and this drawing records no affected status. A sequenced person (with only `pedigree.tsv`, a person with a row of their own) is labelled `sequenced` under the name in the drawing, and the family page draws everyone else with a dashed outline. A line joins partners, and the children hang from it, one generation per row. It draws what the file declares; the relationship check below is what tests it, with each member's sex where the reads can tell it. Beside it, the members and the analyses step 38 planned (`family_plan.tsv`).
- **II, who is related how**: the relationship check (`relationships.tsv`) and the shared segments (`ibd_pairs.tsv`) as one grid of every pair, with ⚑ where the relationship check differs from the declared relation; the IBD degree reads as an estimate and is not flagged (a list of pairs on a phone). Below it, each member whose sex in the reads differs from the pedigree or could not be checked (`sex_check.tsv`). When a pair or a sex disagrees, step 38 stopped there, so the lead, this chapter and chapter IV say that the other family results in the folder are from an earlier run or were never checked. Without `sex_check.tsv` the check is not complete: the page names the file, says to run step 38 again and shows none of the results that rest on it.
- **III, the couple carrier screen**, per couple: how many genes `couple_<a>_<b>.tsv` lists as `shared`, as `x_linked` and as carried by one partner, each gene both carry with its chance per pregnancy (drawn as four children when it is the carrier pattern), the whole table, and a link to `couple_<a>_<b>.md`. A count of 0 is not an all-clear; the report says what the screen does not see.
- **IV, each child**: the stretches of `<child>_segments.tsv` painted per chromosome, the copy from the father above the copy from the mother, coloured by grandparent where step 38 could tell, else by parent; then the child's de novo candidates (`de_novo.tsv`) and compound-het pairs (`compound_het.tsv`, in trans first). Without `<child>_segments.tsv` the page shows `<child>_segments.svg`, or a line saying step 38 has not drawn one. For each child the page says whether step 38 assessed it: "none listed" only for a child it assessed (de novo candidates need both parents sequenced and in the joint call, compound-het pairs one such parent), with the reason. The de novo line also gives the number of sites compared from `trio_sites.tsv`. A child with 0 there was not assessed. For a family folder written before that file, the page says the number is not recorded. When `trio_sites.tsv` and `de_novo.tsv` are not the two files `family_report.md` was written with, the page says it cannot tell whether the child was assessed. Compound-het pairs come only from the child's step 23 candidates: a child whose run is on the site without `clinical/<child>_clinical.vcf.gz` was not assessed. When that file is newer than `compound_het.tsv`, or the child's run is not on the site, the page says it cannot tell whether the child was assessed, and why. Otherwise the page says why not. A missing de novo or compound-het file is named with the reason from `family_plan.tsv`, and a file that is a link out of the family folder is named as one, without showing where it points.
- **V, the members side by side**: each sequenced member's CYP2D6 calls, CPIC phenotypes, HLA types, haplogroups and every blood group system step 41 typed (ABO and RhD first, then Kell, Duffy, Kidd and the rest in step 41's order) from their `summary.json`, one column each. Blood groups are predictions from the DNA, not lab blood types, and a call of low or medium confidence says so in its cell (`A1 (low confidence)`); `.` where a member's summary has no such row, "no summary yet" for a member without one, and "summary not readable" for a member whose `summary.json` is not of the shape the report writes (the rest of the family page still draws). A value from a section older than its input (state stale in `summary.json`) is marked "(older than its input)" in its cell.

A person's page gets a Family card (`assets/live/plugins/family.js`) with a link to each family the person is in. The plugin asks `og live family` for the page data, the drawing and the list of files it may serve, and reads only those files; og reads the files the steps wrote, calls no other tool and computes no genetics. It serves only the pedigree it draws and the result files named above, at `/family/<family>/<file>`, behind the site's login; any other file of the folder, such as `family.vcf.gz`, is 404. `rust/crates/og-live/tests/family_layout.rs` checks the drawing on an invented family (`tests/fixtures/families_live/`), with a swapped parent as the control that must fail. `rust/crates/og-live/tests/family_page.rs` checks the family page's data on that family, and the painting, the de novo and compound-het tables and the side by side on the demo's invented trio (`tests/fixtures/live/demo/DEMO-FAMILY/`), each check with a planted mistake that must fail. `rust/crates/og-browser/tests/live_gate.rs` checks the family page on `og live serve` in Chrome: a child's closed line and its count once opened, a child who is a partner in another family, and a family file that cannot be read. On `tests/fixtures/families_live/` it checks the card, the pedigree, the couple screen's risk drawing, the trio and compound-het lines and the side by side.

```bash
og live family svg "$GENOME_DIR/my_family" > pedigree.svg   # the same drawing, without the site
```

### Limits

- The gVCFs must be DeepVariant's: the GLnexus preset reads DeepVariant's fields. The Nextflow pipeline stops before the joint call when a member's supplied gVCF has a call-pair record that names another caller.
- `run-all.sh` decides from the files under `GENOME_DIR`, not from whether a member's run succeeded: a member whose gVCF is there counts as ready. Step 38 runs on the members ready at that moment; a member processed later needs step 38 run again (the next member's `run-all.sh` does it, or `38-family.sh` by hand).
- In the Nextflow pipeline the folder is `family/` unless `--family_name` names it, also when a families file holds one family. One folder holds one family. The run compares its pedigree with the `members.tsv` in the folder, and counts the people without a row or a sequence too. When the pedigree leaves out a person of `members.tsv` and also names a person who is not there, the run stops, at launch or before the first family task, and replaces nothing in the folder. Give each family its own `--family_name`. If it is the same family with a person exchanged or renamed, move the folder away first. A family that only lost people, or only gained some, runs into its folder again.
- No reads are used for phasing, so an all-heterozygous trio site stays unphased, and a duo is phased only where the genotypes tell. WhatsHap does not phase a site with two or more ALTs; the inheritance table gives its parent of origin where the genotypes tell it, and marks it `ambiguous` where they do not (a `1/2` child of two `1/2` parents).
- somalier's relatedness is one number per pair for the whole genome. The chromosome map covers a child and its parents (and grandparents). Stretches shared by any other pair, such as siblings or cousins, come from the shared segments, which need step 26b's panel.
- The shared segments see only stretches of 2 cM or more, and only on the chromosomes the panel covers (chr1 to chr22). Phasing errors can split a long stretch into shorter ones, so the count of stretches can be too high and the longest stretch too short. Pairs from one endogamous population share many short stretches by chance. The degree estimate of a pair beyond the third degree is rough, and it is rough for any pair when fewer than the 22 autosomes are analysed.
- The chromosome map needs informative sites: a crossover is placed only between two of them, and with short reads and no sequenced grandparent nothing tells the parent's two copies apart. No genetic map is used, so lengths are in bases, not centimorgans. Two siblings with no sequenced grandparent are not compared with each other.
- Runtime on whole genomes has not been measured yet; the CI test runs the joint call on 2.45 Mb of the GIAB Ashkenazi trio, and the shared segments on all of chr20 of the same trio (GIAB's benchmark genotypes as the joint call, `FAMILY_IBD_ONLY=true`).

---

## Carrier Screening for Partners

The most immediately useful multi-sample analysis: checking whether both partners carry pathogenic variants in the **same recessive gene**. If both carry a pathogenic or likely pathogenic variant for the same autosomal recessive condition and both are heterozygous carriers, each child has a 25% chance of inheriting both pathogenic copies (1 in 4); the chance is higher when a partner has two (see below). Whether such a child is affected, and how severely, depends on the condition and the variants (some, such as HFE C282Y or mild CFTR and GJB2 alleles, often cause little or no disease); a genetic counsellor can say.


[Step 39](39-couple.md) does this for two partners of a pedigree: the recessive genes where both carry a change, counting ClinVar hits, Delly deletions of 50 bp or more over an exon (a long one only when read depth shows the loss, and none that matches a common deletion of AnnotSV's benign set), SMN1 copy loss and FMR1 and FXN expansions, the X-linked findings, and what the screen does not see. The cross-check below is the same comparison by hand, for ClinVar hits only.

### Quick Cross-Check

```bash
source versions.env   # from the repository root
PARTNER_A="sample_a"
PARTNER_B="sample_b"

# In a subshell that stops at the first error: a missing hits file or a failed
# query must not leave an empty gene list that reads as "no shared gene".
(
set -euo pipefail
for SAMPLE in "$PARTNER_A" "$PARTNER_B"; do
  # Each partner's ClinVar hits (step 6 writes them with ClinVar's GENEINFO),
  # with the call's GT, GQ and DP. --allow-undef-tags prints "." for a tag the
  # file does not define: step 6 copies CLNDN only when its ClinVar file has
  # it, so "." in the condition column means the condition is unknown.
  docker run --rm -v "${GENOME_DIR}:/genome" "${BCFTOOLS_IMAGE}" \
    bcftools query --allow-undef-tags \
      -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/GENEINFO\t%INFO/CLNSIG\t%INFO/CLNDN\t[%GT]\t[%GQ]\t[%DP]\n' \
      "/genome/${SAMPLE}/clinvar/${SAMPLE}_clinvar_hits.vcf" \
    > "/tmp/${SAMPLE}_clinvar_genes.txt"
  # GENEINFO is SYMBOL:GeneID, several joined by |
  cut -f5 "/tmp/${SAMPLE}_clinvar_genes.txt" | tr '|' '\n' | cut -d: -f1 \
    | { grep -v '^\.$' || true; } | sort -u > "/tmp/${SAMPLE}_genes.txt"
done

# Confirm each per-sample gene file is non-empty before reading the intersection
wc -l "/tmp/${PARTNER_A}_genes.txt" "/tmp/${PARTNER_B}_genes.txt"

# Find genes where BOTH partners have pathogenic hits
comm -12 "/tmp/${PARTNER_A}_genes.txt" "/tmp/${PARTNER_B}_genes.txt"
)
```

**If the recipe stops with an error, there is no result.** A partner's hits file is missing or unreadable, or the query failed. Rerun step 6 for that partner first.

**Before reading the result, check the `wc -l` line.** A gene file with 0 lines means that partner has no hit with a gene name, or the hits file is from an older run. An empty intersection then says nothing about carrier risk. Each file should list the genes of that partner's hits; rerun step 6 if it does not.

**If both gene files have lines and the intersection is empty:** No shared recessive carrier risk was found among the small variants in ClinVar. This is the most common result. It does not cover copy-number carriers such as SMA (see below).

**If genes appear in both lists:** The gene list does not show the condition or the genotype. For each shared gene, read its rows in `/tmp/${PARTNER_A}_clinvar_genes.txt` and `/tmp/${PARTNER_B}_clinvar_genes.txt` (for example `grep -w GENE /tmp/${PARTNER_A}_clinvar_genes.txt`). The columns are CHROM, POS, REF, ALT, GENEINFO, CLNSIG, CLNDN, GT, GQ and DP. Check each of these. The chances in point 4 apply only when points 1 to 3 hold for every variant they count, in both partners:
1. Both partners' variants are in the **same gene** (not just nearby genes)
2. Every variant counted, in each partner, is classified as **Pathogenic** or **Likely pathogenic** (not VUS) for the **same autosomal recessive condition** (ClinVar's condition, the `CLNDN` column). One gene can cause different conditions, some of them dominant; a shared gene name alone does not make a shared risk. `CLNSIG` is the variant's classification over all its conditions. When `CLNDN` lists more than one condition (joined by `|`), it does not say which classification goes with which condition: open the variant's ClinVar page and check that the classification for this condition (its RCV record) is Pathogenic or Likely pathogenic. A `.` in `CLNDN` means the condition is unknown: check the ClinVar page before going on
3. That condition follows **autosomal recessive** inheritance (check OMIM or ClinVar)
4. Each partner's genotype, **confirmed**. The `GT` column (after the condition) is the raw call. Step 6 keeps low-confidence calls among the hits: a genotype quality (`GQ`, the next column) below 30 or a depth (`DP`, the last column) below 10 by default (see [step 6](06-clinvar-screen.md)). Such a `1/1` can be a heterozygous call, or no variant at all. The chances below apply only to genotypes confirmed for both partners, by a clinical test, not to the raw `GT`. Both heterozygous (carriers; for example `0/1`, or `0|1` when phased, or `0/2` for the second ALT allele of a record): a 1 in 4 chance per pregnancy that a child inherits two pathogenic copies. A partner with two pathogenic copies, homozygous (for example `1/1`) or two different variants in the gene on different copies (in trans, which needs phasing or the partner's parents to confirm), passes one on to every child: 1 in 2 with a carrier partner, every child with another such partner. That partner may also be affected. Do not set such a pair aside: it is the higher risk. Whether a child with two copies is affected, and how, depends on the condition's penetrance. See a genetic counsellor.

### Common Carrier Genes

These genes frequently show up in ClinVar carrier screens. Being a carrier is very common. For your children, it matters when your partner carries a pathogenic variant for the same condition. A single MUTYH change can also matter for your own health (see its row):

| Gene | Condition | Carrier Frequency |
|---|---|---|
| CFTR | Cystic fibrosis | 1 in 25 (European) |
| GJB2 | Hearing loss (DFNB1) | 1 in 30 |
| HFE | Hemochromatosis | About 1 in 10 (C282Y) and 1 in 4 (H63D), Northern European |
| MUTYH | Colorectal cancer risk. A single MUTYH change can matter for your own colon screening if a parent, sibling or child had colorectal cancer: tell your doctor | 1 in 50 |
| HEXA | Tay-Sachs disease | 1 in 30 (Ashkenazi), 1 in 300 (general) |

The HFE numbers are the share of people with one copy of the variant (Milman et al., Ann Hematol 2004, doi:10.1007/s00277-004-0874-7). Two copies of C282Y is a different number: about 1 in 156 (UK Biobank, Pilling et al., BMJ 2019, doi:10.1136/bmj.k5222) to 1 in 280 (Denmark). Not everyone with two copies develops iron overload: in UK Biobank, 21.7% of the men and 9.8% of the women had a haemochromatosis diagnosis by the end of follow-up. H63D alone rarely causes it (Hanson et al., Am J Epidemiol 2001, doi:10.1093/aje/154.3.193).

Spinal muscular atrophy is not in this table on purpose. Most SMA carriers have one copy of SMN1 instead of two: a copy-number loss, not a small variant. ClinVar screening of a VCF cannot see it, so this check says nothing about SMA carrier status.

The opt-in [step 35](35-paralogs.md) (Parascopy) estimates SMN1 and SMN2 copy number from each partner's BAM. What it can and cannot say for a couple:

- **Assessed:** each partner's SMN1 copy number, with a quality. One partner with one SMN1 copy (quality 20 or more, filter `PASS`) is a likely carrier; both partners with one copy is the pattern that gives a 1 in 4 chance of an affected child.
- **Not assessed:** a "2+0" carrier, two SMN1 copies on one chromosome and none on the other, reads as two copies like a non-carrier; small variants inside SMN1; the other paralog genes (GBA, CYP21A2, HBA1/HBA2 and so on).

A result that matters for family planning needs a clinical SMN1 carrier test; ask for one that reports the 2+0 risk.

---

## Comparing Pharmacogenomics

PharmCAT results can differ dramatically between partners. Compare the HTML reports side by side for genes that affect commonly prescribed medications. HLA-A, HLA-B and CYP2D6 come from the BAM-based callers through step 36; CYP2D6 has a result only when pypgx and Cyrius (opt-in) agree, so a partner whose CYP2D6 reads `indeterminate` has no comparable result, not a normal one:

| Gene | One Partner is Rapid, Other is Poor? | Clinical Impact |
|---|---|---|
| CYP2C19 | PPIs, SSRIs, clopidogrel | Different SSRI dosing needed |
| CYP2D6 | Codeine, tramadol, psych meds | Codeine and tramadol: risk of serious opioid toxicity for ultrarapid metabolizers; little or no pain relief for poor metabolizers |
| NAT2 | Isoniazid, hydralazine | Slow acetylators get more side effects at standard doses |
| CYP2C9 | Warfarin, NSAIDs | Warfarin dosing differs |

---

## Parent-Child Analysis

If you have WGS data for a parent and child, you can investigate:

### Child and One Parent: a Record Comparison

A de novo variant is one that appeared for the first time in the child: neither parent carries it. A child has about 70 of them on average, more with an older father (Jonsson et al. 2017, https://doi.org/10.1038/nature24018), among 4 to 5 million variants. Finding them needs both parents: with both sequenced, [step 38](#family-analysis-step-38-opt-in) calls de novo candidates from a joint call of the trio, with genotype quality and depth checks.

One parent cannot identify de novo variants. The child got half of its genome from the other parent, so most of the child's variants that this parent lacks came from the other parent. The commands below list the child's records that have no matching record in the parent's file. That list is mostly what the child inherited from the parent who was not sequenced, plus calling errors, and only a few true de novo variants. A record missing from the parent's file is not a confirmed reference genotype either: a single-sample VCF has no record where the parent's reads were too few to call.

Both files are first cut to their `PASS` records whose genotype carries the ALT, one ALT per record. Step 03 keeps DeepVariant's `RefCall` records (sites the caller judged reference), and without this cut those would enter the comparison.

```bash
source versions.env   # from the repository root
PARENT="parent_name"
CHILD="child_name"
OUT="${CHILD}/vcf/not_in_${PARENT}"   # under GENOME_DIR
bcf() { docker run --rm -i -v "${GENOME_DIR}:/genome" -w /genome "${BCFTOOLS_IMAGE}" bcftools "$@"; }
mkdir -p "${GENOME_DIR}/${OUT}"

# Each sample's PASS records with the ALT in its genotype, one ALT per record
for S in $PARENT $CHILD; do
  bcf norm -m -any -Ou "${S}/vcf/${S}.vcf.gz" |
    bcf view -f PASS -i 'GT="alt"' -Oz --write-index=tbi -o "${OUT}/${S}.pass_alt.vcf.gz" -
done

# The child's records that the parent's file does not have
bcf isec -C "${OUT}/${CHILD}.pass_alt.vcf.gz" "${OUT}/${PARENT}.pass_alt.vcf.gz" -p "${OUT}/isec"
```

`not_in_<parent>/isec/0000.vcf` holds those records. Read it as the child's variants that this parent's file does not show, not as new mutations. Before you read anything into a record in a gene that matters, look at the parent's reads at that position, and confirm it by another method.

### Carrier Inheritance Tracing

If the child is a carrier for a recessive condition, you can inspect each parent at the site:

```bash
source versions.env   # from the repository root
FATHER="father_name"
MOTHER="mother_name"
GENE_REGION="chr13:20189473-20189473"  # Example: GJB2 position

for SAMPLE in $FATHER $MOTHER $CHILD; do
  echo "--- ${SAMPLE} ---"
  docker run --rm -v "${GENOME_DIR}:/genome" "${BCFTOOLS_IMAGE}" \
    bcftools view -r "$GENE_REGION" /genome/${SAMPLE}/vcf/${SAMPLE}.vcf.gz
done
```

This is a site inspection, not a parental-origin call:

- Compare alleles, not only the position and `GT`. One position can hold different variants: GJB2 c.109G>A and c.109G>T are both at chr13:20189473 on GRCh38. A parent shares the child's variant only when its record has the same `REF` and its `GT` selects the same `ALT`, with all files on the same reference build.
- No row, or a `./.` genotype, means unknown, not "not a carrier". These VCFs list variant sites only, so a missing row can be a reference call or no call at all. Only the joint call of [step 38](#family-analysis-step-38-opt-in) (`family.vcf.gz`) or the gVCF reference blocks tell the two apart.
- A shared allele does not show which parent passed it on when the other parent is not sequenced or also carries it. For parental origin, use the trio genotypes or the phased genotypes of step 38 (`<child>_inheritance.tsv.gz`).

---

## Structural Variant Comparison

SVs called by multiple callers in one person have lower false-positive rates. Sharing between family members is weaker evidence than it looks (see below). The commands list the Manta SVs two samples share at exactly the same positions:

```bash
source versions.env   # from the repository root
# Compare Manta SVs between two samples
# (Simple overlap check using bedtools-style comparison)
for SAMPLE in $PARTNER_A $PARTNER_B; do
  docker run --rm -v "${GENOME_DIR}:/genome" "${BCFTOOLS_IMAGE}" \
    bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\n' \
      /genome/${SAMPLE}/manta/results/variants/diploidSV.vcf.gz \
    > /tmp/${SAMPLE}_svs.bed
done

echo "Partner A SVs: $(wc -l < /tmp/${PARTNER_A}_svs.bed)"
echo "Partner B SVs: $(wc -l < /tmp/${PARTNER_B}_svs.bed)"

# Exact position matches (most stringent)
comm -12 <(sort /tmp/${PARTNER_A}_svs.bed) <(sort /tmp/${PARTNER_B}_svs.bed) | wc -l
echo "Shared SVs (exact match)"
```

**What the count means:** there is no expected number to compare it with. Most SVs in any genome are common in the population, so unrelated people share most of their common SVs, and relatives share more. The exact-position match also misses shared events: two calls of the same SV often differ by a few bases at a breakpoint, and the commands ignore the genotype. A shared call is not confirmation on its own: common SVs and recurring caller artefacts are shared by unrelated people too. A shared call adds confidence only together with its population frequency (for example gnomAD-SV), the quality of its evidence (split and paired reads, a second caller), and a genotype in each relative that fits how it was inherited.

---

## Mitochondrial Haplogroup Comparison

| Relationship | Expected mtDNA Result |
|---|---|
| Partners | Any haplogroup. Sharing a broad one is common by chance and is weak evidence for a shared maternal line |
| Siblings | Identical haplogroup (same mother) |
| Mother-child | Identical haplogroup |
| Father-child | Any haplogroup (mtDNA comes from the mother). Sharing a broad one is common by chance and is weak evidence for a shared maternal line |

A broad haplogroup is shared by many unrelated people: haplogroup H alone is carried by about 40% of people in much of Europe. A match between partners, or between a father and child, does not show that they are related.

If siblings have different mitochondrial haplogroups, first check the data: that the samples are who you think they are, the chrM coverage, contamination, and whether both calls go to the same depth of the haplogroup tree (one sample called H1, the other only H, is not a difference). Only when all of that holds can a real difference point to different biological mothers. The family run's relationship check above and somalier in [step 33](33-sample-qc.md) test relatedness, not identity: a swapped-in relative of the same degree passes them (a paternal half-sibling in place of a maternal one shares about as much). So confirm each sample against a trusted reference or the sample records before you read a sibling mtDNA difference. Paternal mtDNA inheritance is not a routine explanation: a large trio study traced the apparent cases it found to nuclear copies of mtDNA (NUMTs) passed on by the father.

The Y-chromosome haplogroup ([step 37](37-y-haplogroup.md), male samples) is the paternal counterpart: a father and his sons, and brothers, share it.

---

## Relative Telomere Content Comparison

Relative telomere content (step 10) can be compared only between samples of **similar age** from the **same specimen type** (saliva and blood differ), the **same library preparation** and the **same sequencing batch**; a shared platform alone is not enough:

- **Partners of similar age:** Telomere length varies widely between healthy people of the same age, and this measure also moves with library preparation and sequencing run. A difference between two people does not tell you why it is there, and it cannot be put down to lifestyle or stress.
- **Parent-child:** Not a similar-age comparison, so it falls outside the rule above. The parent will generally have shorter telomeres, and the difference follows the age gap only loosely, so it says nothing about either person.
- **Siblings:** Often similar, but a difference between healthy siblings is common and is not a finding. Clinical telomere tests (such as flow-FISH, compared with age-adjusted ranges) are for a doctor who suspects a telomere biology disorder from symptoms. They measure something different from this relative WGS estimate.

**Caution:** TelomereHunter's `tel_content` is a rough estimate. Only use it for relative comparisons between samples processed identically: the same specimen type, library preparation and sequencing batch. Do not compare with values from other labs, batches, papers, or sequencing platforms.

---

## What This Pipeline Cannot Do

- **Whole-chromosome phasing of one person** (which variants are on which chromosome copy): step 38 phases a child by inheritance, from the parents' genotypes, and [step 31](31-slivar.md#phase-of-each-pair-from-the-reads) phases a compound-het pair from the reads only when one read or read pair covers both variants. Phasing a single person over whole genes or chromosomes needs long reads or statistical phasing tools like Eagle2/SHAPEIT
- **Ancestry estimates**: one sample at a time. Step 26 projects each sample onto a 1000 Genomes panel and [step 26b](26b-ancestry-fine.md) estimates its admixture fractions and paints its chromosomes; neither compares two samples with each other, so read their outputs side by side
