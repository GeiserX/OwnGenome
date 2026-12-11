# Sample identity: design

One person's report must hold only that person's data. Today a file from another person can reach a report, or two people's files can be mixed into one result, and no step refuses. This note describes one shared check that refuses every swap the files can reveal, and the order in which it lands. A swap is detectable when a label names another sample of the run, when two inputs of one sample are two people, or when one person carries another sample's label. A file that was already another person's on its first run, under a plausible label, is not detectable (§3).

## 1. The problem

Every step trusts the sample label it was given (the samplesheet row or the folder name) and never asks the data whose it is. The defects have three shapes.

**A producer relabels its input without reading it.** It writes the declared label over whatever sample the input names.
- `modules/local/deepvariant/main.nf:73` calls a BAM whose read groups name two samples as one person. `scripts/03-deepvariant.sh:108` labels another person's BAM with the folder's sample.
- The same is at `scripts/03e-clair3.sh:105`, `04c-sniffles2.sh:97`, `52-vntyper.sh:52`, `50-mei.sh:134`, `17-cpsr.sh:110`, their modules, `modules/local/somalier/main.nf:64` and the silent Delly reheader (`scripts/19-delly.sh:70-81`).

**An intake accepts any single sample.** It counts sample columns and never compares the name with the declared sample or the other rows.
- `modules/local/vcf_precheck/main.nf:106` accepts a transposed VCF (sample A's file under row B), and a VCF with no sample column.
- `scripts/41-bloodtype.sh:68` combines a VCF from the second argument with RhD depth from the named sample's BAM.
- The same gap is in `og-bloodtype/src/genotypes.rs:167`, `og-steps/src/consumer/export.rs:1066`, `og-lookup/src/vcf.rs:101`, `og-ancestry/src/archaic.rs:940` (it counts columns only), `og-ancestry/src/project.rs:212` (zero columns pass) and `og-ancestry/src/paint.rs:206`. Only `og-steps/src/family/prepare.rs:95-110`, `og-summary/src/collect/phase.rs:473-483` and `og-reports/src/yprivate.rs:431-454` compare the name, each parsing `#CHROM` itself.

**A collector picks a file by a pattern that does not pin the sample, and ignores the sample the file names.**
- `og-summary/src/collect/group_c/repeats.rs:718` can take another sample's `*_eh_stranger.vcf` for HTT; `og-summary/src/collect/group_b.rs:676` can publish another sample's CPSR row; `og-summary/src/prs.rs:515` filters pgsc_calc rows by sampleset only.
- `og-summary/src/collect` holds 12 such patterns, plus loose matches: `pharmcat_at` (`group_b.rs:810-889`, the newest file in any folder wins), `og-summary/src/collect/two_hits.rs:527`, `og-summary/src/collect/group_c/cn.rs:295`, and `og-summary/src/collect/sections.rs:799` (the last PED row, unchecked).
- `og-steps/src/paraphase.rs:842-858` merges every `*.vcf` of the folder into this sample's table.

## 2. Fixed points

- A vendor BAM or VCF whose one sample name differs from the declared label stays accepted: the name passes through to outputs (`docs/nextflow.md:315`). Identity rests on genotypes and a logged alias, never on name equality.
- A genotype fingerprint can identify a person. It never goes into the sample folder, a log, the report, og-live, facts or an export.
- Chips, gVCF-only and VCF-only inputs, family runs, the standalone scripts and consumer exports keep working.

## 3. The primitive: a sample binding

A new crate, `rust/crates/og-identity`, owns every identity decision. Its callers are the CLI `og identity`, `scripts/lib/identity.sh` and `modules/local/identity/main.nf`. No other code compares sample names or parses `#CHROM` sample columns.

**The record.** One per declared sample: `.owngenome-identity/<sample>/binding.json` under `GENOME_DIR` for the scripts and under `params.outdir` for Nextflow, in a private folder (§6). It holds `declared`; `aliases` (each label the sample's inputs used, its role, the run that bound it, and whether another sample shares it); `anchor` (the input that first established the person, with its somalier sketch beside the record); and `inputs` (role, path, size, sha256 of the header text, sha256 of the whole file, label, verdict, and the digest of the sites panel of the run that bound it). It holds no genotypes. Only the anchor's sketch is kept.

**Label rules** cost a header read.
- BAM or CRAM: more than one distinct `SM` is refused; read groups that mix a named and an unnamed `SM` are refused; no `SM` binds as unlabelled, and somalier gets `SOMALIER_SAMPLE_NAME`. somalier names a VCF's or gVCF's sketch after its `#CHROM` column and ignores that variable (somalier.nim:244-245 in v0.3.7), so each extract runs in a folder of its own with `--sample-prefix`, and exactly one sketch must come out.
- Single-sample VCF or gVCF: exactly one sample column. Joint or family VCF: each roster member exactly once.
- The declared name or one of this sample's aliases passes. Another sample's declared name **in this run's roster** is refused: the rows are swapped. The roster comes first: a label an earlier run kept as this sample's alias is refused once it names another row.
- A label equal to another sample's alias, or to a declared name from an earlier run's record or folder, proves nothing: vendors stamp kits `sample1`, and `docs/vcf-first.md:42` suggests `LABEL=sample1`. The genotype rule settles it against that sample's anchor: same person refused, different person kept as a shared alias (logged), cannot tell follows question 1. Two chip-only samples skip the genotype rule and share the alias, logged.
- Any other label becomes a new alias: `NOTICE: sample 'B': binding input label 'KIT123' as an alias of 'B'`.

**Genotype rule.** somalier 0.3.7 (`versions.env:91`) and its 17,766 coding sites (`reference/somalier/sites.hg38.vcf.gz`; `setup.sh` installs it, `setup.sh --sample-qc-data` alone too, and a run gets it from `--somalier_sites` or `SOMALIER_SITES`). `somalier extract` sketches a BAM, CRAM, VCF or gVCF; `somalier relate` compares two sketches. The metric depends on what each side can say about a hom-ref site:
- **Dense** inputs know hom-ref: BAM, CRAM, gVCF. Dense against dense: same person at relatedness of at least 0.9 over at least 1,000 shared sites, the QC cutoffs (`og-summary/src/qc.rs:43,48`), which move into `og-identity`.
- A **variants-only VCF** leaves hom-ref unknown. Between two of them `ibs0` is always 0, so relatedness inflates: unrelated people reach 0.67 to 0.9 and siblings can pass 0.9. A whole-genome variants-only VCF is therefore compared with `relate --unknown`, which reads an absent site as hom-ref, as somalier's README asks for single-sample VCFs. `ibs0` then counts again, and the dense cutoffs apply.
- An exome or chip VCF (chip-to-vcf's `##source` line; the exome flag of the run) cannot use `--unknown`: an absent site there is uncovered, not hom-ref. Its comparisons are inconclusive and follow question 1, or question 7 for chips.
- Different person: at least 1,000 sites below 0.9, and the two sides share at most 80% of the sparser side's hets (`shared_hets` of the smaller of `hets_a` and `hets_b`); first-degree relatives, near 0.5, are different persons. Inconclusive: fewer sites, or more shared hets. `--unknown` imputes a site one side did not cover as hom-ref, so two files of one person that cover different sites score low: 500 shared hets plus 500 more on one side give about 0.67 with no opposite call. Hets are never imputed, so such a pair still shares nearly all of the sparser side's hets, while two people share about half (unrelated and first-degree, `tests/data/*.pairs.tsv`) and siblings about two thirds. A same-person pair whose files each hold more than a fifth of their hets outside the other's coverage still scores as two people: the run stops on it, and no wrong file is accepted.
- Every `relate` call gets `--sites`. `extract` stores allele counts in alphabetical A/B order, and only the sites file says which sites are flipped (REF is B). Without it, `--unknown` imputes a missing flipped site as hom-alt, which corrupts `ibs0` (`relate.nim:409-416, 470-476`, its warning at `:1174-1176`; `common.nim:44-50`). `FAMILY_RELATE` (`modules/local/somalier/main.nf:304`) omits it; without `--unknown` the flip swaps both samples alike, so its relatedness holds and only its hom counts are off. PR 6 adds it.
- `--unknown` gives every site a genotype, so `n` is always the full site count and its floor never fires. The floor that counts is what was observed: hets, which `--unknown` never imputes: it sets an unknown site to hom-ref or hom-alt only (`relate.nim:411-416`). Both verdicts also need at least 500 hets on each side (`hets_a`, `hets_b`), under either method. An empty VCF, or an exome VCF the run did not flag as exome, lands in inconclusive. A whole genome has thousands of hets at these sites; 500 is a floor, not a fit, and the e2e case checks HG002 to HG004 clear it.
- `--unknown` applies to a whole `relate` call, so each pair gets its own call with its own flag, in `identity_check` and in `IDENTITY_COHORT`.
- **One panel per comparison.** somalier stores a sketch as counts in the sites file's order and `relate` compares two sketches site by site (`somalier.nim:91-165`, `relate.nim`), so a sketch made on another panel, or on the same sites reordered, gives a score for the wrong loci. Each sketch keeps the digest of its panel: the sha256 of its sites in order, as `CHROM POS REF ALT` with `chr` dropped, so recompressing the file or naming the contigs `1` does not change it. Sketches on two panels are not related: the pair is inconclusive (question 1). An anchor whose own file comes back in a run with another panel is sketched again on it.
- **Contig names.** A VCF or gVCF that names its contigs `1` ... `22`, `X`, `Y` is supported (the input checks rename them to `chr1` ... before analysis), but it reaches the binding as supplied. somalier finds its records by the sites' contig names, so the extract gets a copy of the sites with `chr` dropped: the same sites in the same order, so the sketch compares with any made on the original.

The tests use pairs tables of one person, a parent, an unrelated person, a thin pair, one person on files of uneven or partly overlapping coverage, and two people on partly overlapping files; the e2e tests refuse HG002's BAM with HG003's VCF, accept it with HG002's own, and verify each GIAB trio member's own BAM and VCF, under `--unknown`.

The rule runs only when it can decide something: a second primary input of a sample (the VCF of a BAM+VCF row, a new file in a later run), an unlabelled input when an anchor exists, and a shared label. The first input sets the anchor: a file that arrived already swapped, with a plausible label, is not detectable on its first run.

**Output rule.** A file the pipeline wrote into the sample's folder must be at the exact path built from the declared name. If its format names a sample, that name must be the declared name, an alias, or a tool-made form of them (`bin/cpsr_sample_id`): VCF `#CHROM` (EH and Stranger, ClinVar hits, Manta, Delly, mito), CPSR `SAMPLE_ID`, PharmCAT `sampleId`, pgsc_calc `IID` (exactly one per sampleset), indexcov `sample_id`, Cyrius `Sample`, ROH column 2, TelomereHunter `PID`, paraphase's per-region VCFs.

**Stamps.** A bound input is reused only when its size, header sha256 and content sha256 (the whole file, where the genotypes are) all match the record, and the decision the record holds still stands under the run's policy. A decision made without a sites file, under the override, or on another sites panel is made again when the run has a sites file, has no override, or has another panel; one made by a comparison that ran and passed stands. Any other file is bound again.

## 4. API and call sites

**Rust (`og_identity`).** `bind::plan(&Request) -> Plan` (label rules, stamp, the comparisons needed); `bind::bind(&Request, &Evidence) -> Outcome` (genotype rule, record); `label::{vcf_label, member_columns, alignment_label}`; `genotype::from_pairs`; `output::check_label`. `SampleFiles` is the only way a collector opens a per-sample output: it builds the exact path from the declared name, runs that kind's content check and returns a `Bound<File>`. `FolderIndex` (`og-summary/src/collect/scan.rs:30`), the `read_dir` scans of `pharmcat_at`, `prs.rs`, `two_hits.rs` and `paraphase.rs`, and the `#CHROM` parsers of `og-bloodtype`, `og-couple`, `og-lookup`, `og-ancestry`, consumer export and family prepare move behind it.

**CLI.** `og` stays free of htslib, so the macOS build keeps the check; og reads BAM and VCF headers itself, and samtools gives a CRAM's.
- `og identity plan|bind --genome-dir G --sample S --role bam|cram|vcf|gvcf --input F [--header F] [--roster F] [--assay wgs|exome] --sites F|--no-sites [--allow-unverified]`: both take the run's policy, as the decision to reuse a record depends on it; `bind` adds `--sketch F` and `--pairs SAMPLE=F`.
- `og identity cohort` settles labels shared within one Nextflow run; `og identity compare PAIRS`; `og identity check-output --sample S --kind K FILE`.

**Bash.** `scripts/lib/identity.sh`: `identity_check` and `identity_row` run plan, somalier and bind; the step wrappers `identity_bind ROLE PATH` and `identity_pair BAM VCF` run them in the tools' images (`run_in --rw` on the private folder).
- Steps 03 to 03e and every step that takes a BAM or VCF from an argument or override call `identity_bind` first, step 41 with a second argument `identity_pair`. `companion-input.sh` and `chip-to-vcf.sh` call it at intake.
- FASTQ aligners (02, 02a, 02b, `ALIGN_MINIMAP2`) write `SM:` from the declared name; the BAM they make is bound after alignment, with the sketch step 33 already makes.

**Nextflow.** `IDENTITY_BIND` runs per row after `ALIGNMENT_PRECHECK` and `CRAM_TO_BAM`, on the row's primary inputs, the run's roster (`IDENTITY_ROSTER`) and the records under `params.outdir/.owngenome-identity/`. A BAM+VCF row runs the genotype rule before either file is released. Rows of one run that share a label have no anchors yet, so `IDENTITY_COHORT`, a barrier like `SOMALIER_RELATE_COHORT` (`workflows/bam_analysis.nf:308`), relates their sketches and settles them by the rules above. It ends with each sample's final status: a pair it accepts under the override, or keeps without a comparison, marks both samples' status files `inconclusive_override` or `not_checked` (the stronger caveat wins, and either beats `verified`), and the run log says so, like a row's own. Only then does it publish the status files and the records: a refused run leaves no new anchor in `.owngenome-identity`, so a retry is checked again. Analysis reads its inputs only from channels joined to the cohort's verdict. `DEEPVARIANT` and the other relabelling processes keep `--sample_name=${meta.id}`: once bound, the declared name is correct. This replaces the concordance on the open `sci2-bam-vcf-identity-check` branch. `sci29-bam-multiple-sample-readgroups` lands first, as it is; its check moves into the label rules, with its test kept, only after it is on main.

**Family runs.** Members' gVCFs are bound, then reheadered to the declared name at intake, so GLnexus columns, `scripts/38-family.sh:295` and `FAMILY_RELATE` keep exact member names.

## 5. Failure

An intake mismatch stops the step or run before any analysis, with exit 1. A collector mismatch withholds only that section: it shows "withheld: this file names another sample" on every surface, and the rest of the report is published. Each message gives labels and counts only, and what to do:

- `ERROR: sample 'B': aligned/B_sorted.bam has read groups for 2 samples (A, B). Split it with 'samtools split' and give each sample its own row or folder.`
- `ERROR: sample 'B': b.vcf.gz names sample 'A', which is another sample here. Check that the two samples' files are not swapped.`
- `ERROR: sample 'B': b.vcf.gz is not the same person as the sample's first input (relatedness 0.08 over 6,412 sites; 0.9 needed). Give B's own file.`
- `ERROR: sample 'B': too few shared sites (412 of 1,000 needed) ... rerun with --allow_unverified_identity; every report surface then names the override.`

"Verified" means a comparison of the sample's own inputs ran and passed; a shared label settled against another sample, or two chips sharing one, leaves a single input "one input". A pairing no comparison could run for keeps the input "not checked", even when it is the sample's first. A refusal deletes nothing and writes no result. A refusal needs a check that ran: a different person, or an inconclusive check without the override. Without a sites file the genotype rule cannot run: the label rules still apply, a pairing is accepted, and a WARNING says how to turn the check on (`setup.sh --sample-qc-data`, then `--somalier_sites`, or `SOMALIER_SITES` for the scripts). The status file, the reports (text and HTML), og-live and facts then show "not checked", worded apart from "verified" and from "inconclusive, accepted under the override"; none of the three reads as another.

## 6. Privacy

The private folder `.owngenome-identity/` is mode 0700. og-live skips dot folders (`og-live/src/runs.rs:118`); `publish-run.sh`, `og facts`, consumer export, the demo copy and `run_manifest.tsv` read only named files. `docs/nextflow.md` "Before you share outputs" names the folder. Messages print labels, counts and relatedness, never genotypes or the sketch's path. Containers run with `--network none` (`scripts/lib/common.sh:176`) and `GENOME_DIR` read-only (`:185`); the bind call gets `run_in --rw` (`:165`) on the private folder only. `SOMALIER` publishes `*.somalier` to `<id>/qc/somalier/` (`modules/local/somalier/main.nf:46`) and step 33 keeps its sketch there (`scripts/33-sample-qc.sh:94-110`): both move into the private folder.

## 7. Run-time cost

| Check | Cost |
| --- | --- |
| Label rules, output rule | A header or the first rows: milliseconds. |
| Stamp | One read of the file for its sha256 in `plan` and one in `bind`: seconds for a VCF, about a minute per 100 GB BAM each. |
| BAM sketch | `somalier extract`, about 3 minutes on one CPU at 30x (Pedersen 2020); only when the genotype rule applies, once per bound input. |
| VCF sketch; `relate` on two sketches | Seconds; under a second. |
| Nextflow | One task per row, one roster task, one cohort task. |

## 8. Enforcement

`scripts/ci/check-sample-identity.sh` runs in `guard.yml` after its `--self-test`, which plants each bypass in an archived copy of the tree and requires a failure (as `scripts/ci/check-name.sh` does). Exceptions are on an ALLOW list by file and line, with the reason.

1. **Relabels.** A line that sets a sample name (`--sample_name`, `--sample-name`, `--sample-id`, `--sample_id`, `-sample_name`, `SOMALIER_SAMPLE_NAME`, `reheader -s`, `SM:`) only in a script that calls `identity_bind` first, or a process whose input carries the binding. Allowed: the FASTQ aligners' `SM:` (no input label exists) and `SOMALIER_SAMPLE_NAME` in `identity.sh` and step 33 (unlabelled BAMs). Catches `deepvariant/main.nf:73`, `03-deepvariant.sh:108`.
2. **Script intake.** A step script that opens a BAM, CRAM, VCF or gVCF path from an argument, an override or `aligned/`/`vcf/` next to one calls `identity_bind` or `identity_pair` on it. Catches `41-bloodtype.sh:68`.
3. **Nextflow wiring.** In `main.nf` and `workflows/`, channels that feed analysis come from the cohort's verdict. Catches `vcf_precheck/main.nf:106`.
4. **Collectors.** In `og-summary`, `og-live`, `og-facts` and `og-steps`, a file pattern with `*`, a `read_dir` on a sample folder, or `FolderIndex` outside `og-identity` fails. Catches `repeats.rs:718`, `group_b.rs:676`, `paraphase.rs:842` and every other scan.
5. **Sample columns.** Splitting a `#CHROM` line into sample columns outside `og-identity` fails, in Rust and in shell. Catches `archaic.rs:940`, `project.rs:212`, `paint.rs:206`.
6. **Content checks.** A table test runs every `SampleFiles` kind on a fixture that names another sample and requires a refusal; a kind without a fixture fails. Catches `prs.rs:515` (two IIDs in one sampleset).

## 9. Rollout

Stacked PRs in landing order, each under 90 files with tests and goldens. Every instance test fails on main and passes with its PR.

| PR | Scope | Tests it adds |
| --- | --- | --- |
| 2 `og-identity` | Crate, CLI (plan, bind, compare), the core of `identity.sh`, `IDENTITY_ROSTER` and `IDENTITY_BIND`, not wired | Label rules (two SM, mixed SM, zero and two columns, roster collision, new alias); `compare` on one person, parent, unrelated and thin pairs tables; the metric per pair type (`--unknown` only for whole-genome VCFs, inconclusive for exome and chip); `--sites` on every relate call; the het floor (an empty and a wrong-contig VCF inconclusive under `--unknown`); no sites file: a pairing accepted as not checked, with the WARNING, a roster collision still refused; two people with one vendor label accepted, the same person refused, a roster collision refused, an old record's declared name settled by genotypes; record round trip; stamps: a same-header, same-size file with other genotypes is bound again; a pairing bound without sites is checked once the run has them, one kept under the override is checked again without it; a reordered panel is another panel, and an anchor on another panel settles nothing; a saved alias that names a row of a later run is refused; a first input against an unsketched holder stays not checked; uneven and partly overlapping coverage of one person inconclusive, two people on partly overlapping files different; a VCF with contigs named `1` verified; no sketch path or genotype in any message |
| 3 Nextflow intake | After `sci29-bam-multiple-sample-readgroups`, without copying its check. Wire `IDENTITY_BIND` and `IDENTITY_COHORT`; `VCF_PRECHECK` refuses zero samples; BAM+VCF rows; the identity status in the report head (text and HTML), og-live and facts (`qc.identity`, `assets/ownhealth/genome-facts.v1.json:66`); the `.somalier` move | Two-SM BAM refused (deepvariant/main.nf:73); transposed rows refused, a vendor label accepted (vcf_precheck:106); two rows sharing a placeholder settled by the cohort, and a pair it keeps under the override or without a comparison carried as `inconclusive_override` or `not_checked` through the status file, render (text, HTML), live and facts; a refused cohort publishes no record; e2e: HG002 BAM with HG003's VCF refused, with HG002's accepted, both with HG001's sites; not checked, verified and the override worded apart in the status file, render (text, HTML), live and facts, a test each; qc-2 and couple-carrier-1 under the override (their slices hold too few sites), qc-2's second row reheadered to a vendor label |
| 4 Script intake | `identity_bind` and `identity_pair` in steps 03 to 03e, the aligners (after alignment), `companion-input.sh`, `chip-to-vcf.sh`, step 41 and every override step; step 33's sketch moves and unlabelled BAMs get `SOMALIER_SAMPLE_NAME` | fake-docker: step 03 refuses a BAM labelled as another sample and accepts a new vendor label (03-deepvariant.sh:108); step 41 refuses another person's VCF (41-bloodtype.sh:68); a BAM without `SM` is sketched |
| 5 Collectors | `SampleFiles` in og-summary and og-steps, `phase.rs:473-483` included; drop the patterns and loose matches; withheld sections rendered as withheld on HTML, text and og-live (never hidden), and in facts as `coverage[].state = not_assessed`, `reason = other` with a note (`genome-facts.v1.json:90-96`); adoption for old folders (question 4) | another sample's Stranger VCF never sets HTT (repeats.rs:718); another sample's CPSR row withheld (group_b.rs:676); two IIDs refused (prs.rs:515); PharmCAT, Cyrius, indexcov, ROH, TelomereHunter, Manta, paraphase foreign-label cases; golden `cb-nf` and its render case, with `known.tsv` rows |
| 6 Other readers | og-bloodtype, consumer export, og-lookup, og-couple, og-ancestry (archaic, project, paint), og-reports `yprivate.rs:431-454`, family prepare with the reheader at intake, `FAMILY_RELATE` with `--sites` | Each refuses a column naming another declared sample, refuses zero columns, and accepts the sample's alias |
| 7 Enforcement | `check-sample-identity.sh`, its self-test, guard wiring | The self-test plants one bypass per rule |

## 10. Choices made

- **Somalier, not a new panel.** It is pinned and published, its sites are installed, the repo uses its cutoffs. Variants-only VCFs use the mode its README prescribes, or none.
- **Logged aliases, not approval prompts.** Accepting vendor labels is a product promise; roster collisions, anchors and genotypes catch the swaps labels can reveal.
- **Content digests, not signed receipts.** The failures are mix-ups, not forgeries, but a mix-up can keep a header and a size: the stamp reads the whole file.
- **Exact paths and a content check.** Either alone leaves a gap.
- **No sites file, no refusal.** Many runs have no sites file (a plain `nextflow run` without `--somalier_sites`, a VCF-only row in `run-all.sh`). Refusing their pairings would refuse users for a check they never turned on, and train them to pass the override. They get the label rules and a visible "not checked" instead; a refusal needs a check that ran.
- **Per sample, not per read group.** Contamination stays with VerifyBamID2. No genotype check tells identical twins apart: twins sharing a placeholder label are refused as one person, the override does not apply (it covers a pairing the genotypes cannot settle, question 1, not one they settle as the same person), and they reheader one file.

## 11. Open product questions (defaults chosen)

1. **Pairing the check cannot settle** (too few sites or hets, an exome or chip VCF, a holder with no record). Refuse, unless `--allow_unverified_identity` (`OG_IDENTITY_UNVERIFIED=accept` for scripts). Every surface then names the override. With no sites file the check does not run: the pairing is accepted as not checked (§5).
2. **Strict mode** refusing any alias? No option in this work.
3. **BAM without `SM`.** Accept as unlabelled; sketch it under `SOMALIER_SAMPLE_NAME`; the genotype rule applies when an anchor exists.
4. **Folders from before this change.** The first `og report` adopts the primary VCF's `#CHROM` name and the primary BAM's `SM` as aliases ("adopted"); a BAM-only folder adopts the `SM`. On a read-only genome folder it adopts in memory and writes nothing. It never refuses.
5. **Existing `.somalier` files in `qc/somalier/`.** The next run moves them into the private folder.
6. **The sites file** has no stated licence (somalier is MIT). Keep installing it, and say so in `docs/licences.md`.
7. **Chip-only samples.** A chip alone needs no genotype rule; two chips sharing a placeholder share the alias, logged. A chip paired with another source follows question 1.
8. **Shared vendor placeholder labels.** A label equal to another sample's declared name in this run is refused. A label equal to another sample's alias, or to a declared name from an earlier run, is settled by the genotypes against that sample's anchor (within one Nextflow run, by `IDENTITY_COHORT`): different people share the alias, the same person is refused, cannot tell follows question 1 (question 7 for two chips).
