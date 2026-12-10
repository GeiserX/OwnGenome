# Sample identity: design

One person's report must hold only that person's data. Today a file from another person can reach a report, or two people's files can be mixed into one result, and no step refuses. This note describes one shared check that makes that impossible, and the order in which it lands.

## 1. The problem

Every step trusts the sample label it was given (the samplesheet row or the folder name) and never asks the data whose it is. The defects have three shapes.

**A producer relabels its input without reading it.** It writes the declared label over whatever sample the input names.
- `modules/local/deepvariant/main.nf:73` calls a BAM whose read groups name two samples as one person.
- `scripts/03-deepvariant.sh:108` calls a BAM whose `@RG SM` names a different person, and labels the VCF with the folder's sample.
- The same pattern is at `scripts/03e-clair3.sh:105`, `scripts/04c-sniffles2.sh:97`, `scripts/52-vntyper.sh:52`, `scripts/50-mei.sh:134`, `scripts/17-cpsr.sh:110` and their Nextflow modules. It is also at `modules/local/somalier/main.nf:64` and in the silent Delly reheader (`scripts/19-delly.sh:70-81`).

**An intake accepts any single sample.** It counts sample columns and never compares the name with the declared sample or with the other rows.
- `modules/local/vcf_precheck/main.nf:106` accepts a transposed single-sample VCF, sample A's file under row B. It also accepts a VCF with no sample column.
- `scripts/41-bloodtype.sh:68` combines a VCF given as the second argument with RhD depth from the BAM in the named sample's folder. One person's ABO can then be shown with another person's RhD.
- The same gap is in `og-bloodtype/src/genotypes.rs:167`, `og-steps/src/consumer/export.rs:1066` and `og-lookup/src/vcf.rs:101`. Only `og-steps/src/family/prepare.rs:95-110` compares the name today.

**A collector picks a file by a pattern that does not pin the sample, and ignores the sample the file names.**
- `og-summary/src/collect/group_c/repeats.rs:718` can take another sample's `*_eh_stranger.vcf` over this sample's HTT call.
- `og-summary/src/collect/group_b.rs:676` can publish another sample's CPSR classification row.
- `og-summary/src/prs.rs:515` filters pgsc_calc rows by sampleset only. A second person's row in the same sampleset overwrites the score.
- `og-summary/src/collect` holds 12 such patterns in all, plus three loose matches (`pharmcat_at` at `group_b.rs:810-889`, where the newest file in any folder wins; `two_hits.rs:527`; `cn.rs:295`). Among them are Cyrius, HLA, ROH, TelomereHunter, Manta and indexcov. For indexcov, `sections.rs:799` takes the last row of the PED unchecked.

## 2. Fixed points

- A vendor BAM or VCF whose one sample name differs from the declared label stays accepted (`docs/vcf-first.md:92-99`, `docs/nextflow.md:315`). Identity rests on genotype evidence and a logged alias, never on name equality.
- A genotype fingerprint can identify a person. It never goes into the sample folder, a log, the report, og-live, facts or an export.
- Chips, gVCF-only and VCF-only inputs, family runs, the standalone scripts and consumer exports keep working.

## 3. The primitive: a sample binding

A new crate, `rust/crates/og-identity`, owns every identity decision. It has three thin callers: the CLI `og identity` in the `og` binary, `scripts/lib/identity.sh` for the step scripts, and one Nextflow module, `modules/local/identity/main.nf`. No other code compares sample names or fingerprints.

**The record.** There is one record per declared sample: `GENOME_DIR/.owngenome-identity/<sample>/binding.json`, in a private folder (§6). It holds `declared` (the label); `aliases` (each label the sample's own inputs used, with the input role and the run that first bound it); `anchor` (the somalier sketch that first established the person, with the sites file's sha256 and the input kind); and `inputs` (per bound primary input: role, path, size, the sha256 of its header text, the label it named and the verdict). The record holds no genotypes. The sketch is a separate file next to it.

**Label rules** run on every input and cost only a header read.
- BAM or CRAM: more than one distinct `SM` is refused. Read groups that mix a named and an unnamed `SM` are refused. No `SM` at all binds the input as unlabelled.
- Single-sample VCF or gVCF: exactly one sample column is required. Zero or two or more are refused.
- Joint or family VCF: each roster member must appear exactly once. The rule returns a member-to-column map.
- A label equal to the declared name, or to one of this sample's aliases, passes.
- A label equal to another sample's declared name is refused. The rule uses the run's samplesheet roster and every record under `.owngenome-identity`. This is the transposition rule.
- A label equal only to another sample's alias proves nothing: some vendors stamp every kit `sample1` or a batch id. The genotype rule runs against that sample's anchor. Same person is refused; different person accepts the label as a shared alias, logged; inconclusive follows question 1.
- Any other label becomes a new alias. It is logged as `NOTICE: sample 'B': binding input label 'KIT123' as an alias of 'B'`.

**Genotype rule.** This rule uses somalier 0.3.7 (pinned, `versions.env:91`) and its 17,766 coding sites, which setup already installs (`reference/somalier/sites.hg38.vcf.gz`). `somalier extract` makes a sketch from the BAM, CRAM, VCF or gVCF. A site that a variants-only VCF leaves out counts as unknown, not as reference. `somalier relate` compares two sketches, and `og identity` reads `relatedness` and `n` from its pairs table.
- Same person: relatedness of at least 0.9 over at least 1,000 sites. These are the cutoffs the QC section already uses (`og-summary/src/qc.rs:43,48`). They move into `og-identity`, so QC and intake share one definition.
- Different person: at least 1,000 sites and a lower relatedness. First-degree relatives, near 0.5, are different persons.
- Inconclusive: fewer than 1,000 sites.

The rule runs only when it can decide something: when a row or a step pairs two primary sources, such as a BAM with a VCF; when a new primary input arrives for a sample that already has an anchor; and when an input is unlabelled and an anchor exists. The first primary input of a new sample sets the anchor. On its own it cannot prove whose it is: a file that arrived already swapped, with a plausible label, is not detectable on its first run.

**Output rule.** This rule covers files the pipeline wrote into the sample's folder. The file must be at the exact path built from the declared name. If its format names a sample, that sample must be in the allowed set: the declared name, the aliases, and the tool-made forms of them, such as `bin/cpsr_sample_id`.
- VCF `#CHROM` (EH and Stranger, ClinVar hits, Manta, Delly, mito).
- CPSR `SAMPLE_ID` and `GENOME_VERSION`.
- PharmCAT `sampleId`.
- pgsc_calc `IID`: exactly one distinct IID among the sampleset's target rows.
- indexcov `sample_id`, Cyrius `Sample`, ROH column 2, TelomereHunter `PID`.

**Stamps.** A step that reads an input that is already bound compares its size and header sha256 with the record. A changed file is bound again. That costs one header read, not a full-file hash.

## 4. API and call sites

**Rust (`og_identity`).** `Binding::load(genome_dir, sample)`; `bind(&mut Binding, Role, header, Option<Sketch>) -> Result<Bound, IdentityError>`; `vcf_columns(&Header, &Binding, Mode::Single | Mode::Members(&[..]))`; `check_label(observed, &Binding, Tool)`; `compare(&Sketch, &Sketch) -> Same | Different | Inconclusive{n}`.
- `SampleFiles`: the only way a collector finds and opens a per-sample output. A collector asks for an output kind, and `SampleFiles` builds the exact path from the declared name, runs that kind's content check and returns a `Bound<File>`.

`FolderIndex` (`og-summary/src/collect/scan.rs:30`), the `read_dir` scans in `pharmcat_at`, `prs.rs` and `two_hits.rs:527`, and the hand-written `#CHROM` parsers in `og-bloodtype`, `og-couple`, `og-lookup`, consumer export and family prepare all move behind it.

**CLI.** CRAM is read by samtools or somalier in their own images. `og` stays free of htslib, so the macOS build keeps the check.
- `og identity bind --genome-dir G --sample S --role bam|vcf|gvcf|joint --header FILE|- [--roster FILE] [--sketch F]`
- `og identity compare A.somalier.pairs.tsv`
- `og identity check-output --sample S --kind K FILE`

**Bash.** `scripts/lib/identity.sh` provides `identity_bind ROLE PATH` and `identity_pair BAM VCF`. They read the header in the tool's image, run `somalier extract` in `SOMALIER_IMAGE` when the genotype rule applies, and call `og identity`.
- Steps 02, 02a, 02b and 03 to 03e call `identity_bind` before they write a label.
- `scripts/lib/companion-input.sh` and `chip-to-vcf.sh` call it at intake.
- Every step that takes a BAM or VCF from an argument or override calls it, including step 41 with a second argument (`identity_pair`).

**Nextflow.** `IDENTITY_BIND` runs after `ALIGNMENT_PRECHECK`, `VCF_PRECHECK` and `GVCF_PRECHECK`. It takes the row's primary inputs and a roster of every row's labels, which one small `IDENTITY_ROSTER` task collects. It emits `[meta, binding]`. The analysis workflows read their inputs only from channels joined to that output, so no process can start on an unbound row. `DEEPVARIANT`, `DELLY` and the other relabelling processes keep `--sample_name=${meta.id}`: once the input is bound, writing the declared name is correct. A BAM+VCF row runs the genotype rule before either file is released. This replaces the hand-made concordance on the open `sci2-bam-vcf-identity-check` branch. The read-group check on `sci29-bam-multiple-sample-readgroups` lands first, as it is. It moves into the label rules, with its test kept, only after it is on main.

## 5. Failure

An intake mismatch stops the step or run before any analysis, with exit 1. A collector mismatch withholds only that section. The section shows "withheld: this file names another sample". The rest of the report is published. Each message says what was found, by label and count only, and what to do:

- `ERROR: sample 'B': aligned/B_sorted.bam has read groups for 2 samples (2 labels). Split it with 'samtools split' and give each sample its own row.`
- `ERROR: sample 'B': the VCF names sample 'A', which is another row of this samplesheet. Check that the two rows' VCF paths are not swapped.`
- `ERROR: sample 'B': the BAM and the VCF are not one person (relatedness 0.08 over 6,412 sites; 0.9 needed). Give B's own BAM and VCF.`
- `ERROR: sample 'B': too few shared sites (412 of 1,000 needed) to tell whether the BAM and the VCF are one person. Give the BAM alone, or rerun with --allow_unverified_identity; every report surface then names the override.`

A refusal deletes nothing and writes no result. A sample without a usable sites file gets label rules only. Its identity shows as "not checked", and the identity rule refuses any pairing unless the override is given.

## 6. Privacy

The private folder is `GENOME_DIR/.owngenome-identity/`. og-live already skips dot folders (`og-live/src/runs.rs:118`) and serves only an allow-list of linked files. `publish-run.sh`, `og facts`, consumer export, the demo copy and `run_manifest.tsv` read only named files, so none of them reaches it.

Logs and messages print labels, counts and relatedness, never genotypes. Every container mounts `GENOME_DIR` read-only and runs with `--network none` (`scripts/lib/common.sh:182-185`), so steps of other samples can read the folder but cannot send it anywhere. Today `SOMALIER` publishes `*.somalier` to `<id>/qc/somalier/` (`modules/local/somalier/main.nf:46`), and step 33 keeps its sketch there (`scripts/33-sample-qc.sh:94-110`). Both move into the private folder.

## 7. Run-time cost

| Check | Cost |
| --- | --- |
| Label rules and stamps | A header read: milliseconds per input. |
| Output rule | The header or first rows of each collected file: under 1 ms. |
| BAM sketch | `somalier extract`, about 3 minutes on one CPU for a 30x genome (Pedersen 2020). Paid only when the genotype rule applies, once per bound input. |
| VCF or gVCF sketch | Seconds, with the index. |
| `somalier relate` on two sketches | Under a second. |
| Nextflow | One task per row, plus one roster task. |

## 8. Enforcement

`scripts/ci/check-sample-identity.sh` runs in `guard.yml` after its own `--self-test`, which plants each bypass in an archived copy of the tree and requires a failure. It follows the pattern of `scripts/ci/check-name.sh`. It has five rules:

1. **Relabels.** A line that sets a sample name is allowed only in a script that calls `identity_bind` first, or in a process whose input tuple carries the binding. Such lines use `--sample_name`, `--sample-name`, `--sample-id`, `--sample_id`, `-sample_name`, `SOMALIER_SAMPLE_NAME`, `reheader -s` or an `SM:` stamp. This rule catches `deepvariant/main.nf:73` and `03-deepvariant.sh:108`.
2. **Script intake.** A step script that opens a BAM, CRAM, VCF or gVCF path must call `identity_bind` or `identity_pair` on it. A path from an argument or an override counts, and so does `aligned/` or `vcf/` read next to an override. This rule catches `41-bloodtype.sh:68`.
3. **Nextflow wiring.** In `main.nf` and `workflows/`, channels that feed analysis must come from `IDENTITY_BIND.out`. This rule catches `vcf_precheck/main.nf:106`, whose output reaches analysis directly today.
4. **Collectors.** In `og-summary`, `og-live` and `og-facts`, a file pattern with `*`, a `read_dir` on a sample folder, or `FolderIndex` use outside `og-identity` fails. This rule catches `repeats.rs:718`, `group_b.rs:676` and every other pattern and scan.
5. **Content checks.** A table test in `og-identity` runs every `SampleFiles` kind on a fixture that names another sample and requires a refusal. A new kind without a fixture fails. This rule catches `prs.rs:515`: aggregated scores become a kind, and its two-IID fixture is refused.

The ALLOW list names each exception, by file and line, with its reason.

## 9. Rollout

The PRs are stacked in landing order. Each one stays under 90 files, tests and goldens included. Every instance test fails on main and passes with its PR.

| PR | Scope | Tests it adds |
| --- | --- | --- |
| 2 `og-identity` | Crate, CLI, `identity.sh`, `IDENTITY_BIND` and `IDENTITY_ROSTER` modules, not yet wired; about 25 files | Label rules (two SM, mixed SM, zero and two columns, collision, new alias); `compare` on recorded somalier pairs tables (same, relative, unrelated, under 1,000 sites); two people with one vendor label accepted, a declared-name collision refused; record round trip; stamps; no sketch path or genotype in any message |
| 3 Nextflow intake | Lands after `sci29-bam-multiple-sample-readgroups`, and does not copy its shell check while that branch is open. Wire `IDENTITY_BIND`; `VCF_PRECHECK` refuses zero samples; BAM+VCF rows; the report head, og-live and facts show the identity status; the `.somalier` move; about 35 files | `tests/test_alignment_precheck_samples.sh`: two-SM BAM refused (deepvariant/main.nf:73); `tests/test_vcf_precheck_samples.sh`: transposed rows refused, vendor label still accepted (vcf_precheck:106); e2e: HG002 BAM against an HG003 VCF refused and against the HG002 VCF accepted; render, live and facts tests of the status |
| 4 Script intake | `identity.sh` in steps 02 to 03e, `companion-input.sh`, `chip-to-vcf.sh`, step 41 and every override step; step 33 sketch move; about 60 files | fake-docker: step 03 refuses a BAM labelled as another sample and accepts a new vendor label (03-deepvariant.sh:108); step 41 refuses an override VCF from another person with this sample's BAM (41-bloodtype.sh:68); `tests/test_identity_sh.sh` |
| 5 Collectors | `SampleFiles` in og-summary; drop the 12 patterns and 3 loose matches; content checks; withheld sections on HTML and text, og-live and facts; about 55 files | `cargo test -p og-summary`: another sample's newer Stranger VCF never sets HTT (repeats.rs:718); another sample's CPSR table is withheld (group_b.rs:676); two IIDs in one sampleset are refused (prs.rs:515); PharmCAT, Cyrius, indexcov, ROH, TelomereHunter, Manta foreign-label cases; golden `cb-nf` (it publishes `T.cpsr...` for sample S today) and its report-render case change, with `known.tsv` rows |
| 6 Other readers | og-bloodtype, consumer export, og-lookup, og-couple, family prepare on `og_identity`; about 25 files | Each reader refuses a single column that names another declared sample and accepts the sample's alias |
| 7 Enforcement | `check-sample-identity.sh`, its self-test and guard wiring; about 6 files | Self-test plants all five bypasses, one per rule |

## 10. Choices made

- **Somalier, not a new panel.** It is pinned and published, its sites are installed, and the repo already uses its cutoffs. Cutoffs we invent would need their own validation first.
- **Logged aliases, not approval prompts.** Accepting vendor labels is a product promise. The transposition rule and the anchor catch the swaps that labels can reveal; a shared alias is settled by genotypes, not by the name.
- **Header stamps, not signed receipts.** The failures are mix-ups, not forgeries. A size plus header digest catches a replaced file cheaply.
- **Exact paths and a content check.** Either one alone leaves a gap: a foreign file under the right name, or the right file under a pattern.
- **Per sample, not per read group.** Contamination stays with VerifyBamID2. Identical twins cannot be told apart by any genotype check.

## 11. Open product questions (defaults chosen)

1. **Pairing with too few sites.** Default: refuse, unless the operator passes `--allow_unverified_identity` (`OG_IDENTITY_UNVERIFIED=accept` for scripts). Every surface then names the override.
2. **Strict mode.** Should there be an option that refuses any alias, for users who want name equality? Default: no option in this work.
3. **BAM without `SM`.** Default: accept as unlabelled and use the genotype rule when an anchor exists.
4. **Folders from before this change.** Default: the first `og report` on such a folder adopts its primary VCF's label as the alias and records "adopted". It does not refuse.
5. **Existing `.somalier` files in `qc/somalier/`.** Default: the next run moves them into the private folder.
6. **The sites file.** Somalier's sites carry no stated licence (the software is MIT). Default: keep installing them as setup does now, and add them to `docs/licences.md` with that note.
7. **Chip-only samples.** Their overlap with the coding sites may fall under 1,000. Default: a chip alone needs no genotype rule. A chip paired with another source follows question 1.
8. **Shared vendor placeholder labels.** Two people's files can carry the same vendor label. Default: a label equal to another sample's declared name is refused; a label equal only to another sample's alias runs the genotype rule against that sample's anchor, accepts it as a shared alias when the two are different people, refuses it when they are the same person, and follows question 1 when it cannot tell.
