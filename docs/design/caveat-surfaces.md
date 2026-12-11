# Caveat surfaces: design

A caveat is an honest limit on one result: "short-read genotype", "construct site", "unverified parent", "paternal line only", "interval-limited run". OwnGenome shows the same result in many places, and each place decides on its own which caveats to print. When one place forgets, the result reads as more certain there than the evidence allows. This note replaces those separate decisions with one shared function per caveat. Every surface asks it for the caveats of the result it shows, and a test fails when any surface shows the result without them.

## 1. The problem

The surfaces are:
- the step report on stdout (`scripts/NN-*.sh`) and the Nextflow task logs and `log.warn` lines;
- the og-render text and HTML report, and the charts JSON with its tooltips;
- og-live: the individual, family and couple views, in `og-live/src/results`, `og-live/src/family.rs` and `assets/live/**/*.js`, including the home page's "Needs attention" list (`home.js:179-203`), search (`plugins/search.js:66-93`) and the couple summary (`plugins/family.js:67-76`);
- og-facts, the couple and family outputs (`og-couple`, `og-steps/src/family`), og-mcp's findings tool, `og lookup`, `og report index` (`og-render/src/index.rs`) and the chromosome map (`og-map`, `assets/live/map.js`).

In the review of the science fixes, at least 96 of 379 change requests named this one defect: a caveat on some surfaces and missing on another. Of the 136 fix branches whose last review asked for changes, 44 had at least one such item, and about 21 had only such items. An item counts when it says a surface omits, drops, lacks or shows without something, and names that surface by crate, file or output. The 104 items found named HTML 43 times, og-live 41, stdout 24, Nextflow 23, couple and family 20, og-facts 18 and charts 3. Each fixup added the caveat to one more surface by hand, and the next round found the next gap. One branch needed 12 rounds. The defects have four shapes.

**Each surface decides again.** The condition is tested where the text is printed, so each surface carries its own copy of the test.
- `og-live/src/results/mod.rs:288-301` derives the section caveats of `og-render/src/notes.rs:366` again: the ACMG filter, the ROH frequency mode and MEI. `og-render/src/charts/build.rs:548,614,661` picks a caveat per mark.
- A finding caveat is a constant, and each surface appends it behind its own `if`. Main holds about 80 `*_NOTE` and `*_CAVEAT` constants in 10 crates. The construct-site caveat is tested separately in step 06, `og-render/src/sections/cpsr.rs`, `og-live/src/results/clinvar.rs` and `clinical.rs`, and never in og-facts or the chart.

**A view shows less than the result has.** A caveat in the finding's evidence does not reach the card beside it (the CYP21A2 couple card). The HTT gauge reads the raw status. `assets/live/person.js:583-589` lists a section's findings without their caveats once it has more than three. `assets/live/plugins/charts.js:41` shows `m.caveat || sp.caveat`, so a mark's own caveat hides the chart's. og-mcp keeps only the first sentence of the first caveat (`og-mcp/src/tools/findings.rs:234-238`).

**A derived result drops its members' caveats.** A trans pair in og-facts, a couple gene row, a family segment, a chart mark and a headline count are built from rows that carry caveats. Each builder chooses which caveats to keep.

**Bash and Nextflow print twice.** `modules/local/clinvar_screen/main.nf:281-290` copies step 06's stdout "as scripts/06 prints them". A caveat added to one runner's echo is missing from the other.

## 2. Fixed points

- No surface shows fewer caveats than it does today. Goldens change where a surface gains a caveat, where two wordings of one limit become one (§3, Wording), and where a card shows a shared caveat once (§9).
- summary.json, the step tables, `tests/schema/summary.schema.json` and `assets/output_contract.tsv` keep their shape. No step table or summary.json field changes, so no producer's `CACHE_RECIPE` rises for this work. The report, charts, live and facts outputs change only in caveat text that og computes, and `docs/design/cache-keys.md:35` already puts the og version in their recipe. A saved summary renders with the caveats its data supports, as it does today.
- `genome-facts.v1.json` keeps its shape: `limitations` stays a list of strings (`:193`).

## 3. The primitive: shared caveat functions

**The registry.** `assets/caveats.tsv` has one row per caveat:
- a stable `id`, such as `clinvar.construct_site`, `family.unverified_parent` or `run.interval_limited`;
- its `scope`: run, section (a card of `og-render/src/notes.rs:366`), finding, or view (a limit on how one surface draws, such as the map's long-run rule, checked on that surface only);
- the finding `kinds` it may attach to (`clinvar.hit`, `cpsr.row`, `str.locus`, `cn.locus`, `couple.gene`, `family.segment`, ...);
- the evidence fields and context keys its function reads, and for a section caveat the `owner` step that prints it;
- `stdout`: yes, or report-only. A row is report-only exactly when its function reads a key of the closed report-time set, today only the secondary-findings preference (`og-summary/src/secondary_findings.rs:5`). Report-only drops the caveat from step stdout and Nextflow logs only, never from og-live or any other reader of summary.json;
- its text, with named fields such as `{sites}` and `{partner}`.

**The crate.** `rust/crates/og-caveat` depends on `pycompat` only. Its API:
- one typed evidence struct per kind (`ClinvarHit { construct_site, cdna_check, origin, ... }`, `CpsrRow`, `StrLocus`, `RohSection`, ...), and one function per registry row from that struct to `Option<Caveat>`;
- `caveats(&Evidence, &Context) -> Caveats`, `section_caveats(card, ...)` and `run_caveats(&Context)`. `Context` holds the run keys: assay, chip, intervals, sex and the secondary-findings preference;
- one rule for the assay, moved here from `og-summary/src/collect/sections.rs:148-174`. A run is an exome when its model type is WES or a capture BED is set. Otherwise the mosdepth summary decides: a `total_region` under half of `total` is a capture. That fallback serves re-renders that have no manifest;
- `merge(&[&Caveats])` for derived results, and `text(&Caveat)`.

Each kind has two adapters to its evidence struct. The summary.json adapter reads the object the collector wrote. The step-file adapter is the collector's own parse of the step's files, joins included, so no second parser exists. These adapters live in og-summary, beside the parsers:
- `clinvar.hit`: the hits VCF joined with `*_clinvar_cdna_check.tsv` (`collect/clinvar.rs:284-340,464-465`);
- `cpsr.row`: the classification table, the cDNA check and the input VCF (`collect/cpsr.rs:274-357`);
- `str.locus`: the ExpansionHunter and Stranger VCFs; ROH: the `bcftools roh` text.

No crate besides og-caveat holds caveat text or tests a caveat's condition.

**One function, every caller.** A step subcommand calls it on the rows it writes, so stdout and the step table agree. og-summary keeps collecting summary.json as it does now. Every surface that reads summary.json calls it on the same rows: og-render, the charts, og-live, og-facts, og-mcp, `og lookup` and og-map. og-couple and the family steps call it on their inputs. The same function on the same fields gives the same answer, so no caveat is stored anywhere. A new caveat needs its evidence in the step's output, which is the fixing branch's own change.

**Shown in full, in every view.** A surface prints every caveat of the result it shows, in that result's own region. Markup may change (escaping, bold, wrapping) and words may not. A preview (`firstSentence`, og-mcp's `caveat_first`) is allowed only when the full text sits in the same region: a `<details>` body, a mark panel, og-mcp's new `caveats` list. `findingLine` and `openMark` print all caveats, and `core.js` has one `caveats()` helper that every view calls.

**Derived results inherit.** A result built from others carries `merge` of its members' caveats, plus its own. A trans pair carries both alleles' caveats. A couple gene row carries both partners' caveats and the gap of a partner not assessed. A family segment carries the status of each parent its origin depends on. A headline count carries the caveats of the rows it counts.

**Wording.** Each distinct limit is one id with one text. Where main states one limit in two wordings, the report's wording wins and the other surface's golden changes: `og-render/src/sections/mei.rs:38-42` rewrites `MEI_NOTE` from "Not callable:" to "Not assessed:", so the registry text says "Not assessed:" everywhere. Texts that state different limits are different ids, each shown wherever its result shows. Examples: `og-map`'s `ROH_CAVEAT` (a view caveat) and the ROH frequency notes; og-facts' "not an absolute risk" (`og-facts/src/build.rs:1649`) and `PRS_ANCESTRY_NOTE`; "A blood test measures Lp(a)" (`:1931`), `LPA_NULL_CAVEAT` and `og-cn/src/markers.rs:195`. Page instructions are not caveats and stay out of the registry: `VIEWER_NOTE` and its live form `LIVE_NOTE` (`og-live/src/plugins.rs:199-203`), `EXPLORE_NOTE`, og-map's `FINDINGS_CAVEAT`, and empty-state lines. `-2-core` lists every pair and its outcome.

## 4. Stdout and Nextflow logs

- `og caveat lines --kind K --file ROLE=PATH... [--ctx key=value]...` prints `  Caveat: <text>` under each result of the kind's step files, read by the kind's step-file adapter: a VCF, a sidecar table or `bcftools roh` text, as the collector reads them (`--file hits=S_clinvar_hits.vcf --file cdna=S_clinvar_cdna_check.tsv`). `og caveat section CARD --file ...` prints a card's caveats. Both read only the files and flags they get, never GENOME_DIR, so a Nextflow task runs them on its staged inputs. A step passes the run's model type and capture BED as `--ctx`, and the shared assay rule decides. No command takes a caveat id from its caller: the caller names the evidence, and og-caveat decides.
- A step that prints a result runs `og caveat lines` on the files it just wrote, or prints through a subcommand that calls the same function. The bash step and its module run the same command, so the two runners print the same lines.
- The registry names the owner step of each section caveat, whatever `assets/steps.tsv` says. Steps with no `sections` there (09b, 26, 36, 38) own the caveats the registry gives them. The owner prints run caveats, the finding caveats of the results it prints, and the section caveats it owns. A caveat that a step prints today cannot be report-only.
- A `log.warn` in `main.nf` or `workflows/*.nf` that reports on a result runs on the host, after the task published its files. It calls one Groovy helper that runs `og caveat lines` on those files, as `main.nf:134` already runs `og` on the host. The somalier identity warnings of `workflows/bam_analysis.nf:391-405` move there: their conditions become a function of the QC evidence.

## 5. Conformance

**Presentations.** One view can show a result more than once. The family page shows a shared couple gene as a card and again as a table row (`assets/live/family-page.js:200-215`), and the person page shows a finding as an article or as a list line (`person.js:635-639`). `assets/caveat_surfaces.tsv` therefore has one row per kind and presentation. A row gives:
- the surface and the presentation: card, table row, list line, article, tooltip, gauge mark, count line, stdout block, log line or fact;
- the fixture state that reaches it;
- `shows`: yes, or no with the file and line that prove it.

Every element that renders a result carries the presentation in its region marker (`data-caveat-region="couple.gene:card"` in HTML and the live DOM, the object path in JSON, the line prefix on stdout). Surfaces and presentations are Rust enums, with an exhaustive match to their drivers.

**The run.** For each caveat id, each kind it attaches to and each presentation that shows that kind, the check loads the kind's fixture (`tests/caveats/<kind>/`, invented data) in the state the row names. It sets the caveat's evidence fields in the fixture's input rows, the member rows for a derived kind. It runs the driver and looks for the text inside that presentation's own region. It fails when the presentation is absent, so a fixture that stops reaching it cannot pass. Each presentation is a separate assertion: a table row that passes says nothing about the card beside it. The live harness grows from `tests/live/family_hide_closed.js`, with `DOMParser`, `importNode`, `classList` and click events. It opens each mark panel and `<details>`, and renders each fixture with 1, 3 and 4 findings per section, so every branch of `person.js:635-639` runs.

**One rendering path.** Every presentation prints caveats through the one renderer of its surface: `caveats()` in `core.js`, one function in og-render, og-live, og-facts, og-mcp and og-map, and `og caveat lines` on stdout and in logs. A surface never derives result text from evidence. The STR mark label of `person.js:191-199` adds "not sized from short reads" from the `sizing` field itself. That condition becomes a caveat of `str.locus`, and the label shows the caveat through the renderer.

**The drivers.** `og dev caveat check` lives in og-dev, beside `og dev contract --static`. Guard's rust job runs the Rust surfaces, `og caveat` and the node harness. Guard's fake-docker job runs each bash step on fixture tool outputs and reads its stdout. The same job runs each module's script block, rendered with its inputs and with fake tools on PATH, as `tests/test_cpsr_sample_id.sh` does. It also runs the Groovy helper's `og caveat lines` call on the published fixture files. A drift test feeds each fixture's raw step files, joins and the capture-BED case included, through the step-file adapter and through og-summary's real collector, then compares the caveats from both.

**Activation.** A kind is active when it has a fixture, every presentation that shows it has a driver (step stdout and the module log included), and every cell passes. `og dev caveat check --coverage` lists each kind as active, or inactive with its missing fixture, drivers and red cells. The guarantee holds only for active kinds, and the check never reports an inactive kind as covered. A PR activates a kind only with all of that, so no cell enters a baseline before it can be measured.

**It fails when:**
1. an active kind's presentation is absent, or shows a result without one of its caveats, or shows a derived result without its members' caveats;
2. an active kind loses a fixture, a driver or a presentation row, or a row says no and the presentation prints that kind;
3. an element renders a result without a region marker, or a JS file under `assets/live/`, an og-live results builder, an og-mcp tool or an `og` subcommand that prints results has no row;
4. the step-time and report-time caveats of a fixture differ for a caveat that is not report-only, or a row is report-only without reading a key of the closed report-time set, or reads such a key without being report-only;
5. outside og-caveat and the adapters, an evidence field of a kind (the fields of its struct) decides text or a branch: an `if`, a ternary, a `match`, a filter or a Groovy condition in Rust, `assets/live/**/*.js`, `main.nf` or `workflows/*.nf`;
6. a `&str` constant or literal outside og-caveat names a caveat (`*_NOTE`, `*_CAVEAT`, `*_HOLD`, `*_LIMIT`, `NOTICE`), or is pushed into `limitations`, a `caveat` field, a label or a tooltip, or repeats a registry text in any Rust, JS, shell or `.nf` file. Numbers are out of scope. Page instructions sit on an allowlist with a reason, which stays after the rollout.

**Self-test.** It plants each fault in an archived copy of the tree and requires a failure. `-2-core` plants them on a synthetic kind with two presentations of one result in one view: a caveat dropped from each presentation in turn, a caveat outside its region, a presentation the fixture no longer reaches, a preview without the full text, a derived result without `merge`, a duplicated predicate in Rust, JS and a Groovy `log.warn`, an inline tooltip caveat, a new `FOO_NOTE` constant, an unmarked element, and a report-only row without a report-time key. Each area PR adds the plants of the surfaces it moves, such as the og-live CPSR card, a `findingLine` that drops caveats, the facts trans pair without `merge` and a caveat echoed in a module.

**Baseline.** `tests/caveat-baseline.tsv` holds only static sites, measured over the whole tree on the day the check lands. A site is a caveat constant or literal (rule 6) or an evidence condition outside og-caveat (rule 5), by file, item and text. There are no counts, no line numbers and no cells. A new site fails at once. A row whose site is gone also fails, so the list only shrinks. Each PR removes the rows of the code it moves.

### Guarantee scope: what the check catches, what we assume

**Catches**, each through the rule named:
- **Presentations (rules 1 and 2).** On every surface of §1, the check covers each presentation of an active kind. These are the card, table row, list line, article, tooltip, gauge mark, count line, stdout block, log line and fact. Rule 1 fails one that is absent, drops a caveat, or shows a derived result without its members' caveats. Rule 2 fails a lost fixture, driver or row, and a "no" row that prints the kind.
- **Runners (rules 1 and 5).** Bash step stdout and each module's script block run in the fake-docker job. Host `log.warn` runs through the Groovy helper's call. Rule 1 checks their text, and rule 5 checks any Groovy condition.
- **New paths (rule 3).** An element without a region marker fails. So does a new JS file under `assets/live/`, og-live results builder, og-mcp tool or `og` subcommand that prints results and has no row.
- **Drift (rule 4 and the drift test).** Step stdout must match the report for every caveat that is not report-only. The report-only flag must match the closed key set. Step files and summary.json must give the same caveats.
- **Bypass (rules 5 and 6, and the baseline).** Rule 5 fails a condition on an evidence field outside og-caveat and the adapters. Rule 6 fails a caveat constant or literal, caveat text in `limitations`, a caveat field, a label or a tooltip, and a registry text repeated in Rust, JS, shell or `.nf`. The baseline fails a new static site and a row whose site is gone.

**Assumes.** A finding outside these two lists is a question about scope, not a defect of this design.
- **Known surfaces.** Results reach people only through the surfaces of §1 and the paths that rule 3 names. A surface that renders outside any listed presentation is a new surface, and rule 3 makes it fail.
- **Active kinds.** The guarantee covers active kinds only. `--coverage` lists the rest, and §7 activates every kind by `-7`.
- **Correct evidence.** Producers write the evidence fields correctly. The PR that adds a caveat reviews its condition and text. The check proves that a caveat reaches every presentation, not that the caveat is true.
- **Real shapes.** Invented fixtures have the shape of real step output, and the rendered script block is the one Nextflow runs. The e2e CI tests Nextflow staging, publishing and channel wiring.
- **Named patterns.** Rules 5 and 6 catch the patterns they name. Review catches a disguised condition, such as a lookup table keyed on an evidence value.
- **Out of scope.** Native tool reports (the CPSR and Exomiser HTML, the pgsc_calc files) are not surfaces. The output contract marks them `native`, and the step and our report say that they lack our caveats. Markup may differ between presentations, but words may not. Page instructions on the allowlist and numbers are not caveats. The report-time key set stays closed.

## 6. Recorded instances

A defect is an instance of this family when its only cause is a caveat present on one surface and missing on another. Its surface does not get a patch. The instance becomes a test, named after it, in the PR that activates its kind, with a control that has no caveat. The test asserts the surface the instance names. It fails on main, where that surface lacks the caveat, and on the branch that added the caveat elsewhere. It passes with the activating PR.

| Instance (caveat id) | Surface it was missing from | Branch | PR |
| --- | --- | --- | --- |
| `cn.cyp21a2_unread_sites` | step 35 stdout, the PARASCOPY log, the live couple card, the family couple table | `sci-cyp21a2-six-site-coverage` | -5, -6 |
| `couple.partner_not_assessed` (FXN) | step 39 stdout, the COUPLE log, unresolved rows on the live couple card and family table | `sci-couple-fxn-repci` | -6 |
| `lineage.paternal_line` | the `y_haplogroup` and `mito_haplogroup` task logs | `sci11-haplogroup-single-line-note-surfaces` | -5 |
| `clinvar.construct_site` | the og-facts fact and the genome chart mark | `sci26-construct-site-real-carrier-caveat-surfaces` | -4 |
| `str.htt_interval` | the live HTT gauge (`assets/live/person.js`) | `sci-htt-penetrance-repci` | -5 |
| `family.unverified_parent` | the standalone chromosome SVG, the origin exports and the live fallback | `sci30-family-phase-unverified-parent` | -6 |
| `clinvar.small_variant_scope` | the CLINVAR_SCREEN task log | `sci2-clinvar-scope-note-surfaces` | -4 |
| `clinvar.somatic_origin` | the genome chart tooltip and the live ClinVar table row | `sci-clinvar-somatic-origin` | -4 |
| `clinvar.cftr_5t_tg` | the og-facts trans-pair fact | `sci3-clinvar-cftr-5t-tg-context-surfaces` | -4 |
| `archaic.unread_runs` | the text and HTML report and the live lineage card | `sci3-archaic-unread-segment-trim` | -5 |

## 7. Rollout

The PRs stack in landing order, each under 90 reviewable files. Goldens under `tests/parity/golden/` and `known.tsv` rows do not count. An area PR that passes 90 splits by kind, and a kind activates only in the PR that completes it.

1. **`prim-caveat-surfaces-1-design`**: this note.
2. **`-2-core`** (about 40 files): og-caveat with the registry of every caveat on main, `og caveat`, and `og dev caveat check` with every driver type: Rust, the node harness, the fake-docker stdout driver, the rendered module script and the Groovy helper. It also brings the synthetic kind, `--coverage`, the wording list, the allowlist, the static baseline, the Guard wiring and the self-test. No real kind is active yet.
3. **`-3a-section-report`** (about 60): section, run and view functions, and og-render's sections calling them. `og-render/src/notes.rs` keeps its constants, so og-live and the charts still build until `-3b` removes them.
4. **`-3b-section-readers`** (about 45): og-live, charts, og-mcp, `og lookup`, `og report index`, og-map, `person.js`, `home.js`, `plugins/search.js` and `plugins/charts.js` on the same functions. One wording per limit, and a shared caveat shown once per card. The cards that no step prints activate here. Each other card activates in the area PR of its owner step.
5. **`-4-clinical`** (about 80, split by kind past 90): ClinVar, CPSR, ACMG, carrier and phase, on every presentation, with the stdout and module log of steps 06, 17, 23 and 31. These kinds activate. Instances `construct_site`, `somatic_origin`, `cftr_5t_tg` and `small_variant_scope`.
6. **`-5-genome`** (about 85, split by kind past 90): repeats, copy number, SV, PGx, HLA, lineage and ancestry, the same way, with their steps' stdout and module logs. Instances `htt_interval`, `archaic.unread_runs`, `paternal_line` and the step 35 side of `cyp21a2_unread_sites`.
7. **`-6-couple-family`** (about 70): og-couple, the family steps and SVG, live family and couple JSON, `family-page.js` and `plugins/family.js`, with steps 38 and 39. Instances `cyp21a2_unread_sites` (couple), `partner_not_assessed` and `unverified_parent`.
8. **`-7-host-and-rest`** (about 50): the host `log.warn` sites in `main.nf` and `workflows/*.nf`, and every kind no area took (QC, coverage, identity). After it, `--coverage` lists no inactive kind.
9. **`-8-close`** (about 10): remove the empty baseline.

## 8. Branches in flight

About 116 fix branches wait in the fixup queue. Reviewers classify each blocking item as caveat-surface or other, and the branches whose items are all caveat-surface are parked.
- **A parked branch** reopens only when `--coverage` shows every kind its caveats attach to as active, every runner and reader included. Being listed somewhere is not enough. It is then rebased, and one registry row and one function replace its hand-added surface code. Its instance test joins the area's tests, and it gets one review round.
- **A branch with other items** goes on through the fixup queue. Fixups fix the other items only. Its caveat-surface items are recorded as family instances in `fixes/family.d`, and reviewers do not block on them.
- **A branch that lands before `-2-core`** keeps its constants. The core PR generates its static baseline from main as it is then, and the area PR removes those rows.
- **After `-2-core`**, a new caveat is a registry row and a function. For an active kind it reaches every presentation at once, and the check proves it. For an inactive kind, the branch waits for the activating PR, or carries that kind's activation.

## 9. Choices made

- **Shared functions, not a stored ledger.** A caveat follows from evidence that the step already writes. The same function on the same fields gives the same answer, so storing the answer would add columns, a summary schema and recipe changes for nothing. The drift test covers the one risk: a step table and summary.json that hold the evidence in different shapes.
- **A caveat shared by many rows of one card** shows once on that card and names its rows. A finding view always shows its own.
