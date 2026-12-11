# Caveat surfaces: design

A caveat is an honest limit on one result: "short-read genotype", "construct site", "unverified parent", "paternal line only", "interval-limited run". OwnGenome shows the same result in many places, and each place decides on its own which caveats to print. When one place forgets, the result reads as more certain there than the evidence allows. This note replaces those separate decisions with one ledger. A caveat is attached once, by a stable id, to the result it qualifies, and every surface prints what the ledger holds. A test fails when any surface shows the result without it.

## 1. The problem

The surfaces are:
- the step report on stdout (`scripts/NN-*.sh`) and the Nextflow task logs and `log.warn` lines;
- the og-render text and HTML report, and the charts JSON with its tooltips;
- og-live: the individual, family and couple views, in `og-live/src/results`, `og-live/src/family.rs` and `assets/live/*.js`;
- og-facts, and the couple and family outputs (`og-couple`, `og-steps/src/family`).

In the review of the science fixes, at least 96 of 379 change requests named this one defect: a caveat on some surfaces and missing on another. Of the 136 fix branches whose last review asked for changes, 44 had at least one such item, and about 21 had only such items. An item counts when it says a surface omits, drops, lacks or shows without something, and names that surface by crate, file or output. The 104 items found named HTML 43 times, og-live 41, stdout 24, Nextflow 23, couple and family 20, og-facts 18 and charts 3. Each fixup added the caveat to one more surface by hand, and the next round found the next gap. One branch needed 12 rounds. The defects have four shapes.

**Each surface decides again.** The condition is tested where the text is printed, so each surface carries its own copy of the test.
- `og-live/src/results/mod.rs:288-301` derives the section caveats of `og-render/src/notes.rs:366` again: the ACMG filter, the ROH frequency mode and MEI. `og-render/src/charts/build.rs:548,614,661` picks a caveat per mark.
- A finding caveat is a constant, and each surface appends it behind its own `if`. Main holds about 80 `*_NOTE` and `*_CAVEAT` constants in 10 crates. The construct-site caveat is tested separately in step 06, `og-render/src/sections/cpsr.rs`, `og-live/src/results/clinvar.rs` and `clinical.rs`, and never in og-facts or the chart.

**A view of the result never asks.** The card and the finding page are two views. A caveat in the finding's evidence does not reach the card beside it (the CYP21A2 couple card). A gauge built from the raw status ignores the table's qualification (the HTT gauge).

**A derived result drops its members' caveats.** A trans pair in og-facts, a couple gene row, a family segment, a chart mark and a headline count are built from rows that carry caveats. Each builder chooses which caveats to keep.

**Bash and Nextflow print twice.** `modules/local/clinvar_screen/main.nf:281-290` copies step 06's stdout "as scripts/06 prints them". A caveat added to one runner's echo is missing from the other.

## 2. Fixed points

- Every caveat shown today stays, with the same words. The registry starts from the texts in `og-render/src/notes.rs` and the other constants, byte for byte. Goldens change only where a surface gains a caveat it lacked.
- `genome-facts.v1.json` keeps its shape, and `limitations` stays a list of strings (`:193`).
- summary.json gains `caveats` fields and moves to `schema_version` 3 (`og-summary/src/collect/model.rs:14`). A version 2 summary still renders with every caveat it shows today (§3, Old summaries).
- No surface shows less than it does today, and no surface decides a caveat on its own.

## 3. The primitive: a caveat ledger

**The registry.** `assets/caveats.tsv` has one row per caveat:
- a stable `id`, such as `clinvar.construct_site`, `family.unverified_parent` or `run.interval_limited`;
- its `scope`: run, section or finding;
- the finding `kinds` it may attach to, such as `clinvar.hit`, `cpsr.row`, `str.locus`, `cn.locus`, `couple.gene`, `family.segment` and `lineage.y`;
- its text, with named fields such as `{sites}`, `{partner}` and `{gene}`.

Each caveat has one text, and every surface uses it. A tooltip or a table cell with no room shows a marker that opens the full text in the same view, never a second wording. An id never gets another meaning. Retiring a caveat deletes its row.

**The crate.** `rust/crates/og-caveat` depends on `pycompat` only and builds the registry in at compile time. Its API:
- `Caveat { id, args }` and `Caveats`, an ordered set;
- `text(&Caveat)`, and `merge(&[&Caveats])` for derived results;
- `to_json` and `from_json` for the `caveats` array (`[{"id": "...", "args": {...}}]`), and `to_cell` and `from_cell` for a TSV column (`id{k=v;k=v}|id`).

`og-render/src/notes.rs` becomes a view of the crate, and no other crate holds caveat text.

**Decided once, by the producer.** The code that has the evidence attaches the caveat to the result it writes. Nothing after it tests the condition again.
- og-summary collectors write `caveats` on each section and on each row they emit. The conditional section caveats (ACMG filter, ROH mode, MEI) move here from og-live and og-render.
- The og subcommands that write a step's table (`og cn call`, `og clinvar hits`, `og couple screen`, the family steps, `og y tree-place`) write a `caveats` column. A bash or awk test that decides a caveat today moves into that subcommand.
- Run-scope caveats (interval-limited, exome, chip, an override in force) come from the run manifest, once, into summary.json's root.

**Rendered everywhere from the ledger.** Each surface has one function that prints the caveats of the result it shows. A surface that shows a result calls it and never filters the list.
- og-render prints them on cards and rows. A chart mark's `caveat` holds the texts, joined.
- og-live puts `caveats`, as texts, on each JSON object it emits for a result: finding, card, table row and gauge. `assets/live/core.js` has one `caveats()` helper that every view calls.
- og-facts appends each text to the fact's `limitations`.
- The couple and family reports, and the family SVG legend, print them under the row.
- Stdout prints them through the route in §4.

**Derived results inherit.** A result built from others carries `merge` of their caveats, plus any caveat of its own.
- A trans pair carries both alleles' caveats.
- A couple gene row carries both partners' caveats, and the gap of a partner not assessed.
- A family segment carries the verification status of each parent its origin depends on.
- A headline count carries the caveats of the rows it counts.

**Old summaries.** A version 2 summary has no `caveats` fields, so the reader runs the same collector functions on the saved section data. Some findings need a file the summary does not hold to decide a caveat. They show "collected by an older version: run og report again to see this result's caveats". Old files never lose a caveat they show today.

## 4. Stdout and Nextflow logs

- `og caveat lines TABLE [--key K]` prints `  Caveat: <text>` for each caveat of each row, or of row K, of a table with a `caveats` column. `og caveat text ID [--arg k=v]...` prints one text, for a `log.warn` in `main.nf`.
- A step prints a result through its og subcommand, which prints the caveats under it with the same function. A step that prints with `echo` or `awk` runs `og caveat lines` on the same file after it. The bash step and its Nextflow module call the same command, so the two runners print the same lines.
- `og caveat section KEY --genome-dir G --sample S` prints the caveats of section KEY, decided by the same og-summary function that writes them into summary.json. The step that owns the section in `assets/steps.tsv` calls it after it writes its outputs, so a step that prints a section caveat today keeps it.
- Rust tests cover the og subcommand's stdout. A `tests/fake-docker` case covers the bash step, and the module's `tests/e2e` case covers Nextflow in CI.

## 5. Conformance

`og dev caveat check` lives in og-dev, beside `og dev contract --static`. Guard's rust job runs it after its `--self-test`.

**The surface table.** `assets/caveat_surfaces.tsv` has one row per finding kind and surface. The row gives the driver that renders it and `shows`: yes, or no with the file and line that prove the surface never shows that kind. Surfaces are a Rust enum, with an exhaustive match to their drivers.

**The run.** The check takes every caveat id, every kind it may attach to, and every surface that shows that kind. It loads the kind's fixture (`tests/caveats/<kind>/`, invented data) and injects the caveat, with probe arguments, into the fixture result's `caveats`. It then runs the driver and looks for the text inside that result's own region of the output:
- JSON (live, facts, charts): the object whose finding key matches. Each live card, finding, table row and gauge is a region of its own.
- Text and HTML: the result's row or card. The HTML marks each one with `data-finding`.
- Stdout and logs: the lines between the result's line and the next result. For a section caveat, the stdout of the step that owns the section.
- `assets/live/*.js`: the result's DOM subtree. The node harness of `tests/live/family_hide_closed.js` renders it from the live JSON of the same fixture.

A caveat elsewhere on the page does not count. Injection is generic, so a new caveat needs no new fixture. The check tests section and run scopes the same way, on every section and run header.

**It fails when:**
1. a surface shows a result without one of its caveats;
2. a kind has no fixture, or a kind or surface has no row in the surface table;
3. a row says no, but the surface prints that kind;
4. an `assets/live/*.js` file, an og-live results builder or an `assets/output_contract.tsv` row has no surface. The contract gains a `surface` column, which `og dev contract --static` requires for every file of format text, html, md, svg or json;
5. no producer attaches a registry id;
6. statically, a `const` or `static` named `*_NOTE`, `*_CAVEAT`, `*_HOLD`, `*_WARN*` or `*_LIMIT*` sits outside og-caveat, or a registry text is copied into another file in Rust, `scripts/`, `modules/` or `assets/live/`.

**Self-test.** It plants each fault in an archived copy of the tree and requires a failure:
- the caveat call removed from the og-live CPSR card;
- a new `FOO_NOTE` constant in og-render;
- a new kind without surface rows, and a new `assets/live` view with no row;
- a caveat text echoed in a module;
- a trans pair built without `merge`.

**Baseline.** `tests/caveat-baseline.tsv` lists every site and cell that fails on the day the check lands. A site is a constant outside og-caveat (file, item, name). A cell is a (caveat, kind, surface) triple that is red. The baseline holds no counts and no line numbers. A new failure that is not in the baseline fails at once. A baseline row that now passes, or whose site is gone, also fails, so the list only shrinks. Each rollout PR removes its own rows.

## 6. Recorded instances

A defect is an instance of this family when its only cause is a caveat present on one surface and missing on another. Its surface does not get a patch. The instance becomes a test, named after it, in the PR that moves its area to the ledger, with a control that has no caveat. Each test fails on main, where no surface carries the caveat, and passes with its PR.

| Instance (caveat id) | Surface it was missing from | Branch | PR |
| --- | --- | --- | --- |
| `cn.cyp21a2_unread_sites` | step 35 stdout, the PARASCOPY log, the live couple card, the family couple table | `sci-cyp21a2-six-site-coverage` | -6, -7 |
| `couple.partner_not_assessed` (FXN) | step 39 stdout, the COUPLE log, unresolved rows on the live couple card and family table | `sci-couple-fxn-repci` | -6, -7 |
| `lineage.paternal_line` | the `y_haplogroup` and `mito_haplogroup` task logs | `sci11-haplogroup-single-line-note-surfaces` | -7 |
| `clinvar.construct_site` | the og-facts fact and the genome chart mark | `sci26-construct-site-real-carrier-caveat-surfaces` | -4 |
| `str.htt_interval` | the live HTT gauge (`assets/live/person.js`) | `sci-htt-penetrance-repci` | -5 |
| `family.unverified_parent` | the standalone chromosome SVG, the origin exports and the live fallback | `sci30-family-phase-unverified-parent` | -6 |
| `clinvar.small_variant_scope` | the CLINVAR_SCREEN task log | `sci2-clinvar-scope-note-surfaces` | -7 |
| `clinvar.somatic_origin` | the genome chart tooltip and the live ClinVar table row | `sci-clinvar-somatic-origin` | -4 |
| `clinvar.cftr_5t_tg` | the og-facts trans-pair fact | `sci3-clinvar-cftr-5t-tg-context-surfaces` | -4 |
| `archaic.unread_runs` | the text and HTML report and the live lineage card | `sci3-archaic-unread-segment-trim` | -5 |

## 7. Rollout

The PRs stack in landing order. Each has under 90 reviewable files. Goldens under `tests/parity/golden/` and `known.tsv` rows do not count.

1. **`prim-caveat-surfaces-1-design`**: this note.
2. **`-2-core`** (about 35 files): og-caveat, the registry with every caveat on main, `og caveat lines|text`, and `og dev caveat check`. It brings drivers for render text and HTML, charts, live JSON and facts, the fixtures of the kinds on main, the generated baseline, the Guard wiring and the self-test. Tests: each planted fault fails, generic injection reaches each driver, and the baseline only shrinks.
3. **`-3-sections`** (about 40): og-summary decides section and run scope, and every surface renders it from `caveats`. The extra decisions in og-live and charts go. Schema 3, the old-summary path and `og caveat section` land here. Tests: a version 2 summary renders the caveats it does today, and a filtered ACMG run, each ROH mode and MEI agree on every surface.
4. **`-4-clinical`** (about 60): ClinVar, CPSR, ACMG, carrier and phase rows, with their facts, chart marks and live cards. Instances `construct_site`, `somatic_origin` and `cftr_5t_tg`.
5. **`-5-genome`** (about 70): repeats, copy number, SV, PGx, HLA, lineage and ancestry. Instances `htt_interval`, `archaic.unread_runs`, and the report side of `cyp21a2_unread_sites`.
6. **`-6-couple-family`** (about 60): og-couple and family TSVs with `caveats`, the family SVG, live family and couple JSON, and `family-page.js` with its node harness. Instances `cyp21a2_unread_sites` (live), `partner_not_assessed` and `unverified_parent`.
7. **`-7-stdout-nextflow`** (about 70, split by step range if it passes 90): `og caveat lines` in every step and module that prints a result, and `og caveat section` in each step that owns a section. Instances `small_variant_scope`, `paternal_line`, and the stdout side of the couple and CYP21A2 rows.
8. **`-8-close`** (about 10): remove the empty baseline.

## 8. Branches in flight

About 116 fix branches wait in the fixup queue. Reviewers now classify each blocking item as caveat-surface or other, and the branches whose items are all caveat-surface are parked.
- **A branch with only caveat-surface items** stays parked, and no fixup works it. After the PR of its area lands, it is rebased. One registry row and one attach in its producer replace its hand-added surface code. Its instance test joins the area's tests, and it gets one review round.
- **A branch with other items** goes on through the fixup queue. Fixups fix the other items only. Its caveat-surface items are recorded as family instances in `fixes/family.d`, and reviewers do not block on them.
- **A branch that lands before `-2-core`** keeps its constants. The core PR generates its baseline from main as main is when it lands. Those constants and their red cells are then listed, and the area PR removes them.
- **After `-2-core`**, a new caveat is a registry row. In an area that already renders from the ledger, it reaches every surface at once. In an area not yet moved, its red cells cannot enter the baseline. The branch then waits for its area PR, or it carries that area's move.

## 9. Choices made

- **A ledger in the data, not a rule in each renderer.** Only the producer has the evidence. Every later reader only prints.
- **Regions, not a page grep.** A caveat in the finding view does not cover the card beside it.
- **Generic injection.** One fixture per kind covers every caveat. A new caveat needs a registry row, not a test.
- **Text, not ids, in facts.** The facts schema keeps its strings, and the check compares texts there.
- **One wording per caveat.** Two wordings drift apart.

## 10. Product decisions

1. **Native tool reports** (the CPSR and Exomiser HTML, the pgsc_calc files) are not surfaces. The output contract marks them `native`. The step and our report say that these files lack our caveats, and name the view that has them.
2. **A caveat shared by many rows of one card** shows once on that card and names the rows it applies to. A finding view always shows its own.
3. **Stdout** prints the run and finding caveats of the results it prints, and the section caveats of the sections its step owns (§4).
4. **Parked branches** wait for the PR of their area (§8).
