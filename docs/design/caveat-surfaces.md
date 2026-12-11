# Caveat surfaces: design

A caveat is an honest limit on one result: "short-read genotype", "construct site", "unverified parent", "paternal line only", "interval-limited run". OwnGenome shows the same result in many places, and each place decides on its own which caveats to print. When one place forgets, the result reads as more certain there than the evidence allows. This note replaces those separate decisions with one shared function per caveat. Every surface asks it for the caveats of the result it shows, and a test fails when any surface shows the result without them.

## 1. The problem

The surfaces are:
- the step report on stdout (`scripts/NN-*.sh`) and the Nextflow task logs and `log.warn` lines;
- the og-render text and HTML report, and the charts JSON with its tooltips;
- og-live: the individual, family and couple views, in `og-live/src/results`, `og-live/src/family.rs` and `assets/live/**/*.js`;
- og-facts, the couple and family outputs (`og-couple`, `og-steps/src/family`), og-mcp's findings tool, `og lookup` and the chromosome map (`og-map`, `assets/live/map.js`).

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
- `stdout`: yes, or report-only when its function needs a context that exists only at report time (the secondary-findings preference, `og-summary/src/secondary_findings.rs:5`);
- its text, with named fields such as `{sites}` and `{partner}`.

**The crate.** `rust/crates/og-caveat` depends on `pycompat` only. For each registry row it holds one function from the evidence to `Option<Caveat>`. Its API:
- `caveats(kind, &dyn Row, &Context) -> Caveats`, where `Row` reads a field by name from a TSV row or a summary.json object, and `Context` holds the run keys (assay, chip, intervals, sex, the secondary-findings preference);
- `section_caveats(card, &Section, &Context)` and `run_caveats(&Context)`;
- `merge(&[&Caveats])` for derived results, and `text(&Caveat)`.

No crate besides og-caveat holds caveat text or tests a caveat's condition.

**One function, every caller.** A step subcommand calls it on the rows it writes, so stdout and the step table agree. og-summary keeps collecting summary.json as it does now. Every surface that reads summary.json calls it on the same rows: og-render, the charts, og-live, og-facts, og-mcp, `og lookup` and og-map. og-couple and the family steps call it on their inputs. The same function on the same fields gives the same answer, so no caveat is stored anywhere. A new caveat needs its evidence in the step's output, which is the fixing branch's own change.

**Shown in full, in every view.** A surface prints every caveat of the result it shows, in that result's own region. Markup may change (escaping, bold, wrapping) and words may not. A preview (`firstSentence`, og-mcp's `caveat_first`) is allowed only when the full text sits in the same region: a `<details>` body, a mark panel, og-mcp's new `caveats` list. `findingLine` and `openMark` print all caveats, and `core.js` has one `caveats()` helper that every view calls.

**Derived results inherit.** A result built from others carries `merge` of its members' caveats, plus its own. A trans pair carries both alleles' caveats. A couple gene row carries both partners' caveats and the gap of a partner not assessed. A family segment carries the status of each parent its origin depends on. A headline count carries the caveats of the rows it counts.

**Wording.** Each distinct limit is one id with one text. Where main states one limit in two wordings, the report's wording wins and the other surface's golden changes: `og-render/src/sections/mei.rs:38-42` rewrites `MEI_NOTE` from "Not callable:" to "Not assessed:", so the registry text says "Not assessed:" everywhere. Texts that state different limits are different ids, each shown wherever its result shows. Examples: `og-map`'s `ROH_CAVEAT` (a view caveat) and the ROH frequency notes; og-facts' "not an absolute risk" (`og-facts/src/build.rs:1649`) and `PRS_ANCESTRY_NOTE`; "A blood test measures Lp(a)" (`:1931`), `LPA_NULL_CAVEAT` and `og-cn/src/markers.rs:195`. Page instructions are not caveats and stay out of the registry: `VIEWER_NOTE` and its live form `LIVE_NOTE` (`og-live/src/plugins.rs:199-203`), `EXPLORE_NOTE`, og-map's `FINDINGS_CAVEAT`, and empty-state lines. `-2-core` lists every pair and its outcome.

## 4. Stdout and Nextflow logs

- `og caveat lines --kind K TABLE [--ctx key=value]...` prints `  Caveat: <text>` under each row of TABLE that has caveats. `og caveat section CARD --kind K TABLE [--ctx ...]` prints a card's caveats. `og caveat text ID [--arg k=v]` prints one text for a `log.warn` in `main.nf`. All three read only the files and flags they get, never GENOME_DIR, so a Nextflow task runs them on its staged inputs. A module passes its params as `--ctx` (for example `assay=exome` from `--model_type`).
- A step that prints a result runs `og caveat lines` on the table it just wrote, or prints through a subcommand that calls the same function. The bash step and its module run the same command, so the two runners print the same lines.
- The registry names the owner step of each section caveat, whatever `assets/steps.tsv` says. Steps with no `sections` there (09b, 26, 36, 38) own the caveats the registry gives them. The owner prints run caveats, the finding caveats of the results it prints, and the section caveats it owns. A report-only caveat appears in the report surfaces only. A caveat that a step prints today cannot be report-only.

## 5. Conformance

`og dev caveat check` lives in og-dev, beside `og dev contract --static`.

**The surface table.** `assets/caveat_surfaces.tsv` has one row per finding kind and surface. The row gives the driver and `shows`: yes, or no with the file and line that prove the surface never shows that kind. Surfaces are a Rust enum, with an exhaustive match to their drivers.

**The run.** For each caveat id, each kind it attaches to and each surface that shows that kind, the check loads the kind's fixture (`tests/caveats/<kind>/`, invented data). It sets the caveat's evidence fields in the fixture's input rows. For a derived kind these are the member rows, so a builder that skips `merge` fails. It then runs the driver and looks for the text inside the result's own region:
- JSON (live, facts, charts, og-mcp): the object whose finding key matches. Each live card, finding, table row and gauge is a region;
- text, HTML and `og lookup`: the result's row or card. The HTML marks each with `data-finding`;
- stdout and logs: the lines between the result's line and the next result, and for a section caveat the owner step's stdout;
- `assets/live/**/*.js`: the result's DOM subtree. A harness grown from `tests/live/family_hide_closed.js` adds `DOMParser`, `importNode`, `classList` and click events. It opens each mark panel and `<details>`, and renders each fixture with 1, 3, 4 and 6 findings per section, so the article and list paths both run.

A caveat elsewhere on the page does not count. A fixture serves every caveat of its kind, so a new caveat needs no new fixture.

**The drivers.** Guard's rust job runs the Rust surfaces, `og caveat`, and the node harness. Guard's fake-docker job runs each bash step on fixture tool outputs and checks its stdout. The same job runs each module's script block, rendered with its inputs, with fake tools on PATH, as `tests/test_cpsr_sample_id.sh` does. A drift test compares, for every fixture, the caveats from the step table at step time with those from the collected summary.json.

**It fails when:**
1. a surface shows a result without one of its caveats, or a derived result without its members' caveats;
2. a kind has no fixture, or a kind or surface has no row in the surface table, or a row says no and the surface prints that kind;
3. a JS file under `assets/live/`, an og-live results builder, an og-mcp tool or an `og` subcommand that prints results has no surface;
4. the step-time and report-time caveats of a fixture differ for a caveat that is not report-only;
5. a `&str` constant or literal outside og-caveat names a caveat (`*_NOTE`, `*_CAVEAT`, `*_HOLD`, `*_LIMIT`, `NOTICE`), or is pushed into `limitations`, a `caveat` field or a caveat evidence line, or repeats a registry text. Numbers are out of scope. Page instructions sit on an allowlist with a reason, which stays after the rollout.

**Self-test.** It plants each fault in an archived copy of the tree and requires a failure:
- the caveat call removed from the og-live CPSR card;
- a new `FOO_NOTE` text constant, and a caveat echoed in a module;
- a new kind without surface rows;
- a trans pair built without `merge`;
- a `findingLine` that drops caveats.

**Baseline.** `tests/caveat-baseline.tsv` lists every site and cell that fails on the day the check lands. A site is a constant or literal (file, item, name). A cell is a red (caveat, kind, surface) triple. The baseline holds no counts and no line numbers. A new failure that is not in the baseline fails at once. A baseline row that now passes, or whose site is gone, also fails, so the list only shrinks. Each rollout PR removes its own rows.

## 6. Recorded instances

A defect is an instance of this family when its only cause is a caveat present on one surface and missing on another. Its surface does not get a patch. The instance becomes a test, named after it, in the PR that moves its area, with a control that has no caveat. Each test fails on main, where no surface carries the caveat, and passes with its PR.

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

The PRs stack in landing order, each under 90 reviewable files. Goldens under `tests/parity/golden/` and `known.tsv` rows do not count.

1. **`prim-caveat-surfaces-1-design`**: this note.
2. **`-2-core`** (about 40 files): og-caveat with the registry of every caveat on main, `og caveat`, and `og dev caveat check` with the Rust drivers and the node harness. Also the fixtures of the kinds on main, the wording list, the allowlist, the generated baseline, the Guard wiring and the self-test. Stdout cells start in the baseline.
3. **`-3a-section-report`** (about 60): section, run and view functions, and og-render's sections calling them.
4. **`-3b-section-readers`** (about 40): og-live, charts, og-mcp, `og lookup`, og-map, `person.js` and `charts.js` on the same functions. The extra decisions in og-live and charts go. One wording per limit, and a shared caveat shown once per card.
5. **`-4-clinical`** (about 60): ClinVar, CPSR, ACMG, carrier and phase rows, with facts, chart marks and live cards. Instances `construct_site`, `somatic_origin` and `cftr_5t_tg`.
6. **`-5-genome`** (about 70): repeats, copy number, SV, PGx, HLA, lineage and ancestry. Instances `htt_interval`, `archaic.unread_runs` and the report side of `cyp21a2_unread_sites`.
7. **`-6-couple-family`** (about 60): og-couple, the family steps and SVG, live family and couple JSON, and `family-page.js`. Instances `cyp21a2_unread_sites` (live), `partner_not_assessed` and `unverified_parent`.
8. **`-7-stdout-nextflow`** (about 70, split by step range past 90): `og caveat` in every step and module that prints a result, and the fake-docker and module-script drivers. Instances `small_variant_scope`, `paternal_line` and the stdout side of the couple and CYP21A2 rows.
9. **`-8-close`** (about 10): remove the empty baseline.

## 8. Branches in flight

About 116 fix branches wait in the fixup queue. Reviewers classify each blocking item as caveat-surface or other, and the branches whose items are all caveat-surface are parked.
- **A parked branch** waits for the PR of its area. It is then rebased, and one registry row and one function replace its hand-added surface code. Its instance test joins the area's tests, and it gets one review round.
- **A branch with other items** goes on through the fixup queue. Fixups fix the other items only. Its caveat-surface items are recorded as family instances in `fixes/family.d`, and reviewers do not block on them.
- **A branch that lands before `-2-core`** keeps its constants. The core PR generates its baseline from main as it is then, and the area PR removes those rows.
- **After `-2-core`**, a new caveat is a registry row and a function. In a moved area it reaches every surface at once. In an area not yet moved, its red cells cannot enter the baseline, so the branch waits for its area PR or carries that area's move.

## 9. Choices made

- **Shared functions, not a stored ledger.** A caveat follows from evidence that the step already writes. The same function on the same fields gives the same answer, so storing the answer would add columns, a summary schema and recipe changes for nothing. The drift test covers the one risk: a step table and summary.json that hold the evidence in different shapes.
- **Regions, not a page grep.** A caveat in the finding view does not cover the card beside it.
- **Evidence set on the inputs.** A fixture per kind covers every caveat, and derived builders are tested through their members.
- **Text, not ids, in facts.** The facts schema keeps its strings.
- **Native tool reports are not surfaces** (the CPSR and Exomiser HTML, the pgsc_calc files). The output contract marks them `native`. The step and our report say that these files lack our caveats, and name the view that has them.
- **A caveat shared by many rows of one card** shows once on that card and names its rows. A finding view always shows its own.
- **Stdout** prints run, finding and owned section caveats (§4).
- **Parked branches** wait for the PR of their area (§8).
