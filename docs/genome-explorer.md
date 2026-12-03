# The Genome in 3D

The 3D explorer is a second view of the [genome map](genome-map.md) on the live site. It draws one person's genome in 3D and zooms without a break from the nucleus of a cell down to single bases. It runs in the browser, from the site's own files, with no outside service.

Open it from the person page, with the button **The genome in 3D** beside the genome map's title. The link carries the map's place, so the explorer opens where the map was. The explorer's **The 2D map** button goes back the same way. The page is `/runs/<run>/explore.html`, beside the person page.

![The 3D explorer on DEMO-001, the invented sample, at the bases level of the UGT1A1 promoter: the reference's letters on the rungs of the helix, and a panel with the TA repeat, six units on the reference and seven on each of this person's copies](images/demo-explorer.png){ loading=lazy }

## What it shows at each level

The level follows how many bases one screen pixel covers, as on the 2D map. The zoom gauge on the view names the levels and marks the one in view; click a level to go there.

| Level | What it draws |
|---|---|
| Nucleus | a see-through nucleus with one folded territory per chromosome (23 or 24); the gene-rich chromosomes (19, 17, 22, 1) sit near the centre and the gene-poor ones (18, 4, 13, X) near the edge, as in real nuclei. The shapes are drawn in kind, not measured from this person |
| Chromosome | the chromosome you picked unfolds out of its territory into a rod across the screen, with its G-bands and the centromere pinched; the other territories dim and fall back |
| Bands | the bands with their names (`2q37.1`) |
| Genes | the rod thickens into a fibre; genes rise as sleeves with their strand's chevrons, exons as bright blocks; findings stand on stalks |
| Chromatin | DNA wound on nucleosomes, one about every 200 bases. This is the textbook spacing, drawn in kind: not where this person's nucleosomes sit |
| Helix | the double helix, 10.5 bases a turn; each rung is a base pair, coloured by its bases |
| Bases | the letters on every rung, from the reference genome (GRCh38). Where this person differs, a panel above the helix shows their own copies |

The part of the fibre in the centre of the view straightens first and the rest stays folded, so the zoom has no jumps.

The line under the view says what is in view: the chromosome, the band, the span, the gene, how many bases upstream of a gene a promoter sits, and the marks in view by kind. A screen reader reads it once the view stops moving. The path at the top (`Nucleus › chr2 › 2q37.1 › UGT1A1 › …`) has a button for each step up.

## Moving around

- Scroll or pinch to zoom, drag to turn the nucleus or to move along a chromosome. The **+** and **−** buttons zoom too.
- Click a chromosome territory to fly to it. Click a gene to fly to it. Click a mark for its card.
- The card of a finding gives its level, title, gene, place and change, with a link to the finding's own page and **Go there**.
- The list under the view has one button per mark in view: the keyboard and screen-reader way to each card.
- The address follows the view, with the same words as the 2D map: `#genome`, `#chr7`, `#chr7:117.4-137.4M`, `#chr7:117.480-117.669M` or `#chr7:117559001-117599000` (1-based, both ends included). A link to one of them opens that place in either view.

### Keys

| Key | What it does |
|---|---|
| `/` | puts the cursor in the search box |
| `?` | opens **About this view** |
| ← → | move a tenth of the view; with Shift, a whole view |
| ↑ ↓, + − | zoom in or out 2× |
| `[` `]` | the chromosome before or after |
| `0` | the whole nucleus |
| Enter | flies to the card's mark |
| Esc | closes the card, then steps out one level |

The keys work with the view focused (`/` and `?` anywhere on the page), never inside a text box or with Cmd, Ctrl or Alt. During the guided tour, ← and → go to the stop before or after and Esc ends it.

## Search

The search box finds a gene by its name, a band by its name (`2q37`), a finding the page shows by its gene, its id, an rsID or its change (`c.-41_-40dupTA`), a pharmacogene by its name or a star allele of its call (`*28`), a repeat locus by its name or its unit (`CAG`), and a place written as the address writes it. Pick a line with the arrow keys and Enter, or click it: the view flies there. The gene names are fetched with the first key typed.

## Layers

**Layers** under the view lists each layer with how many marks it draws, or why it draws none.

| Layer | From | Notes |
|---|---|---|
| Findings | the results the page shows (`map.json`) | each finding with a place, as its level's shape: a diamond to act on, a pill for a medicine, a triangle worth a look, rings for family planning |
| Runs of homozygosity | step 11 | solid for a run of 5 Mb or more, faint for a shorter one |
| Structural variants | step 22 (SURVIVOR's consensus), with AnnotSV's class 4 and 5 calls of step 05 | deletions, duplications, inversions, insertions and breakends, coloured by type; a breakend's two ends joined by an arc. A call says one copy or both only when the callers that read the copies agree; otherwise its card says the callers disagree, or that the copy count was not read. A caller's one-copy `1` counts: on chrY and a man's chrX it means the single copy. At most 20,000 calls are drawn, once the page knows which results are open; classified calls go first, then the longest, and the layer says how many it did not draw |
| Repeat loci | step 09b (Stranger), else step 09 (ExpansionHunter) | each locus with its unit; at the bases level, the reference's count of units beside this person's |
| Pharmacogenes | step 27 | the gene's span with step 27's call and the drugs CPIC's guidance matches |
| Ancestry | step 26b, with step 25's placement | the continental and regional shares; the paint along the chromosomes where step 26b painted it |
| Haplogroups | steps 12 and 37 | the maternal (mt) haplogroup in the middle of the mitochondrial ring, the Y haplogroup as a label on chrY |
| Mitochondrial DNA | step 20 | the 16,569-base circle as a ring beside the nucleus: its genes as arcs (outer lane the + strand, inner lane the − strand) and this person's changes as ticks, longer the more copies carry the change. A change whose share of copies step 20 does not give gets a short grey tick, and its card says the share is not given. Click the ring for a close-up with every gene named; Esc, a click outside or a zoom goes back |
| Shared with a relative | step 38 | the stretches shared with one relative, while **Compare** shows one |

The genes are the GENCODE files setup installs, as on the 2D map. The bases come from the site's reference genome (`REF_FASTA`); without one, the bases level says so and draws the helix without letters. The helix follows the zoom; only its letters wait for the bases of the view, and fade in when they arrive.

A layer whose input is missing or cannot be read says so in words, in the layer list and in **About this view**, never as a blank lane.

## Compare two genomes

**Compare** lists the relatives step 38 measured this person against, with the share of DNA each pair shares. Pick one and the view paints the stretches they share on every chromosome: one copy shared (IBD1) or both (IBD2), with the shared cM per chromosome as bars. The banner names each number, for example "at least one copy shared along 99.8% of the genome analysed · relatedness 50% · 3,400 cM in 23 stretches". A parent and a child share one copy everywhere, about 50% of their DNA; partners usually share close to 0%. The address keeps the choice (`#chr2&with=DEMO-003`), so a link opens the same comparison. Without a family run, the panel says why there is nothing to compare. A relative whose report the family page keeps closed (a child with a result to act on not yet opened, or whose results cannot be read) is not offered, counted or painted, as the family page leaves out that child's shared stretches. The page checks this after the view is drawn, and again every 30 seconds and before it opens or paints a pair, as the family page does: Compare stays closed until the first check answers, and a relative held since drops out of the list and off the view. When no relative can be offered, the panel says so in one sentence, the same whether step 38 measured nobody or only held relatives.

## The guided tour

**Tour** flies through the seven levels on one thread, with a caption at each stop that says what you see, then to this person's open findings (at most eight), and ends at a repeat locus with a call off normal. On DEMO-001 that is the UGT1A1 promoter: seven TA repeats on both copies where the reference has six, the UGT1A1\*28/\*28 that is the usual cause of Gilbert syndrome. It plays by itself; **Pause**, **Next**, the back button or a hand on the view takes over. Esc ends it.

## Save an image

**Save image** writes a PNG of the view, with the path and the date under it, to your own downloads folder. Nothing is uploaded. Where the browser allows it, the message offers to copy the image too.

## Closed results

The explorer keeps closed what the person page keeps closed, by the same rule (`docs/genome-map.md` "Closed results"):

- The page first reads who this is and which results it has, as the person page does: on the live site the run's snapshot (its state and its results, under one hash), and `map.json` and `explore.json` built from that same snapshot; in the demo, the last recorded state and `results.json`. A state or snapshot it cannot read holds the whole page at once, with a message, and so does a state that does not say whether this is a child (no family entry among its plugins). When the snapshot changes between `map.json` and `explore.json` (a 409), the page stops and asks for a reload, as it does when `map.json` answers 409: it draws nothing over the older map.
- APOE stays behind its warning on every page, an adult's too. While it is closed, it has no mark, no search hit, no card and no tour stop, and nothing counts it.
- On the page of a child in a family with a result to act on, the explorer draws nothing. It says the child's report stays closed until every result to act on in adult life is opened on purpose, and links to the person page, where that is done. An opening there is not carried to the explorer.
- A row of a layer that a closed result could come from (a structural variant, a repeat, a pharmacogene, a mitochondrial variant over a closed finding) carries its veil tag and stays hidden the same way. A tag the page cannot resolve counts as closed. A row tagged by a gated result such as APOE keeps only its place and its tag in `explore.json`, in every layer, so nothing of the hidden result is in the file either. Where a row lies over a gated result and an open one, the gated one wins.
- With the secondary findings turned off, `explore.json` leaves out every row on one of those genes: a structural variant with either end on one, a repeat with any gene of its span on one, and every repeat when no GENCODE file is installed to check with. An AnnotSV call is checked the same way, and never brings back a call the choice left out.
- Stretches shared with a relative and the ancestry paint carry no tag: they are no result.
- The address names a place only, never a result.

## Privacy

Nothing leaves your computer, and nothing outside the site is used:

- The page draws with WebGL2 in your browser. The drawing code is OwnGenome's own, in `assets/live/`: no library, no CDN, no web font.
- It reads only the site's own files (the list below), under the live site's policy (`script-src 'self'`, `connect-src 'self'`), behind the site's login.
- A saved image goes to your downloads folder only.
- A browser without WebGL2 gets a message and a link to the 2D map, which shows the same genome.

## The files behind it

The server answers these routes behind its login, with `og`:

| Route | What it is |
|---|---|
| `/runs/<run>/explore.html` | the page, from `assets/live/explore.html` |
| `/runs/<run>/map.json` | the 2D map's document (`docs/genome-map.md`): the chromosomes, bands, findings and runs of homozygosity |
| `/runs/<run>/explore.json` | the layers the 2D map does not draw: `og explore build` with the results the page gets. `?snapshot=<hash>` builds it from that snapshot's results and summary, and answers 409 when the run has moved on |
| `/map/genes/<chrom>.json`, `/map/genes/names.json` | the genes and their names, as for the 2D map |
| `/map/seq/<chrom>/<start>-<end>.txt` | the reference's bases in a window of at most 4,096 (0-based start, exclusive end): `og explore seq` on the site's reference |

The page reads `map.json` and `explore.json` once, a chromosome's genes the first time a view of it reaches the genes level, and bases in 4,096-base tiles below the chromatin level. A tile that has not arrived draws as the level above it. `rust/crates/og-explore/README.md` gives the document's fields and the verbs; `docs/design/genome-explorer-3d.md` the design.

The public demo writes the same files as static ones: each person's `explore.html` and `explore.json`, and the tiles of a public slice of GRCh38 around UGT1A1 (`tests/fixtures/explore/README.md`), so the demo's bases level works there only.

## Tests

- `tests/browser/explore.rs` (`cargo test -p og-browser --test explore`) builds the demo and drives the explorer in a headless Chrome that draws WebGL2 in software: no page error or policy violation, a canvas that is not blank, the levels, the UGT1A1 promoter's bases and repeat, search, the closed results of DEMO-001 (at the nucleus and at APOE's own locus) and DEMO-003 (a held page), the links between the 2D map and the 3D view both ways, the helix without letters, tiles that break off, the compare list without the closed child (at load, after the 30-second recheck, and while a child's results never answer), one empty-compare text, a 409 on `explore.json`, the structural-variant cap once the veil is known, and states that cannot be read or do not name the family.
- `rust/crates/og-live/tests/demo.rs` checks that the demo writes each person's page and document and the UGT1A1 tiles.
- `rust/crates/og-live/tests/explore_routes.rs` checks the routes, og's exit codes and the access log; `rust/crates/og-explore/tests/` the document, its veil tags and the bases.
