# og-explore

The 3D genome explorer's data: one document per person, `explore.json`, with the layers the 2D map (`og-map`) does not draw, built on request from the run folder. It also reads windows of the reference genome for the base level. This crate holds the rules. The page draws what the document says.

The explorer shows only what the map would show. Every row a finding could come from carries a veil tag that starts from the map's own veil (`og_map::veil`), so a result a page keeps closed never shows here either.

## The verbs

```bash
og explore build --root GENOME_DIR --run RUN --assets ASSETS --cache-dir DIR < input.json > explore.json.gz
og explore seq --fasta REF_FASTA --region CHROM:START-END > bases.txt
```

`build`:

- `--root`, `--run`, `--assets`: as for `og map build`.
- `--cache-dir`: where built documents are kept, as `DIR/RUN/<stamp>.json.gz`. A new stamp removes the run's older ones. Use a folder of its own, not the map's: the live site uses `STATE_DIR/explore`.
- stdin: `{"results": <the results body the page gets>, "summary": <the run's summary>}`. Either key can be left out, and empty input is allowed. The findings and the veil come from `results.findings`, read the way the map reads them (`og_map::facts`). The summary is what `og summary collect` makes of the run folder. The live site passes the one it serves: with `?snapshot=`, the one that snapshot's results were built from. `"summary": null` means the caller serves none, and then no summary is read at all. Only without the key is `RUN/summary.json` read.
- Every file of the run is read only when, links followed, it stays inside the run's folder and the root: the check the live site makes before it sends a run's file. A layer file that is a link to another run's file makes its layer `unreadable`, with a note that says so; such a `summary.json` is not read; and a secondary-findings file or run log that leads out counts as the choice off.
- The secondary-findings choice (`RUN/.owngenome-secondary-findings`, else the run log) is honoured the way the live site honours it, and a choice that cannot be read counts as off. It is resolved once per build and is part of the stamp. With it off: a finding on a gene reported only as a secondary finding (`og_summary::secondary_findings::hides`) is dropped before `dict.veil` is built, so the document never names it. A summary that is not the filtered one (`"secondary_findings": false`) is not read at all. A structural variant with either end on such a gene (a breakend's mate too), a repeat with any gene of its span on one, and a pharmacogene that is one are left out and not counted. With no GENCODE release to tell which genes a call lies on, only AnnotSV's calls from the filtered summary are drawn, and no repeat is drawn.
- stdout: the document.

Exit codes: 0 the document is on stdout; 2 usage (bad option, bad run name, stdin that is not a JSON object); 3 no explorer for this run (no folder for it under the root), with the reason on stderr; 1 an internal error. A layer that cannot be read is not an exit code: it is that layer's `unreadable` state.

**The stamp** works as the map's does (`og_map::stamp`): a 64-bit FNV-1a of the format version, the og tree hash, the resolved secondary-findings choice, the stdin bytes, and the path, size and modification time of every input, present or absent. The inputs are the band file, the GENCODE genes file (or the `reference` folder while none is installed), the run's secondary-findings file and run log, `RUN/summary.json`, every layer file below, the GENOME_DIR folder itself (so a new family folder is seen), and each of the person's family folders' `members.tsv`, `pedigree.tsv`, `ibd_pairs.tsv` and `ibd_segments.tsv`. A cache hit returns the stored bytes without reading any input.

`seq` prints the uppercase bases of one window of the reference, with no line break:

- `--region CHROM:START-END`: 0-based start, exclusive end, at most 4,096 bases. An end past the chromosome is cut to its length.
- `--fasta`: a plain (not gzip) FASTA with its `.fai` beside it. One seek per window, never the whole file. A `.fai` row must have a line width one or two bytes longer than its line bases; the window's byte range is computed with checked arithmetic and must lie inside the file before anything is read. A `.fai` contig named `chrom:a-b` (1-based, inclusive, the name `samtools faidx` gives a region) stands for that stretch of `chrom`, so a slice of the reference answers for the windows inside it. The demo serves such a slice (`tests/fixtures/explore/README.md`).
- Exit codes: 0 the bases are on stdout; 2 usage (a region that is not a window); 3 no reference: no file, no `.fai`, a gzip FASTA, or no such stretch in it, with the reason on stderr.

## On the live site

`og live serve` (`rust/crates/og-live/src/explore.rs`) answers these routes behind its login, with its usual headers and policy (`script-src 'self'`, `connect-src 'self'`). Each request writes one access-log row `explore`. The row names the run (or `-`) and the section `-`, `page` or `seq`, never a chromosome, a place, a gene or a finding.

| Route | Answer |
|---|---|
| `GET /runs/<run>/explore.html` | `assets/live/explore.html`, filled like the finding page |
| `GET /runs/<run>/explore.json` | `og explore build` with `--cache-dir STATE_DIR/explore`; 503 while the site has no results producer (og is not run). With `?snapshot=<hash>`, the results come from that snapshot, the one the page read its state from; 409 when the run's snapshot has changed since |
| `GET /map/seq/<chrom>/<start>-<end>.txt` | `og explore seq` on the site's reference (`--viewer-fasta`); chr1-22, X, Y or M, at most 4,096 bases; 404 with why when the site has no reference |

og's exit 0 is 200, 3 is 404 with og's reason, 127 (og cannot run here) is 503, and anything else is 500. The public demo (`og live demo`) writes the same files: `runs/<person>/explore.html`, `runs/<person>/explore.json`, and `map/seq/chr2/<start>-<end>.txt` for the 4,096-base tiles (tile start = floor(pos / 4096) * 4096) of its reference slice around UGT1A1.

## The document, version 1

One gzip member with mtime 0 and no file name, holding JSON written as Python's `json.dumps(doc, separators=(",", ":"))` with the keys in the order below. The same input always gives the same bytes.

- Every span (`s`, `e`) is 0-based with an exclusive end, as BED. A single position `pos` is 1-based, as VCF.
- Each layer is columnar: an object of equal-length arrays, one per field, one row per index. Rows are sorted by chromosome (chr1-22, X, Y), then start. Unlike the map, starts are absolute, not gaps.
- `null` is a value the source does not give.

```jsonc
{
  "v": 1, "build": "GRCh38", "kind": "explore",
  "run": "DEMO-001",
  "stamp": "<16 hex digits>",
  "made_by": "<og tree hash>",
  "layers": {"sv": L, "str": L, "pgx": L, "mito": L, "haplo": L, "ancestry": L, "paint": L, "share": L},
  "sv":  {"chrom": [], "s": [], "e": [], "type": [], "len": [], "chrom2": [], "pos2": [], "gene": [], "n_genes": [],
          "class": [], "zyg": [], "step": [], "veil": []},
  "str": {"locus": [], "gene": [], "chrom": [], "s": [], "e": [], "unit": [], "ref": [], "a1": [], "a2": [],
          "normal_max": [], "path_min": [], "status": [], "veil": []},
  "pgx": {"gene": [], "chrom": [], "s": [], "e": [], "diplotype": [], "phenotype": [], "status": [], "drugs": [], "veil": []},
  "mito": {
    "len": 16569, "haplogroup": "H1c3",
    "genes": {"name": [], "s": [], "e": [], "strand": [], "kind": []},
    "variants": {"pos": [], "ref": [], "alt": [], "af": [], "dp": [], "gene": [], "veil": []}
  },
  "haplo": {"mt": {"name": "H1c3", "step": "12", "source": "..."}, "y": {"name": "I-M253", "step": "37", "source": "..."}},
  "ancestry": {"shares": {"level": [], "code": [], "group": [], "fraction": [], "low": [], "high": []}, "placement": {}},
  "paint": {"chrom": [], "s": [], "e": [], "hap": [], "code": []},
  "share": {
    "pairs": {"other": [], "family": [], "declared": [], "relatedness": [], "degree": [], "shared_fraction": [],
              "shared_cm": [], "ibd2_cm": [], "longest_cm": [], "segments": [], "has_segments": []},
    "per": {"DEMO-003": {"chroms": {"chrom": [], "bp": [], "cm": [], "ibd2_cm": []},
                         "segments": {"chrom": [], "s": [], "e": [], "cm": [], "ibd2_cm": []}}}
  },
  "dict": {"veil": ["<finding id>"], "gate": [true]}
}
```

- `L`, a layer entry, is the map's: `state` (`ok`, `missing` or `unreadable`), `step`, `step_name`, `source` (the file read or looked for, relative to GENOME_DIR), `note` (why it is missing, or `file:line: reason` when unreadable; on an `ok` layer, what was left out), `count` (rows drawn), `totals` (`all` rows read and `kept` rows drawn, when the input was read), `caveat`, and `empty` (the sentence for a read input with no rows). Three answers, never a blank lane: a missing input is `missing`, an input that cannot be read is `unreadable`, and a read input with no rows is `ok` with `count` 0. `count` and `totals` never include a row with a veil tag.
- **`sv`**, step 22: the PASS calls of `RUN/sv_merged/RUN_sv_consensus.vcf.gz` (SURVIVOR's consensus) on chr1-22, X and Y, plus AnnotSV's class 4 and 5 calls (step 05) from the summary's `annotsv` section. A symbolic allele's `POS` is the base before the event and `END` its last base, so `[POS, END)`. An insertion is the point `[POS, POS)`. A breakend (`BND`, SURVIVOR's `TRA`) is its own base `[POS - 1, POS)`, with its mate in `chrom2` and `pos2` (1-based): from `INFO/CHR2` with `POS2`, else `END`, when `CHR2` is a chromosome; else from the ALT's bracket form. Both are null for any other type. `type` is `DEL`, `DUP`, `INV`, `INS`, `BND` or the ALT's own word. `len` is `SVLEN` (absolute), else `e - s`, else null. `gene` is AnnotSV's gene, else the first protein-coding GENCODE gene the call lies on (else the first gene), and `n_genes` counts the GENCODE genes it touches. `class` is AnnotSV's ACMG class (`4`, `5`) or null. `zyg` is `het`, `hom` or `hemi` when every sample column with a `GT` (step 22's columns are its callers) gives that answer, `disagree` when two give different ones, and `unknown` when none gives one. Each caller's `GT` is read as it is, a haploid `1` too: where the genome has one copy (chrY, and a male's chrX, outside the pseudoautosomal regions of `assets/par_grch38.bed`) `1` and `1/1` both mean `hemi`; elsewhere a `1` beside a `1/1` is `disagree`, and a `1` alone is `unknown`. `step` is `22` or `05`, the step whose row it is. A consensus call with the same chromosome, `POS` and `END` as an AnnotSV call takes its class and gene. With the secondary findings off, an AnnotSV call is checked as a consensus call is (its genes, and every GENCODE gene across its span), and one with the key of a withheld consensus call is withheld with it. At most 20,000 untagged rows: every classified call, then the longest, and `note` says how many were left out. The cap and `totals` apply after tagging, so a tagged row never takes a visible row's place. The page cuts again to 20,000 once it knows which tags are open on it (open tagged calls first, then classified ones, then the longest), so it never draws more.
- **`str`**, step 09b (else 09): Stranger's `RUN/expansion_hunter/RUN_eh_stranger.vcf`, else ExpansionHunter's `RUN/expansion_hunter/RUN.vcf`. One row per locus on chr1-22, X and Y. The span is `[POS, END)`: the repeat itself, without the base before it. `locus` is `REPID` (else `VARID`). `gene` is the locus's own name when it is an installed GENCODE gene on that chromosome, else the gene the repeat lies on, so a promoter repeat such as UGT1A1's TA is shown on its gene. `unit` is `RU`, `ref` the reference's count of units (`REF`), `a1` and `a2` the sample's counts (`REPCN`; `a2` is null for one X or Y). `normal_max`, `path_min` and `status` are Stranger's (`STR_NORMAL_MAX`, `STR_PATHOLOGIC_MIN`, `STR_STATUS`), null where it gives none.
- **`pgx`**, step 27: the summary's `cpic` section, one row per gene. `diplotype`, `phenotype` and `status` (`normal`, `non-normal`, `ambiguous`, `not called`, `unclassified`) are step 27's. The place is the gene's GENCODE span, or its rCRS span for a mitochondrial gene (`chrom` `chrM`). `chrom`, `s` and `e` are null for a gene the installed release does not have, and `note` counts those among the untagged rows. `drugs` are the drugs CPIC's guidance matches for the call, from PharmCAT's `RUN/pharmcat/RUN.report.json`, sorted. Rows are sorted by place; unplaced genes come last.
- **`mito`**, step 20: `len` is the rCRS length. `haplogroup` is step 12's, or null. `genes` is the rCRS gene table (37 GENCODE genes and the control region in two parts, `data/rcrs_genes.tsv`), with `strand` `+`, `-` or `.` and `kind` `protein`, `rRNA`, `tRNA` or `control`. `variants` are the PASS records of `RUN/mito/RUN_chrM_filtered.vcf.gz` (Mutect2 in mitochondrial mode), one row per alternate allele. `pos` is 1-based. `af` is the share of reads with the allele (the heteroplasmy; 1 is homoplasmic) and `dp` the depth, from the sample's `AF` and `DP`. A missing `AF` stays null: the page draws a neutral tick and says the share is not given. `gene` lists the rCRS genes the change touches, `,`-joined, or null.
- **`haplo`**, steps 12 and 37: the mt and Y haplogroups from the summary's `haplogroup` and `y_haplogroup` sections, each `null` when not placed. The layer is `ok` when either is placed; `note` says why the other one is missing.
- **`ancestry`**, step 26b (and 25): `shares` are the global continental (`level` `continent`) and regional (`region`) fractions of the summary's `ancestry_fine` section, with their bootstrap range (`low`, `high`). `placement` is step 25's placement on the reference panel, as the summary's `prs.data.ancestry` gives it (`population`, `panel`, `low_confidence`, `mixed`, `second_population`), or null. Nothing is recomputed.
- **`paint`**, step 26b: the local ancestry, only where step 26b painted it: `RUN/ancestry_fine/RUN_painting.bed` (chromosome, start, end, haplotype `hap` 1 or 2, continental group `code`). No other method is applied, so without that file the layer is `missing`.
- **`share`**, step 38: the family folders are found as the live site finds them, with og-live's own functions (`og_live::family::family_dirs`, `members_of`, `inside`). A family folder is one under the root, not leading out of it, that holds `members.tsv` or `pedigree.tsv` and lists the run. `ibd_pairs.tsv` and `ibd_segments.tsv` are read only when they are files inside that folder, and a folder whose members file (the first of `members.tsv`, `pedigree.tsv` there) leads out of it is not read. From each folder, in name order, `pairs` holds every row of `ibd_pairs.tsv` with the run in it. `other` is the relative's run, `family` the folder, `declared` the declared relationship. `relatedness`, `degree`, `shared_fraction` (of the genome analysed), `shared_cm`, `ibd2_cm` (cM where both copies are shared), `longest_cm` and `segments` (the count) are step 38's. `has_segments` is false when the folder has no `ibd_segments.tsv`. `per[other]` holds the pair's stretches from `ibd_segments.tsv`: `segments`, each `[start - 1, end)` (step 38 writes 1-based markers), with its cM and IBD2 cM; and `chroms`, per chromosome with a stretch, the bases covered (`bp`) and the cM of both kinds. Step 38 measures IBD2 in cM only, so the cM shared on one copy only is `cm - ibd2_cm`. A relative in two families is read from the first.
- **The veil.** `dict.veil` starts with the map's own list, in the same order, so an index means the same finding in `map.json` and `explore.json`. The closable findings the map cannot place follow (level `act`, or gated, as `og_map::veil::closable` says): first those whose `viewer` is on chrM (`chrM:3243`, `chrM:3243-3245`; `MT:` and `M:` too), then those known only by their gene. Every row of `sv`, `str`, `pgx` and `mito.variants` carries `veil`, the index of the closable finding that the row overlaps, else -1. Of two, a gated one comes first, whatever its index (the map's own list puts gated findings first, but the ids it cannot place come after all of its own), then the first in `dict.veil` order:
  - a row on chr1-22, X or Y by the map's rule (`og_map::veil::Veil::tag`), and a breakend by either of its two ends;
  - a mitochondrial variant, or the place of a mitochondrial pharmacogene, by the chrM findings' spans;
  - a pharmacogene also by name: a closable finding that names the gene tags its row, so a gene with no place is still covered.

  `dict.gate` says, per id of `dict.veil`, whether the finding is gated (APOE): the page keeps a gated result closed on every page, and treats an id whose gate it cannot read as closed. A row tagged by a gated finding keeps only what the map keeps of the gated APOE finding, its place and its tag: on `sv`, `type`, `zyg` and `step` are empty and `len`, `chrom2`, `pos2`, `gene` and `class` null (`n_genes` 0), and a breakend tagged by its mate alone is placed on its mate; on `str`, `locus` and `unit` are empty and every other field but the place null; on `mito.variants`, `ref` and `alt` are empty and `af`, `dp` and `gene` null; on `pgx`, `diplotype`, `phenotype`, `status` and `drugs` are empty (the gene names the row). Gated rows of `sv` and `mito.variants` at the same place are one row, so no count says how many calls lie there. So `explore.json` never carries text that `map.json` keeps out.

  The page hides a tagged row while its finding is closed. `haplo`, `ancestry`, `paint` and `share` are never a finding's source and carry no tag.

## Tests

- `tests/veil.rs`: og-map's synthetic person with rows of every layer over and beside its closable findings, including one on chrM and one known only by its gene. Every tag, the counts, `dict.veil` and `dict.gate`, the secondary-findings choice (findings and rows on a secondary-only gene go, a breakend by its mate and a repeat by any gene of its span; no repeat without GENCODE; a summary that is not the filtered one is not read; the choice is in the stamp), a breakend's mate from `INFO`, copies only when the callers agree (a haploid `1` too, by the copies the genome has), the cap after tagging, a gated result's rows with only their place in every layer, a gated tag before an open one on the same gene, AnnotSV never bringing back a withheld call, an explicit null summary, run files and members files that lead out of their folder, family folders and tables that lead out of the root, byte-for-byte determinism and the cache.
- `tests/contract.rs`: every path in `og_explore::INPUT_PATHS` is a `file` row of `assets/output_contract.tsv`.
- `tests/seq.rs`: the committed GRCh38 slice gives UGT1A1's `A(TA)6TAA` at its place, and every tile of it is whole. A unit test in `src/seq.rs` refuses a `.fai` whose offsets or widths overflow or point past the file.
- `rust/crates/og-live/tests/explore_routes.rs`: the three routes, og's exit codes, the access log, and `explore.json?snapshot=` (that snapshot's results and summary, 409 once it has changed).
