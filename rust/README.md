# rust/

OwnGenome's own tools, ported from `bin/*.py` one at a time into one static binary, `og`. Each port must write what the Python wrote, byte for byte. The full guide is [docs/rust.md](../docs/rust.md).

| Path | What it is |
|---|---|
| `crates/pycompat` | Python-exact `repr`, format types, `round`, `float()`/`int()`, `math.fsum`, `sum`, `json.dumps`/`loads`, `csv`, `str` methods, truthiness and `str()`/`repr()` of JSON values, float mtimes and `glob.glob` order |
| `crates/og-io` | plain, gzip and BGZF input; Python's universal newlines; atomic writes |
| `crates/og-vcf` | VCF records read in place: INFO kept in order, GT and VEP's CSQ fields, the header passed through; the SNVs of one codon read together (`codon`) |
| `crates/og-bam` | BAM reading as pysam does it (fetch, `reference_end`, `cigarstring`, `get_blocks`), on htslib linked statically, and the tools that read BAMs: the reads at a variant (`reads`: one CIGAR walk per read, SA pieces, filters per tool), `og cdna check`, `og cdna scan`, `og comphet phase`, `og comphet codons`, `og bam contigs`, `og bam read-length`, the CYP2D6 depth check and the RFC1 motif count |
| `crates/og-pedigree` | the pedigree rules of step 38: families files, members, kinship, declared relationships, PARs |
| `crates/og-qc` | `og qc infer-sex`: the sex goleft indexcov's chrX and chrY copy numbers say (steps 16, 37 and 45); `og qc sex-loss`: step 33's mosaic loss of Y or X, with CPython's medians, `fmean` and exact `variance` |
| `crates/og-summary` | the step tables: `og qc sample` (step 33), `og prs table` (step 25), `og mito annotate`, `og mito deletions`, `og mito copies` (step 20); the sections of summary.json, `og summary collect --only a` (QC), `--only b` (ClinVar, carrier list, PGx, CPSR, the clinical filter with ACMG SF and two hits, slivar) and `--only c` (the remaining summary sections), and without `--only` the whole summary.json with its post pass (the readings that join sections, the CYP2D6 block, `not_run`, `not_assessed`, `recheck`, `new_since`), which steps 24 and HTML_REPORT and `generate-report.sh` write through `og report render`; `og roh summary` and `og roh af-file` (step 11) |
| `crates/og-chip` | step 49, clonal haematopoiesis: `og chip prepare`, `og chip report`, `og chip check-table` |
| `crates/og-cn` | copy number from depth, steps 32, 35, 41 and 46: `og cn bed`, `og cn call`, `og cn intervals`, `og cn check-bam`, `og cn marker-regions`, `og cn marker-read` |
| `crates/og-bloodtype` | step 41, blood groups: `og bloodtype report`, `og bloodtype check-markers`, `og bloodtype systems` |
| `crates/og-reports` | the opt-in step reports: `og y str-bed`, `og y str-report`, `og viral report`, `og exomiser prepare`, `og exomiser report`, `og mei report`, `og mei annotsv-input`, `og mocha report`, `og vntyper report`, `og locityper report`; step 37's `og y tree-positions`, `og y tree-place`, `og y private-snps`, `og y yleaf-positions` |
| `crates/og-lookup` | the genotype lookup of `scripts/owngenome-lookup.sh`: `og lookup query`, `og lookup why`, `og lookup resolve`, `og lookup report` |
| `crates/og-filters` | the VCF filters of steps 04, 05 and 07: `og sv svlen-fix`, `og sv inv-filter`, `og pgx refblock-fill`, `og pgx mito-merge` |
| `crates/og-setup` | what `scripts/setup.sh` runs once: `og setup fetch`, `og setup source`, `og setup path`, `og setup plan` and `og setup prune` (every download of setup, from `assets/data-sources.tsv`), `og str catalog` (the STRchive catalog of steps 09 and 9b), `og setup unzip` (Exomiser's zips), `og setup genetic-map` (the genetic map of steps 26b and 51), `og setup megane-kmers` (MEGAnE's k-mer set, step 50), `og setup revel` (the REVEL scores of step 30). Step 11's allele-frequency panel needs no tool of its own: `og setup fetch` downloads it and setup.sh indexes it |
| `crates/og-ancestry` | step 26b, fine-grained ancestry: `og ancestry-fine panel-map`, `check-map`, `freqs`, `chroms`, `project`, `paint`, `simulate`, `report`; step 43's `og archaic table`, `strict`, `genotypes`, `report`; step 44's `og ancient select`, `lift`, `person-geno`, `align`, `report` |
| `crates/og-steps` | step helpers, among them `og pgx outside-calls`, `og pgx hla-concordance` (steps 08, 36), `og pgx pypgx-summary` (step 32) and `og paraphase check-bam`, `og paraphase table` (step 35b) |
| `crates/og-fresh` | `og dev freshness`: the upstream lookups of the monthly freshness issue, each answer typed, HTTP through the host's `curl` |
| `crates/og-recheck` | `og recheck`: which of a finished sample's results a newer ClinVar or catalog would change, `--rerun`, `--affected`, `--launch-dir` |
| `crates/og-render` | `og report render`, `og report index`, `og report charts`: the reports from summary.json (render: both reports, every section, called by steps 24, HTML_REPORT and `generate-report.sh`; charts and index: ported, and the steps get the charts from `og report render --charts-json`) |
| `crates/og-live` | `og live serve`, `og live results`, `og live family`, `og live demo`, `og view serve`: the live site, all ported (`og live serve` with its login, ingest port and results) |
| `crates/og-couple` | `og couple screen`, `og couple genes`: step 39's couple screen and its carrier list |
| `crates/og-identity` | `og identity plan`, `bind`, `compare`: ties each input to its sample, by its label and somalier's genotypes, and keeps the private record (`docs/design/sample-identity.md`) |
| `crates/og-admix` | what the fine-ancestry engines share: the panel's haplotypes, the genetic map, `model/ref.geno`, a seeded RNG and the admixed-genome simulator of `og ancestry-fine simulate`; our own painting and projection |
| `crates/og-browser` | headless Chrome test support over DevTools for browser checks and `og dev pictures` |
| `crates/og-clinvar` | step 06's ClinVar screen: review stars, combined alleles, hit rows, and always-report sites |
| `crates/og-dev` | `og dev`: development and CI verbs, never run by a pipeline step |
| `crates/og-facts` | `og facts`: writes a finished run's `ownhealth.genome-facts/v1` file for OwnHealth |
| `crates/og-intervals` | half-open genomic intervals, BED reading, and UCSC chain files |
| `crates/og-map` | genome map document built from a run folder and reference assets |
| `crates/og-mcp` | `og mcp`: local, read-only stdio MCP server over a person's runs and report |
| `crates/og-nf` | Nextflow trace and pipeline file readers |
| `crates/og-pgx` | `og pgx cpic-report` and `og pgx step36-outside`: PharmCAT `report.json` reader (step 27) |
| `crates/og-runlog` | reads run status, steps catalog (`assets/steps.tsv`), ETAs, and headroom |
| `crates/og-tsv` | TSV table reading and writing matching Python's `csv.DictReader` |
| `og` | the binary: `og <tool> [args]`, `og version`, `og --tree-hash` |
| `og.sh` | build or download `bin/.og/og-linux-{x86_64,aarch64}` and `bin/.og/og-darwin-{arm64,x86_64}`, and check they match this `rust/` |
| `rust-toolchain.toml` | the Rust release, the one `OG_BUILDER` (`versions.env`) ships |

```bash
cargo test                                   # unit tests (needs the pinned toolchain)
cargo clippy --all-targets -- -D warnings
../scripts/setup.sh --og                     # the binaries the pipeline runs, built in Docker
cargo test -p og --bin og vectors            # pycompat against the committed CPython answers
```

A binary from a plain `cargo build` is stamped `unknown`, and `rust/og.sh check` refuses it: only `scripts/setup.sh --og` stamps the source hash of `rust/` as it is on disk plus the data files compiled into `og`, listed in `EMBEDDED_ASSETS` in `rust/og.sh`.

CI readers also run through `og dev pharmcat diplotypes`, `og dev nf-trace requests|attempts` and `og dev smoke`. See [the Rust command notes](../docs/rust.md#ci-readers).
`og traits table`, `og traits phase-sites` and `og traits check` read step 42's
curated catalogs and synthetic or bcftools genotype input. Their tests live
in `og-steps::traits` and the `traits` parity cases.
