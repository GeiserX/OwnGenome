# Cache keys: design

OwnGenome reuses work in many places: a step skips when its output exists, a step reads another step's output, a tool opens the index beside a file, setup keeps a download, Nextflow resumes. Each place decides on its own whether the old file still fits, and most decide by name, presence or modification time. When an input or resource changes and the old file stays, a fresh report can carry a result made from the old data. This note replaces those separate decisions with one receipt and one check.

## The problem and the family

A reused file is current only if everything it was made from is the same now. Presence, a newer modification time or a matching path cannot prove that. The listed cases:

1. `modules/local/vcf_precheck/main.nf:93` links the user's index beside the VCF unchecked. `bcftools index -s` reads contigs from the index, so a stale index hides a chromosome from the ClinVar screen.
2. `modules/local/clinvar_screen/main.nf:137-146` follows the staged ClinVar file with `readlink -f` and reuses a normalised copy beside it when that copy is newer. A ClinVar file replaced with an older timestamp is then screened with the previous release.
3. `scripts/07-pharmacogenomics.sh:148` passes step 36's outside calls to PharmCAT when the file is not empty. PharmCAT lets an outside call override its own, so a new report can show a CYP2D6 call made from an earlier BAM.
4. `scripts/39-couple.sh:124` passes each partner's ClinVar hits, SV, repeat and copy-number files when they exist. After a partner's VCF is replaced, the couple risk is computed from the old hits.
5. `scripts/29-mutect2-somatic.sh:96` keys its reuse on the paths of the BAM and reference and on whether a panel of normals exists, not on content. A new panel at the same path reuses the old PASS calls.

The same pattern appears at about 150 other sites. In `scripts/`: 17 own-output skips, 28 prerequisite reads, 9 trusted indexes, 9 install markers and 26 mtime tests. In `.nf` files: 8 trusted index paths, 17 `.exists()` checks and one out-of-band cache. In Rust: 8 newest-by-mtime choices, 12 index openers and 16 install markers. Two partial mechanisms exist. `input_stamp` (`scripts/lib/common.sh:260`) hashes only the first and last MiB and stamps only the BAM. The call-pair record (`scripts/lib/input-validation.sh:170`) hashes whole files but covers one case.

## The primitive

**Digest.** A source file (reads, a BAM, CRAM, VCF or chip file the user gives, a resource) is known by the SHA-256 of all its bytes. We do not sample: a sampled hash misses an edit in a part it skips. A memo keeps hashing cheap. It maps (device, inode, size, mtime, ctime) to a digest, with no path. The kernel sets ctime on every write and rename, and no user tool can set it back, so a replaced or edited file always misses the memo. An entry is written only when the file's mtime and ctime are at least 2 s older than the start of the hash, so a file still being written is never memoised. The memo lives in `GENOME_DIR/.owngenome-cache/`, or in the user's cache folder when that is read-only. Only `og` on the host uses it; inside a container it always hashes. On a file system without a real ctime (FAT, exFAT) the memo is off. Correctness never depends on the memo.

**Receipt.** A step that writes a reusable file also writes `<output>.ogkey` beside it, last and atomically:

```json
{ "format": "og-receipt-1", "step": "29",
  "recipe": "<sha256 of the step's CACHE_RECIPE number, its pinned images, and the og version if og computes the output>",
  "params": { "intervals": "chip", "pileup_scope": "common-sites" },
  "inputs": { "alignment": "<id>", "reference": "<id>", "pon": "<id>", "germline": null, "common_sites": "<id>" },
  "lineage": { "alignment": "<id>", "reads": "<id>", "reference": "<id>", "pon": "<id>" },
  "outputs": { "vcf": {"sha256": "…", "size": 0}, "tbi": {"sha256": "…", "size": 0} },
  "key": "<sha256 of the canonical format, step, recipe, params and inputs>" }
```

- An input's *id* is its digest when it is a source. When it is another step's sealed output, its id is that step's `key`, and the receipt's output digests bind the key to the bytes. A tool that writes a date into its header therefore gives a new file but the same id, and nothing after it runs again.
- `inputs` holds every file the step read, by role. An optional input that is absent is `null`, so adding, removing or replacing a panel changes the key. `params` hold settings, never paths: a setting that names a file is an input.
- The recipe changes only when the step's output can change. Each step script sets `CACHE_RECIPE=<n>`, and its author raises the number when the step's command or the meaning of its output changes. A log line, a message or a comment leaves it alone, so an upgrade does not realign or recall a genome for a wording edit. The og version enters only for steps whose output og itself computes; those are cheap to run again. `og dev reuse check` holds authors to the number (see Enforcement).
- Images count by their pinned reference (`tag@sha256`, as in `versions.env` and `conf/containers.config`), not the local image id, so another machine or CPU type gives the same recipe.
- `"adopted": true` marks a receipt written for an output made before receipts existed (see below). Consumers accept it like any other.
- `lineage` maps each role the output depends on, through any chain of steps, to its id. A step takes the union of its inputs' lineages. Two inputs that give one role different ids (Cyrius from one BAM, PyPGx from another) are refused. A step that reads several people's files (family, couple) declares one group per person; personal roles are compared within a group, and resources across the whole step.
- A receipt holds no path, sample name or genotype. The digest of a small file can still be guessed by trying candidates (an outside-calls file has few possible contents), so receipts are private, like the outputs. Publishing writes a fixed list of files (`rust/crates/og-summary/src/publication.rs:161`), the consumer export writes fixed members (`rust/crates/og-steps/src/consumer/export.rs:1328`), and og live serves only linked or allowlisted files (`rust/crates/og-live/src/runs.rs:280`). None of them picks up `.ogkey` or `.owngenome-cache`. Messages name files and roles, never digests.
- Identity is not this check's job. A vendor BAM or VCF whose single SM differs from the declared sample (docs/vcf-first.md:92-99) is keyed by its bytes like any other input. Receipts never compare sample names.

**Where it lives.** A new crate, `rust/crates/og-cache`, holds the digest, memo, receipt, key and check code. The `og` binary exposes it as `og cache`. `scripts/lib/cache.sh`, sourced by `common.sh`, wraps it for bash and runs the host `og` through `og_bin`. Nextflow tasks already reach `og` through `bin/og`.

| Need | Rust | CLI / bash |
| --- | --- | --- |
| skip when current | `Action::hit()` | `og cache hit` / `cache_hit` |
| record what was made | `Action::seal()` | `og cache seal` / `cache_seal` |
| read another step's output | `require(path, lineage)` | `og cache require FILE --as role=PATH` / `cache_require` |
| use an index | `index_for(data)` | `og cache index DATA [IDX]` / `cache_index` |
| a file's digest or id | `digest(path)`, `id(path)` | `og cache digest FILE`, `og cache id FILE` |

A bash step declares its action once (`cache_step 29; cache_in alignment "$BAM"; cache_in_opt pon "$PON_VCF"; cache_param intervals "$INTERVALS"; cache_out vcf "$FINAL"`). It then calls `cache_hit && exit 0`, runs the tool, and calls `cache_seal`. `hit` is true only when the receipt's key equals the key of the current inputs and every output still has its recorded digest.

**How each kind of site calls it.**

- *Own-output skip* (steps 01b, 02, 02a, 03a-03d, 04, 04a, 04b, 05, 08, 09b, 16b, 29, 30 and `generate-report.sh`): `cache_hit` / `cache_seal` replace `have_output`, `RUN_FILE`, `input_stamp` and `-nt`. `have_output` stays as the check that a tool finished. *Adoption*: when an output has no receipt at all and the step's old check would have skipped it, `cache_adopt` seals it once as adopted, binding the inputs as they are now, and the step skips. Today's code already trusts such an output, so this is no step back, and the report says nothing about it. Adoption cannot prove what an old output was made from. After it, every real change misses as usual. An output whose receipt exists but misses is never adopted.
- *Prerequisite read* (07 reads 36 and 20, 39 reads 06/09/18/19/35, 27 reads 06 and the PharmCAT JSON, 36 reads 08/21/32, 05 reads 15/18/19, 23, 31, the lookup launcher): `cache_require` with the files the consumer holds now (its BAM, VCF, reference, ClinVar release). Producers of a file another step reads seal it. `assets/output_contract.tsv` names the producing step, so the message can name the step to run again.
- *Index*: an index is used only if a receipt binds it to its data's id. OwnGenome writes that receipt whenever it builds an index. A user's `.tbi`, `.csi`, `.bai` or `.crai` is not read: OwnGenome builds its own once, in `.owngenome-cache/index/` under the data's digest, and tools see the data through a link with that index beside it. A reference `.fai`, `.dict` or minimap2 index without a receipt is rebuilt the same way. A BWA or BWA-MEM2 index is too costly to rebuild (BWA-MEM2 needs about 90 GB of RAM, and the docs say to copy it in), so it is adopted once instead: `og cache adopt` checks that its `.ann`, `.amb` and `.pac` give this FASTA's contig names, lengths and packed sequence, then seals the set. Rust readers open indexes only through `index_for`. Without a proven index they stream the file.
- *Out-of-band cache in Nextflow*: banned. ClinVar normalisation becomes its own process, `CLINVAR_NORM`, with the ClinVar file and the reference as staged inputs. It runs once per run and is cached by Nextflow. `workflows/upstream.nf:60` stops trusting a `.sr.mmi` beside the FASTA unless it has a receipt for that FASTA.
- *Nextflow resume*: Nextflow's own cache keys on path, size and modification time. Inside one work folder that is sound for files Nextflow made, because each task writes to its own folder. Two gaps remain. First, a user's file or a resource can be replaced at the same path with the same size and time. At launch, `main.nf` runs `og cache digest` on the host for each sample's sources and each resolved resource, next to the `og` check it already runs at `main.nf:134`, and compares them by role with the record in the work folder. With no record yet (the first launch after the upgrade), it writes one and adds nothing to `meta`, so every task hash stays as it was and `-resume` reuses every task. After that, each source has a generation number that grows only when its digest differs from the record. A generation above 0 goes into that sample's `meta`, so task hashes change only on a real change of content, and only for that sample. A resource is shared by every sample, so a silent change to one stops `-resume` instead (below). Second, the files a run publishes that another step reads are sealed on the host after the run, from the lineage in `meta`, instead of hashing the BAM again. No task script gains a line for this, so no task hash moves.
- *Rust collectors* (`collect/group_c/repeats.rs:721` compares mtimes, `collect/group_b.rs:868` takes the newest PharmCAT JSON): `require` against the run's lineage replaces the mtime choice. A file that fails is shown as not assessed for this run, never as a result.
- *Setup*: install markers (`DONE`, `INSTALLED`, `.installed`, ClinVar `RELEASE`) become receipts over the downloaded bytes, the build recipe and the tool image. The keyed markers in `og-setup` (ROH index, Locityper, Cyrius) already work this way. A download whose digest equals the installed file's is dropped, and the installed file is left untouched.

## Failure behaviour

A changed input misses the receipt, so the step runs again. That is the normal path and needs no message. A consumer whose prerequisite is stale, has no receipt, or was edited after it was sealed stops with exit code 2 (the code steps already use for an input they cannot use) before it calls any tool. The message names the file, the role that changed and the command that fixes it:

```text
ERROR: pgx_consensus/S1_outside_calls.tsv was made from a different alignment than aligned/S1_sorted.bam.
  Run scripts/36-pgx-consensus.sh S1 again (it reads steps 08, 21 and 32), then this step.
```

Nextflow under `-resume`, only when a resource's digest changed but its size and time did not: `ERROR: <file> changed but kept its size and time, so -resume would reuse results made from the old file. Run: touch <file>, then the same command. Only the tasks that read it run again.` A producer whose inputs disagree on a role names both inputs. An index OwnGenome cannot build (a VCF that is not bgzip-compressed) fails as it does today, with the file and the fix.

## No false refusals in normal use

A check refuses or reruns only on a real change of content, recipe or settings. Each case that is not one:

- *A resource reinstalled byte for byte*: setup keeps the installed file, so nothing changes. A file copied in by hand misses the memo, is hashed once and gives the same digest: every receipt still hits, and `-resume` does not stop. Nextflow itself reruns the tasks that read a file with a new time; that costs time, never a refusal.
- *GENOME_DIR moved, renamed or copied* (`mv`, `cp -a`, `rsync`, another disk): receipts, keys and the memo hold no path, and containers see GENOME_DIR as `/genome` wherever it is, so a step that does run again writes the same bytes. Each file misses the memo once and is hashed again. Under `-resume`, Nextflow reruns tasks whose paths changed, as it does today.
- *GENOME_DIR or a resource folder mounted read-only*: `hit`, `require` and `id` only read. The memo and rebuilt indexes go to the user's cache folder, or to the task folder when there is none. A report, og live or og lookup over a finished run works; a step that has to write fails as it does today.
- *An index rebuilt with the same content*: same digest, so it is used. One rebuilt by another htslib version with other bytes misses its receipt, and OwnGenome builds its own once. A rebuilt data file with the same bytes keeps its id; a step run again with unchanged inputs keeps its key even when its tool stamps a date.
- *The same file through a symlink, a hard link or another mount*: the same bytes, the same id.
- *Results from before receipts existed*: the first run after the upgrade adopts them, so it reruns nothing that today's code would skip. The first `-resume` writes the record and reuses every task. Only a consumer run on its own before its producer asks once for that producer, whose run then adopts its output in seconds (question 2).
- *An upgrade*: a step runs again only when its `CACHE_RECIPE`, a pinned image or a setting changed, or, for steps og computes, the og version.

## Run-time cost

SHA-256 runs at about 1.8 GB/s on one core with the CPU's SHA instructions (1.9 GB/s measured on an Apple M-series). Disks usually read slower than that. The first check of a 60 GB BAM takes about 35-60 s, and a 100 GB FASTQ pair about 1 min. A 3 GB reference takes 2 s, and ClinVar, panels and tables take less than 1 s. That happens once per version of a file. After that a check is one `stat` per file. A full run reads each source once more: about 1-2 min on a run that takes most of a day. Rebuilding a user's index costs seconds for a VCF, about 1 min for a gVCF and a few minutes for a BAM, once. Adopting a BWA-MEM2 index reads its 10 GB once. Resources are hashed at install, where `og setup fetch` already reads every byte to check it. Receipts are a few hundred bytes each.

## Enforcement

`og dev reuse check` (in `og-dev`, next to `og dev contract --static`) runs in Guard's Rust job and fails the pull request on any reuse site that does not go through `og cache`. It scans:

- bash steps and libraries for `-nt`, `-ot`, `-newer`, `if have_output … exit 0`, `RUN_FILE` and `RUN_KEY`, `input_stamp`, index builders guarded by `[ ! -s/-f ]`, and marker files. It also flags any read of a path that `assets/output_contract.tsv` gives to another step and that has no `cache_require` for that path in the same script;
- `.nf` files for `readlink -f` in a task script, `.exists()` on a derived file, `-nt`, `storeDir`, a `cache` directive, and an index input that is linked into an output instead of going through `og cache index`;
- Rust sources for `.modified()` or `mtime` in a comparison or sort, `Reader::open`, `IndexedReader` and `with_index` outside `og-cache`, and marker names in `og-setup`.

On a pull request, the check also compares each step with the base commit. A change to a step script's lines, other than comments, blank lines and messages (an `echo` or `printf` to the terminal or log, never one redirected into a file), or to a `scripts/lib` function the step calls directly or through other functions, fails unless the step's `CACHE_RECIPE` is raised. When a change cannot alter the output, a commit trailer `Cache-Recipe: same <step> (<reason>)` lets it pass. It lives in the history, like the changelog check's `Changelog: none`, instead of in a list that only grows.

A site that only checks a tool finished (`wrote_vcf`, `have_output` right after the tool ran), a log liveness test or a lock goes on an allowlist with a reason. Allowlist entries are keyed by file, function (`main` for top-level code, the process name in Nextflow) and pattern, with a count, not by line number. On the day the check lands, `tests/reuse-baseline.tsv` lists every site that exists then, and each rollout PR removes its own rows. A new site that is not in the baseline fails at once. A baseline row whose site is gone also fails, so the list can only shrink. As in Guard's other checks, self-tests run first: they plant each listed case in a copy of the file, and the check must catch it:

| Case | Planted fault | Rule that fails |
| --- | --- | --- |
| 1 | `ln -s` of `vcf_index` into `checked/` | index input linked into an output |
| 2 | `readlink -f` plus a `-nt` sibling in `CLINVAR_SCREEN` | `readlink -f` in a task, `-nt` |
| 3 | `[ -s "$OUTSIDE" ]` used as `-po` input in step 07 | contract path of step 36 read without `cache_require` |
| 4 | `[ -f clinvar/${s}_clinvar_hits.vcf ]` in step 39 | contract path of step 06 read without `cache_require` |
| 5 | `RUN_KEY` with presence-only resource flags in step 29 | `RUN_KEY`, `if have_output … exit 0` |

## Rollout

Stacked branches, each under 90 files, landing in this order. Each listed case gets a test that fails on main and passes on its branch. Fix branches already in flight for single sites (run keys in steps 03a-03d and 16b, the precheck index, the ClinVar copy for VEP, step 27's freshness tests, the lookup annotation note) can land first. The PR that covers each site then replaces that branch's mechanism and keeps its tests.

1. **`prim-cache-keys-1-design`**: this note.
2. **`-2-core`** (about 25 files): `og-cache`, `og cache`, `scripts/lib/cache.sh`, `og dev reuse check` with the baseline, and the Guard step with self-tests. Tests: a same-size, same-mtime byte edit misses; a middle-byte edit of a large file misses; an absent optional input differs from an empty one; a memo entry newer than 2 s is not used; a copied receipt does not match another output; roles that disagree are refused, but two partners' different BAMs are not; a byte-identical copy, a moved folder and a read-only folder all hit; an output with no receipt that the old check would skip is adopted, and a changed input after adoption misses; a log-text edit to a step needs no `CACHE_RECIPE` raise, a command change without one fails the check, and a raise misses; the five planted faults are caught.
3. **`-3-intake-clinvar`** (about 20): the Nextflow prechecks and `cache_index`, `og cache adopt`, `CLINVAR_NORM`, step 06's normalised copy keyed on ClinVar, reference and image, the bloodtype index choice (module and step 41), and `upstream.nf`'s `.mmi`. Tests: case 1 (`tests/test_vcf_precheck_samples.sh`: an index without chr2 cannot hide a chr2 hit), case 2 (`tests/test_nf_clinvar_norm.sh`: an older release's normalised copy with a newer time is not used, fresh or resumed). Also a user's index in a read-only folder is rebuilt in the cache, and a copied BWA-MEM2 index is adopted.
4. **`-4-step-skips`** (about 40): every own-output skip in `scripts/`. Tests: case 5 (`tests/fake-docker/mutect2-pon-replaced.sh`: a new panel at the same path, size and time calls again). Also a reference swap, a capture BED change and a new Stranger catalog each miss, a moved GENOME_DIR hits, and the first run after the upgrade with unchanged inputs reruns nothing.
5. **`-5-prerequisites`** (about 45): producers seal their outputs, and consumers in `scripts/` require them. Tests: case 3 (`tests/fake-docker/pgx-outside-calls-stale.sh`: outside calls from BAM A refuse with BAM B), case 4 (`tests/fake-docker/couple-stale-partner.sh`: hits from a replaced VCF refuse; a current empty hits file still counts as screened). Also step 36 refuses Cyrius and PyPGx from different BAMs, and a producer run again on the same inputs does not make its consumer refuse.
6. **`-6-nextflow`** (about 50): the resume record, source generations in `meta`, the launch check, and sealing after the run. Tests: the first `-resume` after the upgrade reuses every task; a source replaced later with the same size and time reruns only the tasks that read it; a resource replaced that way stops `-resume` with the message; a byte-identical copy does neither. Nextflow tests run in CI only.
7. **`-7-rust-readers`** (about 40): og-summary collectors, og-live, og-lookup and og-bloodtype go through `require` and `index_for`. Tests: a Stranger report from another EH run is not shown; an older PharmCAT JSON with a newer time is not used; a finished run on a read-only folder still renders.
8. **`-8-setup`** (about 60): install markers become receipts. Tests: a ClinVar file replaced by hand is a new release; a byte-identical reinstall changes nothing; a changed annotation index is rebuilt.
9. **`-9-close`** (about 15): remove the empty baseline. `input_stamp` and `RUN_FILE` remain only as the adoption gate, on the allowlist, until the next major release removes them. The check then allows no exceptions besides the allowlist.

## Open product questions (with the default we chose)

1. *A stale prerequisite in a standalone step*: stop (default), or run without it and mark that part not assessed. A prerequisite that is simply absent keeps today's behaviour (step 07 without step 36: HLA and CYP2D6 uncalled).
2. *Results from before the upgrade, which have no receipts*: adopt (default). On the first run after the upgrade, an output that the step's old check would skip is sealed once as adopted, with its inputs as they are now, and nothing is recomputed. Adoption cannot prove what an old output was made from; it trusts exactly what today's code trusts. The alternative is to recompute every step's output once, which realigns and recalls every genome.
3. *A user's index*: built again once into the cache (default), even when it is probably fine. Aligner indexes too costly to build are adopted by the content check instead.
4. *What counts as the recipe*: the step's `CACHE_RECIPE` number, its pinned images, its settings, and the og version only for steps og computes (default). The author raises the number when the command or the output's meaning changes, and the CI check fails a code change without a raise unless a commit trailer says why the output cannot change. An upgrade then reruns only the steps whose output can differ.
5. *The first `-resume` after the upgrade*: it writes the digest record and adds nothing to `meta`, so every task is reused (default). Later, only a real change of a source's content changes the hashes of that sample's tasks.
6. *A resource replaced by hand outside `og setup`*: treated as a new release, so the results that depend on it run again (default). A byte-identical copy is not a new release.
7. *A shared, read-only resource folder*: a derived copy (the normalised ClinVar, a rebuilt index) is built in GENOME_DIR's cache, or the user's cache folder, instead (default).
