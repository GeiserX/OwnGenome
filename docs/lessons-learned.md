# Lessons Learned

Every failure encountered during pipeline development (Mar 2026), documented so they don't happen again.

## Caller settings for joint calls and bounded regions

- GLnexus applied the whole-genome preset to exome and targeted-capture family gVCFs. Both entry points hard-coded `DeepVariantWGS`. Nextflow now selects the preset for whole-genome runs and exome runs with a capture BED when it calls every family member. For preexisting family gVCFs or runs with `--intervals`, set `--glnexus_preset` to match the input assay.
- Octopus skipped the first base of each bounded interval for female samples and samples without a sex setting. The launcher passed 1-based inclusive bounds to Octopus, which expects zero-based half-open regions. The launcher now converts `INTERVALS` through the same parser for every sex.
- Octopus called a female sample's chrY haploid, its default, so reads mismapped there became confident hemizygous calls on a chromosome an XX genome does not have. `--contig-ploidies chrY=0` cannot fix it: Octopus 0.7.4's single-sample caller stops on a ploidy of 0. Step 03d now leaves chrY out of a female sample's calling regions.

## MCP findings and the live journal

Grouping source rows for the live journal before MCP applies its privacy rules
can change which evidence and IDs a client receives. MCP reads each source row
with its original ID, applies its privacy rules, then deduplicates the visible rows.

## Sample paths in Live summaries

Live resolves sample paths before it collects results so a link cannot bring
another run's output into the summary. Apply the same check to companion files
that a reader opens by name. Live can show a family report when an unsequenced
member has no sample folder. If an existing member's preference cannot be read
within its sample folder, Live hides the family report. The offline collector
follows staged links because Nextflow uses them to assemble the HTML report
inputs.
## ClinVar call evidence

A multi-sample hits VCF can list an alternate allele carried by only one sample.
PGx reads the named sample's genotype and quality fields together. When facts
export holds back a hit, its reason belongs on the gene's assessment. Saved
carrier rows with a confirmation reason still appear in the live review list.

## A task killed for memory that exits 1

`PRS` retries with twice the memory when a pgsc_calc task ends in 137. With its
trace on, Nextflow runs a memory watcher beside the program in the same
container, and its wrapper stops the watcher in an ERR trap (`kill $mem_proc`).
When the kernel kills the watcher too, that `kill` fails, and under `set -e`
the task ends in 1 in place of 137. The retry then never ran. The exit status
alone does not show a kill for memory: `PRS` and step 25 now also read the
`Killed` line bash writes to the task's error output.

## A ClinVar refresh during a VEP run

Step 13 checked the refresh marker once, then gave VEP the shared path in
`clinvar/` for a run of hours. VEP opens the VCF and its index at different
times, so a refresh in between paired a new VCF with an old index, or removed
step 06's copy. A check of a shared path covers only the moment of the check.
The step now links both files into its own folder before the first tool starts,
looks at the marker after that, and then compares the links with the shared
files. That order matters: with the marker looked at first, a refresh that
starts after the look goes unseen.

## A failed rerun and the results of the run before

Step 06 refused a VCF with two samples and exited 1, but the hits of an earlier
run stayed in `clinvar/`. Step 27 and the couple screen then read those old
hits as current. A step now removes its earlier results
(`withdraw_results` in `scripts/lib/common.sh`) before it checks any input.
A test had pinned the old behaviour: it expected the first run's hits after a
stopped rerun. Step 06 also records which calls its hits come from, because a
VCF replaced with no rerun leaves old hits too, and file times do not show it
when the new VCF was copied with its old time.

## Setup A/B seed copies

When an installer rewrote a seeded file in place, a hard link carried the write back to the source seed. The second installer then started with the first installer's changes. `tests/setup/ab.sh` now gives each installer its own copy and uses copy-on-write clones when supported.

## Docker Image Issues

### AnnotSV: Official image doesn't exist
- **Failed:** `bioinfochrustrasbourg/annotsv:3.4.4` — no such image on Docker Hub
- **Fix (then):** Used `getwilds/annotsv:3.4.4` (Fred Hutch maintained). That image is retired here; the pipeline now pins the Bioconda build `quay.io/biocontainers/annotsv` (see `ANNOTSV_IMAGE` in `versions.env`).

### SnpEff/SnpSift: Combined package
- **Failed:** `quay.io/biocontainers/snpsift:5.2--hdfd78af_1` — no such manifest
- **Fix:** Use `quay.io/biocontainers/snpeff:5.2--hdfd78af_1` — SnpSift is bundled inside the SnpEff package

### SnpEff Database: Azure blob storage outage
- **Failed:** `snpEff download GRCh38.105` and all database names — Azure blob storage returned 0-byte files for ALL URLs including `GRCh38.105`, `GRCh38.mane.1.2.ensembl`
- **Root cause:** SnpEff databases are hosted on Azure blob storage which was down
- **Fix:** Pivot to Ensembl VEP as alternative functional annotation tool

### ExpansionHunter: Different image formats
- **Failed:** `quay.io/biocontainers/expansionhunter:5.0.0--hd03093a_1` — manifest not found. Also `mgibio/expansionhunter:latest` — not found
- **Fix (then):** Used `weisburd/expansionhunter:latest`, binary at `/ExpansionHunter/bin/ExpansionHunter`, variant catalogs at `/pathogenic_repeats/GRCh38/`. That was ExpansionHunter v2.5.5, which uses `--repeat-specs` (a directory), not `--variant-catalog` (one JSON). The pipeline now pins the Bioconda build of v5.0.0 (`EXPANSIONHUNTER_IMAGE` in `versions.env`), and step 09 passes `--variant-catalog`.

### ExpansionHunter: Missing required --log parameter
- **Failed:** Container exits immediately with "the option '--log' is required but missing"
- **Fix:** Always include `--log /output/sample_eh.log` in the command

### StellarPGx: Empty Docker image
- **Failed:** `twesigomwedavid/stellarpgx:latest` — image exists but contains no StellarPGx binaries
- **Status:** UNSOLVED. No working Docker image found for StellarPGx as of Mar 2026.

## Tool-Specific Issues

### TelomereHunter: Permission denied
- **Failed:** `OSError: [Errno 13] Permission denied: '/output/<sample>'` when writing output (the sample name in the error path will vary)
- **Fix (then):** Added `--user root` to `docker run`. Step 10 now runs as the caller through `run_in`, which mounts the sample folder writable, so it needs no root. Output that an earlier root run left in the sample folder is root-owned, and a run as the caller cannot overwrite it: take the folder back first ([Permission denied](troubleshooting.md#permission-denied-writing-to-mounted-volumes)).

### TelomereHunter: pip install on host fails
- **Failed:** `pip install telomerehunter` on the host gives `UnicodeDecodeError` — Python environment issues
- **Fix:** Use a Docker image instead of a native install. The pipeline pins the Bioconda build (`TELOMEREHUNTER_IMAGE` in `versions.env`); the first image used here, `lgalarno/telomerehunter`, is retired.

### HLA-LA: Graph not serialized (3 failures)
- **Failed attempt 1:** `zlskidmore/hla-la:latest` — graph at `src/additionalReferences/PRG_MHC_GRCh38_withIMGT/` exists but is NOT serialized. HLA-LA exits silently.
- **Failed attempt 2:** Copied graph files to `graphs/PRG_MHC_GRCh38_withIMGT/` — "graph not complete"
- **Failed attempt 3:** Ran `--action prepareGraph` in detached container — container exited during prep, graph still not serialized
- **Root cause:** HLA-LA requires a pre-serialized graph (~40GB RAM to prepare, takes hours). No standard Docker image includes it.
- **Fix (then):** Tried `jiachenzdocker/hla-la:latest` (27.5GB image with pre-built graph), which crashed (next entry), and switched to T1K. Step 08 runs T1K (`T1K_IMAGE` in `versions.env`); HLA-LA is no pipeline step, and [step 8](08-hla-typing.md#alternative-hla-la) pins that image by digest only for a run by hand.

### HLA-LA: Binary crash with pre-built graph image
- **Failed:** `jiachenzdocker/hla-la:latest` — read extraction succeeds but `HLA-LA` C++ binary crashes during graph alignment even with 32GB RAM and 8 threads. Error: "HLA-LA execution not successful."
- **Root cause:** Likely an incompatibility between the pre-built binary and the BAM data format, or an unmet memory requirement (the graph deserialization may need >32GB)
- **Status:** UNSOLVED. HLA-LA from WGS BAMs is unreliable in Docker. Alternative: a clinical lab result, if you have one, or arcas-hla or T1K with partial coordinates

### T1K: Coordinate file with wrong values
- **Failed:** `t1k-build.pl -d hla.dat -g reference.fasta.fai` produced coordinate file with `chr19 -1 -1 +` for all HLA genes
- **Root cause:** The `-g` parameter expects the actual reference FASTA (3.1GB), not the FAI index (158KB). The `AddGeneCoord.pl` script needs to align HLA sequences against the genome to find coordinates.
- **Fix:** Use `-g Homo_sapiens_assembly38.fasta` (the full FASTA, not the .fai)

### T1K: BAM extraction produces 0-byte FASTQ
- **Failed:** `bam-extractor` runs but produces empty `_candidate_1.fq` and `_candidate_2.fq`
- **Root cause:** Coordinate file had `-1 -1` coordinates (see above), so no genomic region was extracted
- **Fix:** Regenerate coordinate file with proper reference FASTA

### Cyrius CYP2D6: Inconclusive on short-read WGS
- **Result:** Cyrius returned `None` for CYP2D6 star alleles
- **Root cause:** CYP2D6 has extensive pseudogene homology (CYP2D7, CYP2D8) making short-read WGS unreliable
- **Mitigation:** Use a clinical lab result, if you have one, for CYP2D6; consider long-read sequencing in future

## bcftools/htslib Issues

### "The index file is older than the data file" on published BAMs and VCFs
- **Observed:** samtools warned about the published `<sample>_sorted.bam.bai`, and htslib about the VEP VCF's `.tbi`, on every region query after a Nextflow run, although each task wrote its index after its data file.
- **Root cause:** publishDir (mode `copy`) copies a task's output files in parallel. The small index finishes first and the large BAM or VCF gets the later time.
- **Why it matters:** the warning is noise there, and it hides the real case: an old index left beside a BAM or VCF that was rewritten, which serves the wrong regions without an error.
- **Fix:** `workflow.output.copyAttributes` in `nextflow.config` makes a copy keep the time its task gave the file, so an index written after its data stays newer than it, whatever order the copies finish in (`tests/test_publish_copy_index.sh` runs a real task to check it). For a file system that cannot keep times, main.nf's completion handler runs after the last copy. It sets each published index that this run wrote, and that is older than its data file, to the data file's time. An older index from before the run, or a hard link into `work/`, is left as it is and named in a warning. `validate-setup.sh` warns about any index under the sample folder older than its data file: index it again when the data changed, touch it when the file was only copied.

### bgzip/tabix not in bcftools image PATH
- **Failed:** `staphb/bcftools:1.21` does not include `bgzip` or `tabix` in `$PATH`
- **Fix:** Use `bcftools view -Oz -o output.vcf.gz` (native bgzip output) and `bcftools index -t` (native tabix index) instead of piping to `bgzip`/`tabix`
- **Alternative:** Use `quay.io/biocontainers/samtools:1.21` which includes all htslib tools

### MIS VCF conversion: 0-byte output files
- **Failed:** All 22 chr files in `mis_ready/` were 0 bytes
- **Root cause:** Script used `bgzip -c > output.vcf.gz` which failed silently because bgzip wasn't available
- **Fix:** See above — use `bcftools view -Oz -o`

## VEP Cache Issues

### VEP INSTALL.pl: Permission denied on temp directory
- **Failed:** `Cannot open Local file /opt/vep/.vep/tmp/homo_sapiens_vep_112_GRCh38.tar.gz`
- **Fix (then):** Ran with `--user root` and pre-created the temp dir with `chmod 777`. Step 13 no longer uses `INSTALL.pl`: it downloads the cache itself, checks it against Ensembl's `CHECKSUMS` and unpacks it, as the caller, with no world-writable folder.

### VEP INSTALL.pl: Silent download failure
- **Failed:** Container exits after "downloading..." with no cache files extracted
- **Root cause:** The 17GB download timed out or was interrupted; INSTALL.pl doesn't retry
- **Fix:** Download manually with `wget -c` (supports resume), then extract with `tar xzf`, then run VEP with `--cache --dir_cache /path/to/cache`

## General Docker Tips

### Always use resource limits
```bash
docker run --cpus 4 --memory 8g ...
```
Without limits, tools like DeepVariant or minimap2 will consume ALL available RAM and crash the host.

### Build for amd64 from macOS
```bash
docker build --platform linux/amd64 ...
```
macOS is arm64; most Linux servers are amd64. Images built on Mac without `--platform` won't run on amd64 servers.

### Use --rm for one-shot containers
Always use `--rm` for analysis containers to avoid accumulating stopped containers. Use `-d` (detached) for long-running jobs.

### Run containers as the caller, not as root
Most bioinformatics containers name a non-root user of their own, which may not be able to write to a bind-mounted host folder. The early scripts ran every container with `--user root`, which left root-owned files in the sample folder. The step scripts now start each container through `run_in` (`scripts/lib/common.sh`) as the caller (`--user` with the caller's UID and GID, `HOME=/tmp`), with only the sample folder writable, plus any folder the call names with `--rw` (a shared index, for example). A step whose image cannot run unprivileged passes `--root` at its call, with the reason in a comment. The Nextflow `docker` profile runs each task as the caller too (`-u ${UID}:${GROUPS}`, `HOME=/tmp`). `CNVPYTOR` and `MITO_VARIANTS` (step 20's shifted-reference pass) run as root, and each gives its work files back to the caller when its script ends, also when it fails; Nextflow's `docker.fixOwnership` does it only after a task that succeeds, and only in an image whose `chown` knows GNU's `--from` (BusyBox's does not). A file they write outside their work directory stays root's.

## CI / Workflow Issues

### ShellCheck warnings still fail the GitHub Action
- **Observed:** `ludeeus/action-shellcheck@master` exits non-zero even when configured with `severity: warning`
- **Impact:** Once the check is required on `main`, "warning-only" findings still block merges
- **Fix:** Clear ShellCheck warnings before enabling required status checks, or explicitly relax the workflow instead of assuming warnings are advisory only

### Early grep exits can fail a pipeline

ShellCheck 0.12.0 reports SC2337 when `grep -q` can close a pipe after its
first match. With `pipefail` set, the producer's SIGPIPE can fail the whole
pipeline despite the match. For piped input, use `grep ... > /dev/null` so
`grep` reads to the end and the pipeline still reports producer errors.

### Protect `main` only after CI is green
- **Observed:** Required status checks become a trap if you enable branch protection while the default branch or active PR branch is still red
- **Fix:** Get `Lint` and `Smoke Tests` green first, then enable required checks, block force-pushes, and block deletion

## MToolBox Issues

### MToolBox: No working Docker image exists
- **Failed:** `robertopreste/mtoolbox:latest` — "repository does not exist or may require docker login"
- **Also checked:** No image on quay.io/biocontainers, ghcr.io, or Docker Hub
- **Root cause:** MToolBox was never officially containerized. GitHub issue #107 (Mar 2022) confirms: "Not at the moment."
- **Fix:** Use GATK Mutect2 in mitochondrial mode instead (`broadinstitute/gatk:4.6.2.0`, the version the scripts pin). Mutect2 handles mitochondrial heteroplasmy detection natively and is well-maintained.

## CNVnator Issues

### CNVnator: Biocontainer tag with wrong build hash
- **Failed:** `quay.io/biocontainers/cnvnator:0.4.1--py312hc02a2a2_7` — manifest not found
- **Fix:** Use `quay.io/biocontainers/cnvnator:0.4.1--py312h99c8fb2_11`. Biocontainer hashes encode the conda build hash and change between builds. Always verify at quay.io/repository/biocontainers/cnvnator.

## Delly Issues

### Delly: Biocontainer tag doesn't exist
- **Failed:** `quay.io/biocontainers/delly:1.2.9--ha41ced6_0` — manifest not found
- **Fix:** Use `quay.io/biocontainers/delly:1.7.3--hd6466ae_0` (latest as of Mar 2026). Biocontainer tags are version-specific and change frequently — always verify at quay.io/repository/biocontainers/delly.

### Delly: SV annotation phase takes 2-3 hours
- **Observed:** Delly's "SV annotation" step runs for 2-3 hours at 100% CPU on a 30X WGS genome. No new log output appears during this time, which can look like the process is stuck.
- **This is normal.** Delly genotypes every candidate SV site against the reference, which is CPU-intensive. Total runtime for 30X WGS: ~3-4 hours.
- **Tip:** Use `docker stats` to confirm the container is still using CPU. If CPU is at 0%, the process may actually be stuck.

### Delly: Output is BCF format, not VCF
- **Gotcha:** Delly writes BCF (binary VCF), not VCF. The output file has a `.bcf` extension.
- **Fix:** Convert with `bcftools view input.bcf -Oz -o output.vcf.gz` and index with `bcftools index -t output.vcf.gz`. The pipeline script handles this automatically.

### CNVnator: ROOT file appears empty (266 bytes) during tree extraction
- **Observed:** During the `-tree` step, the `.root` file stays at 266 bytes (just the ROOT header) until the entire BAM is parsed.
- **This is normal.** For a 30X WGS (~80GB BAM), the tree step takes ~5-10 minutes. The ROOT file grows to ~900MB-1.2GB only at the very end when the tree is flushed to disk.
- **If the container exits and the file is still 266 bytes:** Check if a corrupt `.root` file from a previous failed run is blocking it. Delete and retry.

## CPSR/PCGR Issues

### CPSR: --pcgr_dir path confusion (PCGR 1.x, historical)
- **Failed:** `cpsr --pcgr_dir /genome/pcgr_data/data` → "Data directory (/genome/pcgr_data/data/data) does not exist"
- **Root cause:** CPSR 1.x internally appends `/data` to whatever `--pcgr_dir` you pass. If you point to the `data/` directory inside the extracted bundle, it looks for `data/data/`.
- **Fix (1.x):** Point `--pcgr_dir` to the **parent** of the `data/` directory: `--pcgr_dir /genome/pcgr_data` (not `/genome/pcgr_data/data`)
- **Superseded by PCGR 2.x** — the `--pcgr_dir` flag no longer exists. See migration notes below.

### CPSR: Docker image is inside PCGR
- **Failed:** `sigven/cpsr:2.0.0` does not exist on Docker Hub
- **Fix:** Use `sigven/pcgr:2.2.5` which bundles both `pcgr` and `cpsr` binaries at `/usr/local/bin/`

### PCGR 2.x Migration (1.4.1 to 2.2.5)
- **CLI completely changed:** The `--pcgr_dir` flag is gone. Replaced by `--refdata_dir` (for the ref data bundle) and `--vep_dir` (for the VEP cache). These are separate mount points inside the container.
- **Docker volumes changed:** PCGR 1.x used a single `-v ${GENOME_DIR}:/genome` mount. PCGR 2.x requires four separate mounts: VEP cache (`:/mnt/.vep`), ref data bundle (`:/mnt/bundle`), input VCFs (`:/mnt/inputs`), and outputs (`:/mnt/outputs`).
- **Data bundle is smaller and different:** The old monolithic ~21 GB bundle (`pcgr.databundle.grch38.20220203.tgz`) that included VEP cache is replaced by a smaller ~5 GB ref data bundle (`pcgr_ref_data.20250314.grch38.tgz`). VEP cache is now provided separately (reuse the same cache from step 13).
- **Bundle extraction requires extra step:** After `tar xzf`, the extracted `data/` directory must be moved into a version-stamped directory: `mkdir -p 20250314 && mv data/ 20250314/`. The `--refdata_dir` mount points to this version directory.
- **Docker tag:** `sigven/pcgr:1.4.1` → `sigven/pcgr:2.2.5`. The image still bundles both `pcgr` and `cpsr` binaries.
- **Old data bundle is incompatible:** If you have the 1.x bundle, you must download the 2.x bundle fresh. The directory structure and expected paths are completely different.

## Michigan Imputation Server Notes

### Minimum 20 samples per job
- MIS is designed for genotyping array data from cohort studies
- Single-sample WGS submissions may be rejected (20-sample minimum)
- For individual WGS: imputation adds minimal value (you already have 90%+ variant coverage)
- Main benefit for WGS would be **phasing**, not imputation

### Registration required
- Must create account at imputationserver.sph.umich.edu
- API tokens expire after 30 days
- Results auto-deleted after 7 days

### TOPMed panel is best for Europeans
- TOPMed Freeze 8 (r2): 132K samples, 705M variants, GRCh38 native
- Uses `chr` prefix (which GRCh38 BAMs already have)
- HRC r1.1 (32K samples) is European-centric but hg19 only

## Alternative Variant Caller Issues

### FreeBayes 1.3.7: SIGILL crash (exit code 132)
- **Failed:** `quay.io/biocontainers/freebayes:1.3.7--h1870644_0` — `freebayes --version` works, but actual variant calling triggers `SIGILL` (illegal instruction, exit code 132)
- **Tested on:** Intel i5-14500
- **Root cause:** Likely a build-time CPU optimization mismatch in the 1.3.7 biocontainer binary
- **Fix:** Use `quay.io/biocontainers/freebayes:1.3.6--hbfe0e7f_2` which works correctly

### FreeBayes: Memory grows to ~13 GB on full genome
- **Observed:** FreeBayes memory usage grows unpredictably during full-genome runs: 463MB at 30 min, 6.4GB at 60 min, 12.7GB at 90 min, then stabilizes ~12GB
- **Original limit:** `--memory 16g` was too tight — would have OOM-killed at 80% usage
- **Fix:** Use `--memory 32g` for full-genome runs. Peak observed was 12.8GB but growth is non-linear and region-dependent.

### FreeBayes: Single-threaded, no parallelism
- **Observed:** FreeBayes has no `-t` or `--threads` flag. Full 30X WGS takes 8-12 hours.
- **Workaround:** Use `--region chr22` (or `INTERVALS=chr22`) for quick testing (~20-40 min)
- **For production:** Consider GNU parallel with per-chromosome regions, then merge VCFs

### GATK HaplotypeCaller: bcftools index fails on existing .tbi
- **Failed:** `bcftools index -t` fails with "index file exists" after GATK already creates its own `.tbi`
- **Fix:** Use `bcftools index -ft` (with `-f` force flag) to overwrite the GATK-generated index

### GATK HaplotypeCaller: Requires .dict file
- **Failed:** GATK HaplotypeCaller fails if `Homo_sapiens_assembly38.dict` is missing
- **Fix:** Generate once with `gatk CreateSequenceDictionary -R /genome/reference/Homo_sapiens_assembly38.fasta`

### bcftools isec: -R vs -r for region strings
- **Failed:** `bcftools isec -R chr22` treats `-R` (uppercase) as a BED file path, fails with "file not found"
- **Fix:** Use `-r chr22` (lowercase) for region strings. `-R` expects a file.

### TIDDIT >=3.9: Requires BWA index for local assembly
- **Failed:** `tiddit --sv` exits with "The reference must be indexed using bwa index; run bwa index, or skip local assembly (--skip_assembly)"
- **Root cause:** TIDDIT 3.9+ uses local assembly for breakpoint refinement, which requires BWA index files alongside the reference
- **Fix:** Use `--skip_assembly` when no classic BWA index is available. TIDDIT's assembly step calls classic `bwa`, which needs the classic index files (`.amb .ann .bwt .pac .sa`). BWA-MEM2's index (`.bwt.2bit.64`, `.0123`) is a different format and does not work, even after aligning with BWA-MEM2.

### TIDDIT: Image tag 3.7.0 doesn't exist on quay.io
- **Failed:** `quay.io/biocontainers/tiddit:3.7.0--py312h24f4cff_1` — manifest unknown
- **Fix:** Use `quay.io/biocontainers/tiddit:3.9.5--py312h6e8b409_0`. Always verify tags at quay.io/repository/biocontainers/tiddit.

### Strelka2: --callRegions needs bgzipped + tabixed BED
- **Failed:** `--callRegions reference.fasta.fai` → "Can't find expected call-regions bed index file"
- **Fix:** Create a proper bgzipped BED file with tabix index. Use GATK container for bgzip/tabix (not in bcftools or samtools staphb images).

### bgzip/tabix not in staphb/samtools or staphb/bcftools images
- **Observed:** Neither `staphb/samtools:1.20` nor `staphb/bcftools:1.21` include `bgzip` or `tabix` in PATH
- **Fix:** Use `broadinstitute/gatk:4.6.1.0` which has both at `/usr/bin/bgzip` and `/usr/bin/tabix`. Or use `bcftools view -Oz` as a bgzip alternative.

### FreeBayes chr22 variant count (3x more than DeepVariant)
- **Observed:** on chr22 FreeBayes calls about 3x as many variants as DeepVariant, and more than that against GATK
- **Interpretation:** The FreeBayes-only variants are mostly false positives. FreeBayes maximizes sensitivity at the cost of precision.
- **Recommendation:** Always quality-filter FreeBayes output with `bcftools filter` or `vcffilter` before use.

## Chip Data Conversion (Genotyping Arrays → VCF)

### plink silently corrupts single-sample homozygous ALT genotypes
- **What failed:** `plink --23file` (1.9) to import + `plink2 --ref-from-fa force` to fix REF/ALT
- **Why:** For single-sample data, ALL homozygous positions are monomorphic. The single-sample import sees only one allele there and leaves the second allele missing in the `.bim` (the format has two allele columns; the import does not fill the second). `--ref-from-fa` does not fill in a missing allele, so it cannot create a proper ALT. Homozygous ALT genotypes silently become homozygous REF. A `.bim` that declares both alleles is fixed correctly by `--ref-from-fa`.
- **Verified:** on one homozygous-alternate chip position (chip genotype AA where the reference base is T): plink wrote `REF=A, ALT=., GT=0/0` (WRONG); bcftools wrote `REF=T, ALT=A, GT=1/1` (CORRECT). Every homozygous-ALT position of a chip is hit.
- **Fix:** Use `bcftools convert --tsv2vcf -f <reference.fa>`. Single command, no intermediate binary format.

### plink 1.9 --23file quirks
- `--allow-extra-chr` cannot be used with `--23file`
- Female samples with Y calls (MyHeritage GSA PAR region) error with sex=F
- Sex inference defaults to male unless explicitly set

### MyHeritage CSV must be converted to TSV
- Quoted CSV with `"RSID","CHROMOSOME","POSITION","RESULT"` columns
- Strip `##` comments, header, quotes; convert commas to tabs

### bcftools hg19 VCF needs chr prefix before liftover
- hg19 reference uses numeric chromosomes; chain file expects chr prefix
- `bcftools annotate --rename-chrs` between conversion and liftover

### PharmCAT chip vs WGS results (MyHeritage GSA, verified 2026-03-31)
- **Correct:** CYP2B6, CYP4F2, DPYD and NUDT15 matched the WGS diplotypes
- **Missed:** CYP2C19 (25 missing), VKORC1 (1 missing)
- **Wrong:** CYP3A5 can come out as the reference diplotype because 4 of its defining positions are not on the chip, whatever the genotype there
- **Fix:** treat a chip-only call as unresolved when any of its defining positions are missing from the chip, and confirm it from WGS before relying on it
- Total: 888 missing PGx positions from the GSA chip

### ROH and PRS need special flags for chip data
- ROH: `-G30` required (no FORMAT/PL in chip VCF)
- PRS: `no-mean-imputation` required (single sample lacks allele frequencies)
- PRS matching: a chip matches a much smaller share of a large scoring file than WGS does

## v0.3.0 Tool Additions (Apr 2026)

### ExpansionHunter v5.0.0: Completely different CLI from v2.5.5
- **Old (v2.5.5):** `--bam`, `--ref-fasta`, `--repeat-specs` (directory), `--vcf`, `--json`, `--log` (all required)
- **New (v5.0.0):** `--reads`, `--reference`, `--variant-catalog` (single JSON), `--output-prefix`, `--threads`
- **The `--log` flag is gone** in v5.0.0. Do NOT pass it or the command will fail.
- **Biocontainer image:** `quay.io/biocontainers/expansionhunter:5.0.0--hc26b3af_5`. Binary is `ExpansionHunter` (on PATH, not at `/ExpansionHunter/bin/`).
- **Bundled catalog:** `/usr/local/share/ExpansionHunter/variant_catalog/grch38/variant_catalog.json` (31 loci). No need to download separately.

### GRIDSS: Requires BWA index (not minimap2)
- **Failed:** GRIDSS exits with "BWA index not found" when using default minimap2 alignment
- **Fix:** Build the classic BWA index (`bwa index` on the reference, about an hour). GRIDSS runs classic `bwa` internally, so BWA-MEM2's index files (`.bwt.2bit.64`) do not help, and aligning with BWA-MEM2 first does not provide the index it needs. The `04b-gridss.sh` script checks for the classic files and prints the command.
- **Note:** GRIDSS outputs ALL SVs as BND (breakend) notation. Standard DEL/DUP/INV types require post-processing conversion for SURVIVOR merge compatibility.

### GRIDSS: 32 GB memory requirement
- **Observed:** A 28 GiB GRIDSS heap inside a 32 GiB container left 4 GiB for everything outside the heap, including BWA and samtools.
- **Fix:** Run GRIDSS with `--memory 32g` and a 24,320 MiB heap, given as `--jvmheap` and as `JAVA_TOOL_OPTIONS`. The synthetic deletion test returned the same breakend records with a 28 GiB and a 24 GiB heap.

### Java tools: the heap must leave room inside the container limit
- **Observed:** A Java heap close to its container limit gets the container killed (exit 137): Java uses memory outside its heap (metaspace, thread stacks, buffers), and the file cache of the files it writes counts against the same limit. Picard's liftover failed at 8 GiB in a 10 GiB container and passed at 5 GiB. Without `-Xmx` the heap is whatever Java or the tool's wrapper picks, and several wrappers hard-code one (HaploGrep 3's asks for 10 GiB in a 2 GiB container).
- **Fix:** Every Java launch gets an explicit heap of at most 75% of its limit less 256 MiB, from one helper per side: `jvm_xmx` in `scripts/lib/jvm-heap.sh` and `jvmXmx` in `modules/local/jvm_heap.nf`. A limit under 1 GiB is refused. A wrapper that hard-codes `-Xmx` gets `_JAVA_OPTIONS`, which Java reads after the command line. The fake docker refuses any JVM launch without a heap within the rule, and `tests/test_jvm_heap.sh` renders every Java process at 1 to 64 GB.

### GRIDSS: ENCODE blacklist download
- **Observed:** GRIDSS benefits from an ENCODE blacklist to suppress known artifact regions
- **Fix:** Script auto-downloads `ENCFF356LFX.bed.gz` (hg38 blacklist) from ENCODE on first run. If download fails (offline), GRIDSS runs without it (lower precision but still functional).

### fastp: Maximum 16 threads despite --workers flag
- **Observed:** fastp accepts `-w` (workers) up to 16. Values above 16 are clamped to 16. The `-w` flag controls I/O worker threads; actual adapter detection is single-threaded.
- **Recommendation:** Use `-w` matching `THREADS` up to 16. For most WGS runs, `-w 4` is sufficient.

### fastp: BGI/MGI adapter auto-detection
- **Observed:** fastp's `--detect_adapter_for_pe` works for Illumina, BGI, and MGI adapters without specifying adapter sequences. BGI/MGI adapters are compiled into fastp's `knownadapters.h`.
- **No action needed:** The `--detect_adapter_for_pe` flag handles all common sequencing platforms.

### mosdepth: --fast-mode counts overlapping mates twice
- **Observed:** `--fast-mode` counts every base from a read's start to its end. It does not correct for the two mates of a pair that overlap, and it does not read the CIGAR, so the bases of a deletion count as read. A short-insert pair lifts the depth of its overlap to 2 where one fragment was read. The per-base `.per-base.bed.gz` is left out by `--no-per-base`, not by `--fast-mode`; this entry said otherwise before.
- **Why it mattered:** step 16b's gene callability pass ran with `--fast-mode`, so a gene with fewer than 10 fragments over its bases could still reach 10x and read as read.
- **Fix:** the gene callability pass runs without `--fast-mode`. The genome-wide 500 bp pass keeps it, because it only describes depth. Use `--fast-mode` only where a base's depth decides nothing.

### MultiQC: Auto-discovers fastp JSON by content, not filename
- **Observed:** MultiQC identifies fastp output by looking for `"before_filtering": {` in JSON files, not by filename pattern. Files must end in `.json`.
- **Tip:** Ensure fastp's `-j` output uses `.json` extension.

### Octopus: No issues observed
- Docker image `dancooke/octopus:0.7.4` works out of the box for germline calling
- Supports `--threads` for parallelism (unlike FreeBayes)
- Typical memory: 8-12 GB for 30X WGS (much less than FreeBayes peak of 13 GB)

## PharmCAT 3.x Migration (2.15.5 to 3.2.0)

### Preprocessor script renamed (no .py extension)
- **Old (2.15.5):** `python3 /pharmcat/pharmcat_vcf_preprocessor.py`
- **New (3.2.0):** `python3 /pharmcat/pharmcat_vcf_preprocessor`
- **Impact:** Step 7 preprocessor command must drop the `.py` suffix or the container exits with "No such file"

### Reporter flags: must be explicit for both formats
- **Old (2.15.5):** `-reporterJson` produced JSON; HTML was always generated by default
- **New (3.2.0):** If ANY format flag is specified, ONLY those formats are produced. To get both HTML and JSON, you must pass `-reporterJson -reporterHtml`
- **Impact:** Step 7 now passes both flags explicitly. Without `-reporterHtml`, the HTML report (used for manual review) would silently stop being generated.

### JSON property rename: wildtypeAllele to referenceAllele
- **Old (2.15.5):** `wildtypeAllele` property in gene result JSON objects
- **New (3.2.0):** Renamed to `referenceAllele`
- **Impact:** Step 27's JSON parser does not use this property directly, so no code change was needed. Any downstream scripts or notebooks that parse `wildtypeAllele` must be updated.

### New features in 3.2.0
- **NAT2 calling:** PharmCAT 3.x includes improved NAT2 acetylator status calling
- **BCF support:** Preprocessor now accepts BCF input files directly (no conversion needed)
- **Single-gene calling:** New `-g` flag allows running PharmCAT on a single gene (useful for targeted re-analysis)

## Nextflow version compatibility (2026-06)

### The pipeline needs Nextflow 26.10.0 or newer
- **Observed:** A full run requires the validated Nextflow release (`NEXTFLOW_VERSION` in `versions.env`; 25.10.4 when this was found, 25.10.8 until October 2026, 26.04.7 until 2026-10-14, 26.10.x since). Other versions fail before any process executes:
  - **26.04.4** — the strict config parser rejects top-level `def`/variable declarations in `nextflow.config` ("Variable declarations cannot be mixed with config statements"), and then the `def check_max(...)` function in `conf/base.config` ("Unexpected input: '('").
  - **24.04.4** — the DSL2 module parser flags the optional annotation inputs in `modules/local/vcfanno/main.nf` as "Variable already defined in the process scope" (`cadd_snv`/`cadd_indel`/`spliceai_*`/`revel`/`alphamissense`, referenced inside the `def has_nochr`/`def has_chr` expressions). 25.10.4 tolerates this; 24.04.4 does not.
- **Fix status:** `nextflow.config` is strict-parser-clean — the execution-report timestamp is inlined into each report path (no top-level `def`; see #30/#31), which also preserves per-run report history. `conf/base.config` has since replaced `check_max()` with `process.resourceLimits`, which clears the second 26.x parse error above. The last 26.x error was `VCF_PRECHECK` setting `FILTER_STATUS` and `FILTER_COUNTS` without declaring them as `env()` outputs; it declares them now. CI (`nextflow.yml`) runs `nextflow lint` and the all-tools stub run on both the pinned release and the newest 26.10.x release; the real-data runs (`e2e.yml`) use the pinned release. The pinned job also runs every stub on the oldest release the manifest accepts. The vcfanno input scope is not refactored, so 24.x still fails.
- **25.10 stopped working later:** Nextflow 25.10.4 and 25.10.9 cannot compile `main.nf`: they stop with "String too long" (113,813 characters, and the limit is 65,535). The manifest still accepted 25.10.4, and nothing in CI ran it. 26.04.0 is the oldest stable release that starts the pipeline.
- **26.04 can hang:** a run on 26.04.x can stop without an error and never finish, because [its local executor loses track of what is free](#the-local-executor-can-lose-track-of-free-memory-and-a-task-that-needs-all-of-it-then-never-starts). No 26.04 release has the fix (we read 26.04.0 to 26.04.9), and 26.10.0 is the first stable one that does, so it is the floor now.
- **26.10.0 to 26.10.7 can hang too, for another reason:** when Nextflow cannot submit a task at all and the task's error strategy is `ignore`, which our report-only tools use, the run waits for ever. Resource accounting has no part in it. Nextflow 26.10.8 has the fix (nextflow-io/nextflow#7894), so we pin 26.10.9. The floor stays at 26.10.0: with an older 26.10.x, stop a run that hangs like this and start it again with `NXF_VER=26.10.9` and `-resume`.
- **Tip:** `NXF_VER=26.10.9 nextflow run main.nf ...` runs the release the real-data tests use; `run-all.sh` sets `NXF_VER` from `versions.env` unless you set it yourself. The `manifest.nextflowVersion` floor is `!>=26.10.0`; there is no cap, and 26.10.x passes the lint and stub checks. Nextflow before 26.04 compiles `main.nf` before it reads that floor, so the `mainScript` line of `nextflow.config` checks the version too. An older release stops there and names the version it needs and why.

### CYP2D6 copy number: no single caller settles it (withdrawn lesson)
- **Withdrawn:** an earlier version of this entry told readers to trust pypgx on the BAM over Cyrius and PharmCAT for CYP2D6 deletion and duplication alleles, because pypgx made a deletion call where Cyrius returned `None/None` and PharmCAT `No Result`. That conclusion does not hold.
- **Why:** pypgx calls copy number from read depth. On a reference with ALT contigs and an aligner that is not run ALT-aware, reads from the CYP2D locus can split between the primary copy and an ALT copy, depth on the primary drops, and a depth-based caller can report a whole-gene deletion that is not there.
- **Rule:** on a reference with ALT contigs, compare CYP2D6 depth with its flanks before trusting any copy-number call from pypgx or Cyrius, and report CYP2D6 only when two callers agree. A Cyrius `None/None` means "no call", not "no deletion" and not "deletion". If you have a clinical lab result for CYP2D6, it outranks all of these.

### A reference with ALT contigs and an aligner that is not run ALT-aware thin the depth at paralogous loci
- **Failed:** `setup.sh` installed the Broad `Homo_sapiens_assembly38.fasta` (3,366 sequences, with ALT, HLA and decoy contigs), and step 02 aligned with plain `minimap2 -x sr`. A read that matches a primary locus and its ALT copy equally well got MAPQ 0, and callers skip MAPQ 0 reads, so depth thinned at CYP2D6, the MHC and KIR. Measured on the HG002 fixture (`ALT depth A/B` workflow): depth at MAPQ >= 1 was 0.0x at CYP2D6 and HLA-A where the no-ALT analysis set gives 16.8x and 26.9x, and 85% of the MHC reads were aligned to ALT or HLA contigs. See [realignment](realignment.md#how-much-depth-alt-contigs-cost).
- **Root cause:** ALT contigs only help an aligner that is run ALT-aware (BWA-MEM with the `.alt` file and its post-processing, or DRAGEN's graph reference); the pipeline runs none. The extra contigs also forced per-contig workarounds in CNVpytor and Delly.
- **Fix:** the default reference is NCBI's GRCh38 no-ALT analysis set, `reference/GRCh38_no_alt_analysis_set.fasta` (195 sequences), under a new name so an old file is never read by accident. `validate-setup.sh` fails on a reference with `_alt` or `HLA-` contigs (unless `ALLOW_ALT_REFERENCE=true`) and on a BAM whose `@SQ` names and lengths differ from the `.fai`, naming the first difference.
- **Rule:** a change of reference means realigning every sample, from FASTQ or from the old BAM ([realignment](realignment.md)). Never run a step on a BAM whose header does not match the reference; `validate-setup.sh` checks it.

## CNVpytor migration (2026-07)

### CNVpytor 1.3.2 biocontainer ships without GC/mask data and its downloader is broken
- **Failed:** `cnvpytor -his` aborts with `Some reference genome resource files are missing. Run 'cnvpytor -download'` — the `quay.io/biocontainers/cnvpytor:1.3.2--pyhdfd78af_0` image's `cnvpytor/data/` dir contains only an empty `readme.txt`.
- **Failed:** `cnvpytor -download` itself crashes in 1.3.2 (`AttributeError: 'PosixPath' object has no attribute 'split'` in `genome.py`), so it cannot self-heal.
- **Fix:** Pre-download the pinned **v1.3.2** GC/mask files and bind-mount them onto the container's package data dir (`/usr/local/lib/python3.12/site-packages/cnvpytor/data`). Runs then work fully offline (verified with `--network none`). See `docs/00-reference-setup.md`.

### CNVpytor's resource check requires every genome's files to exist, not just hg38
- **Observed:** `genome.py:check_resources()` iterates every bundled reference genome (hg19, hg38, chm13v2.0, chm13v1.1, kn99) and `os.path.exists()`-checks each `gc_file`/`mask_file`. Mounting only `gc_hg38.pytor`+`mask_hg38.pytor` still fails the check.
- **Fix:** Provide all seven files. Only `gc_hg38.pytor`/`mask_hg38.pytor` are actually read for an hg38 BAM; the others just need to exist (the check is existence-only). All seven total ~90 MB.

### CNVpytor container has no bcftools/bgzip
- **Observed:** Unlike the old CNVnator biocontainer, `cnvpytor:1.3.2` bundles no bcftools/bgzip/tabix/samtools.
- **Fix:** The bash step runs a separate `staphb/bcftools` container for VCF normalization; the Nextflow module splits into two processes (`CNVPYTOR` calls → `CNVPYTOR_VCF` reheader/sort/index). `cnvpytor -view` emits a proper VCFv4.2 (SVTYPE/END/SVLEN, ALT DEL/DUP/LOH, GT/CN) but only carries `##contig` lines for processed chromosomes — reheader from the reference `.fai` before merging with Manta/Delly in step 22.

## Real-data lessons from full-WGS runs (2026-07)

### CNVpytor chokes on GRCh38 ALT/HLA/decoy contigs — restrict `-rd` to canonical chromosomes
- **Failed:** On a real full-reference GRCh38 BAM (hundreds of ALT/HLA/decoy contigs), `cnvpytor -rd` (no `-chrom`) crashes/stalls during read-depth import and produces **no calls** (only a tiny stub `.pytor`). The bundled GC-correction data covers only the main chromosomes. A chr20-only validation did **not** surface this.
- **Fix:** Pass `-chrom chr1 … chr22 chrX chrY` to the `-rd` step (`scripts/18-cnvpytor.sh` + `modules/local/cnvpytor`). Validated on two real 30× genomes. Lesson: validate depth-based callers on a **full** BAM, not a single chromosome.

### pypgx image must match the bundle version — 0.27.0 mismatched 0.26.0 and shipped pandas 3.0.3
- **Failed:** `pypgx:0.27.0--pyh106432d_0` failed **all** genes at runtime with `pandas.errors.LossySetitemError` / `TypeError: Invalid value` — pypgx assigns floats into int columns, which pandas ≥2.1 (the 0.27.0 image bundles **3.0.3**) rejects. It was also mismatched against the pipeline's **0.26.0** `pypgx-bundle`. The smoke test only runs `pypgx --version`, so CI could not catch it.
- **Fix (v0.8.2):** pin the image to **`pypgx:0.26.0--pyh7e72e81_0`** to match the bundle (pandas 2.3.3, no error). Verified end-to-end on a real 30× genome: **23/23 genes succeed**. Lesson: the pypgx image version MUST track the `pypgx-bundle` branch, and bumping one without the other (and without a real gene-call test) silently breaks step 32.

### Stranger over-flags RFC1 (CANVAS) from short reads — do not read it as a diagnosis
- **Observed:** Stranger can report RFC1 `STR_STATUS=full_mutation` for a modest expansion of the degenerate `AARRG` motif. CANVAS requires the **AAGGG** motif specifically, **biallelic**, at **~400–2000+** repeats — short-read ExpansionHunter cannot resolve AAGGG vs the benign AAAAG, and the catalog's `STR_PATHOLOGIC_MIN=12` is not the clinical threshold.
- **Interpretation:** Treat an RFC1 flag as **uninterpretable from short-read WGS** — confirm with motif-aware/flanking-PCR testing only if clinically indicated. (Documented in `docs/09b-stranger.md`.)
- **Since then:** ExpansionHunter's count still cannot tell the motifs apart, but when Stranger flags RFC1, step 9b counts the motif in the reads over the repeat (`og str motif`, a port of the first `bin/rfc1_motif.py`) and gives a verdict; without the sample's BAM and its index the verdict is `not_checked` ([STR Annotation, Notes](09b-stranger.md#notes)).

## Vendor VCF intake (2026-10)

### PharmCAT's Java step stops on a backslash in a valid header line
- **Failed:** `pharmcat.jar` exits with `Error parsing metadata: character to be escaped is missing` when a `##FILTER` or `##INFO` line holds a backslash. bcftools writes such a line itself for a soft filter with a quoted string (`bcftools filter -s LowDP -e 'FORMAT/DP<10 && GT!="0/0"'`), and the VCF 4.3 spec asks for the escape. The preprocessor copies the line through; the bundled vcf-parser 0.3.1 refuses it. PharmCAT 3.4.0 bundles the same parser.
- **Fix:** step 07 and the PHARMCAT module rewrite the header of PharmCAT's own copy (`\"` to `'`, any other `\` to `/`, on `##` lines) before the Java step. The calls are the same as without the line. Remove the rewrite once a PharmCAT release bundles a newer vcf-parser; bumping PharmCAT is not the fix.

### Ensembl contig names fail silently
- **Failed:** with contigs named `1`, `MT`, `bcftools view -r chrM` returns no record with exit 0, so haplogrep3 writes a header-only file, and the ROH summary's `chrX|chrY` filter lets `X` through. Only the ClinVar screen failed loudly, and only when selected.
- **Fix:** `VCF_PRECHECK` stops the run before any analysis when no contig holding records is chr-named, and prints the `bcftools annotate --rename-chrs` command. Lesson: a step that selects a region by name must not read zero records as a clean result.

### `bcftools norm -f` stops at the first contig the reference lacks
- **Failed:** exit 255 (`The sequence "NT_113889.1" was not found`) on the full chr-renamed ClinVar file, and on a sample record on a scaffold the reference lacks (a half-done rename, or the no-alt reference).
- **Fix:** the ClinVar screen reads both files only on the contigs they share with each other and the reference, with a targets file whose end is a constant (`chrom 1 2147483647`): a header without contig lengths would otherwise give an empty region and zero records.

### `workflow.onComplete` saw `workflow` as null
- **Failed:** `Cannot get property 'success' on null object` on every run under Nextflow 25.10: the handler runs with the script binding's variable map as its delegate, and a map answers null for a name it lacks.
- **Fix:** the handler reads local variables (`run_info`, `run_log`, `outdir`) set in the workflow body; closures resolve those where they are written.

## PGx consensus and the step backlog (2026-10)

### The planned CYP2D6 depth rule passed the broken BAM and flagged the clean one
- **Failed:** the plan for step 32's CYP2D6 depth check was a ratio rule: unreliable when CYP2D6 has less than 0.6 of the depth of its flanks. On the e2e fixture's CYP2D slice, mapped to the no-ALT reference, CYP2D6 has 0.62 of the flank depth with all reads and 0.57 at MAPQ >= 1, its normal value; mapped to the Broad hg38 FASTA with ALT contigs, CYP2D6 keeps 0.28 of the flank depth with all reads. On those measured depths the ratio cut at 0.6 flagged the clean BAM and passed the broken one ([CYP2D6 depth check](32-pypgx.md#cyp2d6-depth-check)).
- **Why:** CYP2D6 sits beside CYP2D7 and CYP2D8, so its depth is below the flanks on a correct alignment too. What an ALT contig changes is where the reads go: a third of them move to `chr22_KI270879v1_alt`, and the ones left get MAPQ 0.
- **Fix:** the shipped rule (`og pgx cyp2d6-check`, a port of the first `bin/cyp2d6_depth_check.py`) is the share of reads with MAPQ >= 1: unreliable when more than 40% of the reads at CYP2D6 (when it has at least 15% of the flank depth) or in the flanks have MAPQ 0. The share is 0.91 without ALT contigs and 0.005 with them. The ALT depth A/B workflow runs the check on both mappings and fails unless it passes the first and flags the second.
- **Rule:** measure a threshold on both the good and the broken input before writing it down; a ratio that sounds right can sit on the wrong side of the normal value.

### SURVIVOR names its columns after the input samples and exits 0 on a missing file
- **Failed (found while replacing step 22's position binning):** SURVIVOR merge takes each output column's name from the input VCF's sample. Three callers of one sample give three columns with one name, which bcftools then refuses. And when it cannot open an input it prints a message and exits 0.
- **Fix:** step 22 and `SURVIVOR_PREP` rename each input's sample to the caller's name, and the step checks that SURVIVOR wrote a VCF instead of trusting the exit code.

### Yleaf downloads the whole hg38 FASTA unless its config names one
- **Failed:** Yleaf 3.2.1 checks for a full reference before anything else and downloads hg38 when its config file (inside the image, read-only) names none, also for a BAM, whose pileup never needs the sequence. Under `--network none` that fails.
- **Fix:** step 37 and `Y_HAPLOGROUP` pass `--ref-fasta "$REF_FASTA_C"` directly to `Yleaf` (originally set in a one-line Python launcher before calling Yleaf's `main()`).

### The Yleaf image has no samtools, and Yleaf then hangs instead of failing
- **Failed:** the image tests of Yleaf ran into their one-hour limit. The Bioconda recipe of Yleaf 3.2.1 lists no samtools, which Yleaf calls for a BAM (`samtools idxstats`, `samtools mpileup`). Yleaf runs each BAM in a `multiprocessing.Pool` worker and stops on the failed call with `SystemExit`; that kills the worker, and `Pool.map` waits for a result that never comes. With a serial pool the same run stops at once with `samtools: command not found`.
- **Also missing:** the package installs Yleaf's Python code only, without its data folder (marker positions, haplogroup tree): `setup.py` lists no package data. `setup.sh --yleaf-data` installs that folder from the release archive, checked by sha256, and the launcher points Yleaf at it.
- **Fix:** Yleaf 4, whose image ships its own data folder, and no launcher (`bin/yleaf_run.py` is gone). Step 37 and the pipeline write Yleaf's marker positions with `og y yleaf-positions` from the `setup.sh --yleaf-data` copy of that folder, then make the idxstats and the pileup at those positions in `SAMTOOLS_IMAGE` (with Yleaf's own flags). When the pileup has reads, `Yleaf -rp --ref-fasta` reads it instead of running samtools, with the data folder of its image. When the pileup is empty, Yleaf does not run: `og y yleaf-no-reads` writes the row Yleaf gives for too few markers, from the idxstats.

### A shared test report hid an export that trusted a call nothing verified
- **Failed:** the health-facts export wrote CYP2D6 at `high` from the saved summary's agreement while PharmCAT's report held the call as an outside call that step 36's current table no longer passed on, or with no table at all. The tests used one shared PharmCAT report (an outside `*1/*3`) under summaries that said something else, so no test had a folder a real run leaves.
- **Fix:** a fact that rests on an outside call is checked against step 36's table before it gets a confidence or guidance (`outside_calls_held` in `rust/crates/og-facts/src/build/pgx.rs`). The tests now put the report and the table on disk as the scenario has them (`cyp2d6_own_call`, `cyp2d6_handed_over` in `rust/crates/og-facts/tests/facts.rs`). A degraded copy of each joint-guidance fixture must release no more guidance and no higher confidence than the whole one.

## Dependency bumps (2026-10)

### The first `-resume` on Nextflow 26.04 caches nothing from a 25.10 work directory
- **Failed:** after the Nextflow 26.04.7 bump, a `-resume` over a work directory written by 25.10 reran every process. 26.04 hashes a map input by its keys and values where 25.10 hashed it differently, and every process here takes the `meta` map, so every task hash changed.
- **Fix:** none needed in the code; the first run after the upgrade starts a fresh work directory, and later resumes behave as before. A BAM that an earlier run already produced goes in through the BAM entry of the samplesheet instead of a resume.

### Renovate's `commitMessagePrefix` is used as written
- **Failed:** `"commitMessagePrefix": "deps"` gave PR titles like `deps Update python Docker tag to v3.14.8`: no colon, so not a conventional commit, while this page and `updating.md` said `deps:`.
- **Fix:** `semanticCommits` enabled with `semanticCommitType` `deps` and an empty scope (`ci` for the lint tools), which writes `deps: update ...` itself. The five PRs of 2026-10-09 were retitled by hand before the squash.

### `config:recommended` turned the `deps:` titles back into `chore:`
- **Failed:** Renovate's PR titles started with `chore:` although `semanticCommitType` said `deps`. `config:recommended` includes the `:semanticPrefixFixDepsChoreOthers` preset, whose package rules set `chore` for every package and `fix` for runtime dependencies. Package rules win over the top-level setting, and a dependency found by a custom regex manager has no dependency type, so every PR got `chore:`.
- **Fix:** `:semanticCommitTypeAll(deps)` after `config:recommended` in `extends`: its rule sets `deps` for every package and comes later, so it wins. The `ci` rule for the lint tools and the Renovate CLI comes later still. The dry run lists the new pins; the first Renovate PR after the change shows the title.

## Nextflow's local executor (2026-10)

### The local executor can lose track of free memory, and a task that needs all of it then never starts
- **Failed:** the Nextflow CI step that fails six kinds of stub task once on purpose (exit 137, as a kill for memory would) and reads the doubled memory of each retry went silent until the 45-minute job timeout, twice on real commits. Its config told the local executor it had 16 CPUs and 64 GB, and three of the retries ask for 64 GB each. A loop of that one step on Nextflow 26.04.7, on GitHub's 4-CPU runners, stopped the same way in 22 of 600 runs, and in 34 of 600 more runs with trace logging on.
- **Why:** Nextflow 26.04.7 keeps the local executor's free CPUs and memory in two plain fields (`availCpus` and `availMemory` in `LocalPollingMonitor`). One thread subtracts a task's request when it starts the task, another adds it back when the task ends, and nothing locks the two. When both happen at the same moment one of the changes is lost. In a hung run captured with trace logging, all 30 submitted tasks had completed, `.nextflow.log` said `No more task to compute`, and the executor still counted `availCpus: 16` and `availMemory: 62 GB` of 64. Two GB had gone missing from the count. The two retries waiting for 64 GB could not start, and no running task was left to free anything. In 33 of the 34 hangs captured that way the count of free memory was short. In the other one memory was right and the count of free CPUs was 4 of 16. In four of the 34 the executor counted more free CPUs than the 16 it was given, which is the same race the other way round: a lost subtraction lets it start more than it was told it has.
- **Fix:** nothing in this repo can repair the count, so the CI step no longer depends on it. It tells the executor it has 512 CPUs and 2048 GB, more than the 248 CPUs and 856 GB that all 46 task attempts of the run ask for added together, and fails when that stops being true. With that config the loop ran 600 times with no hang. The step also has a 10-minute limit of its own, and a failed job prints the tasks that were running or waiting and uploads `.nextflow.log`.
- **In a real run:** the same code counts the machine's CPUs and RAM, so a real run can stop the same way; we have not seen one do it. The loss needs one task to end in the instant another starts. Stub tasks that fail within milliseconds do that often; how often real tools do is not measured. What to look for and what to do is in [Troubleshooting](troubleshooting.md#the-run-is-silent-and-no-container-is-running). We reported the race upstream as [nextflow-io/nextflow#7816](https://github.com/nextflow-io/nextflow/issues/7816).
- **Fix status:** Nextflow 26.10.0 keeps both counts in atomic counters ([nextflow-io/nextflow#7652](https://github.com/nextflow-io/nextflow/pull/7652); the class is `ResourceTracker`), so a start and an end at the same moment no longer lose a change. The releases before it have the race (we read the source of 25.10.4, 26.04.0, 26.04.7 and 26.04.9). The pipeline moved to 26.10.0 on 2026-10-14, and refuses anything older since the floor moved there too: until then the CI step that runs every stub on the oldest accepted release could still hang, and one such run on 26.04.0 did, after 372 of 430 tasks. The CI step keeps its large executor.

## Polygenic scores on the default list (2026-10)

### pgsc_calc's own retry gives its first task more threads under the same memory cap
- **Failed:** in one run on a ~30x sample, the Nextflow PRS path stopped at its last tool. pgsc_calc v2.3.0's `FORMAT_SCOREFILES` ran on 2 CPUs in an 8 GB container and was killed (exit 137); pgsc_calc retried it on 4 CPUs in the same 8 GB, where it died with `BrokenProcessPool` (exit 1). pgsc_calc then exited 1, which our retry list does not cover, so the run ended. In another run `PRS_PREPARE` was killed at 2 GB and again at 4 GB.
- **Why:** pgsc_calc's `process_medium` label asks for 2 CPUs and 16 GB times the attempt, capped at `--max_memory`, and `pgscatalog-format` holds one scoring file per thread in memory. Under a fixed cap the retry raises the need and keeps the limit. Measured on a GitHub runner on the default list: about 14.2 GB on one thread, 15.7 GB on two, 23.8 GB on four.
- **Fix:** both entry points give `FORMAT_SCOREFILES` one thread, the whole of pgsc_calc's memory and no retry inside pgsc_calc. `PRS` asks for 24 GB and turns a memory kill inside pgsc_calc into exit 137, so Nextflow's retry doubles the cap; `PRS_PREPARE` asks for 16 GB. `tests/test_prs_memory.sh` checks the requests against the recorded figures on every pull request, and measures them again on dispatch.

### pgsc_calc drops a called 1/2 genotype unless `--keep_multiallelic` is set
- **Failed:** a fully called record with two ALT alleles (GT 1/2) at a score position was left out of the PRS. A score whose effect allele is one of those ALTs lost a copy the reads had called, and the score could still pass the 75% match rate and publish a sum.
- **Why:** pgsc_calc v2.3.0 converts the genotypes with plink2 `--max-alleles 2` unless `--keep_multiallelic` is set, so it drops every multiallelic record.
- **Fix:** step 25 and the Nextflow PRS task both pass `--keep_multiallelic`. plink2 keeps the record whole, pgscatalog-match splits its ALT alleles, and `plink2 --score` counts one copy of each ALT.

### `maxRetries = 0` still allows one retry
- **Failed:** to stop pgsc_calc retrying `FORMAT_SCOREFILES` under the same memory cap, the PRS steps first gave it `maxRetries = 0`. The Nextflow CI stand-in for pgsc_calc, which exits 2 on any attempt after the first, showed pgsc_calc retried it anyway.
- **Why:** Nextflow 26.04.7, and still 26.10.0, reads `maxRetries` as `result ? result as int : 1` (`TaskConfig.getMaxRetries`). Zero is false in Groovy, so `maxRetries = 0` means one retry.
- **Fix:** the PRS steps set an `errorStrategy` that never retries on `FORMAT_SCOREFILES`: first `'finish'`, now `'terminate'` (next entry). To turn retries off for a process, set its `errorStrategy`, not `maxRetries`.

### `errorStrategy 'finish'` can leave a nested pgsc_calc running for ever
- **Failed:** in a run on a test machine, a pgsc_calc task was killed for memory and the `PRS` task never ended. pgsc_calc logged the kill and "Execution cancelled -- Finishing pending tasks before exit". A pending ancestry task finished minutes later, and then pgsc_calc logged nothing more until it was stopped by hand. The outer run waited on `PRS` the whole time.
- **Why:** with `'finish'`, Nextflow waits for the pending tasks and then for every dataflow operator to end. In pgsc_calc's ancestry branch an operator can stay open after its last task, so the wait never ends. It is a race: it did not happen on every run. With `'terminate'`, Nextflow kills the pending tasks and skips that wait (`Session.await` joins the operators only when the session was not aborted). pgsc_calc's own default is `'finish'` for every exit it does not retry.
- **Fix:** both PRS entry points give every pgsc_calc task `'terminate'` for a failure it does not retry. A generic `errorStrategy` line in their config covers the tasks that take pgsc_calc's default, and a `withName` line covers `FORMAT_SCOREFILES` and the processes that set `errorStrategy` themselves (`MATCH_VARIANTS` and `PLINK2_SCORE` set `'finish'` at v2.3.0). The e2e case `t3-run-fixes-2-1-prs-kill-ends` kills `FORMAT_SCOREFILES`, then `MATCH_VARIANTS`, for memory while a task is still pending, and checks that `PRS` ends in seconds and is retried.
- **Trap:** a process directive outranks a generic config line, so a generic `errorStrategy` does not reach a process that sets its own; only a `withName` (or `withLabel`) line does. The first fix gave pgsc_calc only the generic line, and `MATCH_VARIANTS` and `PLINK2_SCORE` kept `'finish'`. The `withName` list is not written by hand: `modules/local/prs/pgsc_error_override.sh` reads it from the pgsc_calc copy the run uses, and `tests/test_pgsc_error_strategy.sh` checks every `errorStrategy` of the pinned release against it, so a pgsc_calc update that adds one is either covered or fails that test.

### A PRS summary with a `Variants_Used` column comes from the old scoring path
- **Failed:** before 2026-10-01 step 25 scored with plink2 directly and wrote `<sample>_prs_summary.tsv` with the columns `Condition`, `PGS_ID`, `Score`, `Variants_Used`, `Variants_Total`. `Score` held plink2's `SCORE1_AVG` (an average, not the sum), `Variants_Used` held `NAMED_ALLELE_DOSAGE_SUM` (a dosage sum, not a count of matched variants), and the condition labels came from a hard-coded list that named PGS000738, a vitiligo score, as schizophrenia.
- **Why:** the script read the last two columns of plink2's `.sscore` by position and took the labels from its own list instead of the PGS Catalog.
- **Fix:** the summary now has `Score_SUM` and `Variants_Matched` and labels each score with the catalog's trait. Such old files can still sit in a sample folder. Do not reuse them or compare them with new ones: a header with `Variants_Used` marks one. Rerun step 25 instead ([Keeping versions up to date](updating.md#what-to-check-by-hand)).

## Fine-grained ancestry (2026-10)

### ADMIXTURE's bootstrap crashes when it is combined with projection
- **Failed:** `admixture -P -B100 sample.bed 6` printed `Bootstrap replicate #0` and died with a segmentation fault, on the 1.3.0 BioContainer, on every input we tried: a planted person, a real one, 235 SNVs and 1,003 SNVs.
- **Why:** not investigated beyond the crash; 1.3.0 is the only build BioContainers publishes, so a newer ADMIXTURE would need an image built here.
- **Fix:** step 26b runs its own block bootstrap. `og ancestry-fine sample-bed` writes `run_admixture.sh`, which projects the sample once per level, then for each replicate draws 100 blocks of neighbouring SNVs with replacement (awk, seeded by the replicate number), writes them as a PLINK `.ped` with the matching rows of the frequency file, and projects that. 100 replicates of 1,003 SNVs take about a second in total.
- **No longer used since 1.0.0:** step 26b runs no ADMIXTURE. `og ancestry-fine project` projects the sample and runs its own bootstrap of 5 cM blocks and reference people; `sample-bed` and `run_admixture.sh` are gone.

### ADMIXTURE reads a `.ped` the other way round from a `.bed`
- **Failed:** the same genotypes projected as a `.bed` and as a `.ped` gave different fractions (0.96 against 0.46 for the largest group).
- **Why:** in PLINK's "12" coding, allele 2 is the `.bim`'s A1 (what plink2 wrote as the ALT allele here), not allele 1. Writing homozygous-ALT as `1 1` mirrors every genotype.
- **Fix:** `og ancestry-fine sample-bed` (its `ped_alleles`) mapped the `.bed` codes to `2 2`, `1 2` and `1 1`.
- **No longer used since 1.0.0:** step 26b writes no PLINK file (`.ped` or `.bed`) for the sample. `og ancestry-fine project` reads the genotypes from the VCF.

### ADMIXTURE stops on a SNV with no genotype, which for one person is every missing site
- **Failed:** `admixture -P` exited 255 with `detected that all genotypes are missing for a SNP locus`.
- **Why:** ADMIXTURE refuses a SNV whose genotypes are all missing. With one person in the input, every site where that person has no genotype is such a SNV.
- **Fix:** the sample's input holds only the SNVs it has a genotype for, and each level's `.P.in` is cut to the same rows, so the frequencies still line up.
- **No longer used since 1.0.0:** step 26b runs no ADMIXTURE. `og ancestry-fine project` skips a SNV the sample has no genotype for.

### RFMix dies with a segmentation fault on a short chromosome
- **Failed:** RFMix 2.03 printed `mm::allocate() ... requesting zero or negative size (0)` at `setup_ref_haplotypes()` and segfaulted on the fixture's slices (0.1 to 2.7 cM each), while the same command on chr6:29.9-33.1 Mb and on chr22:20-35 Mb ran to the end.
- **Why:** not investigated beyond its message: on those slices `setup_ref_haplotypes()` asks for a buffer of size zero, and the longer ranges do not hit it.
- **Fix:** the step paints a chromosome only with 100 genotyped SNVs or more spanning 5 cM or more (`og ancestry-fine chroms`, from the panel's genetic map). Every autosome of a whole genome spans more than 40 cM; on a slice panel the step says it painted nothing instead of crashing.
- **No longer used since 1.0.0:** step 26b paints with `og ancestry-fine paint` and runs no RFMix. The 100-SNV and 5 cM rule stays as a floor of information: below it the painter has too little evidence to tell the groups apart.

### htslib writes a remote index into the working directory
- **Failed:** `bcftools view https://.../hgdp1kgp_chr1...bcf` inside the container could not create `hgdp1kgp_chr1....bcf.csi` in its working directory, so it could not read the index and failed.
- **Why:** htslib saves the index of a remote file in the current directory, and the container's working directory is not writable.
- **Fix:** the install runs that command with the writable panel folder as its working directory and deletes the downloaded `.csi` files when it ends.

## E2E parity checks (2026-10)

### A tabix index differs between two runs with the same records
- **Failed:** family-joint-1 checks that a single-sample run publishes the same files as main. It failed on three runs in a row (PRs 149 and 151, unrelated changes), each time on `HG002/clinvar/HG002_pass.vcf.gz.tbi` alone, with a different md5 every time.
- **Why:** the check hashes each file's text without its date and command lines, but an index is binary. It holds byte offsets into the bgzip file, and the VCF header carries bcftools' dated command line, so the first block compresses to a different size from run to run and every offset moves.
- **Fix:** the check lists `.tbi` and `.csi` files by name only, so a missing index still fails it. The records behind them are compared through the VCF itself.

## The raw-data export's site table (2026-10)

### `grep -Fwf` with 620,000 rsIDs never finished reading dbSNP
- **Failed:** the first full build of step 40's site table (`setup.sh --consumer-sites`) read 0.1% of dbSNP's 30 GB GRCh38 VCF in two hours, with grep at one full core. On a 200,000-line slice (30 MB) the same command printed nothing in 20 minutes. CI never builds the full table, so nothing had run it at full size.
- **Why:** we did not profile grep. What we measured: with the same 620,000 patterns, GNU grep 3.11 is fast without `-w` and stalls with it. The likely cause is the word check: many rsIDs are prefixes of others (rs1 of rs10, rs100, ...), so nearly every line has hits that fail the check and send grep back to retry the other patterns there.
- **Fix:** each rsID is wrapped in the tabs that surround dbSNP's ID column and matched with `grep -F` alone. On a 5-million-line slice it took 4.6 s, kept the same lines as an exact lookup in awk, and gave a table identical to Python reading the slice unfiltered. The full table builds in about 25 minutes.

### A rerun after a failed build downloaded dbSNP again
- **Failed:** the build's failure message said the dbSNP download was kept and to run the command again, but the rerun started the 30 GB download from zero.
- **Why:** `fetch` always downloads into `<name>.part` and renames it when the checksum matches. It never looks at a finished file under the final name, so the kept file was not used.
- **Fix:** `install_consumer_sites` skips the download when the finished file exists. That file is whole: only `fetch` writes it, after the md5 matched.

## Pharmacogenomics from the gVCF (2026-10)

### PharmCAT sets aside a one-base record at a position longer than one base
- **Failed:** after step 7 expanded the gVCF's reference blocks into one record per base, the alleles PharmCAT defines by an indel (DPYD, UGT1A1 \*28, TPMT, CYP3A4 and others) stayed uncallable, even where the gVCF showed the reference over the whole span.
- **Why:** PharmCAT 3.4.0's preprocessor does not read a one-base 0/0 record as a call at a position whose REF or ALT is longer than one base. It sets the record aside with FILTER `PCATxINDEL` (or `PCATxREF` for a two-base substitution) and lists the position as missing; where PharmCAT's REF is longer than one base, the matcher then discards it.
- **Fix:** `og pgx refblock-fill` (was `bin/pgx_refblock_fill.py`) writes PharmCAT's own record (its ID, REF and ALT) as 0/0 at each such position when every base of the span lies in reference blocks with GQ 20 or more and nothing else overlaps it. The details are in [Pharmacogenomics, Input the preprocessor or PharmCAT refuses](07-pharmacogenomics.md#input-the-preprocessor-or-pharmcat-refuses).

### A low-quality reference call reached PharmCAT as a confident 0/0
- **Failed:** a one-base reference block with GQ 5 at CYP2C19 rs4244285 (the \*2 position) reached PharmCAT as 0/0, so the sample read as "not \*2" when the data could not tell. A DeepVariant `RefCall` record with a low GQ did the same.
- **Why:** `bcftools convert --gvcf2vcf` writes a 0/0 record for every base of a block, whatever its GQ, and the GQ 20 floor of `og pgx refblock-fill` held only for the 0/0 records it writes itself at positions longer than one base. Every other reference call passed through unchecked.
- **Fix:** `og pgx refblock-fill` leaves out every reference call (GT all 0) below GQ 20, or without a GQ, so PharmCAT reads the position as missing. A variant call passes whatever its GQ. The step log counts them and names those at PharmCAT positions. The details are in [Pharmacogenomics, Input the preprocessor or PharmCAT refuses](07-pharmacogenomics.md#input-the-preprocessor-or-pharmcat-refuses).

### PharmCAT reads MT-RNR1 only as an outside call
- **Failed:** MT-RNR1 (aminoglycoside-induced hearing loss) was No Result on every sample, although step 20 calls chrM with Mutect2 at high depth.
- **Why:** PharmCAT 3.4.0 has no MT-RNR1 allele definition for its matcher, so chrM records in its VCF input are never matched for the gene. It lists MT-RNR1 among the genes it prefers as an outside call, and its own MT-RNR1 test passes the gene that way.
- **Fix:** `og pgx mito-merge` (was `bin/pgx_mito_merge.py`) turns step 20's chrM calls into one MT-RNR1 outside call (a named allele at AF 0.05 or more, heteroplasmic included, or `Reference` only when the BAM covers every named position), added to step 36's outside calls. Step 27 checks only CYP2D6, HLA-A and HLA-B against step 36's table: MT-RNR1 never appears there, and checking it marked the new call stale. The details are in [Pharmacogenomics, Input the preprocessor or PharmCAT refuses](07-pharmacogenomics.md#input-the-preprocessor-or-pharmcat-refuses).

### PharmCAT's log file needs a writable working directory
- **Failed:** every step 07 run printed a logback status dump with a `pharmcat.log (Permission denied)` stack trace. The calls were not affected.
- **Why:** the jar's built-in `logback.xml` writes `pharmcat.log` by a relative path, into the working directory. In the image that is `/pharmcat`, which the calling user cannot write. No `-D` property moves the file.
- **Fix:** step 07 runs the jar with `-w /tmp`. A Nextflow task already runs in its own writable work directory, so the module needed no change.

## Nextflow's task wrapper header (2026-10)

### Nextflow 26.10.3 quotes task names with double quotes
- **Failed:** the nextflow (26.10) job, which runs the newest 26.10.x release, counted 0 T1K_BUILD, HLA_TYPING, INDEXCOV and DEEPVARIANT tasks on every branch from 2026-10-20, although the run's log shows them completed.
- **Why:** each task's `.command.run` starts with a YAML header. Up to 26.10.2 Nextflow wrote `### name: 'X'`; 26.10.3 writes `### name: "X"` (BashWrapperBuilder now renders the values as YAML double-quoted strings). The counts matched single quotes only.
- **Fix:** every reader of that header (four steps in `.github/workflows/nextflow.yml` and `tests/e2e/couple-carrier-1.sh`) accepts either quote, so the pinned release and the newest one both count.

## MUC1 VNTR with VNtyper (2026-10)

### VNtyper's image runs only its own command words
- **Failed:** `docker run VNTYPER_IMAGE bash -c ...` and Nextflow's task wrapper started VNtyper's entrypoint, which accepts `vntyper`, `celery`, `beat`, `health` and `bash`, and ignores the arguments of `bash`.
- **Why:** the image's `/usr/local/bin/entrypoint.sh` dispatches on its first word. VNtyper also reads its references through paths relative to `/opt/vntyper`.
- **Fix:** step 52 passes `--entrypoint ""` and runs `cd /opt/vntyper && vntyper pipeline ...`; `nextflow.config`'s docker profile gives the VNTYPER process the same `--entrypoint ""`.

### VNtyper refuses an output folder inside the BAM's folder
- **Failed:** the VNTYPER process read "not assessed" on a BAM the bash step called positive. Its log said `Pipeline log file is inside an operator-owned input tree`.
- **Why:** VNtyper 2.0.47 will not write its log under the folder of `--bam`, the link's folder or the file's. Nextflow stages the BAM as a link in the task folder, which is where `run/` goes. The bash step writes to `vntyper/`, beside `aligned/`, so it never hit this.
- **Fix:** the process links the BAM and its index into `in/` and passes `in/<bam>`; `run/` is then outside both folders. The e2e case `vntyper-1` compares the process's table with the bash step's byte for byte.

## Nextflow's trace file (2026-10)

### The trace file can list a finished task twice
- **Failed:** the nextflow (pinned) job's retry-memory step failed at random, once with `FAIL MANTA: 5 first and 4 second attempts in the trace` and once with `FAIL DEEPVARIANT: 3 first and 2 second attempts in the trace`. A rerun of the job passed both times. No retry was missing: the run's log shows every task submitted once and retried once.
- **Why:** the extra row was the same failed first attempt, written a second time as the last line of the trace. Nextflow's trace observer keeps a map of running tasks: a submit or start event puts a task in it, the complete event removes it and writes its row, and at the end of the run every task still in the map is written again. A stub task that exits 137 at once can have its submit event handled after its complete event (the failing run's log prints the retry note before the task's own "Submitted process" line), so the task goes back into the map and gets a second row. The code is the same on 26.10.2 and on Nextflow's main branch.
- **Fix:** the step adds `task_id` to the trace fields and counts each task once. A repeated row must match the first one (only its exit status may read `-`), and each task name must have exactly one first attempt and one retry. The two steps that read back the memory retries of ALIGN_MINIMAP2 and PRS key their rows on `task_id` the same way. Any other trace reader that counts rows should too.

## Mobile element insertions with MEGAnE (2026-10)

### MEGAnE stops on a BAM that lacks one of its GRCh38 contigs
- **Failed:** `call_genotype_38` on a BAM of chr20 alone stopped with "Chromosomes ... were NOT found" before reading a read.
- **Why:** the wrapper passes `-mainchr` with its own list of every GRCh38 contig, ALT contigs included, and MEGAnE refuses a BAM that misses any of them. A BAM aligned to the no-ALT analysis set has none of the ALT contigs.
- **Fix:** step 50 writes the list from the BAM's header (chr1 to chr22, chrX, chrY as the BAM names them) and passes it as `-mainchr` after the wrapper's own, so it wins.

### MEGAnE stops when chrX is missing, unless told the sample has no sex chromosomes
- **Failed:** with that list, a chr20-only BAM stopped with "Sex chromosome {'chrX', 'X'} was NOT found".
- **Why:** MEGAnE measures the depth of chrX to genotype it against the autosomes.
- **Fix:** when the BAM has no chrX, step 50 passes `-no_sex_chr`, which reads every chromosome as an autosome.

### MEGAnE refuses a `.fai` that is not newer than its FASTA
- **Failed:** MEGAnE stops with "Fasta index ... was older than fasta" when the `.fai` is not strictly newer than the FASTA, which a copied or unpacked reference can be (MEGAnE's `scripts/setup.py`).
- **Why:** MEGAnE checks that the index was written after the FASTA. A Nextflow task stages both as links, which carry the times of the files they point to.
- **Fix:** step 50 and the MEI process give MEGAnE a link to the FASTA with a fresh copy of the `.fai` beside it.

### On one chromosome MEGAnE writes `MEI_final_failed_genotyped.vcf`, not the percentile VCF
- **Failed:** on HG002's chr20 the step found no `MEI_final_percentile_genotyped.vcf`, the file MEGAnE's log recommends for one sample, although the run ended with exit 0.
- **Why:** MEGAnE fits the read support of its candidates to set its filter thresholds and needs at least three clean candidates for the fit. One chromosome gave fewer, so it logged "Cannot automatically determine thresholds" and wrote its calls under fixed thresholds to `MEI_final_failed_genotyped.vcf`.
- **Fix:** step 50 reads the percentile VCF and falls back to that file with a warning. A whole genome gives the percentile VCF.

### MEGAnE crashes on a few hundred kilobases of reads
- **Failed:** on the image test's 500 kb slice, `call_genotype_38` stopped with an IndexError in `process_mapped_seq.py` (`check_true_pos`).
- **Why:** with so few reads one of its read lists is empty, and the code indexes it anyway.
- **Fix:** the image test builds the k-mer set and checks the options; the call is tested on all of chr20 in the e2e case `mei-1`.

### MEGAnE's image has no `ps`, and every Nextflow task in it stops
- **Failed:** the MEI process exited 1 within seconds with "Command 'ps' required by nextflow to collect task metrics cannot be found"; the bash step on the same BAM ran.
- **Why:** with a trace, report or timeline on, Nextflow's task wrapper lists the task's processes with `ps -e -o pid= -o ppid=` to measure its memory, and checks for `ps` first. MEGAnE's image does not have it, and it is the only image there is.
- **Fix:** `modules/local/mei/resources/usr/bin/ps` prints those two columns from `/proc`. It is a module binary (`nextflow.enable.moduleBinaries = true`), so it is on the PATH of the three tasks of `modules/local/mei` only.

### MEGAnE's BLAST search of unmapped reads can run out of memory
- A BLAST query batch exhausted the container's memory during a whole-genome run.
- Peak memory depends on how BLAST groups query sequences into batches. Smaller batches can use less memory.
- `scripts/50-mei.sh` passes `BATCH_SIZE=10000` to `run_in`, and the `MEI` process exports it. The setting reduced peak memory for the failing batch. Changing batch size can affect which hits BLAST keeps when hits tie. `tests/fake-docker/mei-blast-batch-size.sh` checks both entry points.

### The staphb samtools image cannot read a BAM over https
- **Failed:** streaming the GIAB BAM's chr20 with `SAMTOOLS_IMAGE` failed with libcurl error 60.
- **Why:** the image has no CA certificate bundle.
- **Fix:** the e2e case mounts the runner's `/etc/ssl/certs` and sets `CURL_CA_BUNDLE`, as the LPA case does.

### MEGAnE's image leaves the e2e runner short of disk
- **Failed:** with steps 50, 51 and 52 all on main, the e2e job stopped with "No space left on device" in the cases after `mei-1` (`mocha-1`, later the `nextflow-*` cases). Removing only the case's files was not enough: the free disk went from 7.6 GB to 8.9 GB, and the job still ran out.
- **Why:** the e2e job pulls every image before the first case, and MEGAnE's image is about 6.4 GB to download and much more unpacked. It stayed on the disk after `mei-1`, the only case that uses it.
- **Fix:** `tests/e2e/mei-1.sh` removes its whole sample directory and the image by its id when it ends, and logs the free disk before and after. With the image gone every case passed. The image is pinned by digest, so the e2e image cache never saves it anyway.
- **Image sizes step:** the job's "Image sizes" step then stopped with `numfmt: invalid number: ''`. For an image that is gone, `docker image inspect -f` prints an empty line before the `|| echo 0` fallback, so the step's own "not here" branch never ran. The fix in `.github/workflows/e2e.yml` reads the size into a variable first (`size=$(docker image inspect ...) || size=0`) and prints `${size:-0}`.

### Docker's containerd image store on ubuntu-26.04 doubles the e2e images on disk
- **Failed:** shards 2 and 5 of main's run 41938436657 stopped in the pre-pull with "no space left on device" under `/var/lib/containerd`, while pulling MEGAnE's image. The same commit passed on other legs.
- **Why:** `ubuntu-latest` hands out runners of two sizes, 145 GB and 72 GB (48 GB free after the clean-up step), and on the ubuntu-26.04 image Docker 29 keeps images in containerd's store, which holds each layer as a compressed blob and as an unpacked copy: DeepVariant's, GATK's and VNtyper's images took 24.8 GB there against 17.6 GB on overlay2. In that store `docker image inspect -f '{{.Size}}'` gives the compressed size (7.2 GB for the same three), so the image table understated what the disk held. Every leg also pre-pulled all 56 case images, the five largest included, whatever its cases ran.
- **Fix:** each e2e leg turns `containerd-snapshotter` off in `/etc/docker/daemon.json` and restarts Docker before it restores an image, so images go to overlay2; the five largest images are pulled at a case's first `docker run` of them (`tests/e2e/bin/docker`) and removed when the case ends; the image cache keys moved to `e2e-images-ovl-`, because 7 of the 46 archives saved from containerd's store did not load into overlay2; and `e2e-run.sh` fails a leg with less than `E2E_MIN_FREE_GB` free before its first case, so a short disk shows as one clear error instead of a failure in a pull or a case.

### A 72 GB runner hides a blank 220 GB disk
- **Failed:** shard 1 of #297's run 42018365546 had 16 GB free before its cases, where main's run of the same cases had 89 GB free and used 26 GB at peak. DeepVariant's lazy pull inside the Nextflow run then failed with "no space left on device", and four cases failed.
- **Why:** `ubuntu-latest` gives some legs a runner whose root disk is 72 GB. `/mnt` is a plain directory on that disk, so the work area pick found no second disk. The runner does have one: a blank NVMe disk (220.7 GB, no partition, no file system, nothing mounted), seen with `lsblk` in probe run 42037810203.
- **Fix:** the leg's first step formats a blank whole disk and mounts it at `/mnt`; the work-area pick then takes `/mnt`, and the "Docker image store" step sets Docker's `data-root` to `/mnt/docker`.

## Copy number from depth (2026-11)

### A BAM without MAPQ 0 reads could read as a CYP21A2 deletion
- **Failed:** the CYP21A2 row of `bin/cn_loci.tsv` added up the depth over CYP21A2 and CYP21A1P with no mapping quality check. The two are about 98% alike, so a read that fits both gets MAPQ 0. An aligner that leaves those reads out (novoalign does by default) lowers the module total. On HG002's reads, removing them takes the estimate from 4.22 to 3.81; on a genome whose depth runs lower it rounds to 3, which with a low PSV site reads as the 30 kb chimeric deletion: a false carrier finding for congenital adrenal hyperplasia.
- **Why:** HBA had the guard (a second `samtools bedcov -Q 1` pass and `mapq0_min`); the CYP21A2 row was added later without it. On HG002's 35x reads, 9.9% of the depth over the two targets comes from MAPQ 0 reads, with BWA-MEM and with minimap2 `-ax sr` alike, so a share near 0 means the aligner dropped them.
- **Fix:** the row runs both bedcov passes with `mapq0_min` 0.02. Under that share it is not assessed (`low_mapq0_share`), and the table's `message` row, which both reports print, says the BAM has few or no multi-mapping reads there. `rust/crates/og-cn/tests/genome_cn.rs` (was `tests/test_copy_number.py`) and the e2e case `cn-guard-1-mapq0` check it.

### The KIV-2 count and its 4925G>A reading disagreed at a MAPQ 0 share of 0.1996
- **Failed:** step 46's count judged the MAPQ 0 share on the raw value, and the 4925G>A reader judged it on the value the count table printed, rounded to three places. At a share of 0.1996 the count said not assessed (under 0.20) while the marker read 0.200 and said present, a reading from the very reads the count had refused.
- **Why:** the marker ran as a second program that could only see the count's table, not the count's numbers.
- **Fix:** `og cn call --marker LPA_KIV2_4925` reads the marker in the same call as the count and passes it the raw share, so both judge the same number. The parity case `marker-lpa-share1996-kiv-present` holds the fixed output.

### Two rows of the SMN table over exon 7 gave two different SMN1 counts
- **Failed:** the SMN1 marker took the last row of step 35's SMN table that held exon 7, and the Paraphase comparison took the first. A table with two such rows made the marker message and the comparison read different psCN values.
- **Fix:** one rule in `og cn` (`rust/crates/og-cn/src/smn.rs`): the first row whose region or homologous regions hold exon 7 gives the psCN. The parity case `smn-smn-present-smn-two-rows` holds the fixed output.

### The first row over exon 7 still decided the SMN1 count when the rows disagreed
- **Failed:** with "first row wins", two `PASS` rows over exon 7 that gave 1 and 2 SMN1 copies read as a carrier or as not a carrier by their order in the table alone.
- **Fix:** every row over exon 7 is read (`og_cn::smn::agreed`). One count from all of them is the count, with the lowest quality. Different counts, or a row that is not resolved beside one that is, make SMN1 not resolved, in either order. The report's SMN1 line and the couple screen read the same function.

### One CYP21A2 copy stood beside the finding `none`
- **Failed:** a site is low at 0.6 copies under 2, but the copy number is the sites' median rounded, which turns to 1 at 0.5 under 2. A median of 1.47 with no low site gave `cyp21a2_copies` 1 with `finding` `none`. The `none` reading also said "at the six sites read" when one site had enough reads.
- **Why:** two rules with two margins judged the same estimate, and the reading was fixed text.
- **Fix:** with no low site and a median that rounds under the usual count, the screen is not assessed (`between_counts`) and writes no copy number. The reading fills `{n_sites}` and `{unread}` from the sites read, and a reading with no `{unread}` gets the sites not read at its end. When two rules read one number, test the values between their margins.

### A saved copy of step 36's result stood in for the table
- **Failed:** the health-facts export took the summary's saved "two callers agree" for CYP2D6 as proof. With PharmCAT's report unreadable, or written in a layout without a diplotype list (where `callSource` was not read), the saved agreement gave the call `high` while step 36's table was gone or said something else.
- **Why:** the summary holds a copy of the table, and a copy says nothing about the table as it is now. The first check ran only for a call known to be an outside call, and the layouts without a diplotype list lost that fact.
- **Fix:** the saved agreement counts only with the table on disk, and one diplotype must be in the table, in the saved agreement and first in PharmCAT's report. Every layout keeps `callSource` and the positions not read. A call whose origin cannot be checked is left out.

### A check ran only when its input was given
- **Failed:** `og pgx cpic-report` without `--consensus` skipped the check of outside calls, so a report with an outside CYP2D6 call got its drug guidance, also under the other gene of a pair.
- **Fix:** with no table the check runs against an empty one, which confirms nothing. When a missing input means "nothing is confirmed", run the check on the empty input. Do not skip it.

### The order of the rows decided a result
- **Failed:** step 36's table with two CYP2D6 rows confirmed the call when the passing row came first. VNtyper's `Negative` row beside a call was held only when `Negative` came first.
- **Fix:** both read every row before they decide: rows of one gene that differ confirm nothing, and a `Negative` row beside any other result row is not assessed. Test each such rule with the rows in both orders.

### A proof kept its name when it got stricter
- **Failed:** `ok (defining ALT genotypes verified)` first meant "each defining ALT is in the genotype" and later "the ALT copies fit the call". A summary from the earlier caller still passed the later check.
- **Fix:** the stricter proof has its own text, `ok (defining ALT copies verified)`, and every reader asks for that one. When a proof starts to mean more, give it a new name, so old files fail the new check.

### A genotype that left a gene out stood for the pair
- **Failed:** an annotation that listed (A, X) and, in another genotype, B alone was read as listing (B, X): the genotype without the second gene matched any result of it.
- **Fix:** one genotype must name every gene that the annotation's genotypes name, with the sample's diplotype. A gene no genotype names is checked by the annotation's phenotype only.

### The absence of a mark stood for its opposite
- **Failed:** a CYP2D6 call counted as PharmCAT's own when its `callSource` was not exactly `OUTSIDE`, so `"OUTSIDE "`, `outside`, `NONE` and a missing value all got the trust of PharmCAT's own call. A PyPGx row with no copy-number call (`.`, empty, `N/A`) counted as `Normal`. A CYP21A2 result with no deletion counted as clear with one copy, or with no copy count, beside it.
- **Why:** each check asked "is the bad value there?", so every value it did not know passed.
- **Fix:** each check now asks for the good value by name: `MATCHER` for PharmCAT's own call (`CallSource` in `rust/crates/og-pgx/src/report.rs`), `Normal` for the copy number (`cyp2d6_cnv_normal`), two copies for a clear CYP21A2. Every other value, and no value, fails. Test a rule like this with a missing value, an unknown value and a value in another spelling.

### The first entry of a gene decided, in two more readers
- **Failed:** PharmCAT's report and the saved summary were read "first entry of a gene wins". Two entries of one gene with different results gave the guidance of whichever came first.
- **Fix:** both readers compare every entry of a gene. Entries that differ leave the gene with no result, in either order. When one reader gets this rule, look for every other reader of a list keyed by gene.

### A saved copy was exported without a look at what it copies
- **Failed:** the health-facts export wrote a PGx fact at `high` from the saved summary while PharmCAT's report, the file that row is a copy of, gave the gene no call, another pair or another phenotype. A saved "two callers agree" stood in for a row with no call while the report held another call or none.
- **Why:** each earlier fix compared one field for one path (the outside call, the phenotype of a joint row). A fact from a saved row was never compared with its source as a whole.
- **Fix:** every fact made from a saved row is checked against the report's entry of the gene: state, diplotype, phenotype and positions not read. A run's own rows always pass: a test builds the rows from each checked-in report and expects no fact left out.

### A deny-list passed the notation it did not know
- **Failed:** the two-copy rule refused `*2x2`, `*4xN` and `*36+*10`, and passed `*1x≥3`, a copy count that CPIC's own allele table writes with `≥`.
- **Why:** the rule listed the spellings to refuse. A spelling it did not list passed.
- **Fix:** the rule names what a plain allele is (`*`, a number, at most one suballele number) and refuses everything else. A test runs every name of the allele table through it.

### An empty entry was dropped before the entries were compared
- **Failed:** a report that listed CYP2D6 once with a call and once with an empty diplotype list kept the call, in both orders.
- **Why:** the parser made no call from the empty entry and forgot the entry, so the check for entries that differ never saw it.
- **Fix:** an entry of a gene with no diplotype is kept until the entries are compared, and it differs from an entry that calls the gene.

### One reader trimmed a name and the other did not
- **Failed:** a table row for `CYP2D6 ` (a space after the name) was a second gene to step 27 and the export, so a withheld row did not conflict with a passing one. The summary reader trimmed the name and called the same table unreadable.
- **Fix:** the table parser trims the gene name, so every reader groups the rows the same way.

### Three readers of one table compared different columns
- **Failed:** two CYP2D6 rows of step 32's summary that differed only in `Min_GQ` or `Defining_variants` were rows that differ for step 27, and one row for step 36 and the summary. Step 36 passed the call on and the summary gave a probable call.
- **Why:** each reader compared the columns it used itself.
- **Fix:** one function (`pypgx_gene_rows` in `rust/crates/og-steps/src/pgx_rules.rs`) compares every cell, and steps 27 and 36 and the summary all call it. When several readers must agree on a table, give them one reader, not one rule written three times.

### A header spelled another way made the table an older one
- **Failed:** a summary with the header `Status ` (a space after the name), or with two `Status` columns, was read as a summary from before the column, so a `failed` row passed as a call. With two columns the last one won.
- **Why:** the reader asked the header for the exact name. No such column meant an older file, and an older file gets the looser rule.
- **Fix:** `Columns` (same file) reads a header name without the spaces around it and in any case, and refuses a header that names a column twice. Only a header with no such name is the older format. When a missing column selects a looser rule, test the header with a space, another case and a second copy of the column.

### A damaged header was read as an older format
- **Failed:** a current summary whose `Status` header was blank or misspelled (`Statu`) had no column of that name, so it was read as a summary from before the column. Its `failed` row passed step 36 and gave a probable call.
- **Why:** "no such column" was the whole test for the older format.
- **Fix:** `pypgx_columns` (`rust/crates/og-steps/src/pgx_rules.rs`) takes a header with no `Status` column only when it shows that it is an earlier one: every name is one step 32 has written, no evidence column that came with `Status` is there, and no row has more cells than the header. When an older format gets a looser rule, say what the older format is. Do not define it as "not the new one".

### The same gene under two spellings was two genes
- **Failed:** step 27 grouped the rows of `cyp2c19` and `CYP2C19` as one gene and filed the result under the first spelling. The code that holds a CYP2C19 call for review asked for `CYP2C19`, so the order of the two rows chose between the review and the call.
- **Fix:** a gene's name has one form (`pypgx_gene` in `rust/crates/og-pgx/src/tables.rs`), used when rows are grouped, when the result is stored and when it is looked up. A key that is compared loosely must also be stored and asked for in one form.

### One entry gave two genes a call
- **Failed:** an entry of PharmCAT's report filed under `CYP2C19` that named `CYP2D6` in `geneSymbol` was read as an entry of both genes. The one call met a recommendation made for the two genes together.
- **Fix:** an entry whose key and `geneSymbol` name different genes is a call of neither. A rule that reads one record under two names must not let that record count twice.

### A prefix was dropped from every name
- **Failed:** step 36's rows were matched to a gene after `HLA-` was cut from every name, so a row for `HLA-CYP2D6` confirmed an outside call of CYP2D6.
- **Fix:** the prefix is read only for the genes that have it (HLA-A and HLA-B). Normalise a name only against the list of names the rule is for.

### The last status of a depth check won
- **Failed:** a CYP2D6 depth check with `unreliable` and then `ok` passed step 36 and the probable call. In the other order it stopped both.
- **Fix:** `depth_check_status` (`rust/crates/og-steps/src/pgx_rules.rs`) gives one status only when every status row agrees. Step 36, the summary and the gene depth check all call it.

### A count of called genes counted rows it did not know
- **Failed:** the summary's count left out the statuses it knew as "no call" and counted every other row: `depth check failed`, `invalid`, a row with no gene name, and a gene listed twice counted twice.
- **Fix:** the count names the statuses that count (`called`, and `ok` and `normal` of earlier tables) and counts each named gene once. A list of what is refused lets every new value through. A list of what is accepted does not.

### A check of the first 64 cells let the 65th pass
- **Failed:** the test for a row with more cells than its header read 64 cells past the header and stopped. A `failed` status 65 tabs past a header with no `Status` column was not seen, and the row passed as a call of an earlier format.
- **Fix:** `pypgx_columns` (`rust/crates/og-steps/src/pgx_rules.rs`) reads every cell past the header. A bound on how far a guard looks is a way around the guard. The same header check now takes two names that differ only in case as one column named twice.

### Two readers of one file read a damaged row two ways
- **Failed:** a `status` line of the CYP2D6 depth check with no value was an empty status for step 36 and no row at all for the summary. Step 36 withheld the call, and the summary and the export gave a probable call with guidance. A `status ` key with a space hid `unreliable` from both. Step 32 kept the last verdict of a gene in its depth check, so `unreliable` and then `ok` kept a deletion call.
- **Fix:** one reader for each file, `depth_check_table` and `gene_depth_verdicts` (`rust/crates/og-steps/src/pgx_rules.rs`), used by step 32, step 36 and the summary. A status row with no value is not `ok`, and rows that differ are not `ok` in either order. A rule that two readers each write for themselves drifts at the damaged input. Share the reader, not only the rule.

### A name that named nothing stood in front of the name that disagreed
- **Failed:** an entry of PharmCAT's report was checked by `geneSymbol`, with `gene` read only when `geneSymbol` was absent. `"geneSymbol": null` beside `"gene": "CYP2C19"` under the key `CYP2D6` passed as an entry of CYP2D6.
- **Fix:** both fields are read, a value that names nothing is skipped, and any name that differs from the key or from the other field makes the entry a call of neither gene. When a record can state one fact in two fields, check every field that is filled.

### Under a header named twice, only the first column named the gene
- **Failed:** step 36's table with two `Gene` columns gave a damaged row to the gene in the first one only. A withheld row of HLA-A and HLA-B read `B*57:01` absent in one column order and uncertain in the other. A row that passed a call on in a table with no `Result` column read as passed.
- **Fix:** `parse_consensus` (`rust/crates/og-pgx/src/tables.rs`) gives a damaged row to every gene under every `Gene` column, and a row that passes a call on needs a result.

### The total counted rows where the count beside it counted genes
- **Failed:** `Genes called: 1/2` for two rows of one gene. The count took each gene once and the total took every row. Rows of `cyp2d6` and `CYP2D6` with the same cells were rows that differ, and a row in lower case filed its copy number under another key than the reports look up.
- **Fix:** `gene_name` (`rust/crates/og-steps/src/pgx_rules.rs`) is the one form of a gene's name for grouping, comparing, counting and the copy-number key. Two numbers shown as a pair must count the same thing.

### A rule applied to one layout left the other layouts open
- **Failed:** an entry of PharmCAT's report that names two genes was refused in the map layouts and still read in the two list layouts. The `genes` list took `geneSymbol` and the `geneResults` list took `gene`, so each gave the first name a call the second name denied, with its guidance.
- **Fix:** `two_gene_names` (`rust/crates/og-pgx/src/report.rs`) is asked of every list entry. When a rule is about a record, list every path that reads such a record before the fix is called done.

### A no-call with a slash in it passed a check of the parts
- **Failed:** `is_call` split a diplotype at `/` and checked each part, so `*4/N/A` was `*4`, `N` and `A`, and `*4/*4/*4` was three alleles. Both callers gave the text, they agreed, and the call went to PharmCAT. A consensus row that said `yes` beside `indeterminate` read as passed.
- **Fix:** a call has exactly two haplotypes, and no part of one is a no-call text. `is_passed_call` (`rust/crates/og-steps/src/pgx_rules.rs`) makes a `yes` row need a call of its gene. Count the parts before checking them.

### A header line skipped unread hid the first row
- **Failed:** the reader of the gene depth check skipped line 1 and read cells by place. A table with no header lost its first row, so `unreliable` then `ok` kept a deletion call. A cell in quotes (`"GSTM1"`, `"status"`) was another gene or another key, and hid `unreliable` beside `ok`. The summary kept a call beside a check that spoke against it.
- **Fix:** `gene_depth_verdicts` needs a header that names `gene`, `status` and `message` once each and reads cells by column name, a row has one cell for each column, and both depth readers take quotes off before they compare. The summary keeps no call that the check beside it does not confirm.

### A call with one allele missing matched an annotation that named the same text
- **Failed:** `*1/Unknown` was a call with one allele missing, and the reader matched it against the drug annotations by its text. An annotation whose genotype said `*1/Unknown` then matched, and the recommendation went out under the gene and, for a pair of genes, under the other gene at high confidence. `*1/*1/*1` was a call too.
- **Fix:** `partial_call` (`rust/crates/og-pgx/src/report.rs`) names a call with an allele that has no name. Such a call matches no annotation (`matching`), holds every recommendation that rests on it (`unresolved_co_genes_held`), and is exported at low confidence with `no_call`. Three haplotypes are no call. Keep what was observed, and give no advice that needs the part that was not.

### A gene in small letters was no gene in an implication
- **Failed:** `implication_genes` took a name before the colon as a gene only in capitals. `cyp2d6: ...` named no gene, so a recommendation that rested on a withdrawn CYP2D6 was given under CYP2C19.
- **Fix:** the name is put in its one form first when it is a known gene or a one-word name with a digit, and the symbol is looked for in that form. Words of ordinary text stay no gene. A rule that reads a name must use the form every other reader uses.

### A reader with its own list of reasons read a new reason as none
- **Failed:** the summary's HLA reader knew three of step 36's withholding reasons. The new one, for an allele that is no allele name, was not on its list, so it judged the marker on T1K's pair and wrote `B*57:01 absent` beside `HLA-B*?`. Step 32 wrote `called` beside `*4/*?`, and step 27 and the summary's count took the row as a call, because each asked the general rule and only step 36 asked CYP2D6's. `*4x0` passed the grammar.
- **Fix:** the summary names the reasons it can read from T1K's own table (`hla_reason_keeps_t1k_pair`) and treats every other reason, and a text in T1K's table that is no allele name, as doubt. `is_gene_call` (`rust/crates/og-steps/src/pgx_rules.rs`) is the one rule step 32, step 27, step 36 and the summary ask of a CYP2D6 row, and a copy count is 1 or more. When a producer gains a new answer, check every reader of it, and make the unknown answer the careful one.

### Two ways to write "no score" made one result two
- **Failed:** an entry with a list of diplotypes gave one missing score for each, and an entry with no list gave none. The same result in `genes` and in `geneResults` then differed, and the gene lost its call.
- **Fix:** `same_entry` compares the scores that were given, and the scalar layouts read their own `activityScore`. Compare what was said, not how the absence of it is stored.

### Each reader had its own words for "no allele", and its own way to split a label
- **Failed:** the report reader split a diplotype on `/` and looked for `N/A` in the text before it split. `*1/ N/A`, `*1|?` and `*1/No Result` were complete calls, and the guidance reader and the export each had another list of words. The call state of a gene came from the first diplotype of its list, and the export read the first label again, so `*1/*1` before `*1/Unknown` was `high` and the other order was `low`. A label of `*1/*1` stood over the allele names `*1` and `Unknown`. A `geneResults` entry skipped the CYP2C19 marker check that a `genes` entry got, and a partial CYP4F2 diplotype still gave a warfarin dose rule.
- **Fix:** `label_alleles` and `unnamed_allele` (`rust/crates/og-pgx/src/report.rs`) split a label and name an allele that is none, on the one vocabulary of `no_call_text` (`rust/crates/og-steps/src/pgx_rules.rs`), for the report reader, the guidance reader and the export. `withhold_unresolved` reads every possible diplotype and its allele names, and the export asks the report's own call. `cyp2c19_needs_review` is asked of both collections. Normalize first, then ask one rule, and ask it of every candidate before one stands for the gene.

### An HLA allele was cut to two fields before it was read
- **Failed:** step 36 cut `HLA-B*57:01:xx` to `*57:01` and chose `*07:01` from the tie `HLA-B*07:01:01,HLA-B*?`, then checked the name it had made. The summary compared texts, so `B*57:01N` was not of the group `B*57:01` and read absent, while `B*57:01:01N` read uncertain. The export trusted a saved `absent` beside `HLA-B*?`.
- **Fix:** `HlaName`, `hla_slot` and `hla_slot_match` (`rust/crates/og-steps/src/pgx_rules.rs`) parse every candidate whole, with its locus, and compare fields after the suffix is taken off. Step 36, the summary and the export all ask them, and the export asks them again of the saved alleles before it writes a negative. Validate the input as it was written, before any cut or choice, and in one place.

### A list was read by dropping what did not parse
- **Failed:** an entry of a gene's diplotype list that was `null` was skipped, so `*1/*1` beside it was a full call. An empty candidate in T1K's list (`HLA-B*57:01,`) was filtered out before the list was checked, and an OptiType cell of two alleles was cut to its first. A genotype of `./.` or `N/A` counted as a position read, because the check was "the text is not empty". `*1/*N/A` was split into three parts and the rule that joins `N` and `A` did not know the star.
- **Fix:** the readers count what they cannot read. `diplotype_call` (`rust/crates/og-pgx/src/report.rs`) turns an entry that is no object into a diplotype that is no call, `allele_names` reads a second allele given without a name as none, `unread_positions` asks `unnamed_allele` of each base, and `read_t1k` and `read_optitype` (`rust/crates/og-steps/src/pgx_rules.rs`) keep an empty or surplus candidate so the slot fails its check. A filter before a check hides the damaged input from the check.

### Rows of one position were read one at a time
- **Failed:** with two rs4244285 rows in a CYP2C19 entry the marker check found no single genotype and treated that as no evidence, so `*38/*38` over `A/A` twice passed. The warfarin rule took the first rs2108622 row with a variant base, so `C/T` then `C/C` printed a rule and `C/C` then `C/T` printed another, and a row in a `genes` list was not found at all. The check of allele names against the label compared texts, and refused `*36x2+*10` beside `*36+*36+*10`.
- **Fix:** `cyp2c19_entry_evidence` folds every row (the same dosage stays, anything else is a conflict), `position_genotype` gives a genotype only when every row in every layout agrees, and `names_contradict_label` asks `same_diplotype`. Several rows of one fact are one answer or none, never the first one, and two spellings are compared with the comparator that already knows them.

### A list of texts to refuse let every other text pass
- **Failed:** a CYP2D6 allele was any text that began with `*`, and a no-call was a text on a list. `*4/*?`, `*4/*Unknown` and `*4/*4|*5` were on no list, so two callers agreed on them, and step 36 wrote `4/4` and `*?/*08:01` into PharmCAT's input. PharmCAT's own calls (`MATCHER`) were not asked the rule at all.
- **Fix:** `star_allele` and `hla_allele` (`rust/crates/og-steps/src/pgx_rules.rs`) say what an allele is made of, and `is_passed_call` is asked before step 36 passes a result on, by every reader of its table and by the reader of PharmCAT's report for every source. Name what is allowed. A list of what is refused is never complete.

### A name compared as written was another gene
- **Failed:** the reader of PharmCAT's report asked "is this a gene of step 36" with the name as written. `cyp2d6` was not, so its outside call needed no consensus, and the drug annotations keyed `cyp2d6` still matched it. A `geneResults` list was read only when the report had no `genes` section, so an entry there that spoke against `genes` was never seen.
- **Fix:** `canonical_gene` (`rust/crates/og-pgx/src/report.rs`) gives the one form of a name before any question is asked of it, for the entries and for the annotations, and every collection of the report is read and reconciled together. Put a key in its one form where it is read, not where it is compared.

### A quote at one end was read as part of the text
- **Failed:** both depth readers took a pair of quotes off a cell and left a cell with one quote as written. `status"` was a key of its own beside `status`, and ` "GSTM1` a gene of its own beside `GSTM1`, so their `unreliable` hid beside an `ok`. In the summary, a row with the status `failed` or `no call (depth check)` kept the deletion in its `CNV_call` cell, because the cell was read before the status.
- **Fix:** a cell with a quote that is not one whole quoted text damages the whole table, for both readers, and a row that names no gene does too. The status of a row is read before its cells. A record that cannot be read is a reason to refuse the file, never a record to skip.

### The source was checked only after the saved copy failed
- **Failed:** the health-facts export read pypgx's table only when the saved proof of a probable CYP2D6 call was not enough. A saved proof that passed was exported while the table on disk said `failed`, another pair or a duplication.
- **Fix:** the table and the depth check are read every time, and the fact needs the saved proof and the current one. A check of what a copy copies must not depend on the copy.

### Nothing to compare with passed the comparison
- **Failed:** the guidance of an agreed CYP2D6 pair was compared with the phenotype CPIC's table gives the pair. For a pair the table has no phenotype for (`*1/*10x3`) there was nothing to compare, and the guidance went out with any phenotype the report named.
- **Fix:** no expected value is no proof. The fact stays, and its guidance is left out with the reason in its limitations.

### An entry of a gene was read as a container
- **Failed:** an entry with no diplotype list and a nested object (`"metadata": {}`) was read as a guidance source of PharmCAT's 2.x layout, so it never counted as a second entry of the gene.
- **Fix:** an object that can be either is read both ways: as an entry of its key, and as a section whose members are entries. An entry that names its gene in `geneSymbol` is also an entry of that gene.

### Rows that withhold a gene for other reasons are rows that differ
- **Failed:** two withheld HLA-B rows of step 36's table with different reasons were one result, and the first reason decided whether an allele read absent or uncertain. A quoted gene name and a row cut short were not seen as rows of the gene.
- **Fix:** the summary reads the table with step 27's parser. Rows of a gene conflict when they differ in the result, the outside-call value, the reason or the evidence, and a row that is not one step 36 writes says nothing of its gene.

### JSON `true` was read as the number 1
- **Failed:** a Locityper result with `"quality": true` was called with quality `1.0` and passed the filter at HLA and KIR.
- **Why:** the number reader followed Python's `float(True)`.
- **Fix:** a Boolean is no number, for the quality and for the weighted distance.

### A check that ran only when the other copy had an entry
- **Failed:** the export compared each saved PGx row with PharmCAT's report, but only when the report held the gene. With the report missing, the gene left out, or its entry empty, a saved CYP2C19 `*2/*2` still went out at `high`.
- **Why:** "no entry to compare with" was read as "nothing differs".
- **Fix:** a saved row is a fact only beside a result of its gene in the report as it is now. A check that needs a second copy fails when the copy is gone.

### The first row, or the last, stood for a gene listed twice
- **Failed:** step 36 took the first CYP2D6 row of pypgx's summary and step 27 the last row of each gene, so two rows that differ gave a passing call in one order and none in the other. In step 27 a called CYP2C19 row after a row that asked for the marker review dropped the review.
- **Fix:** every reader of the summary takes all rows of a gene. Rows that differ are no result, and for CYP2C19 the review is kept.

### A diplotype was a call whatever the row's status said
- **Failed:** a pypgx row with `*4/*4`, the copy-number proof and the status `failed` was a probable call, and step 36 passed it when Cyrius agreed.
- **Fix:** a row of the current format is a call only with the status `called`, in step 36 and in the summary, and the saved proof keeps the status.

### Guidance followed the diplotype, not the call it came from
- **Failed:** a probable CYP2D6 fact took PharmCAT's guidance from a report call of the same diplotype with no source, or with another phenotype.
- **Fix:** a fact that PharmCAT's report does not make takes its guidance only from a report call with a source to trust and the same phenotype.

### A mark was checked for being there, not for what it names
- **Failed:** a saved row that marked `rs456` as not read passed beside a report whose unread position was `rs123`.
- **Fix:** the positions of the saved mark must be the ones the report gives.

### A distance below zero passed "at most 30"
- **Failed:** a Locityper `weight_dist` of `-1` or `"-inf"` passed the filter at HLA and KIR.
- **Fix:** a distance is a finite number, zero or more. Anything else fails.

## Downloads (2026-11)

### One bad transfer of a large file failed the whole setup
- **Failed:** `setup.sh --archaic` stopped on a wrong md5 for the 1000 Genomes phase 3 sites VCF (about 1.5 GB) in the e2e case `archaic-ancestry-1`. Other runs on the same day downloaded the same file with the right md5.
- **Why:** `fetch` tried a download again only when the transfer itself failed. A transfer that finished with the wrong bytes failed its check, and `fetch` deleted it and returned 1 at once, so one bad transfer ended the run.
- **Fix:** a download that fails its checksum, `gzip -t` or non-empty check is deleted and downloaded again from the start, up to `FETCH_TRIES` tries `FETCH_WAIT` apart, the same budget as a broken transfer. A broken transfer still keeps its `.part` and the next try resumes it. The Rust tests of `og setup fetch` (`rust/crates/og-setup/tests/fetch.rs`) cover a server that fails the first tries and a download that fails its checksum.

### A stopped AnnotSV merge left the benign files without their last chromosomes
- **Failed:** `setup.sh` was stopped while AnnotSV merged gnomAD-SV into its benign files. The next `setup.sh` reported success, but a benign file had no row for the chromosomes after the cut, so common deletions there were graded as if no one carried them.
- **Why:** AnnotSV writes `benign_<type>_SV_GRCh38.tmp.formatted.bed` chromosome by chromosome, and takes that file as complete when it finds one. It also exits 0 when a write to it fails.
- **Fix:** `og setup install` copies the benign files aside before the merge, puts them back when the merge did not finish, and records the release only when no chromosome of any file lost a row. `og setup check` fails on an install that is already cut.

## CI flakes (2026-11)

### AnnotSV's merge run in `setup.sh` failed in two seconds
- **Failed:** `tests/test_annotsv_benign_mane.sh` failed now and then with `setup.sh --annotsv-data` exiting 1, and the rerun passed. Its log showed AnnotSV's merge run ending with exit 125 two seconds after it started, and the gnomAD-SV file left unmerged.
- **Why:** the merge run was the first use of the AnnotSV image on the runner, so `docker run` pulled it. One pull broke off (`short read: expected 603618355 bytes but got 8388608: unexpected EOF`), and `docker run` does not try a pull again: it exits 125 before AnnotSV starts.
- **Fix:** `annotsv_merge_benign` pulls the image first with `pull_image`, which tries `FETCH_TRIES` times. The **Repeat a test** workflow (`.github/workflows/repeat-test.yml`) runs the test 30 times on fresh runners to show it no longer flakes.

### A slow download used up an e2e case's hour
- **Failed:** `archaic-ancestry-1` ran into the 3600-second case timeout on one e2e run (run 40933547961, attempt 1) and pushed the job past its own limit; the rerun passed.
- **Why:** `setup.sh --archaic` downloads the 1000 Genomes phase 3 sites VCF (1.36 GB) from EBI. On that run EBI sent it at about 440 KB/s, and the download alone took 53 minutes, so the case's Nextflow half started with minutes left. The download never stopped: it was slow, not stalled. MoChA's chr20 panel in `mocha-1` comes from the same server.
- **Fix:** the e2e job caches both files (keyed on their pins) and `scripts/ci/e2e-run.sh` hands them to the two cases, so a run with a cache hit downloads neither. Separately, `_get` now bounds a real stall, which nothing did before: `curl` gets `--connect-timeout 30 --speed-limit 1024 --speed-time ${FETCH_STALL:-120}`, so a transfer under 1 KB/s for two minutes fails and `fetch` tries again, resuming the `.part`. `wget` gets `--connect-timeout=30 --read-timeout=${FETCH_STALL:-120}`, which fails only when no data arrives for that long. A slow but moving transfer like the one above is left alone.

### With no data cache, an e2e leg spent its whole limit on EBI
- **Failed:** in November 2026, fork runs and a cache-seeding run with no Actions cache for the two data entries had shards 2 and 5 cancelled at the 240-minute leg limit, still downloading. An Actions cache belongs to one repository, so a fork starts with none, and an evicted entry leaves main in the same place.
- **Why:** both EBI hosts for 1000 Genomes (`ftp.1000genomes.ebi.ac.uk` and `ftp.ebi.ac.uk/1000g`) swung between a few KB/s and about 3 MB/s from one request to the next in the same hour. No other copy of the pinned v5c sites file exists: AWS's `1000genomes` bucket holds only v5b, and NCBI's 1000 Genomes path answers 404.
- **Fix:** the pinned files are kept as assets of the GitHub release `e2e-data-1`, and `data_fetch` in `scripts/ci/e2e-run.sh` tries `E2E_DATA_MIRROR` once before the source. The pin checks both copies, so the mirror changes only where the bytes come from. A file missing from the release falls back to EBI.

### A data fill with no time cap could still eat a leg's limit
- **Failed:** with the mirror in place, a data fill that falls back to EBI had no bound on its total time. `fetch` cuts only a stall (under 1 KB/s for two minutes), so a transfer that moves slowly runs on, and two shard legs reached their 240-minute limit on the 1000 Genomes sites VCF (fork run 41957608395). The PGS Catalog score files and the HAPNEST panel had no mirror copy at all.
- **Fix:** `data_fill` in `scripts/ci/e2e-run.sh` runs each fill within `E2E_DATA_BUDGET` seconds (2400 in `e2e.yml`) and stops it after that, with a message; its case then fails without running. The four score files and the HAPNEST panel are in `e2e-data-1` too, pinned by md5 (`PGS_MD5`) and sha256 (`HAPNEST_SHA256`), and tried there before EBI.

### free-disk hid a cleanup that failed
- **Failed:** `.github/actions/free-disk` ran its deletions and the image prune in the background and never read their exit codes, so a failed part showed only as fewer GB freed.
- **Fix:** each part is waited for; a failure is a warning and a line in the job summary, and the step still passes. `tests/test_e2e_data_cache.sh` plants a failing `rm` and a failing prune.

## Shared files and what a screen left out (2026-12)

### Two locks for one set of files protect nothing
- **Failed:** `setup.sh --refresh clinvar` replaced the ClinVar files while a run was reading them. The run could match its first steps against one release and its last ones against another.
- **Why:** runs held `clinvar/.refresh.lock`, and setup locked the `clinvar/` folder itself. Each lock worked, and neither side ever saw the other's. `og recheck --refresh-clinvar` did take the runs' lock, so the fault showed only in a refresh by hand.
- **Fix:** one lock file for every reader and every writer. `og recheck` holds it and starts `setup.sh`, so it hands its open descriptor over as stdin: a second open of the same file would wait for its own parent for ever. The case `tests/fake-docker/clinvar-refresh-lock.sh` covers both.

### One PASS record hid every record without a filter
- **Failed:** a VCF whose caller had filtered its SNVs and left every indel at FILTER `.` went through steps 06, 23 and 31 with no word about its indels. "0 indel hits" and "no indel was read" looked the same.
- **Why:** each step asked one question of the whole file, "is there a PASS record?", and the answer for the SNVs decided for the indels too. Steps 23 and 31 did not even ask: on a VCF of `.` records alone, step 31 ended well with empty tables, and step 23 stopped without a reason.
- **Fix:** `bin/filter-ledger` counts the records by type, FILTER and reason left out. Step 06 publishes the table, and the steps, their Nextflow modules and `VCF_PRECHECK` use the same counts to warn or stop. `tests/test_filter_ledger.sh` runs the three steps on such a VCF.

### A helper's task made a step with no result `ok`
- **Failed:** step 32 on a genotyping-array VCF with a BAM ended `ok`, though PyPGx had not run. The report then took an earlier run's PyPGx file for this run's and showed its medicines as current.
- **Why:** a step's result was read from all its processes together. The depth check read the BAM and ended well, and only PharmCAT and CPIC were asked by name whether they had run. The same rule called a selected step `ok` when nothing in the workflow had called it.
- **Fix:** `assets/steps.tsv` names the processes that write each step's result (`producers`). `run-all.sh` and `og run state` ask those, and `og dev steps-check` fails when a recorded step names none. A step of several parts is `ok` only when its last part ended too: step 20 used to be `ok` from `MITO_VARIANTS` while `MITO_VARIANTS_ANNOTATE` was unfinished. A pipeline that ends well and leaves no table, or one that is not whole, gives no step `ok`. The first version of this check looked at each row by itself, so it believed the rows of a table with a wrong header or a cut row. The cases `tests/fake-docker/run-all-array-medicines.sh` and `run-all-no-table.sh` cover it.

### `mv` onto a folder ended well, and the BAM was deleted
- **Failed:** with a folder named `<sample>_sorted.cram`, or a link to one, step 34 moved the checked CRAM inside that folder, ended with exit 0 and deleted the BAM. No reader found the CRAM.
- **Why:** `mv FILE NAME` puts FILE inside NAME when NAME is a folder. The step had checked the CRAM under its `.part` name and took the exit code of `mv` for proof that it was now at its own name.
- **Fix:** the step refuses such a name before it starts and again before it moves a file. It deletes the BAM only when the CRAM and its index are plain files at their own names with the sizes that were checked. `tests/fake-docker/qc-steps-33-34.sh` covers it.

### A process number was trusted after a restart
- **Failed:** after a power cut, a sample could not run until someone removed its lock by hand, or `og recheck` said for ever that the run was going on. On a folder shared by two computers, one could take over the lock of a run that was alive on the other.
- **Why:** the lock held a process number and a start time. Both mean something only within one boot of one computer, and in one container. `og` did not read the lock at all: it took a status file without an end record for a live run.
- **Fix:** the lock names the boot, the process namespace, the machine and its name. The same computer after a restart means that the owner is gone. Another computer or container means that nobody here can tell, and then the lock stays and the message says how to remove it. `og` reads it by the same rule, and `rust/crates/og-runlog/tests/lock.rs` holds the Rust side against the Bash side.

### No answer was taken for another process
- **Failed:** a new run could take the lock while a task of the old run's Nextflow still wrote files.
- **Why:** the first process of that Nextflow ended between two looks at it. `ps` then gave no start time, and "no start time" is not the recorded one, so the lock's reader took the number for that of a new process.
- **Fix:** only two start times that are both known and differ prove that a number was given to a new process. In every other case the process group decides, and it is looked at last. `scripts/lib/common.sh` and `rust/crates/og-runlog/src/lock.rs` have the same rule, and `tests/test_run_all_exit_handler.sh` covers it.

### Cleanup that lives in a trap does not survive `kill -9`
- **Failed:** a run that was killed while Nextflow copied results was resumed by the next one, and a half-written file could stay as a result.
- **Why:** the mark "these results are incomplete" was written by the signal handler. SIGKILL and a power cut run no handler.
- **Fix:** write the fact before the danger, not after it. `run-all.sh` writes `nextflow/open-run` before Nextflow can publish a file and removes it once it has read how the pipeline ended. With `--outdir` on another folder, it writes the same record beside the results there, because the reports read that folder and not `nextflow/`. `tests/test_run_all_exit_handler.sh` kills the launcher at each step in between.

### One temporary name for two writers
- **Failed:** two calls of `atomic_out` for one file wrote into the same `.part` file. The first to finish renamed a file that held both.
- **Why:** the temporary name was made from the target's name alone.
- **Fix:** each call makes its own folder beside the target with `mktemp`, and only a whole file is renamed. The case `tests/fake-docker/atomic-out-writers.sh` runs two writers at once.

### `mv` into a folder that has the file's name
- **Failed:** another program made a folder with the name of a result just before the step moved the result there. `mv` put the file into that folder, over a file of the same name, and the step's cleanup then deleted it.
- **Why:** `mv FILE NAME` means another thing when NAME is a folder. A look at NAME before the `mv` does not help, because the folder can come after the look.
- **Fix:** `take_name` in `scripts/lib/common.sh` renames with `og setup take-name`. That is one `rename(2)`, which fails on a folder and never enters it. Before a step deletes the source of a file, it compares the SHA-256 of the file at its final name, not its size.

### The size, the time and both ends of a file are not the file
- **Failed:** `34-cram-archive.sh --delete-bam` deleted a BAM that had replaced the archived one while the step worked. The two differed in one read in the middle.
- **Why:** the step compared the stamp that the run records use: size, time, first MiB and last MiB. That stamp says cheaply whether to compute a result again. It does not prove that two files are the same. `run-all.sh` used it too, to tell its own BAM from yours, and with `INPUT=fastq --publish_dir_mode copy` wrote over a BAM that differed only in the middle.
- **Fix:** the step reads the whole BAM and its index before it writes the CRAM and again before it deletes them, and compares the SHA-256. The second time, both have left their names for a folder of the step's own, so no other file can come between the check and the deletion. Neither is deleted before both are right. The CRAM and its index are read once more after them, because they can go while a large BAM is read. The last look is one `stat` of all four files, the CRAM and its index last. `run-all.sh` compares every byte of the two BAMs, and a tool that fails means that the BAM is yours. `tests/fake-docker/qc-steps-33-34.sh` and `keep-user-calls.sh` cover it.

### A result was fresh because the file next to it was
- **Failed:** after a new alignment, step 28 showed the read counts of the old BAM, and step 9b kept motif counts from its reads.
- **Why:** step 28 asked only whether the file was there. Step 9b compared its VCF, which a new alignment need not change.
- **Fix:** each table has its own run record with the stamp of the BAM that was read. The case `tests/fake-docker/bash-step-other-input.sh` covers both.
