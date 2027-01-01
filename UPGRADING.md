# Upgrading OwnGenome

This page says how to move an install to a newer release. It has the steps for every upgrade, then one section for each major release, newest first. [CHANGELOG.md](CHANGELOG.md) lists every change, and each release on [GitHub Releases](https://github.com/GeiserX/OwnGenome/releases) carries its entry.

## Every upgrade

1. Note the release you run now, so you can go back to it: `git -C /path/to/OwnGenome describe --tags`.
2. Read the section below for each major release you skip.
3. Let every run, setup and `og recheck` of the old release end first. An old and a new release can lock the ClinVar files in different ways, so neither waits for the other. If you know the current checkout supplied the files for your older results, record them once per data folder. Set `GENOME_DIR` and, if you use it, `OG_DOWNLOADS` as for a normal run. Use a copy of the new binary with `PGP_ROOT` pointing to the **old** checkout.

    ```bash
    PGP_ROOT=/path/to/OwnGenome /path/to/new/og cache prepare-upgrade
    ```

    Skip this command if the original checkout has changed or you lack a binary that supports it. Never delete the upgrade record to retry. It cannot fill gaps in an earlier record. Without a record, steps that use shipped files may have to run again.

    Then check out the new release:

    ```bash
    cd /path/to/OwnGenome
    git fetch --tags origin
    git tag --list 'v*' --sort=-v:refname | grep -E '^v[0-9]+\.[0-9]+\.[0-9]+$' | head -n 5   # the newest releases
    git checkout vX.Y.Z   # the release you move to
    ```

    Put the release you move to in place of `vX.Y.Z`. [GitHub Releases](https://github.com/GeiserX/OwnGenome/releases) marks the newest one.

4. Name your data folder for this shell: `export GENOME_DIR=/path/to/your/data`. `validate-setup.sh` and `run-all.sh` read it from the environment, so it must be exported.
5. Run setup again with the same folder: `./scripts/setup.sh "$GENOME_DIR"`. It keeps what is already installed and current. It installs what the new release pins: the `og` binaries, images, references and databases. Do this before you use `og recheck --refresh-clinvar`: an old `og` that starts the new setup waits for itself.
6. Check each sample before you run it: `./scripts/validate-setup.sh <sample>`.
7. Run the sample as before: `./scripts/run-all.sh <sample> <male|female>`. A rerun can reuse finished steps whose inputs still match.

To go back:

1. Check out the release you noted in step 1: `git checkout <that release>`.
2. Run setup again, as in step 5. It installs the `og` binaries and the images that release pins.
3. Run each sample again, as in step 7, so its results come from that release. Until then, do not use the older release to read reports or the live page of a sample that the newer release ran. The older release does not know every field of a newer `summary.json`, so it can leave out a result, for example a repeat count that the newer release keeps. Some results can stay absent after the rerun, because only the newer release has them. One example is a repeat catalog of your own (`EH_CATALOG`) with the corrected region at one locus and an old region at another: an older release can then hold back the count of the corrected locus too.

A major release can need more than that: its section says what.

### Results of the optional callers from 1.0

GATK, FreeBayes, Strelka2 and Octopus (steps 03a to 03d) take hours, and 1.0 did not record the content of the reference they called on. A later release keeps such a result when its VCF header, the BAM and the reference's date show no difference. To see which results were kept, look for `NOTE: kept, inputs unknown` in the output of `run-all.sh`, or for "Inputs unknown" under Quality control in the report. The note has the command that makes that step again, with the caller comparison and the reports. Two kinds of result are always called again: an Octopus result of a female sample, because 1.0 also called chrY, and a Strelka2 result of an exome run. Step 16b (mosdepth) measures once more, which takes a few minutes. A Mutect2 result (step 29) stays in the same way when its run record fits this run.

If you deleted the BAM to save disk space, the results that need it stay as they are. The run says which ones, and how to make them again once the BAM is back. The two kinds of result above that are always called again stay as well, and the note says what is wrong with them. Steps 06, 12, 17, 31 and 41 start from the VCF and use the reads as an extra, so without the BAM they can run again and their results hold less. `run-all.sh` moves the fuller files of the earlier run to `previous/` in the folder of that step first, and names the steps and the folders. Nextflow started directly writes over them.

### When a step needs a fresh run

Steps that use `og cache` can keep older results as **legacy** when the old skip check passes and the upgrade record supports reuse. This does not verify how those results were made.

- **Every step that uses `og`.** With Nextflow or `run-all.sh`, the first run on a new release makes these steps again, also when their inputs are the same. Some large tools run in the same step as `og`, for example Manta and ExpansionHunter, so they run again too. So does every step that reads a new result of such a step, for example the Mutect2 calls of step 29, Exomiser and the polygenic scores. The alignment, DeepVariant, Delly, CNVpytor and VEP do not use `og` and read no result of a step that does. They keep their finished work unless the release changes the step, its image or its input files, or an earlier step whose result they read, such as the check of a BAM or VCF you supply. The first run after 1.0.1 is different, because much has changed since then: expect most large steps to run once more, DeepVariant included when the run calls the variants itself, and plan the time of a full run. If you follow `main` between releases, an update alone may not make the `og` steps run again: see [Resume after failure](https://geiserx.github.io/OwnGenome/nextflow/#resume-after-failure).
- **The ClinVar screen's normalised copy.** Step 06 keeps one copy of ClinVar for all samples, `clinvar/clinvar_pathogenic_chr.norm.vcf.gz`. A copy from an older release has no receipt, and its date does not say which ClinVar file it was made from. So it is never kept as legacy: the first run of step 06 makes it once more, and later runs reuse it. With Nextflow, the first `-resume` after the upgrade runs the ClinVar screen and the steps that read it again. VEP has its own copy, so this one does not make VEP run again.
- **Custom resources.** A file or folder outside `GENOME_DIR` and `OG_DOWNLOADS` has no upgrade record unless it ships with OwnGenome. Even if you left it unchanged, the step must run once to replace an old result. If a later step needs an unverified prerequisite, rerun its producer first. The new receipt lets subsequent runs reuse matching work.
- **Files that ship with OwnGenome.** With a complete record from `prepare-upgrade`, a matching file can support legacy adoption. Without one, an older result can stay only when the file is still the one of 1.0.0 and 1.0.1. Today that is the pseudoautosomal regions and the CHIP driver genes that step 29 calls by default. The result stays with unknown inputs: it has no receipt, and no later step counts it as verified. When a new release changes such a file, or when you changed it yourself, the step runs again.
- **Files in the genome and downloads folders.** The upgrade records file metadata first. Replacing a file, even with an identical copy, can force a rerun before its first digest is recorded. For a folder this applies to each member until the folder has its own digest. Once that digest exists, identical content matches.

## Upgrading to 1.0

OwnGenome 1.0 is the first stable release. It is one Nextflow pipeline from FASTQ, BAM or VCF to the report. OwnGenome's own code is one Rust binary, `og`. The default reference is a new file, so every BAM from 0.x must be aligned again. From 1.0 on, options, config keys and output file names and formats stay as they are until 2.0. A 1.x release can add a column or a file. A rename or a removal waits for 2.0, and CI fails when a stable output breaks. [Output contract](https://geiserx.github.io/OwnGenome/output-contract/) lists what that covers.

These steps move an install of 0.8.2, or of any earlier 0.x release, to 1.0.

### What changed

- **A new name.** The project is now called OwnGenome. The repository, the docs site and the reports carry the new name. Step 3 points your checkout at it.
- **A new reference.** The pipeline aligns to NCBI's GRCh38 no-ALT analysis set, `reference/GRCh38_no_alt_analysis_set.fasta`. 0.x used the Broad `reference/Homo_sapiens_assembly38.fasta`, which has ALT, HLA and decoy contigs. Reads at CYP2D6, the HLA genes and KIR got mapping quality 0 on it, so depth there was wrong. `validate-setup.sh` refuses a BAM aligned to another reference. [Realigning after a reference change](https://geiserx.github.io/OwnGenome/realignment/) says why and what to redo.
- **`run-all.sh` runs Nextflow.** It takes the same arguments as in 0.x, `<sample> <male|female>`. It writes a samplesheet and starts `nextflow run main.nf -resume`, so a full run needs Java 17 or later and Nextflow. The results go to the same `<genome_dir>/<sample>/` folders. Options after the sex go to Nextflow as they are. The bash scheduler is gone. The numbered scripts still run one step each.
- **The `og` binary.** OwnGenome's own tools are one static Rust binary, `bin/og`. Setup installs it. On a release tag it downloads the release's binaries and checks them against `SHA256SUMS`. On `main` it builds them in a container, which takes longer. `./scripts/setup.sh --og` installs only `og`. A step that needs `og` stops and says so when it is missing.
- **Nextflow with `--clinvar` needs `og` on the machine that starts the run.** The launch now takes the SHA-256 of the local ClinVar and reference files with `bin/og`, before any task starts. Until now only the tasks needed it, unless the run used `--capture_bed` or a local ROH panel. On Linux it is the binary the tasks already use. On a Mac it is the macOS binary. `./scripts/setup.sh --og` installs both. Without it, the run stops at the launch and names that command.
- **No Python of OwnGenome's own.** 0.x ran its own Python inside the Python image for several steps. That code is now part of `og`. The host needs no `python3`.
- **Rust setup.** `scripts/setup.sh` and `scripts/validate-setup.sh` remain available throughout 1.x as deprecated wrappers. After installing `og`, use `bin/og setup install` and `bin/og setup check`. Run `bin/og setup plan --for setup` to review the downloads before starting setup.
- **Setup installs more by default.** `./scripts/setup.sh <genome_dir>` now also installs the clinical data. Steps 13, 23, 30 and 31 read the VEP 116 cache. Step 17 reads the VEP 115 cache and the PCGR bundle. 0.x left these to you. `--no-clinical-data` skips them. Each optional step has its own setup flag, and `--everything` installs all of them. [Reference data setup](https://geiserx.github.io/OwnGenome/00-reference-setup/) lists them.
- **The downloads folder.** Setup keeps every raw download in `<genome_dir>/downloads`, or in the folder that `OG_DOWNLOADS` names. A rerun then downloads nothing it already has. The kept files take about 69 GB for a plain setup. `--no-keep-downloads` deletes each one after its install. Setup moves an archive that 0.x left in `vep_cache/` or `pcgr_data/` into the downloads folder, and checks it there.
- **CPSR 2.3.2.** Step 17 runs PCGR/CPSR 2.3.2 from `ghcr.io`, not 2.2.5. It reads the bundle `pcgr_data/20260620/` and the VEP 115 cache. 0.x read the bundle `20250314` and the VEP 113 cache. The new bundle and cache are about 31 GB to download (7 GB and 24 GB). Its variant table is now `cpsr/<sample>.cpsr.grch38.classification.tsv.gz`, not `<sample>.cpsr.grch38.snvs_indels.tiers.tsv`.
- **The Nextflow pipeline starts from reads.** The samplesheet takes `fastq_1`, `fastq_2` and `sex` columns. A 0.x samplesheet (`sample,vcf,vcf_index,bam,bam_index`) still works. An option or a `--tools` name the pipeline does not know stops the run with its name, so a misspelt option is no longer ignored. `--genome` is gone. `cyrius` is no longer in the default `--tools`, because its licence is non-commercial. `run-all.sh` runs it when `setup.sh --cyrius` installed it. `--slivar_bin` is ignored with a warning in 1.0.

### Steps

1. Note the release you run now: `git -C /path/to/OwnGenome describe --tags`. That release is your way back.
2. Install Java 17 or later and the Nextflow release that `NEXTFLOW_VERSION` in `versions.env` pins. [Install the requirements](https://geiserx.github.io/OwnGenome/getting-started/#install-the-requirements) has the commands for each platform, and a check.
3. Point the checkout at the new name, then check out 1.0. GitHub still forwards the old name, but the new one is safer:

    ```bash
    cd /path/to/OwnGenome
    git remote set-url origin https://github.com/GeiserX/OwnGenome.git
    git fetch --tags origin
    git checkout v1.0.1
    ```

4. Name your data folder for this shell: `export GENOME_DIR=/path/to/your/data`. Setup, `validate-setup.sh` and `run-all.sh` all use it.
5. Run setup: `./scripts/setup.sh "$GENOME_DIR"`. It downloads the new reference, installs `og`, pulls the new images and installs the clinical data. It checks the free disk before the first download and stops when the downloads do not fit. Add the setup flags for the optional steps you use. For all optional data, run `./scripts/setup.sh --everything "$GENOME_DIR"`. Use `--no-clinical-data` if you do not run steps 13, 17, 23, 30 and 31.
6. Align each sample again. [Realigning after a reference change](https://geiserx.github.io/OwnGenome/realignment/) has the steps, one sample at a time, and the check that a BAM is on the new reference. Results made from a 0.x BAM have to be made again.
7. Check each sample: `./scripts/validate-setup.sh <sample>`. Fix each `[FAIL]` line before you run.
8. Run each sample: `./scripts/run-all.sh <sample> <male|female>`. A full run from FASTQ can take more than a day on 8 CPUs. Start it inside `tmux` or `screen`.
9. If you start Nextflow yourself, remove `--genome` from your command, and add `cyrius` to `--tools` if you want it.
10. If you made an array VCF with an earlier release, convert the original array file again. Rerun that sample with `./scripts/run-all.sh <sample> <male|female>` to refresh its reports. For an array VCF with `.` in every `FILTER` field, set `--allow_unfiltered true` explicitly to run PharmCAT and PyPGx on those calls. Clinical screening can review the calls without that opt-in. If you have saved LRP12 results, refresh the summary from the original repeat calls.
11. Once each sample has run on 1.0, delete the files 1.0 no longer reads. They are the old reference, `reference/Homo_sapiens_assembly38.fasta`, with its `.fai`, `.dict`, `.sr.mmi` and any BWA index beside it. They are also `pcgr_data/20250314/` and `vep_cache/homo_sapiens/113_GRCh38/`.

### Known issues

A family folder that an earlier release wrote has no mark that ties its relationship check to its run. The family page says that the check must be run again. Run step 38 again for that family: `GLNEXUS_PRESET=DeepVariantWGS ./scripts/38-family.sh <family> <pedigree>`. Use `DeepVariantWES` when the members' gVCFs are from exomes or targeted capture.

In the same data directory, finish setup and any ClinVar refresh before starting a run, and finish all runs before starting setup or a ClinVar refresh.

### If you ran `main` before 1.0

Some parts of 1.0 replaced work that only `main` had between 0.8.2 and 1.0. If you ran a checkout of `main` in that time, these steps apply too.

**The database re-check.** `bin/owngenome_recheck.py` is gone. Point each crontab line at `bin/og recheck` with the same arguments. [Database re-check](https://geiserx.github.io/OwnGenome/recheck/) has the lines.

**MultiQC and somalier results.** 1.0 writes each sample's MultiQC report to `<sample>/multiqc/multiqc_report.html`, and its somalier tables to `<sample>/qc/somalier/<sample>.samples.tsv`, `<sample>.pairs.tsv` and `<sample>.html`, the names step 33 uses. Only a Nextflow run of two samples or more writes the root `multiqc/` and `somalier/`, with the report and tables across its samples. On `main` before 1.0 every run wrote there. So a results folder from that time (the `GENOME_DIR` of `run-all.sh`, or the `--outdir` of a Nextflow run you started) still holds a root `multiqc/` and `somalier/` with the report and tables of the sample that ran last. 1.0 never updates or deletes them. The pipeline warns while `somalier/versions.yml` is there: only the old one-sample task wrote that file. Delete the two folders, or move them into the folder of the sample that ran last.

**The site table of the raw-data export (step 40).** 1.0 takes each site's strand from UCSC's hg19ToHg38 chain. A site table built on `main` before this change keeps its file name, `reference/consumer/23andme_v5_sites_dbsnpb157.tsv.gz`. But it has the wrong strand at 179 sites on inverted blocks, and it keeps 167 sites whose strand cannot be told. A 1.0 table has a `## table_format: 2` line after its title; the old one has none. Step 40 refuses the old table: `scripts/40-export-consumer.sh`, the Nextflow module and `og consumer export` stop and name the fix. `validate-setup.sh` fails on any table that is not the pinned build, and `run-all.sh` runs it first. So `run-all.sh` stops for every sample while the old table is there, even for a run without `consumer_export`, until the table is built again or deleted.

Run `./scripts/setup.sh --consumer-sites "$GENOME_DIR"` once. It builds the table again in its place. It reuses the dbSNP download when the downloads folder still has it, and otherwise downloads it again (about 30 GB). The build takes about 7.5 minutes on 4 cores. If you do not use step 40, delete the table instead. A raw-data file (the 23andMe or AncestryDNA zip) exported before this change has the wrong bases at those sites. Do not upload it anywhere: export it again with 1.0.

**The live site.** Up to 1.0, `main` served the live site with the Python server `bin/owngenome_live.py`. 1.0 serves it with `og live serve`, which reads the same state folder, so the runs, their messages and the password hash carry over. Switch between runs: a run that is still going keeps its old `live.config`, which has no token.

1. Note the commit you run now. It still has the Python server, and it is your way back: `git -C /path/to/OwnGenome rev-parse HEAD`.
2. Stop the site (`systemctl stop owngenome-live`) and copy what it uses: `cp -a <state dir> <state dir>.before-og` and `cp /etc/systemd/system/owngenome-live.service ~/owngenome-live.service.before-og`. The state folder is `OWNGENOME_LIVE_STATE_DIR`, else `GENOME_DIR/.owngenome-live`. Both servers must use the same one. If yours is another folder, set `Environment=OWNGENOME_LIVE_STATE_DIR=...` in the unit.
3. Check out the release, as in [Every upgrade](#every-upgrade) step 3: `git fetch --tags origin`, then `git checkout v1.0.1`. Then install `og`: `scripts/setup.sh --og`. On the release tag it downloads the release's binaries and checks them.
4. Give the state folder to the account in the unit's `User=`, and let no other account write to it: `chown -R genome <state dir>` and `chmod -R go-w <state dir>`. `og live serve` does not start on a state folder that another account owns or may write to.
5. Remove `--plugin-dir` from `ExecStart` and `plugin_dir=` from the `--config` file. The plugins are part of `og` now, and `og live serve` refuses both. A plugin of your own (`owngenome_live_<name>.py`) does not run under `og`. Port it to `rust/crates/og-live/src/plugins.rs` ([Plugins](https://geiserx.github.io/OwnGenome/live-site/#plugins)), or stay on the Python server until you do. The Run health card and `/metrics` are built in, with the same flags ([Run Alerts](https://geiserx.github.io/OwnGenome/alerts/)).
6. If `ExecStart` runs `bin/owngenome_live.py` itself, point it at `scripts/owngenome-live.sh` with the same flags. Then run `systemctl daemon-reload` and `systemctl restart owngenome-live`.
7. Check the site. `systemctl status owngenome-live` shows `og live serve` running. `<state dir>/ingest-token` exists with mode 600. The site loads in a browser, and the home page lists the earlier runs. Start the next run with `run-all.sh` as before: it sends the token itself.

To go back, stop the site. Check out the commit from step 1 (`git -C /path/to/OwnGenome checkout <commit>`, or `git worktree add` it in another folder). Put back the unit you copied in step 2, run `systemctl daemon-reload` and start the site. The unit's `scripts/owngenome-live.sh` is then that commit's script, which starts the Python server. The Python server reads the same `runs/<run>/events.jsonl` files, including the messages that `og live serve` took. It ignores the files that `og live serve` added (`ingest-token` and the `.lock` files). A 1.0 `run-all.sh` posts to `/ingest/<run>` with the token in a header, and the Python server takes those posts too, so a run that started meanwhile keeps reporting. The copy from step 2 holds the state as it was before the switch. Put it back only if you want that state, because the messages taken since then are only in the current folder.
