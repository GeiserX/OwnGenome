# Step 34: CRAM Archive

## What This Does
Writes the sample's alignments as CRAM beside the BAM and checks their read content. It deletes the BAM only when you ask, after the checks pass. `--restore` writes the BAM back from the CRAM.

## Why
A 30x genome keeps 80 to 120 GB of BAM after the analysis is done. A CRAM stores each read as its difference from the reference and is about half that size or less. The CI fixture has 68 MB of CRAM for 133 MB of BAM. Read content is checked before the original can be deleted. Most people keep their alignments to rerun a step when a tool or database improves. A CRAM keeps that option for half the disk.

The price is the reference: a CRAM can only be read with a FASTA that holds the same sequences as the one it was written with. Keep `reference/GRCh38_no_alt_analysis_set.fasta` (or your `REF_FASTA`) as long as you keep the CRAM. samtools checks each contig's MD5 when it reads a CRAM and stops with an error on a different file, so a wrong reference cannot give silently wrong reads.

## Tool
- **samtools** (`view -C`, `index`, `quickcheck`, `flagstat`, `checksum`)

## Docker Image
- `SAMTOOLS_IMAGE`

Pinned in `versions.env`. [Image versions](versions.md) lists the current tag.

## Command
```bash
./scripts/34-cram-archive.sh your_name               # write and check the CRAM; the BAM is kept
./scripts/34-cram-archive.sh your_name --delete-bam  # the same, then delete the BAM and its index
./scripts/34-cram-archive.sh your_name --restore     # write the BAM back from the CRAM
```

The script runs, in the samtools container:
```bash
samtools view -C --reference "${REF_FASTA}" --output-fmt-option store_md=1 --output-fmt-option store_nm=1 -o aligned/${SAMPLE}_sorted.part.cram aligned/${SAMPLE}_sorted.bam
samtools quickcheck -v aligned/${SAMPLE}_sorted.part.cram
samtools index aligned/${SAMPLE}_sorted.part.cram
samtools flagstat aligned/${SAMPLE}_sorted.bam
samtools flagstat --input-fmt-option reference="${REF_FASTA}" aligned/${SAMPLE}_sorted.part.cram
samtools checksum -PCMc -b 0xfff -f0 -F0 -z all,cigarx -t '*' aligned/${SAMPLE}_sorted.bam
samtools checksum -PCMc -b 0xfff -f0 -F0 -z all,cigarx -t '*' --input-fmt-option reference="${REF_FASTA}" --input-fmt-option decode_md=0 aligned/${SAMPLE}_sorted.part.cram
```

The CRAM must pass `samtools quickcheck`, the two `flagstat` reports must match, and the content checksums must match. The checksum reads every record, including secondary and supplementary alignments. It covers read names, sequences, qualities, flags, positions, CIGARs, mate fields and all auxiliary tags. A changed base quality or tag can leave `flagstat` counts unchanged and still fail this check. A decoding error also fails the step.

The checksums use samtools' order-independent aggregation. The comparison ignores the filename header and sorts the report rows, so read and tag order do not affect it. samtools sanitizes format-level differences, such as an unmapped read's MAPQ and equivalent CIGARs. Explicit `MD` and `NM` tags are stored in the CRAM. For a CRAM this step wrote, they are not regenerated during the check or restore, so missing tags stay missing. An older or external CRAM, written without stored `MD`/`NM`, keeps only the tags that differ from the reference. Restoring it regenerates `MD` and `NM` from the reference, and the check decodes the CRAM the same way. These CRC-based content checks detect conversion faults. They are not a cryptographic identity proof. See the [samtools 1.24 checksum manual](https://www.htslib.org/doc/1.24/samtools-checksum.html).

Only after all checks pass does the CRAM lose its `.part` name. A mismatch or a failed or empty checksum command removes the partial CRAM, keeps the BAM and its index, and exits non-zero. This also applies with `--delete-bam`. An older published CRAM stays in place if a new attempt fails. The new files get their names only after the checks, and the step then reads them once more. For that time the older CRAM, its index, checksum and flagstat, and the checksum of the BAM it was made from, wait in a folder of their own, `aligned/${SAMPLE}_sorted.cram.older.XXXXXX/`. When the step fails or is stopped, they get their names back. When it ends well, they are deleted. After a `kill -9` they can still be in that folder. The next archive of the sample puts them back before it writes a new CRAM. `--restore` then stops, changes nothing and says what to do, because the CRAM at its name can be the new one without its last check. After a power cut that folder can be there too, but a file in it, or a new one at its name, can be incomplete: keep the BAM until an archive has ended well. Every archive attempt writes a fresh CRAM from the current BAM before it can delete anything. The step takes the SHA-256 of the CRAM and of its index before it checks them, and again when they have their own names. Another program can put a file there in between, and one with the right size can hold only zeros. `--delete-bam` deletes the BAM only when both SHA-256 values are the same, and when the BAM is still the file that the CRAM was made from. For this it takes the SHA-256 of the whole BAM and of its index before it writes the CRAM. At the end it first writes the CRAM, its index and their names out to the disk. When the disk gives an error, the BAM stays. Then it moves the BAM and its index to a folder of its own, `aligned/${SAMPLE}_sorted.bam.old.XXXXXX/`, takes the SHA-256 of both there again, and deletes them only when both are the same. After that it takes the SHA-256 of the CRAM and of its index once more, because they are all that is left afterwards. Each file can change while the step reads another one. So its last look is one call that reads the size, the times and the file number of all four files, the CRAM and its index last. The deletion follows at once. A checksum program that fails counts as a failed check, also when it printed the right value. When a check of the CRAM fails, the step removes the new CRAM and keeps the BAM. When the BAM or its index changed, both get their names back, nothing is deleted, and the step ends with exit 1. The same happens when you stop the step. After a `kill -9` or a power cut at that moment, the two files are still in that folder. Keep them: the last check had not ended, so they can hold reads that the CRAM does not. Move them back to `aligned/` and run the step again. It writes a new CRAM from them and checks it before it deletes anything. When another program has put a file into that folder, the file and the folder stay, and a note says so. When the BAM or its index is a link, only the link is deleted. The content checksum and the SHA-256 add some full reads of each file to the archive and restore checks.

**What `--delete-bam` guarantees.** The BAM is safe from every other program up to the last look, just before the deletion. Before that look, a program can change, replace or remove the BAM, the CRAM or one of the two indexes. The step then keeps the BAM and its index and ends with exit 1. After the last look there is no guarantee. A POSIX file system cannot check one file and delete another in a single operation. So a program that takes no lock can still remove or change the CRAM after the last look. Then you have neither the BAM nor the CRAM.

A run that takes the same lock cannot work on the BAM at the same time at all. This is what each lock covers:

- **`run-all.sh`** locks the sample's folder in its `GENOME_DIR`, `${GENOME_DIR}/<sample>/`, and no other folder. With a separate `--outdir`, the sample's folder there has no lock. Do not archive or delete a BAM in that folder while the run goes on.
- **Another archive or restore** of the sample in the same `GENOME_DIR` takes the same lock.
- **A Nextflow `CRAM_ARCHIVE` task** excludes this step only on Linux, and only when `flock` works for both: on the host, in the container and on that file system. Both must also use one lock file. The task takes it beside the BAM that it reads, so its samplesheet row must name the BAM in `aligned/`. A task that reads a BAM which the same run aligned has its lock in the `work/` folder. Nextflow copies or links the finished CRAM to `<outdir>` after the task, and by then the lock is gone.

Let nothing else write in `aligned/` while `--delete-bam` runs.

`--restore` does the same in reverse: the BAM is written under a `.part` name, checked against the CRAM, and moved into place. It refuses to write over a BAM that exists, also one that comes while it works. The BAM and its index must have the SHA-256 of the files that were checked when the restore ends. A failed check removes the partial BAM and keeps the CRAM, and leaves no BAM of its own. When another file has replaced the BAM that the step put in place, the step does not delete that file. It moves it to `aligned/previous/` and says so. The restored BAM has the time of its restore, not that of the CRAM, so a result made from an older BAM never looks newer than this one. Steps 07, 27 and 36 therefore treat results made before the restore as out of date. If you know that a result was made from the same alignment, use the `touch -r` command the step prints. Otherwise run the named step again.

**A folder with the name of a file.** A folder, or a link to one, can have the name of a file that this step writes, such as `aligned/${SAMPLE}_sorted.cram`. Archive and restore then stop before they start and change nothing. The error names the folder. Move it away and run the step again. A folder can also get the name while the step works. The step then fails, and every file in that folder stays as it was. An archive keeps the BAM, and a restore removes the files that it made.

**The checksum of the original.** The archive keeps the checksum of the BAM it read, `aligned/${SAMPLE}_sorted.bam.checksum`. It belongs to the CRAM, so when a new archive fails, the older checksum comes back with the older CRAM. A restore compares the new BAM with it, whatever wrote the CRAM, and never replaces it. So a CRAM that changed after the BAM was deleted cannot pass by agreeing with itself: the restore stops, writes no BAM and keeps the CRAM. The one case where you go on by hand is a checksum file that belongs to another BAM. If you know that the CRAM is right, move that file away and restore again. When no checksum of the original is there, as for a CRAM from another place, the BAM is compared with the CRAM as it is now, and the step says so.

**The header.** Whether the CRAM stores `MD` and `NM` is read from its header. A restore stops when it cannot read the header. It used to take that for a CRAM without the tags.

**No other run may use the BAM.** Archive, `--delete-bam` and `--restore` first take the lock of `run-all.sh`, `${GENOME_DIR}/<sample>/.run-all.lock`. While a `run-all.sh` of the sample runs in that `GENOME_DIR`, they stop at once with an error that names the lock, and `run-all.sh` waits while they run. When the lock is that of a run that was cut off, they put it back when they end, also when they fail. It shows that the run stopped, and only the next `run-all.sh` clears it. The reports refuse the results of that run before, during and after the archive or restore. A step script that you start by hand takes no such lock: do not run one on the BAM while `--delete-bam` runs.

One archive or restore of a sample runs at a time. They also take `aligned/${SAMPLE}_sorted.lock`, with `flock`, before they read or write any of the sample's files. A second run on the same sample, from another terminal or a Nextflow `CRAM_ARCHIVE` task, stops at once with an error. It changes nothing. Run it again when the first has finished. Without the lock, two runs would delete or overwrite the `.part` files the other is writing and checking, and `--delete-bam` could remove a BAM the other run is still reading. The lock goes when its run ends, including on an error, Ctrl-C or `kill -9`. The empty `.lock` file stays and means nothing on its own. `flock` comes with util-linux on Linux. On macOS install it with `brew install flock`, or the step warns and runs without this second lock.

In Nextflow, `cram_archive` in `--tools` runs the same conversion and check (`CRAM_ARCHIVE`) for every BAM of the run, except the rows given as CRAM, which have one already, and publishes `<outdir>/<sample>/aligned/<sample>_sorted.cram`. It never deletes anything: delete the BAM yourself once the CRAM is there, or run this script on it. It takes the same lock, next to the BAM the samplesheet row names (`<BAM name without .bam>.lock`), and fails the task while this script holds it. This script and a `CRAM_ARCHIVE` task exclude each other on Linux, where the container shares the host kernel. On macOS with Docker Desktop, only two runs of this script exclude each other, or this script and a `run-all.sh`. When it cannot write the lock file there, it warns and reads the BAM without the lock.

## Output Files
| File | Description |
|---|---|
| `aligned/${SAMPLE}_sorted.cram` | The alignments |
| `aligned/${SAMPLE}_sorted.cram.crai` | Its index |
| `aligned/${SAMPLE}_sorted.cram.flagstat`, `aligned/${SAMPLE}_sorted.bam.flagstat` | The two `flagstat` outputs the check compared |
| `aligned/${SAMPLE}_sorted.cram.checksum`, `aligned/${SAMPLE}_sorted.bam.checksum` | Normalized content checksum reports, without the filename header. Nextflow publishes only the CRAM report. |
| `aligned/${SAMPLE}_sorted.lock` | The empty file the lock is taken on |

## Rerunning steps from a CRAM

| How you run | From a CRAM |
|---|---|
| Nextflow | Every step. Put the CRAM in the samplesheet's `cram` and `crai` columns (with the `vcf` columns, or a `sex` column to call it again) and pass the reference it was written with as `--reference`. `CRAM_TO_BAM` writes it out once as a BAM in the work directory, checked against the CRAM, and every BAM step reads that. The BAM needs the disk space of the original until the run's work directory is removed |
| The bash steps that read alignments | None directly: steps 03, 04, 04b, 08, 09, 10, 15, 16, 16b, 18, 19, 20, 21, 28 (its samtools flagstat), 29, 32 and 33, and the alternative callers 03a to 03d and 04a, read `aligned/${SAMPLE}_sorted.bam` (03e and 04c read `aligned_longread/`, which this step does not archive). Run `./scripts/34-cram-archive.sh your_name --restore` first, then the step |
| VCF-only steps | Every one: steps 06, 07, 11, 12, 13, 14, 17, 22, 23, 25, 26, 27, 30 and 31 read the VCF, which this step never touches |

## Runtime
Writing a CRAM reads the whole BAM and compresses it again. The checks read both files for flagstat and again for the checksum. On a synthetic 100,000-read BAM in the pinned image, three trials took 4.44 to 4.99 seconds with 44.1 to 45.3 MiB peak RSS. The count-only checks took 3.39 to 3.99 seconds with 36.3 to 36.5 MiB. These measurements use one thread under amd64 emulation and exclude container startup. A whole genome has not been timed here.

## Notes
- Keep the reference FASTA (and its `.fai`) with the CRAM. A FASTA decodes the CRAM only when every contig the CRAM uses has the same sequence. Keep the file you wrote it with.
- The CRAM is written with samtools' default CRAM version and compression, which every current htslib, Picard and GATK read.
- A CRAM made elsewhere (nf-core/sarek writes them) can go straight into the Nextflow samplesheet. For the bash steps, `--restore` needs it at `aligned/${SAMPLE}_sorted.cram` with its `.crai`.
