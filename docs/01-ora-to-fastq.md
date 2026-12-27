# Step 1: ORA to FASTQ Conversion

## What This Does
Converts Illumina's proprietary ORA-compressed sequencing files into standard FASTQ format. ORA is Illumina's lossless compression format (~5x smaller than gzipped FASTQ).

## Why
Raw sequencing data from Illumina DRAGEN comes in ORA format. All downstream tools expect FASTQ.

## Tool
- **orad** (Illumina ORA decompression tool)
- Not available as Docker image — must be installed natively

## Prerequisites

Illumina's DRAGEN ORA Decompression Software requires acceptance of its end-user licence. Read the [Illumina agreement](https://support.illumina.com/content/dam/illumina-support/documents/downloads/software/dragen-decompression/1000000139522_02_Ora_Decompression_SW_EULA.pdf) before downloading, installing, or using `orad`.

- `orad` binary (download from Illumina). The script is checked against orad 2.7.0, from https://webdata.illumina.com/downloads/software/dragen-decompression/orad.2.7.0.linux.tar.gz
- The ORA reference directory: the `oradata/` folder that comes with `orad` (in the 2.7.0 download, `orad.2.7.0.linux/oradata`). It holds the default human reference, which decompresses human ORA files. The reference is per species, not per sequencing run, so your lab or provider does not need to send one. For other species, download the reference that compressed the files from Illumina's ORA support site and extract it into `oradata/`: https://help.ora.illumina.com/product-guides/dragen-ora-decompression/references-installation
- Sufficient disk space: ORA→FASTQ.gz expands ~5x (e.g., a 30X genome is 15-20 GB of ORA and 60-90 GB of FASTQ.gz)

## Command

The script takes three arguments and decompresses one ORA file per call. Set `ORAD` if `orad` is not at `/opt/orad/bin/orad`. It runs `orad --ora-reference <ora_reference_dir> --path <temporary folder> <ora_file>`; CI runs `orad --help` from the 2.7.0 release and fails if an option the script passes is not listed.

```bash
export GENOME_DIR=/path/to/your/data
export SAMPLE=your_name

# Arguments: <sample> <ora_reference_dir> <ora_file>; run once for R1 and once for R2
# /path/to/oradata is the oradata/ folder that came with orad (for example orad.2.7.0.linux/oradata)
./scripts/01-ora-to-fastq.sh $SAMPLE /path/to/oradata /path/to/${SAMPLE}_S1_L001_R1_001.fastq.ora
./scripts/01-ora-to-fastq.sh $SAMPLE /path/to/oradata /path/to/${SAMPLE}_S1_L001_R2_001.fastq.ora
```

Before orad starts, the step checks that it may write the output name. It never replaces a FASTQ that it did not write itself, so it stops there, not after hours of work.

orad writes into a temporary folder inside the output folder. The step then reads each `.fastq.gz` to its end. It fails when orad exits 0 but one of these is true:

- orad wrote no `.fastq.gz`.
- The gzip data of a file is cut short or damaged.
- A record is not whole: a header, at least one base, a `+` line and as many qualities as bases.
- One call wrote R1 and R2, and they have different numbers of reads.

Then nothing reaches the output folder. A file left there by an earlier call, such as R1 when you decompress R2, does not count. When orad fails, its partial file is removed too. The temporary folder of a call that was killed goes at the next call.

One call that writes R1 and R2 puts both in the output folder, or none. When a file cannot be moved, the files that were there before go back. When the call is killed at that moment, R1 is missing until the next call, which puts the older files back first. So a new R1 never stands beside an older R2. The same holds after a power cut: the new files are written to the disk itself before an older one moves or is deleted. Two calls can also run at the same moment. Just before a call moves its own files, it looks again for what a killed call left. It puts older files back only when every file of that pair is still the one the killed call moved. When one of them is not, it stops, moves nothing and names the folder. Something of yours can also take the name of an older file after the step has looked at it: a folder, a link or another FASTQ. The call then fails and leaves it there. Reading a whole-genome FASTQ to its end adds some minutes.

Two separate calls for R1 and R2 are compared by the name of the first read only: the step warns when the other mate in the folder starts with another read, as after you convert a new R1 and not yet its R2. Steps 1b and 2 compare the read counts of the two files.

The output lands in `${GENOME_DIR}/${SAMPLE}/fastq/` and keeps the ORA file's name (`..._R1_001.fastq.gz`). Step 1b and step 2 read `${SAMPLE}_R1.fastq.gz` and `${SAMPLE}_R2.fastq.gz`, so rename the two files. If the sample was split across several lanes, skip this rename and use the join below:

```bash
cd ${GENOME_DIR}/${SAMPLE}/fastq
mv ${SAMPLE}_S1_L001_R1_001.fastq.gz ${SAMPLE}_R1.fastq.gz
mv ${SAMPLE}_S1_L001_R2_001.fastq.gz ${SAMPLE}_R2.fastq.gz
```

If the sample was split across several lanes (`L001`, `L002`, ...), decompress every file, then join each read direction in lane order. Do not rename a lane first: the join would write over it. Concatenated gzip files are valid gzip:

```bash
cd ${GENOME_DIR}/${SAMPLE}/fastq
# A link with one of these names goes first: cat would write into the file it points to
for f in ${SAMPLE}_R1.fastq.gz ${SAMPLE}_R2.fastq.gz; do if [ -L $f ]; then rm $f; fi; done
cat ${SAMPLE}_S1_L00*_R1_001.fastq.gz > ${SAMPLE}_R1.fastq.gz
cat ${SAMPLE}_S1_L00*_R2_001.fastq.gz > ${SAMPLE}_R2.fastq.gz
```

## Notes
- The ORA reference is Illumina's species reference, not a file of your run. Human data uses the one in `orad`'s `oradata/` folder (see Prerequisites)
- If you receive FASTQ.gz directly (e.g., from a resequencing service), skip this step
