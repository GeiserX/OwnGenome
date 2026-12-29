# Step 4d: PanGenie Structural Variant Genotyping (opt-in)

## What This Does
Looks for the structural variants of the human pangenome in your reads. PanGenie counts the k-mers of the reads and compares them with the haplotypes of 44 people whose genomes were assembled from long reads (HPRC, the Human Pangenome Reference Consortium), then says which of those variants you carry.

## Why
A short read is rarely long enough to show an insertion, so Manta and Delly miss most of them. PanGenie does not have to assemble the insertion: its sequence is already in the panel.

## What it cannot do
- It only finds variants that one of the 44 panel genomes carries. Private variants and most rare variants, often the kind that matter in a clinic, are not in the panel, though a rare variant carried by one of the panel participants can be genotyped: keep Manta's calls.
- chrY and chrM are not in the HPRC v1.0 panel: the panel's own Tabix indices in [Zenodo record 6797328](https://zenodo.org/records/6797328) hold records on 23 contigs only (chr1–22 and chrX). Before genotyping, the script runs `samtools quickcheck` on the BAM, checks that all 23 contigs exist in `${REF}.fai` and the BAM header, builds its own BAM index inside its temporary workspace (so it never needs or trusts an index beside the BAM, adding a few minutes and roughly 10 MB of temporary disk space for a 30X genome), and checks through that private index that each contig has at least one mapped read passing the extraction filter (`-F 0xD04`, excluding unmapped, secondary, duplicate, and supplementary reads; a chromosome with very few reads still passes). After each chromosome, it checks that `genotypes.vcf` contains only records on that chromosome and at least one fully called genotype (every allele called, so `./1` does not count) before filtering to carried SVs, so a `0/0`-only chromosome passes while an empty, wrong-chromosome, or uncalled one stops without publishing. PanGenie assumes two copies of every chromosome, so chrX genotypes of a male are not reliable as genotypes.
- No other step reads its result yet: it is not in the consensus (step 22), not annotated by step 5 and not in the report.

## Tool
- **PanGenie** (Ebler et al., Nature Genetics 2022), panel of the HPRC v1.0 Minigraph-Cactus graph (Liao et al., Nature 2023)

## Docker Image
- `PANGENIE_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## The panel
Two files from [Zenodo record 6797328](https://zenodo.org/records/6797328) (CC BY 4.0), about 2.9 GB together. `setup.sh` does not download them.

```bash
export GENOME_DIR=/path/to/your/data
source versions.env   # from the repository root
mkdir -p "${GENOME_DIR}/reference/pangenie" && \
  wget -P "${GENOME_DIR}/reference/pangenie" \
    "${PANGENIE_PANEL_URL}/cactus_filtered_ids.vcf.gz" \
    "${PANGENIE_PANEL_URL}/cactus_filtered_ids_biallelic.vcf.gz"
```

`scripts/04d-pangenie.sh` checks both files against `PANGENIE_PANEL_MD5` and `PANGENIE_PANEL_BIALLELIC_MD5` before starting any container (using `md5sum`, `md5 -q` on macOS, or `openssl md5`).

## Command
```bash
export GENOME_DIR=/path/to/your/data
./scripts/04d-pangenie.sh your_sample
```

The script runs one chromosome at a time, with the reads aligned to that chromosome plus the unmapped reads. PanGenie's authors index the whole genome at once, which needs far more memory; the figures below were measured the way the script works. A failed run starts from the first chromosome on rerun (`PANGENIE_KEEP_WORK=true` keeps a failed workspace for inspecting logs only).

PanGenie writes one record per bubble of the pangenome graph, and one ALT of it can hold several variants. `og sv pangenie-biallelic` writes one record per variant, as `convert-to-biallelic.py` of PanGenie's authors does (same records on HG002 chr22 and chrX; the order of two variants at one position is fixed here). The script then keeps the variants of 50 bp or more that the sample carries.

## Output
`sv_pangenie/<sample>_sv.vcf.gz` and its index: sequence-resolved deletions and insertions with `GT` and `GQ`. Low `GQ` does not mean a wrong call here: filtering on it removed far more true variants than false ones.

## Accuracy
HG002 (NA24385, not one of the panel genomes), 30X short reads, against GIAB's assembly-based SV benchmark (T2TQ100 v1.1 for GRCh38) with `truvari bench` and `truvari refine`, variants of 50 bp or more:

| Calls | Precision | Recall | F1 |
|---|---|---|---|
| Manta | 0.885 | 0.223 | 0.356 |
| PanGenie (this step) | 0.809 | 0.750 | 0.779 |
| PanGenie plus the Manta calls it lacks | 0.798 | 0.764 | 0.780 |

The last row is not an output of the pipeline; it shows what Manta adds. The filters and settings were chosen on chr20. Without chr20 (`truvari bench` only, no refine) PanGenie has precision 0.744, recall 0.693 and F1 0.718, the same as with it, and Manta 0.873, 0.218 and 0.349. chrY is not in the panel and its variants count as missed.

## Resource Requirements
- Memory: about 7 GB per chromosome; the container limit is `PANGENIE_MEM` (default 16 GiB)
- Disk: the panel (2.9 GB) and about 15 GB of temporary files in the sample folder
- Runtime: 10 to 70 minutes per chromosome, about 10 hours for a genome on 8 threads (genotyping runs on one thread per chromosome)
