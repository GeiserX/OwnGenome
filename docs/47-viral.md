# Step 47: Viral DNA in the Unmapped Reads

## What This Does

Takes the reads that did not map to the human genome, realigns them to 24 viral genomes, and reports per virus how many unique, mappable reads it got, how much of its genome they cover and how deep, against the human depth of the same sample. Opt-in.

Its main finding is **inherited chromosomally integrated HHV-6** (iciHHV-6). In about 1% of people in most studies, and about 1% to 3% in two large UK cohorts (highest in Scotland: 2.7% of 23,637 people in Generation Scotland, 1.1% of 7,910 in an English cohort, [Wood et al. 2025](https://doi.org/10.1128/jvi.02160-24)), a whole HHV-6A or HHV-6B genome sits in a telomere of one chromosome and is inherited like any other part of the genome ([Pellett et al. 2012](https://doi.org/10.1002/rmv.715); [Liu et al. 2020](https://doi.org/10.1371/journal.pgen.1008915)). Usually one copy is inherited, so every cell carries one viral copy, so the reads cover the whole viral genome at about half the depth of a human chromosome, which has two copies. Knowing it matters because a blood PCR test for HHV-6 then reads high, which can be taken for an active infection ([Pellett et al. 2012](https://doi.org/10.1002/rmv.715)).

The other viruses are reported as found, as below the threshold, or as not found. **This is not a test for an infection.** Most adults carry herpesviruses that stay in their cells for life, and laboratory reagents carry viral DNA of their own: in 8,240 blood genomes, [Moustafa et al. 2017](https://doi.org/10.1371/journal.ppat.1006292) found sequences of 19 human viruses in 42% of the people, and judged most of the other 75 viruses they saw to be contamination of reagents and the environment.

## Why

The reads a human alignment leaves unmapped are already in the BAM and nothing else in the pipeline reads them. Moustafa et al. 2017 and Liu et al. 2020 both took exactly these reads from whole-genome sequencing of blood to find viral DNA and integrated HHV-6.

## Tool

- samtools to take the reads out of the BAM and to measure the depths
- minimap2 (`-ax sr --frag=no`) to realign them to the viral genomes
- `og viral report` (OwnGenome's Rust binary, [og](rust.md)) for the calls

## Docker Image

- `SAMTOOLS_IMAGE`, `MINIMAP2_IMAGE` and `OG_IMAGE` in the bash step; `MINIMAP2_SAMTOOLS_IMAGE` (the same minimap2 and samtools releases in one image) and `OG_IMAGE` in the Nextflow processes

Pinned in `versions.env`; [Image versions](versions.md) lists the current tags. The step adds no image.

## Reference data

`./scripts/setup.sh --viral-data <genome_dir>` downloads the 24 NCBI RefSeq records of `VIRAL_REF_ACCESSIONS` (versions.env) as one FASTA from NCBI's E-utilities and checks it against `VIRAL_REF_SHA256`; it is about 1.6 MB, stored as `reference/viral-<VIRAL_REF_VERSION>/viral_genomes.fa`. An accession with its version number names one fixed sequence. The download was checked on 2026-10-25: two fetches gave the same file, with 24 sequences.

| Group | Genomes (RefSeq) |
|---|---|
| HHV-6 | HHV-6A (NC_001664.4), HHV-6B (NC_000898.1) |
| Other herpesviruses | EBV (NC_007605.1), CMV (NC_006273.2), HSV-1 (NC_001806.2), HSV-2 (NC_001798.2), VZV (NC_001348.1), HHV-7 (NC_001716.2), HHV-8 (NC_009333.1) |
| Papillomaviruses | HPV-16 (NC_001526.4), HPV-18 (NC_001357.1), HPV-6b (NC_001355.1), HPV-11 (NC_001525.1) |
| Hepatitis and retroviruses | HBV (NC_003977.2), HCV (NC_004102.1), HIV-1 (NC_001802.1), HTLV-1 (NC_001436.1) |
| Polyomaviruses | BK (NC_001538.1), JC (NC_001699.1), Merkel cell (NC_010277.2) |
| Others | adenovirus 5 (AC_000008.1), Torque teno virus 1 (NC_002076.2), parvovirus B19 (NC_000883.2) |
| Lab control | phiX174 (NC_001422.1), which Illumina adds to sequencing runs |

HCV is an RNA virus with no DNA stage; its row stays because Moustafa et al. 2017 found HCV-matching DNA reads in one person (18 reads, all within about 2 kb of the genome) and proposed an integration, without a read across a human-virus junction. An HCV call here is HCV-matching sequence in your reads, most likely from contamination; it shows neither an integration nor an infection, which needs an HCV RNA test.

## Input

- `${SAMPLE}/aligned/${SAMPLE}_sorted.bam` with its `.bai` (`ALIGN_DIR` as for the other BAM steps). A VCF alone has no reads, so a sample without a BAM is left out.
- the viral FASTA above (`VIRAL_REF` overrides its path, inside `GENOME_DIR`). HHV-6 is known by its two accessions, NC_001664 (HHV-6A) and NC_000898 (HHV-6B). With a FASTA that lacks one of them, the HHV-6 line names only the species it holds (`no integrated HHV-6 (HHV-6B only: HHV-6A is not in the viral panel)`); with neither, it reads `not assessed (HHV-6 is not in the viral panel)`, and it adds `the BAM has no unplaced unmapped reads` when that holds too.

## Command

```bash
./scripts/47-viral.sh your_name
```

With `run-all.sh`: `TOOLS=...,viral`; a run lists step 47 only when `TOOLS` names it. In the Nextflow pipeline: `viral` in `--tools` with `--viral_ref reference/viral-1/viral_genomes.fa` (processes `VIRAL_READS` and `VIRAL_REPORT`).

## How it works

1. The reads with the unmapped flag (`samtools view -f 4`), which includes a read unmapped beside a mapped mate, and the reads mapped to chrEBV, the EBV genome the GRCh38 analysis set carries. `samtools fastq` leaves out secondary and supplementary records, so each read is realigned once. Neither set takes a read the sequencer marked QC-failed (flag 0x200): FASTQ keeps no flag, so the realignment would count it as an ordinary read.
2. minimap2 aligns them to the viral genomes as single reads (`--frag=no`, so two mates that sit next to each other in the FASTQ are not paired), with no secondary alignments.
3. `samtools coverage` gives each viral genome's length and its aligned records, `samtools depth -aa` the depth at every base, zero included, and `samtools view -F 4` the alignments themselves.
4. `samtools coverage` over the sample's BAM gives the human depth: chr1 to chr22, over the bases with at least one read. Both coverages count duplicates and leave out unmapped, secondary and QC-failed reads, so the two depths are measured the same way.
5. `samtools idxstats` of the sample's BAM gives its unplaced unmapped reads, the pairs where neither read mapped. A whole-genome BAM always has many. None means the BAM was cut to regions or filtered (`samtools view -F 4`), so the step had little to look in: only reads on chrEBV and unmapped reads kept beside a mapped mate.

`og viral report` counts a read as evidence for a virus only when all of these hold:

- it is the read's primary alignment, not a supplementary, secondary or QC-failed one;
- its mapping quality is 20 or more, so it does not sit equally well on two genomes, such as the segments HHV-6A and HHV-6B share, or on a repeat;
- it is not low complexity: its DUST score is 7 or less. The score is PRINSEQ's ([Schmieder and Edwards 2011](https://doi.org/10.1093/bioinformatics/btr026)): the DUST score of [Morgulis et al. 2006](https://doi.org/10.1089/cmb.2006.13.1028) over 64-base windows every 32 bases, scaled from 0 to 100. A random sequence scores about 1.5, a dinucleotide repeat about 49 and a run of one base 100; 7 is the cut-off PRINSEQ's authors suggest. Poly-A tails, telomere repeats (TTAGGG) and other simple repeats do not count;
- it is not a duplicate: no counted read on the same genome and strand starts at the same unclipped 5' position. This check looks at each read on its own, so PCR copies of one read count once. The two reads of a pair are aligned as single reads (step 2), lie on opposite strands and start at different places, so both reads of one DNA fragment can count: 10 counted reads can be as few as 5 fragments.

A supplementary record of counted quality adds to the breadth, not to the reads, so a read across the joining point of a circular genome counts once and still covers both ends. The integration call does not use this selection: it reads the depth of every primary alignment, as the human depth does.

Per genome, `og viral report` writes:

| Column | Meaning |
|---|---|
| `reads` | counted reads, as above; every aligned record is in `_viral_coverage.tsv` |
| `breadth` | the fraction of the genome covered by a counted read |
| `mean_depth`, `mode_depth` | the mean depth, and the most common depth over the genome's bases, from every primary alignment |
| `relative_depth` | `mode_depth` / human depth |
| `copies_per_cell` | copies per diploid genome, a depth ratio: for an integration and for HHV-6 above the inherited level, 2 x `mode_depth` / human depth (for an integration a cell holds two copies of each autosome, so this is per cell; DNA above the inherited level can be shed virus or contamination, so there it stays a depth ratio); for viral DNA found, 2 x `mean_depth` / human depth, which does not show the DNA is inside cells; `.` for phiX, a spike-in the lab adds, and for the other calls, where the depth is a pile on a few bases |
| `call` | see below; the column is named `call_v2` when a row reads "HHV-6 DNA above the inherited level" |

The calls:

- **not assessed**: a genome with no call above the threshold, when the BAM has no unplaced unmapped read. Nothing could be found, so nothing is ruled out. A genome whose kept reads still make a call keeps it, with a note that the counts are a floor.
- **inherited integrated HHV-6 likely**: HHV-6A or HHV-6B with `relative_depth` from 0.30 to 1.30. This is the rule of [Liu et al. 2020](https://doi.org/10.1371/journal.pgen.1008915): the mode of the per-base depth over the viral genome against the genome's sequencing depth, here the mean depth over chr1 to chr22, with integration at 0.30 or more. One integrated copy gives about 0.5; viraemia gives 10 to 1000 times less, by the studies they cite. The mode is used, not the mean, so a pile of reads on a short repeat (HHV-6's ends carry the same TTAGGG repeat as human telomeres) cannot lift a genome that has no reads elsewhere. When both species pass, both are called: one integrated genome does not bring the other species near this depth, as the reads they share are a small part of each genome. A laboratory test tells them apart.
- **HHV-6 DNA above the inherited level**: HHV-6A or HHV-6B with `relative_depth` above 1.30 (a depth ratio above about 2.6 copies per diploid genome). Inheritance gives a fixed dose: one integrated copy per cell is about 0.5, two about 1.0. Inheritance alone does not give more, so this is not called inherited. It can be active or reactivated HHV-6, virus shed into a saliva or cheek-swab sample, or contamination, with or without an inherited copy (Pellett et al. 2012, [doi:10.1002/rmv.715](https://doi.org/10.1002/rmv.715)). The 1.30 is this pipeline's choice: above two copies (1.0), with room for the noise of a depth ratio. Whether HHV-6 is inherited is not assessed; a clinical test, HHV-6 DNA in hair follicles or nails, tells. The summary's HHV-6 line reads "HHV-6B DNA above the inherited level (inheritance not assessed)", and both reports and the live page give the row's note.
- **lab control (phiX)**: any counted phiX read. It was added in the lab and says nothing about the sample.
- **viral DNA found**: at least 10 counted reads, over at least 10% of the genome.
- **a few reads**: at least 10 counted reads, over less than 10% of the genome.
- **below threshold**: 1 to 9 counted reads. The note gives the count. Too few to tell the virus from contamination at this depth.
- **not found**: no counted read. When the genome has aligned records that did not count, the note says how many.

For HBV, HIV-1 and HTLV-1, a row with viral DNA found or a few reads gets a note that asks for a clinical test, and both reports show it beside the table. An infection with any of the three can pass to others through blood, sex or birth, also when it causes no symptoms: most people with HTLV-1 never have any. An HBV or HIV-1 infection can be treated, and a known HTLV-1 infection changes how blood, milk and organs are given. Herpesvirus DNA is different: most adults carry those viruses for life. Their DNA can also come from contamination in the lab: [Moustafa et al. 2017](https://doi.org/10.1371/journal.ppat.1006292) traced viral reads to other samples of the same run and to lab vectors. So the note says the DNA is not a diagnosis either way and names the test: HBsAg, anti-HBs and total anti-HBc for HBV, an HIV antigen/antibody test for HIV-1, and an HTLV-1/2 antibody test for HTLV-1.

The 10 reads and 10% are this pipeline's choices, not published values. They count reads, not DNA fragments: on paired-end data, 10 counted reads can be 5 fragments read from both ends. The breadth counts each covered base once, so the two reads of a short fragment that overlap add no breadth twice. The 10% is a share of each genome's own length, so the reads it takes grow with the genome. With 150-base reads that do not overlap, 10 reads cover 10% of a genome up to 15 kb: HPV, HBV, HIV-1, the polyomaviruses, parvovirus B19 and TTV need only the 10 reads. Adenovirus 5 (36 kb) needs about 24, and the herpesviruses (125 to 236 kb) about 84 (VZV) to 158 (CMV). On a herpesvirus, "a few reads" can therefore stand for over a hundred reads; its `reads` and `breadth` columns say how many.

The summary keeps the HHV-6 result right when a table and a report come from different releases. A release that does not know "HHV-6 DNA above the inherited level" would read it as no integrated HHV-6. So a table that holds that call names its call column `call_v2`, and such a release marks the section unreadable instead. The current release reads both names. It refuses an HHV-6 call that it does not know, and a table of an older release that calls a `relative_depth` above 1.30 inherited: run step 47 again to replace that table.

The step prints one line per sample: each genome with a call other than not found, with its count when it is below the threshold, or "no reads above the threshold at this depth".

## Output

| File | Contents |
|---|---|
| `viral/${SAMPLE}_viral.tsv` | one row per viral genome: `virus`, `accession`, `length`, `reads`, `breadth`, `mean_depth`, `mode_depth`, `human_depth`, `relative_depth`, `copies_per_cell`, `call` (or `call_v2`, above), `note` |
| `viral/${SAMPLE}_viral_reads.bam` (`.bai`) | the realigned reads, on the viral genomes; open it in IGV with the viral FASTA |
| `viral/${SAMPLE}_viral_coverage.tsv` | `samtools coverage` of that BAM |
| `viral/${SAMPLE}_human_coverage.tsv` | `samtools coverage` of the sample's BAM |

Both reports show the HHV-6 call and every genome with counted reads in their "Viral DNA in the unmapped reads" section. An HHV-6 genome called inherited or above the inherited level is listed also when none of its reads counted, because those calls read the depth of every primary alignment.

## Runtime

Not measured on a whole genome. samtools reads the BAM twice from end to end, once for the unmapped reads and once for the human depth; minimap2 then aligns only the unmapped reads, to 24 small genomes.

## Notes

- Not a diagnosis. A virus found means its DNA was in the sequenced sample, which can come from latent virus in blood cells, a past or current infection, or a reagent.
- Sample type. The studies cited here used blood. From saliva or a cheek swab, herpesvirus DNA can also come from virus shed in the mouth, which is common in healthy adults: HHV-7 was grown from the saliva of most healthy adults tested ([Wyatt and Frenkel 1992](https://doi.org/10.1128/JVI.66.5.3206-3209.1992)), and carriers of EBV shed it in saliva ([Hadinoto et al. 2009](https://doi.org/10.1371/journal.ppat.1000496)). Blood figures, such as the 42% above, do not apply to such a sample, and copies per cell is then relative to a mix of cheek and blood cells.
- What integrated HHV-6 means for health is not settled. [Pellett et al. 2012](https://doi.org/10.1002/rmv.715) list what is known: it can make blood tests read as an active infection, transplant recipients with it may be at higher risk, and its role in disease needs more research. With the usual single inherited copy, each child of a carrier has about a one-in-two chance of inheriting it, as for any variant on one chromosome. Some people carry two inherited copies ([Wood et al. 2025](https://doi.org/10.1128/jvi.02160-24)); their depth is about that of a human chromosome, and the chance for a child is then higher.
- A finding is confirmed by a test in a clinical laboratory; Liu et al. 2020 used droplet digital PCR.
- [Liu et al. 2020](https://doi.org/10.1371/journal.pgen.1008915) also describe people who carry only one direct repeat (DR) of HHV-6B, a "solo-DR": reads on the genome's ends only. Such a pattern gives a low mode depth here and is not called integrated; look at the BAM when HHV-6 has reads but no call.
- A negative is narrower than "no virus". "Not found" and "below threshold" mean no counted read, or too few, at this sequencing depth, among the 24 genomes, at the strains of their RefSeq records. A strain far from its record can be missed.
- Only the reads the human alignment left unmapped are realigned, and the reads on chrEBV. Viral sequence that maps to the human genome stays there: the human end of an integration junction, and HHV-6's TTAGGG ends, which map to the telomeres.
- A BAM cut to a few regions, or filtered to its mapped reads, has no unplaced unmapped read, and the step says "not assessed" for every genome without a call from the reads it kept.
- On the e2e fixture the case plants synthetic reads drawn from the HHV-6B genome at half the human depth as unmapped reads, and the call is integration; at a tenth of the human depth over the same genome it is not. It plants CMV at a low level and phiX too, and three decoys that must not count: three HBV molecules read four times each, which give 3 counted reads and "below threshold"; simple repeats (poly-A, TTAGGG and AT); and the HHV-6A reads an HHV-6B genome brings with it, which read "not found". A copy of the BAM without its unmapped reads reads "not assessed". Nothing in the case is a finding about the fixture's own sample.
