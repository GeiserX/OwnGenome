# Step 15: SV Quality Annotation with duphold

## What This Does
Adds depth-based quality scores to structural variant VCFs, enabling simple filtering of false positive SVs. duphold annotates each SV call with three scores derived from read-depth evidence around the breakpoints.

## Why
Manta (step 4) calls structural variants from paired-end and split-read evidence, but many calls are false positives. duphold adds depth-of-coverage annotations that allow filtering on read depth. In duphold's own evaluation, against the GIAB HG002 Tier 1 v0.6 deletions over 300 bp, dropping deletions with DHFFC of 0.7 or more removed 62.8% of the false positives and kept 99.1% of the true deletions (1,483); from 1 kb up, 84.2% and 98.5%. So the filter trades some sensitivity for specificity: it can drop a true deletion. Those figures come from one genome and another caller's calls; deletions of 300 bp or less were not evaluated, and the filter's effect on this pipeline's Manta calls has not been measured.

## Tool
- **duphold** (Brent Pedersen)

## Docker Image
- `DUPHOLD_IMAGE`

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Annotations Added
duphold writes these as **FORMAT** fields (one value per sample), not INFO fields.

| Tag | Meaning | Interpretation |
|---|---|---|
| DHFC | Fold-change of depth inside the SV vs the median of the chromosome it is on, the SV's own bases included | General quality indicator; with DHBFC, checks large Manta deletions in [step 05](05-annotsv.md) |
| DHBFC | Fold-change of depth inside the SV vs positions of the same chromosome with similar GC content (duphold's README says the genome; its code works per chromosome, the SV's own bases included) | > 1.3 for duplications supports a real duplication (depth rises) |
| DHFFC | Fold-change of depth inside the SV vs its flanking regions | < 0.7 for deletions supports a real deletion (depth drops as expected) |

## Command
```bash
source versions.env   # from the repository root
REF_FASTA=reference/GRCh38_no_alt_analysis_set.fasta   # see 00-reference-setup.md#the-reference-path-on-every-page
docker run --rm \
  --cpus 4 --memory 4g \
  -v ${GENOME_DIR}:/genome \
  "${DUPHOLD_IMAGE}" \
  duphold \
  -v /genome/${SAMPLE}/manta/results/variants/diploidSV.vcf.gz \
  -b /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam \
  -f "/genome/${REF_FASTA}" \
  -o /genome/${SAMPLE}/duphold/${SAMPLE}_sv_duphold.vcf
```

This writes the annotated VCF only. For the filtered VCF, which step 5 reads, run the script. It does both parts and builds the index:

```bash
./scripts/15-duphold.sh ${SAMPLE}          # add male or female when you know it
```

Without the filtered VCF, step 5 annotates Manta's unfiltered calls.

## The Depth Filter
Both entry points keep deletions and duplications up to and including 300 bp and add the INFO flag `DH_SMALL`. The filter uses the absolute value of `SVLEN`, or `END - POS` when the length is missing or zero. The ratios remain in FORMAT. At this size the pipeline uses neither ratio to confirm or reject a call. The published deletion benchmark does not establish a duplication threshold at this size either.

The Bash script and Nextflow use the same filter. [Step 5](05-annotsv.md) reads the filtered VCF. For longer calls with a depth value, the filter reads the first sample. It removes deletions with DHFFC of 0.7 or more and duplications with DHBFC of 1.3 or less. It keeps other types and calls without a reading.

For a man, declare the sex with `./scripts/15-duphold.sh <sample> male` or in `run-all.sh`. A duplication over 300 bp with at least half its bases in the pseudoautosomal regions (PARs, `assets/par_grch38.bed`) needs DHBFC above 2.6. A man has two copies of the PARs and one of the rest of chrX. Duphold compares the median depth with sites of similar GC content on the same chromosome. It uses the whole chromosome if there are too few sites. Normal depth in a PAR therefore reads about 2 and a real gain about 3.

When less than half the call lies in the PARs, the median comes from outside and the threshold stays at 1.3. Without a declared sex, the filter uses 1.3 everywhere for longer calls. [Step 5](05-annotsv.md) writes `not checked` for the PAR case.

The script prints how many records it kept. How many SVs the filter removes from a real genome has not been measured here.

## Runtime
3 to 4 minutes per genome, peak memory about 1 GB, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)).

## Notes
- Run this AFTER Manta (step 4) and before AnnotSV (step 5), which annotates the filtered file when it is there and Manta's calls otherwise.
- Requires the original BAM and reference FASTA — it re-calculates depth around each SV.
- Outputs: `duphold/${SAMPLE}_sv_duphold.vcf` (uncompressed), the same VCF with three new FORMAT fields, and `duphold/${SAMPLE}_sv_filtered.vcf.gz` with its `.tbi`, after the depth filter above.
