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

## The Depth Filter
The script then writes `duphold/${SAMPLE}_sv_filtered.vcf.gz` with its index: the same calls without the deletions and duplications the depth does not support. It is the filter of the Nextflow `DUPHOLD_FILTER`, and step 5 (AnnotSV) annotates this file. The tags are FORMAT fields, so the expression uses `FMT/<tag>[0]` (the first sample):

```bash
# Drop deletions with DHFFC >= 0.7 and duplications with DHBFC <= 1.3;
# other SV types, and records without a value, stay.
docker run --rm -v ${GENOME_DIR}:/genome "${BCFTOOLS_IMAGE}" \
  bcftools view \
  -e '(INFO/SVTYPE="DEL" && FMT/DHFFC[0] >= 0.7) || (INFO/SVTYPE="DUP" && FMT/DHBFC[0] <= 1.3)' \
  -Oz -o /genome/${SAMPLE}/duphold/${SAMPLE}_sv_filtered.vcf.gz \
  /genome/${SAMPLE}/duphold/${SAMPLE}_sv_duphold.vcf
docker run --rm -v ${GENOME_DIR}:/genome "${BCFTOOLS_IMAGE}" \
  bcftools index -t /genome/${SAMPLE}/duphold/${SAMPLE}_sv_filtered.vcf.gz
```

In a man (declared with `./scripts/15-duphold.sh <sample> male`, or to `run-all.sh`), a duplication with at least half of its bases in the pseudoautosomal regions (PARs, `assets/par_grch38.bed`) needs DHBFC above 2.6, not 1.3, because duphold divides the call's median depth by that of the positions of the same chromosome with a similar GC content (of the whole chromosome when there are too few of them), and a man has two copies of the PARs and one of the rest of chrX, so normal depth reads about 2 there and a real gain about 3. With less than half of the call in the PARs the median comes from the part outside, so 1.3 holds. With no sex given, 1.3 holds everywhere here, and [step 5](05-annotsv.md) writes `not checked` for such a call.

The script prints how many records it kept. How many SVs the filter removes from a real genome has not been measured here.

## Runtime
3 to 4 minutes per genome, peak memory about 1 GB, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)).

## Notes
- Run this AFTER Manta (step 4) and before AnnotSV (step 5), which annotates the filtered file when it is there and Manta's calls otherwise.
- Requires the original BAM and reference FASTA — it re-calculates depth around each SV.
- Outputs: `duphold/${SAMPLE}_sv_duphold.vcf` (uncompressed), the same VCF with three new FORMAT fields, and `duphold/${SAMPLE}_sv_filtered.vcf.gz` with its `.tbi`, after the depth filter above.
