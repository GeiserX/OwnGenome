# Step 31: Variant Prioritization (slivar)

Prioritizes clinically interesting variants using tiered filters and detects compound heterozygote candidates. Optionally annotates results with gnomAD gene constraint metrics.

## Why

A typical VEP-annotated VCF contains thousands of MODERATE/HIGH impact variants. Most are common population variants or benign polymorphisms. This step filters down to the variants most likely to be clinically relevant using a three-tier approach, then flags potential compound heterozygotes that could cause autosomal recessive disease.

slivar (by Brent Pedersen, author of vcfanno, mosdepth, duphold) is a streaming VCF filter that replaces the unmaintained GEMINI database approach. It uses JS expressions for flexible filtering without loading variants into a database.

## Prerequisites

- VEP-annotated VCF from step 13, or vcfanno-enriched VCF from step 30 (recommended). The step 30 output is used only when it holds the same calls, filters, sample fields and VEP annotation as the VEP output. Otherwise it is ignored with a notice. File times do not count. When no VEP output is there, it is used with a notice that it was not checked.
- Optional: gnomAD v4.1 gene constraint TSV at `${GENOME_DIR}/annotations/gnomad_v4.1_constraint.tsv`
- Optional: the sample's BAM, `aligned/${SAMPLE}_sorted.bam` with its `.bai` (`ALIGN_DIR` picks another folder), to phase the compound-het pairs and the SNVs that share a codon. Without it every pair is `unknown`.

## Docker Images

- `SLIVAR_IMAGE` (compound het detection)
- `BCFTOOLS_IMAGE` (variant filtering via split-vep)
- `PYPGX_IMAGE` (where `og comphet phase` reads the BAM for the phase of each compound-het pair, as in step 06's read check, and `og comphet codons` for the SNVs that share a codon)

Pinned in `versions.env`; [Image versions](versions.md) lists the current tag.

## Usage

```bash
export GENOME_DIR=/path/to/your/data
./scripts/31-slivar.sh your_sample
```

## Filter Tiers

"Rare" is the rule step 23 uses (`og vcf csq-rank`): VEP's `MAX_AF` (highest frequency in any 1000 Genomes or gnomAD exome/genome population) below 1%; without `MAX_AF`, the values of `gnomADe_AF` and `gnomADg_AF` below 1%. Exome frequency alone would call a variant that is common in genomes but absent from exomes rare. A variant with no frequency value at all is not counted as rare: VEP reported no usable frequency for it. A blank can come from a rare or private allele, from missing population data, or from a calling or representation issue, such as a common indel written differently from gnomAD. The blank alone shows neither that gnomAD lacks the allele nor that it meets ACMG PM2; check it in gnomAD by position. HIGH and MODERATE variants of unknown frequency go into their own tier, `freq_unknown`. With none of these fields the tiers are not filtered by frequency and the step prints a notice.

Tier 1 takes the impact on the MANE Select transcript, else the canonical one, as step 23 does (`PGP_IMPACT` of `og vcf csq-rank`). VEP gives HIGH by the consequence alone, whatever the transcript, so a HIGH consequence only on a non-coding, retained-intron or nonsense-mediated-decay transcript does not count. The other tiers take the impact of the most severe consequence over every transcript (`bcftools +split-vep -s worst`); the TSVs show that worst consequence beside the MANE Select one.

### Tier 1: rare_high
- PASS variants with HIGH VEP impact (VEP's whole HIGH class: stop-gain, frameshift, splice donor/acceptor, and also start-lost, stop-lost, transcript ablation and transcript amplification) on the MANE Select transcript, else the canonical one
- Rare

### Tier 2: rare_moderate_deleterious
- PASS variants with MODERATE VEP impact (missense, in-frame indel), as the worst consequence or on the MANE Select (else canonical) transcript
- Rare
- At least one deleterious predictor hit (if vcfanno annotations available):
  - CADD PHRED >= 20 (SNV and/or indel tags, whichever are present)
  - REVEL >= 0.5 (deliberately below ClinGen's PP3_Supporting threshold of 0.644, so this tier casts a wider net; a hit here is not PP3 evidence)
  - AlphaMissense "likely_pathogenic"
  - SpliceAI delta score >= 0.2 in any of the four delta fields for a gene on one of the record's alternate alleles
- Without vcfanno: all rare MODERATE variants included (same as step 23)
- Only annotation tags that exist in the VCF header are referenced — partial installs (e.g., CADD SNVs only) work correctly

### Tier 3: clinvar_pathogenic
- PASS variants with ClinVar pathogenic or likely_pathogenic, from the first source present, as in step 23: step 6's hits (the current ClinVar file, matched by allele), else `ClinVar_CLNSIG` (step 13's `--custom` ClinVar file), else VEP's cached `CLIN_SIG`, which is frozen at the cache release. The Nextflow module has no step 6 hits and starts at `ClinVar_CLNSIG`. The log names the source
- Excludes `conflicting_interpretations_of_pathogenicity` (the substring match `~"pathogenic"` would otherwise include these)
- No frequency filter (pathogenic variants can be common carriers)

### Tier 2b: freq_unknown
- PASS variants with HIGH or MODERATE VEP impact and no frequency value
- Not counted as rare; kept so the compound-het search still sees them

All tiers are merged and deduplicated into a single prioritized VCF.

## Compound Heterozygote Detection

slivar's `compound-hets` command groups heterozygous variants by gene from the prioritized VCF and reports pairs that could form compound heterozygotes (two different damaging variants in the same gene, one from each parent). It requires a PED file (`--ped`) describing sample relationships. For singleton samples (no trio), the `--allow-non-trios` flag is required.

By default slivar leaves out a variant whose consequences in a gene are all intronic, splice region, UTR, NMD or non-coding. That would drop a ClinVar pathogenic intronic allele the ClinVar tier kept, such as a deep intronic splice variant, so it could never pair with a coding variant in the same gene. The step passes `--skip intergenic_region,upstream_gene,downstream_gene` instead: the tiers already chose which variants enter, so only consequences outside a gene are left out. A prioritized variant that lies in an intron of a second gene can then also pair in that gene; such a pair is a candidate like any other. Limitation: slivar 0.3.4 deduplicates compound-het pairs by variant pair and sample, not by gene. When two variants fall in two overlapping genes (including an overlapping intronic gene), slivar writes `slivar_comphet` for the first gene it visits and drops the second gene's annotation.

The command outputs VCF to stdout with `INFO/slivar_comphet` annotations linking partner variants. Each VCF record represents a unique variant; the `slivar_comphet` field lists all its compound-het partners (format: `sample/GENE/PAIR_ID/chrom/pos/ref/alt`, comma-separated). A gene with N variants produces up to C(N,2) pairs but only N VCF records. The script counts unique pair IDs from this field and exports a human-readable TSV with columns: GENE, CHROM, POS, REF, ALT, IMPACT, Consequence, GT, PHASE, MAX_AF, gnomADe_AF, gnomADg_AF, FREQ_TIER, TRANSCRIPT, MANE_Consequence -- sorted by gene so that compound-het partners appear in consecutive rows. The frequency columns are VEP's (`.` for a field VEP did not write), `FREQ_TIER` is `rare`, `unknown`, `common` (a ClinVar record) or `none` (no frequency field), `TRANSCRIPT` is the set step 23 ranks on (`MANE`, `CANONICAL` or `ANY`), and `MANE_Consequence` is the consequence on the MANE Select transcript (`.` when the variant has none). The summary TSV ends with the same six columns, before the constraint columns. The Nextflow `SLIVAR_PRIORITIZE` module applies the same tiers and writes the same summary columns; it writes no per-variant compound-het TSV.

### Phase of each pair, from the reads

Two variants in one gene hit both copies of the gene only when they sit on different copies (in trans). On the same copy (in cis) the other copy is intact, which for a recessive gene usually means no disease. The genotypes of one sample do not tell the two apart, but the reads can: a read, or a read and its mate, that covers both positions shows both alt alleles together in cis, and one without the other in trans.

`og comphet phase` does this for every pair slivar lists, from the sample's BAM. Each variant's reads are read once. It counts the reads and read pairs that show an allele at both positions. A proper read pair (SAM flags 0x1 and 0x2 set by the aligner) counts once, with what its two mates show together; a pair whose mates disagree at a position is not counted. The mates of a discordant pair (0x2 not set: unexpected orientation or distance, as with chimeric fragments) count as separate reads, so they never link two positions that one of them does not cover on its own. Reads that count are mapped, primary, not duplicates, not QC-failed, with known mapping quality of 20 or more. Every base used to assign an allele needs a recorded base quality of 20 or more. A reference skip in the alignment is not evidence of a deletion. The verdict is `trans` or `cis` when at least 2 reads or read pairs cover both positions and at least 80% of them agree; otherwise `unknown`, with the reason. SNVs, MNVs and indels that share their first base with the reference are phased; a complex allele is not.

Two positions further apart than a read pair spans (about 500 bp for short reads) are never covered by one fragment, so the pair stays `unknown`. For those, a parent's genome (step 38, [family analysis](multi-sample.md#family-analysis-step-38-opt-in)) or long reads can phase the pair; this step does not run WhatsHap over whole genes.

The step writes `${SAMPLE}_compound_het_pairs.tsv`, one row per pair: GENE, CHROM, POS_1, REF_1, ALT_1, POS_2, REF_2, ALT_2, DISTANCE, PHASE, CIS_READS, TRANS_READS, PHASE_NOTE. The pipeline records the sample name in the internal `PGP_READ_PHASE_V2` column to identify phase computed with the current read checks. CIS_READS and TRANS_READS are the reads or read pairs that show the two variants on the same copy and on different copies. The per-variant TSV gets a PHASE column after GT: `trans` when the variant is in trans with at least one partner, else `unknown` when one of its pairs is unknown, else `cis`. The HTML and text reports count the pairs by phase and list the first 20 trans ones by name. Older phase tables, including those marked `PGP_READ_PHASE_V1`, are read as unknown. Rerun step 31 and regenerate the summary and reports to refresh older phase results. To refresh older cDNA read-check results affected by reference skips, rerun [step 6](06-clinvar-screen.md#the-cdna-read-check) for ClinVar and [step 17](17-cpsr.md#output) for CPSR before regenerating the reports.

In a Nextflow run the `COMPHET_PHASE` process does the same (same script, `PYPGX_IMAGE`) after `SLIVAR`, on its compound-het VCF and the sample's BAM; a sample without a BAM gets every pair `unknown`. It publishes `slivar/<id>_compound_het_pairs.tsv`. `HTML_REPORT` gets the table, so the Nextflow report shows the pairs by phase too.

**Important:** `cis` and `unknown` pairs are not two-hit findings. A `trans` pair only says the two variants sit on different copies. When both are classified pathogenic or likely pathogenic for the same recessive condition, take the pair to a clinician even without symptoms or family history. Otherwise a `trans` pair is a candidate worth a look in a gene that fits your health history. Confirming any pair still needs a clinical test.

## SNVs That Share a Codon

VEP annotates each record alone, against the reference codon. When two SNVs of one codon sit on the same copy of the gene, that copy holds one codon with both changes, and it can read as something neither record says:

| `EFFECT` | What the codon gives on that copy |
|---|---|
| `stop_gained` | A stop, though no SNV alone gives one |
| `stop_lost` | The natural stop is gone, though no SNV alone removes it |
| `stop_removed` | An amino acid, though one SNV alone gives a stop |
| `stop_loss_removed` | The natural stop is kept, though one SNV alone removes it |
| `other_amino_acid` | An amino acid neither SNV gives alone |
| `amino_acid_restored` | The reference amino acid, though one SNV alone changes it |
| `as_alone` | What one of the SNVs gives alone, or, in trans, no shared codon at all |

For example, `CGT` (Arg) with `C>T` in its first base reads as Cys and with `T>A` in its third base as Arg still; with both it is `TGA`, a stop. A stop ends the protein there and cuts it short, so a new one often breaks that copy of the gene. In gnomAD 2.1 about 60% of the SNV pairs within one codon gave a protein change that neither SNV gives alone, and a person had on average 55 altered codons, 4.4 stops that were none and 0.06 new stops (Wang et al., Nat Commun 2020, PMID 32461613).

`og comphet codons` lists each codon with two or more called SNVs. It reads the whole annotated VCF, not the tiers above, because the partner of a rare SNV can be common or synonymous. Only calls with FILTER `PASS` or `.` count. The codon comes from VEP's `Codons` field, on the MANE Select transcript, else the canonical one, else any, as in tier 1; a codon split over two exons is read like any other. A homozygous or hemizygous SNV is on every copy, so it needs no reads. Two heterozygous SNVs are phased from the reads with the rules above. Without a verdict the row says `unknown`, and its codon holds only if one copy has the SNVs of the row and no other SNV of that codon.

Each row is one way to read the codon, so a codon can have several rows. The command tries every way to put the SNVs on the two copies of the gene that fits the genotypes and the reads:

- A codon that one copy holds in every way is certain, and its row says `cis`. When two SNVs are homozygous and a third is heterozygous, each copy gets its row: one with all three changes, one with the two.
- A codon that a copy holds only in some ways says `unknown`. Three heterozygous SNVs that no read phases give four rows: all three together, and each two.
- Two SNVs that each lie on the other copy from a third share a copy, so their row says `cis`, also when no read covers both.
- When the reads contradict each other, none of them counts, and every row says `unknown`.

An entry counts only when it names a transcript (`.` and `-` name none) and a protein position of 1 or more, when both SNVs are on one contig, and when its codon holds the REF and ALT of the record (or their complements on the reverse strand). The bases of the codon must also lie on the contig in the direction of that strand.

The names of the gene, the transcript and the contig hold only letters, digits, `.`, `_` and `-`. A gene whose symbol is missing or holds something else goes by its gene ID, and without one by its transcript. An entry whose transcript or contig has no such name is left out.

The step writes `${SAMPLE}_same_codon.tsv`: GENE, TRANSCRIPT, TRANSCRIPT_SET, PROTEIN_POSITION, VARIANTS, GENOTYPES, CODON_REF, PROTEIN_ALONE (each SNV alone, in the order of VARIANTS), CODON_TOGETHER, PROTEIN_TOGETHER, EFFECT, COPIES (`one` or `every`), PHASE, CIS_READS, TRANS_READS, PHASE_NOTE, LOWEST_AF, FREQ_TIER. Codons are in the direction of the transcript. LOWEST_AF is the highest population frequency of the rarest SNV: a copy with all of them is at most as common, and can be much rarer. FREQ_TIER is `rare` when that is below 1%, `unknown` when an SNV has no frequency, else `common`: each SNV is common alone. It is `none` when VEP wrote no frequency field. The last column, `PGP_READ_PHASE_V2`, holds the sample name, as in the pairs table.

The reports count these codons and list the rows that read differently: the certain ones first, then the ones of unknown phase, stops first in each. The text of a row of unknown phase says "would be ... if both are on one copy". When the codon has a third SNV, the row of two says "if only these two changes are on one copy", because all three together can give another codon. A row whose SNVs are each common alone is counted and not listed, unless it gains or loses a stop. After 20 rows only stops gained or lost are still listed; the rest are counted. A row in trans is in the table only. A gene of the ACMG list is marked. When secondary findings are off, a codon is left out when its gene is on the ACMG list only, and also when one of its SNVs lies inside such a gene but the row names another gene. All rows of that codon are left out, also the ones that name only SNVs outside of the gene, and the counts do not include it. The codons beside it stay. A codon on a contig other than chromosomes 1 to 22, X and Y is left out too, because its position cannot be checked against those genes.

The reports read only a table with exactly the columns above, and only the rows of this sample. When one line is not as the step writes it, the whole table counts as damaged: the reports say "not read together" with a fixed text for the reason, and show nothing from the file. The reports check every column:

- An `#unavailable: ` line gives one of the reasons above, word for word.
- GENE and TRANSCRIPT are names, and TRANSCRIPT_SET is one of the three sets.
- VARIANTS are different SNVs of one contig, each with a genotype in GENOTYPES that calls it. Each record has one ALT, so a genotype with an allele above 1 is not accepted, and the step leaves out such a call.
- CODON_REF, PROTEIN_ALONE, CODON_TOGETHER, PROTEIN_TOGETHER and EFFECT are what these SNVs give. The reports work this out again from the variants. Only a changed start codon can say `as_alone` whatever its codon reads.
- PHASE and COPIES are possible with the genotypes, and CIS_READS and TRANS_READS give the phase and the note of the row.
- LOWEST_AF is a share from 0 to 1 that belongs to its FREQ_TIER.

Two things cannot be checked. A wrong value that agrees with the rest of its row reads as a true one. The note of a run without a BAM is free text, and the reports never show it.

What it does not do:

- It changes no VEP annotation. Steps 6, 17, 23 and 30, the tiers above and the secondary findings still read each record alone, so a stop that `stop_removed` names still shows as HIGH there, and a `stop_gained` codon does not. Read this list beside them.
- Indels are left out. Two frameshifts that restore the reading frame, or an indel next to an SNV, need the transcript's sequence, which the VCF does not hold.
- Codons of the mitochondrial genome (`M` or `MT`, with or without `chr`, in any case) are left out: it has another genetic code. The reports do not accept a row of one either. A changed start codon, or a natural stop that an SNV alone removes too, is `as_alone`: it is lost either way. A `TGA` that VEP reads as selenocysteine, not as the stop, is left out.
- It does not grade the result. Each row is a prediction from the DNA alone. Many rows can come from genes that short reads map badly: HLA genes, mucins and families of near-identical genes. There, reads of one gene can land on its sibling, and two false SNVs side by side look like one new codon. Look at the reads (the Viewer links) and confirm a finding with a clinical test. ClinVar, REVEL, AlphaMissense and CADD values of the single SNVs do not describe the codon with both.

A VCF whose CSQ has no `Codons` field, as from a VEP run without it, gives a notice and a file without rows. Its first line is `#unavailable: ` with the reason, so the table of an earlier run never stands for this one, and the reports say "not read together" instead of 0. In a Nextflow run the `CODON_PHASE` process does the same on the VEP or vcfanno VCF and the sample's BAM, and `HTML_REPORT` gets the table.

## Gene Constraint Enrichment

If `gnomad_v4.1_constraint.tsv` is available, the summary TSV is enriched with per-gene constraint metrics:

| Column | Description | Threshold |
|---|---|---|
| LOEUF | Loss-of-function observed/expected upper bound | < 0.6 = constrained (gnomAD's cutoff for the v4.1 table; v2 used < 0.35) |
| pLI | Probability of LoF intolerance | >= 0.9 = constrained |
| mis_z | Missense Z-score (gnomAD v4.1 `mis.z_score`) | > 3.09 = constrained |
| CONSTRAINED | YES if LOEUF < 0.6 or pLI >= 0.9; NO if LOEUF or pLI is known and neither says so; `.` if the gene has no constraint values | Flag column |

The values come from `og table constraint-join`, the loader step 23 and the Nextflow module run too: only canonical transcripts count, and of a gene's two canonical rows (Ensembl and RefSeq) the Ensembl one wins, so steps 23 and 31 report the same value for a gene. When rows carry gene symbols and not one matches the table, the step fails rather than write `.` in every row.

Variants in constrained genes are more likely to be pathogenic -- these genes are under strong purifying selection against damaging variants.

## Output

| File | Description |
|---|---|
| `slivar/${SAMPLE}_prioritized.vcf.gz` | All prioritized variants (merged, deduplicated) |
| `slivar/${SAMPLE}_slivar_summary.tsv` | Human-readable table with gene constraint |
| `slivar/${SAMPLE}_compound_hets.vcf.gz` | Compound het candidate variants (VCF) |
| `slivar/${SAMPLE}_compound_hets.tsv` | Compound het candidates (human-readable TSV, with PHASE) |
| `slivar/${SAMPLE}_compound_het_pairs.tsv` | Each compound-het pair: cis, trans or unknown, with the read counts |
| `slivar/${SAMPLE}_same_codon.tsv` | Each codon with two or more SNVs: what they give together, and their phase |
| `slivar/${SAMPLE}_rare_high.vcf.gz` | Tier 1: HIGH impact |
| `slivar/${SAMPLE}_rare_moderate_del.vcf.gz` | Tier 2: MODERATE + deleterious |
| `slivar/${SAMPLE}_freq_unknown.vcf.gz` | Tier 2b: HIGH or MODERATE, frequency unknown (when the VEP output has a frequency field) |
| `slivar/${SAMPLE}_clinvar_path.vcf.gz` | Tier 3: ClinVar P/LP |

## Runtime

4 to 10 minutes, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)); almost all of it is the prioritising pass, where bcftools split-vep filters.

## Interpretation

A typical 30X WGS sample produces:
- **rare_high:** 50-200 variants (rare HIGH impact on the MANE Select or canonical transcript: candidate loss of function, not confirmed)
- **rare_moderate_deleterious:** 200-1,000 variants (depends on predictor availability)
- **clinvar_pathogenic:** 0-10 variants (most are heterozygous carriers)
- **compound het candidates:** 1,000-2,000 pairs across 100-200 genes (combinatorial: N variants in a gene = N*(N-1)/2 pairs). Most variants of a gene lie further apart than a read pair spans, so most pairs read `unknown`

Focus review on:
1. Variants in **constrained genes** (CONSTRAINED=YES)
2. **Homozygous** rare HIGH/MODERATE variants (potential recessive disease)
3. **Compound het pairs in trans** in known disease genes
4. Any **ClinVar pathogenic** variants, especially in dominant disease genes
5. **Codons that read differently together**: a new stop, or a HIGH variant that is no stop on the copy that carries it

See [docs/interpreting-results.md](interpreting-results.md) for pathogenicity score thresholds.
