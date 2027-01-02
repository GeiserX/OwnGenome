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

Every tier reads PASS records. A VCF without one stops the step, and FILTER `.` counts as PASS only for a genotyping-array VCF or with `ALLOW_UNFILTERED=true`, as in [step 23](23-clinical-filter.md#what-gets-filtered).

"Rare" is the rule step 23 uses (`og vcf csq-rank`): VEP's `MAX_AF` (highest frequency in any 1000 Genomes or gnomAD exome/genome population) below 1%; without `MAX_AF`, the values of `gnomADe_AF` and `gnomADg_AF` below 1%. Exome frequency alone would call a variant that is common in genomes but absent from exomes rare. A variant with no frequency value at all is not counted as rare: VEP reported no usable frequency for it. A blank can come from a rare or private allele, from missing population data, or from a calling or representation issue, such as a common indel written differently from gnomAD. The blank alone shows neither that gnomAD lacks the allele nor that it meets ACMG PM2; check it in gnomAD by position. HIGH and MODERATE variants of unknown frequency go into their own tier, `freq_unknown`. With none of these fields the tiers are not filtered by frequency and the step prints a notice.

Tier 1 takes the impact from one transcript, by the rule of [step 23](23-clinical-filter.md) (`PGP_IMPACT` of `og vcf csq-rank`). Each gene offers the most severe MANE Select or HIGH/MODERATE MANE Plus Clinical consequence, preferring Select on a tie. The fallback is a canonical transcript, then the most severe transcript of any kind. The most severe of these counts. VEP gives HIGH by the consequence alone, whatever the transcript. So in a gene with a MANE Select or canonical transcript, a HIGH consequence only on a non-coding, retained-intron or nonsense-mediated-decay transcript does not count. In a gene with neither, such a transcript can put the variant in Tier 1: `PGP_TX` reads `ANY` there, so check its biotype before you use the result. The other tiers take the impact of the most severe consequence over every transcript (`bcftools +split-vep -s worst`); the TSVs show that worst consequence beside the MANE Select one.

### Tier 1: rare_high
- PASS variants with HIGH VEP impact (VEP's whole HIGH class: stop-gain, frameshift, splice donor/acceptor, and also start-lost, stop-lost, transcript ablation and transcript amplification) on the gene's ranked transcript
- Rare

### Tier 2: rare_moderate_deleterious
- PASS variants with MODERATE VEP impact (missense, in-frame indel), as the worst consequence or on the ranked transcript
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
- Step 6 hits made from other calls than those in `vcf/` now are left out with a warning, as in step 23
- Excludes `conflicting_interpretations_of_pathogenicity` (the substring match `~"pathogenic"` would otherwise include these)
- No frequency filter (pathogenic variants can be common carriers)

### Tier 2b: freq_unknown
- PASS variants with HIGH or MODERATE VEP impact and no frequency value
- Not counted as rare; kept so the compound-het search still sees them

All tiers are merged and deduplicated into a single prioritized VCF.

## Compound Heterozygote Detection

slivar's `compound-hets` command groups heterozygous variants by gene from the prioritized VCF and reports pairs that could form compound heterozygotes (two different damaging variants in the same gene, one from each parent). It requires a PED file (`--ped`) describing sample relationships. For singleton samples (no trio), the `--allow-non-trios` flag is required.

By default slivar leaves out a variant whose consequences in a gene are all intronic, splice region, UTR, NMD or non-coding. That would drop a ClinVar pathogenic intronic allele the ClinVar tier kept, such as a deep intronic splice variant, so it could never pair with a coding variant in the same gene. The step passes `--skip intergenic_region,upstream_gene,downstream_gene` instead: the tiers already chose which variants enter, so only consequences outside a gene are left out. A prioritized variant that lies in an intron of a second gene can then also pair in that gene; such a pair is a candidate like any other. Limitation: slivar 0.3.4 deduplicates compound-het pairs by variant pair and sample, not by gene. When two variants fall in two overlapping genes (including an overlapping intronic gene), slivar writes `slivar_comphet` for the first gene it visits and drops the second gene's annotation.

The command outputs VCF to stdout with `INFO/slivar_comphet` annotations linking partner variants. Each VCF record represents a unique variant; the `slivar_comphet` field lists all its compound-het partners (format: `sample/GENE/PAIR_ID/chrom/pos/ref/alt`, comma-separated). A gene with N variants produces up to C(N,2) pairs but only N VCF records. The script counts unique pair IDs from this field and exports a human-readable TSV with columns: GENE, CHROM, POS, REF, ALT, IMPACT, Consequence, GT, PHASE, MAX_AF, gnomADe_AF, gnomADg_AF, FREQ_TIER, TRANSCRIPT, MANE_Consequence -- sorted by gene so that compound-het partners appear in consecutive rows. The frequency columns are VEP's (`.` for a field VEP did not write), `FREQ_TIER` is `rare`, `unknown`, `common` (a ClinVar record) or `none` (no frequency field), `TRANSCRIPT` is the set step 23 ranks on (`MANE`, `MANE_PLUS_CLINICAL`, `CANONICAL` or `ANY`), and `MANE_Consequence` is the consequence on the selected MANE Select or MANE Plus Clinical transcript (`.` for other transcripts). The summary TSV ends with the same six columns, before the constraint columns. The Nextflow `SLIVAR_PRIORITIZE` module applies the same tiers and writes the same summary columns; it writes no per-variant compound-het TSV.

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
| `as_alone` | What one of the SNVs gives alone (`CALLER_PHASE` gives the phase separately) |

For example, `CGT` (Arg) with `C>T` in its first base reads as Cys and with `T>A` in its third base as Arg still; with both it is `TGA`, a stop. A stop ends the protein there and cuts it short, so a new one often breaks that copy of the gene. In gnomAD 2.1 about 60% of the SNV pairs within one codon gave a protein change that neither SNV gives alone, and a person had on average 55 altered codons, 4.4 stops that were none and 0.06 new stops (Wang et al., Nat Commun 2020, PMID 32461613).

The codon table reads the VEP VCF on the first MANE Select transcript for each gene, falling back to VEP Canonical, then any coding transcript. Each row gives a reference-transcript calculation for applying only the listed substitutions to that codon, beside raw genotypes, per-pair caller GT/PS phase, and fragment counts, without claiming which protein the person makes. A rerun without a BAM prints a notice before publishing, writes no read counts, and replaces any earlier codon table once published.

`og comphet codons` reads the whole annotated VCF (calls with FILTER `PASS` or `.`), not only the prioritized tiers above, because the partner of a rare SNV can be common or synonymous. A codon split over two exons is read from VEP's `Codons` field on either strand. No verdict is derived from genotypes, caller phase, or fragment counts; if facts disagree, all are shown side by side:

- Two SNVs at distinct bases in a codon produce one conditional row. Three SNVs at distinct bases produce the triple row plus each pair row whose excluded third SNV is not called `1/1` or `1|1` (a lone `1` has unresolved copy count and does not suppress a pair row). Every kept pair row records the excluded third SNV and its genotype in `EXCLUDED_IN_CODON`.
- Genotypes and caller `PS` phase sets are reported per pair (labelled `1+2`, `1+3`, `2+3` on triple rows). Phased genotypes without a shared `PS` report `No shared phase set is available for this pair.`, and incomplete genotypes never assert opposite copies.
- Fragment counts (`both/first_only/second_only/neither`, labelled per pair on triple rows) include only fragments with an identifiable reference or listed alternate allele at both positions (`neither` means reference at both; duplicate, QC-failed, MAPQ < 20, baseQ < 20, disagreeing mates, and third alternate alleles are excluded). Zero qualifying fragments with a BAM writes `0/0/0/0`, distinct from `.` when no BAM was given.
- Mitochondrial contigs (`M`, `MT`, `chrM`, `chrMT`), unsupported reference `TGA` codons where VEP does not annotate a stop, and codons where two or more SNVs share one genomic base (including 4 or more SNVs) emit one `not_read` row for the whole codon with empty amino-acid fields (`REF_AA` included) and no pair rows.
- Any indel, multi-base substitution, or missing/partial allele in the same codon already present in the VEP VCF is recorded as a plain fact in `IN_FILE_NOTE`. Missing calls absent from the VEP VCF, other changes in the codon, nearby insertions or deletions, and earlier frameshifts in the gene are not checked.

The step writes `${SAMPLE}_same_codon.tsv`, starting with the fixed limit header comment and 21 columns: `SAMPLE`, `GENE`, `TRANSCRIPT`, `CODON_POS`, `REF_CODON`, `REF_AA`, `VARIANTS`, `GENOTYPES`, `PHASE_SETS`, `CALLER_PHASE`, `READ_COUNTS`, `READS_NOTE`, `COMBINED_CODON`, `COMBINED_AA`, `EFFECT`, `EXCLUDED_IN_CODON`, `LOWEST_AF`, `FREQ_TIER`, `IN_FILE_NOTE`, `STATUS`, `READING`. `LOWEST_AF` is the lowest population frequency among the listed SNVs (`FREQ_TIER` is `rare` below 1%, `unknown` when an SNV has no frequency, `common` when each SNV is common alone, or `none` when VEP wrote no frequency field).

The HTML report, text report, and live page count distinct codons (`Codons with two or more changes`), displayed conditional rows (`Conditional readings shown`), `not_read` codons, and common non-stop rows omitted. Stop changes are listed first and never filtered by frequency; after 20 rows, only stop-gained or stop-lost rows stay listed and the rest are counted. When secondary findings are hidden, any codon matching an opted-out gene, span, or non-nuclear contig (across `GENE`, `VARIANTS`, and `EXCLUDED_IN_CODON`) is withheld whole from rows, counts, and notes. When a step 31 result exists without a codon table, reports and the live page show `Same-codon table not available for this result.`

Limits:

- It changes no VEP annotation, tier, clinical count, or secondary finding. Read this table beside those lists and confirm any row before use.
- Missing calls, other changes in the codon, nearby insertions or deletions, and earlier frameshifts in the gene are not checked.
- Genes that short reads map badly (HLA genes, mucins, near-identical gene families) can carry mapping artifacts; inspect the reads before trusting a row.

A VCF whose CSQ has no `Codons` field writes `#unavailable: ` with the reason and the header, replacing any earlier table so reports show `not available (<reason>)`. In a Nextflow run, `CODON_PHASE` runs on the VEP or vcfanno VCF and the sample's BAM, emits a workflow-level warning whenever no BAM is given (on fresh and resumed runs), and passes the table to `HTML_REPORT`.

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
| `slivar/${SAMPLE}_same_codon.tsv` | Each codon with two or more single-base changes: reference-codon calculation beside raw genotypes, caller phase, and fragment counts |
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
