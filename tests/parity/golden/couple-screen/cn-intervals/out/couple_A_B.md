# Couple carrier screen: A and B

A (female) and B (male), partners in the pedigree. The screen covers 3292 genes of autosomal recessive and X-linked conditions (assets/carrier_genes.tsv: the ACMG and ACOG carrier screening genes and the recessive and X-linked genes of Orphanet).

This is a screen, not a diagnosis, and not medical advice. Before acting on a result, or on its absence, see a genetic counsellor: a clinical carrier test confirms a finding, and the counsellor can say what a negative screen leaves out for your ancestry.

## Shared findings in non-X-linked genes

- **NAGA** (Condition-specific review; ACMG): condition-specific review; not checked by step 06's cDNA read check: A and B (no read-check table: the check failed, or an older step 06 made the hits)
  - A: chr22:42051896 A>G het, Pathogenic, 2 stars, ClinVar 90000, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - B: chr22:42051903 A>G het, Pathogenic, 2 stars, ClinVar 90007, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - Step 06's cDNA read check did not check the findings of A and B, so what follows from them holds only if these variants are confirmed. Review the NAGA findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk.

## X-linked findings

No qualifying X-linked finding in the inputs screened. Not assessed: FMR1 repeats of A (no ExpansionHunter, step 09); deletions of A (no Delly calls, step 19); FMR1 repeats of B (no ExpansionHunter, step 09); deletions of B (no Delly calls, step 19) (see What was assessed).

## Genes with findings in one partner

- **CYP21A2** (Condition-specific review; ACMG): condition-specific review; not checked by step 06's cDNA read check: B (no read-check table: the check failed, or an older step 06 made the hits)
  - B: chr6:32040309 A>G het, Pathogenic, 2 stars, ClinVar 90000, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - Step 06's cDNA read check did not check the finding of B, so what follows from it holds only if this variant is confirmed. Review the CYP21A2 findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk.
- **TNXB** (Condition-specific review; ACMG): condition-specific review; not checked by step 06's cDNA read check: B (no read-check table: the check failed, or an older step 06 made the hits)
  - B: chr6:32098243 A>G het, Pathogenic, 2 stars, ClinVar 900018, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - Step 06's cDNA read check did not check the finding of B, so what follows from it holds only if this variant is confirmed. Review the TNXB findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk.
- **UGT1A1** (Condition-specific review; Orphanet): condition-specific review; not checked by step 06's cDNA read check: B (no read-check table: the check failed, or an older step 06 made the hits)
  - B: chr2:233766787 A>G het, Pathogenic, 2 stars, ClinVar 90000, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - Step 06's cDNA read check did not check the finding of B, so what follows from it holds only if this variant is confirmed. Review the UGT1A1 findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk.

## Carrier deletion alleles and AZF regions (read depth, step 35)

Each allele is present, absent or not assessable from the read depth over it. A present deletion needs a clinical test. The AZF regions are read on a male partner only. The three beta-globin rows overlap: the Sicilian deletion covers both HBB rows, and the 619 bp and exon 3 rows share 487 bp, so one deletion can read as present on two or three of them; only a clinical test tells which allele it is.

- A, GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele): **present** (read depth, step 35: 1 of 2 copies); CNVpytor (step 18) calls no deletion here
- A, CFTRdele2,3: **absent** (read depth, step 35: 2 of 2 copies)
- A, HBB exon 3 deletion: **not assessable** (read depth, step 35: not assessed (between_counts))
- A, HBB 619 bp deletion: **absent** (read depth, step 35: 2 of 2 copies)
- A, Sicilian (delta-beta)0 deletion: **absent** (read depth, step 35: 2 of 2 copies)
- A, AZF regions: not applicable (no Y chromosome)
- B, GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele): **absent** (read depth, step 35: 2 of 2 copies)
- B, CFTRdele2,3: **absent** (read depth, step 35: 2 of 2 copies); CNVpytor (step 18) calls a deletion here
- B, HBB deletion signal: **present** (read depth, step 35: HBB exon 3 deletion row, 1 of 2 copies; HBB 619 bp deletion row, 1 of 2 copies; Sicilian (delta-beta)0 deletion row, 1 of 2 copies; these rows overlap, so read depth does not say which deletion this is or whether there is more than one); Sicilian (delta-beta)0 deletion: CNVpytor (step 18) calls no deletion here
- B, AZFa deletion: **absent** (read depth, step 35: 1 of 1 copies)
- B, AZFb deletion: **absent** (read depth, step 35: 1 of 1 copies)
- B, AZFc (DAZ copies; a complete AZFc deletion leaves none, gr/gr and b2/b3 leave two of four): **reduced** (read depth, step 35: 2 of 4 copies); a reduced DAZ count: possibly a partial AZFc deletion (gr/gr or b2/b3), which read depth cannot tell apart; such a partial deletion is a modest risk factor whose effect differs between populations and Y lineages, not a cause of infertility by itself, and DAZ copy number also varies between Y lineages; CNVpytor (step 18) calls no deletion here

## What was assessed

| Partner | ClinVar hits (in listed genes / all) | Deletions | SMN1 | FMR1 and FXN repeats |
|---|---|---|---|---|
| A | 1 / 2 (1 without a cDNA read check) | not assessed (no Delly calls, step 19) | not assessed (no Parascopy, step 35) | not assessed (no ExpansionHunter, step 09) |
| B | 4 / 4 (4 without a cDNA read check) | not assessed (no Delly calls, step 19) | not assessed (no Parascopy, step 35) | not assessed (no ExpansionHunter, step 09) |

Deletions shorter than 50 bp are left to the small-variant caller. Common deletions: not filtered, no benign SV set was given (AnnotSV's annotations, step 05): a deletion many people carry can show as a finding.

## What this screen does not see

- Relatedness of A and B: not measured (there is no relationships.tsv from step 38). A couple related in a way the pedigree does not say is not flagged.
- Genetic sex of A: not checked (no step 33 sample QC table, --sample-qc, and no step 16 sex check, --sex-check): the X-linked lines take the pedigree's sex on trust.
- ClinVar hits of A: 1 not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits); a chance for a child from it holds only if the variant is confirmed.
- Deletions of A: no Delly calls (step 19).
- SMN1 copy number of A: no Parascopy (step 35).
- CYP21A2 deletion and conversions of A: step 35's CYP21A2 table was not passed to the couple screen (--cyp21a2).
- FMR1 and FXN repeats of A: no ExpansionHunter (step 09).
- Genetic sex of B: not checked (no step 33 sample QC table, --sample-qc, and no step 16 sex check, --sex-check): the X-linked lines take the pedigree's sex on trust.
- ClinVar hits of B: 4 not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits); a chance for a child from them holds only if the variant is confirmed.
- Deletions of B: no Delly calls (step 19).
- SMN1 copy number of B: no Parascopy (step 35).
- CYP21A2 deletion and conversions of B: step 35's CYP21A2 table was not passed to the couple screen (--cyp21a2).
- FMR1 and FXN repeats of B: no ExpansionHunter (step 09).
- Changes ClinVar does not list as pathogenic or likely pathogenic: a new loss-of-function change, or one of uncertain significance, is not counted.
- Genes outside the carrier list (assets/carrier_genes.tsv).
- SMN1 silent carriers: two copies on one chromosome and none on the other read as two copies.
- Changes in genes with a near-identical copy (HBA1 and HBA2, CYP21A2, GBA1, SMN1): short reads place them poorly, and a gene conversion is not seen. A deletion there counts only when Delly calls it; for CYP21A2, step 35's table (--cyp21a2) adds the 30 kb chimeric deletion and conversions at six of its pseudogene variant sites, nothing else.
- Repeat expansions other than FMR1 and FXN, and the exact size of a long FMR1 or FXN allele: short reads do not span it.
- Deletions Delly does not call, deletions longer than 1000 bp that read depth (Delly's RDCN) does not confirm, duplications, inversions and insertions.
- Delly deletions shorter than 50 bp: they count only when the small-variant caller also calls them and ClinVar lists them, so one it misses is missed here.
- With AnnotSV's benign set, a deletion that matches a common one there (1% or more, 50% reciprocal overlap) is not counted. A pathogenic deletion at the same place as a common one is missed, also a common one. Deletions over HBA1 and HBA2 are kept. Step 35 counts the alpha-globin genes.
- Low-level mosaicism, and whether two changes of one person in one gene sit on the same copy.
- A variant both partners inherited from a common ancestor: partners who are related, or who come from the same small community, can share one that is rare, private to the family or of uncertain significance, and only ClinVar's pathogenic and likely pathogenic changes in the listed genes count here. For partners who are second cousins or closer, ACMG suggests broader carrier testing (its tier 4, near the whole exome) than this screen of listed genes.

A result without shared findings leaves residual risk for the screened conditions.
