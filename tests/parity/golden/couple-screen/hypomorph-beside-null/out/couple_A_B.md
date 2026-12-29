# Couple carrier screen: A and B

A (female) and B (male), partners in the pedigree. The screen covers 3292 genes of autosomal recessive and X-linked conditions (assets/carrier_genes.tsv: the ACMG and ACOG carrier screening genes and the recessive and X-linked genes of Orphanet).

This is a screen, not a diagnosis, and not medical advice. Before acting on a result, or on its absence, see a genetic counsellor: a clinical carrier test confirms a finding, and the counsellor can say what a negative screen leaves out for your ancestry.

## Shared findings in non-X-linked genes

- **RBM8A** (Condition-specific review; Orphanet): condition-specific review; not checked by step 06's cDNA read check: A and B (no read-check table: the check failed, or an older step 06 made the hits)
  - A: chr1:145927447 C>T het, c.-21G>A (rs139428292), a low-expression allele: TAR syndrome with a null allele such as the 1q21.1 deletion on the other copy, a hypomorph allele, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - B: chr1:145924501 A>G het, Pathogenic, 2 stars, ClinVar 90000, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - Step 06's cDNA read check did not check the findings of A and B, so what follows from them holds only if these variants are confirmed. Review the RBM8A findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk. A low-function allele needs condition- and haplotype-specific interpretation.

## X-linked findings

No qualifying X-linked finding in the inputs screened. Not assessed: FMR1 repeats of A (no ExpansionHunter, step 09); deletions of A (no Delly calls, step 19); FMR1 repeats of B (no ExpansionHunter, step 09); deletions of B (no Delly calls, step 19) (see What was assessed).

## Genes with findings in one partner

- **HEXA** (Condition-specific review; ACMG,ACOG): condition-specific review; not checked by step 06's cDNA read check: A (no read-check table: the check failed, or an older step 06 made the hits)
  - A: chr15:72358680 A>G het, Pathogenic, 2 stars, ClinVar 900011, not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits)
  - Step 06's cDNA read check did not check the finding of A, so what follows from it holds only if this variant is confirmed. Review the HEXA findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk.

## What was assessed

| Partner | ClinVar hits (in listed genes / all) | Deletions | SMN1 | FMR1 and FXN repeats |
|---|---|---|---|---|
| A | 1 / 3 (2 without a cDNA read check) | not assessed (no Delly calls, step 19) | not assessed (no Parascopy, step 35) | not assessed (no ExpansionHunter, step 09) |
| B | 1 / 1 (1 without a cDNA read check) | not assessed (no Delly calls, step 19) | not assessed (no Parascopy, step 35) | not assessed (no ExpansionHunter, step 09) |

Deletions shorter than 50 bp are left to the small-variant caller. Common deletions: not filtered, no benign SV set was given (AnnotSV's annotations, step 05): a deletion many people carry can show as a finding.

## What this screen does not see

- Relatedness of A and B: not measured (there is no relationships.tsv from step 38). A couple related in a way the pedigree does not say is not flagged.
- Genetic sex of A: not checked (no step 33 sample QC table, --sample-qc, and no step 16 sex check, --sex-check): the X-linked lines take the pedigree's sex on trust.
- ClinVar hits of A: 2 not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits); a chance for a child from them holds only if the variant is confirmed.
- Set aside for A, not a carrier finding on its own: chr15:72350584 G>A het in HEXA: c.739C>T p.Arg247Trp, a pseudodeficiency allele.
- Set aside for A, not a carrier finding on its own: chr1:145927447 C>T het in RBM8A: c.-21G>A (rs139428292), a low-expression allele: TAR syndrome with a null allele such as the 1q21.1 deletion on the other copy, a hypomorph allele.
- Deletions of A: no Delly calls (step 19).
- SMN1 copy number of A: no Parascopy (step 35).
- CYP21A2 deletion and conversions of A: step 35's CYP21A2 table was not passed to the couple screen (--cyp21a2).
- FMR1 and FXN repeats of A: no ExpansionHunter (step 09).
- Genetic sex of B: not checked (no step 33 sample QC table, --sample-qc, and no step 16 sex check, --sex-check): the X-linked lines take the pedigree's sex on trust.
- ClinVar hits of B: 1 not checked by step 06's cDNA read check (no read-check table: the check failed, or an older step 06 made the hits); a chance for a child from it holds only if the variant is confirmed.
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
