# Family analysis

Sequenced: dad, kid, mum. In the pedigree, not sequenced: grandpa.

## Relationships

Relatedness is twice the kinship coefficient: at each autosomal position one copy the two share from a common ancestor counts half and two shared copies count in full, averaged over the genome (1 the same person or identical twins; 0.5 parent and child, who share one copy everywhere, or full siblings; 0.25 second degree; 0 unrelated). somalier measures it at its sites; the pedigree gives the expected value.

| Pair | Declared | Expected | Measured | Opposite homozygotes | Sites | Verdict |
|---|---|---|---|---|---|---|
| dad and kid | parent-child | 0.500 | 0.490 | 0.0% | 5000 | ok: first degree, as declared |
| dad and mum | partners | 0.000 | 0.010 | 12.0% | 5000 | ok: unrelated, as declared |
| kid and mum | parent-child | 0.500 | 0.510 | 0.0% | 5000 | ok: first degree, as declared |

## kid

Father: dad (sequenced). Mother: mum (sequenced).

Sites of the joint VCF where kid has a genotype and a sequenced parent does too: 18. `kid_inheritance.tsv.gz` lists them.

- the allele from the father is known at 8 (44.4%)
- the allele from the mother is known at 9 (50.0%)
- parental origin not determined by the available genotypes (both parents heterozygous like the child, or one parent heterozygous and the other not sequenced or not called): 2 (11.1%)
- inconsistent with the declared parents (a genotype error, a deletion, or a new mutation): 6 (33.3%)
- left out on chrX or chrY outside the pseudoautosomal regions (sex unknown, or a heterozygous call on a single X or Y): 1

Sites screened for de novo alleles: 15, the variants of kid where each parent who passes the site on has a call (`trio_sites.tsv`).

De novo candidates (an allele neither parent has): 5, 2 of them with GQ >= 20 and depth >= 10 in the child and in each parent who passes the site on (on a son's X outside the pseudoautosomal regions the mother, on his Y the father), fewer than 2 reads and under 5% of the reads on the new allele in each such parent and, for a heterozygous call, an allele balance of 0.25 to 0.75 (`de_novo.tsv`). Most candidates of a genome are genotype errors; a candidate that matters needs confirming by another method.

## Compound heterozygotes

Pairs of the clinical filter's candidate variants a child carries heterozygous in one gene: 3; in trans (one from each parent, both copies of the gene hit) 1, in cis (both from one parent) 2, origin unknown 0 (`compound_het.tsv`).

## Chromosome map

For each child, the stretches of each chromosome that came from each parent, from the sites where that parent is heterozygous and the genotypes give the allele passed on. When a parent's own parent is sequenced too, each stretch also says which of the parent's two copies it is (the grandfather's or the grandmother's), and a change between them is a crossover. `<child>_segments.tsv` lists them, `<child>_dnapainter.csv` is the same list in DNA Painter's import format, `<child>_segments.svg` draws it. The CSV holds GRCh38 positions and no cM, and DNA Painter draws its chromosome map on build 37 (GRCh37), so the segments land in the wrong place there unless they are lifted over to GRCh37 first. After the liftover, replace Start and End in the CSV, and change `GRCh38 positions` to `GRCh37 positions` in each row's Notes field, so the note names the build the row is on.


A stretch starts and ends at its first and last informative site: a crossover lies somewhere between two stretches, not at a base. Short reads give no long-range phase, so without a sequenced grandparent the map says only which parent a stretch came from.

<!-- de novo screen: 278fce76d6e687c1c8899cce3f2326fd13aeeea9d6b44b896fc26de958d62b66 f24a2b3fa845cf33c5ee51967670ead7934111963bf156cf5c154ffedc9b828d -->
<!-- family run: 01efea41eda75de6c8d8e18eb88a7f2568a47a192890c26fd349f0991835f185 -->
