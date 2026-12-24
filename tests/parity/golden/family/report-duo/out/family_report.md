# Family analysis

Sequenced: kid, mum. In the pedigree, not sequenced: dad, grandpa.

## Relationships

Relatedness is twice the kinship coefficient: at each autosomal position one copy the two share from a common ancestor counts half and two shared copies count in full, averaged over the genome (1 the same person or identical twins; 0.5 parent and child, who share one copy everywhere, or full siblings; 0.25 second degree; 0 unrelated). somalier measures it at its sites; the pedigree gives the expected value.

| Pair | Declared | Expected | Measured | Opposite homozygotes | Sites | Verdict |
|---|---|---|---|---|---|---|
| kid and mum | parent-child | 0.500 | 0.500 | 0.0% | 5000 | ok: first degree, as declared |

## kid

Father: dad (not sequenced). Mother: mum (sequenced).

Sites of the joint VCF where kid has a genotype and a sequenced parent does too: 3. `kid_inheritance.tsv.gz` lists them.

- the allele from the father is known at 2 (66.7%)
- the allele from the mother is known at 2 (66.7%)
- parental origin not determined by the available genotypes (both parents heterozygous like the child, or one parent heterozygous and the other not sequenced or not called): 1 (33.3%)
- inconsistent with the declared parents (a genotype error, a deletion, or a new mutation): 0 (0.0%)

The father is not sequenced. At 2 of these sites (66.7%) the genotypes give the allele the father passed on to kid: that is the half of the father's genome kid carries. The other half was not passed on and is not seen here.

No de novo candidates are called: that needs both parents sequenced.

## Compound heterozygotes

No candidate variants were given (the clinical filter, step 23, did not run for a child), so no pair is reported.

## Chromosome map

For each child, the stretches of each chromosome that came from each parent, from the sites where that parent is heterozygous and the genotypes give the allele passed on. When a parent's own parent is sequenced too, each stretch also says which of the parent's two copies it is (the grandfather's or the grandmother's), and a change between them is a crossover. `<child>_segments.tsv` lists them, `<child>_dnapainter.csv` is the same list in DNA Painter's import format, `<child>_segments.svg` draws it. The CSV holds GRCh38 positions and no cM, and DNA Painter draws its chromosome map on build 37 (GRCh37), so the segments land in the wrong place there unless they are lifted over to GRCh37 first. After the liftover, replace Start and End in the CSV, and change `GRCh38 positions` to `GRCh37 positions` in each row's Notes field, so the note names the build the row is on.


A stretch starts and ends at its first and last informative site: a crossover lies somewhere between two stretches, not at a base. Short reads give no long-range phase, so without a sequenced grandparent the map says only which parent a stretch came from.

<!-- de novo screen: 6d3de6fa0409705a3a2c79e4459b9fc7485c336e539fa95a001cfa20411a0ef7 d508cd73863a1e805fbe48a588ca6e1883f1a9a09be262dfbcca161160e48ef8 -->
<!-- family run: 43cee7afd10c65c83235b963f6c3d694de67341d982c5b234b799e059f3c17d6 -->
