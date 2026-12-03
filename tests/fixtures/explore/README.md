# 3D explorer fixtures

Two files for the 3D genome explorer (`rust/crates/og-explore`) and its
public demo (`og live demo`). Neither holds data about a real person.

## `ugt1a1.fa`, `ugt1a1.fa.fai`: a public slice of GRCh38

28,672 bases of the GRCh38 reference around UGT1A1 on chr2. They are
0-based `[233,754,624, 233,783,296)`, which is seven aligned tiles of 4,096
bases (the tiles the explorer asks for). The contig is named the way
`samtools faidx ref.fa chr2:233754625-233783296` names a region (1-based,
inclusive). `og explore seq` reads a window of chr2 inside that range
through it.

- Source: the UCSC Genome Browser API, hg38 (the same sequence as GRCh38
  chr2), fetched on 2026-12-03:
  https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr2;start=233754624;end=233783296
  The API's `start` and `end` are 0-based, end-exclusive.
- How the file was made: the API's `dna` field, uppercased, 60 bases per
  line, under the header `>chr2:233754625-233783296`. The `.fai` holds the
  one line `chr2:233754625-233783296  28672  26  60  61`, the line
  `samtools faidx` writes for this file.
- sha256 of `ugt1a1.fa`:
  `701e8d8f4208d7ffdeac2bb093f4b56617672a9ddce6beccb68fb71d96aff556`.
- The check: the UGT1A1 promoter's TATA box reads `A(TA)6TAA` on the
  reference, the `*1` allele. The `A` is at 0-based 233,760,233, and the six
  TA units are 0-based `[233,760,234, 233,760,246)`. Gilbert syndrome's
  `*28` allele has seven units, `A(TA)7TAA`.
  `rust/crates/og-explore/tests/seq.rs` reads that window from this file.
- The reference sequence is public data, free to use.

## `DEMO-FAMILY/ibd_segments.tsv`: invented shared stretches

The demo family's step 38 output (`ibd_segments.tsv`, the columns
`og family ibd` writes) for the invented trio DEMO-001, DEMO-002 and
DEMO-003. It agrees with the demo's `ibd_pairs.tsv`
(`tests/fixtures/live/demo/DEMO-FAMILY/`):

- Each parent with the child: one stretch per autosome, from 60,001 to 60,000
  bases before the chromosome's end, on one copy (`ibd2_cm` 0). That makes
  22 stretches. The cM per chromosome follow the relative lengths of the
  sex-averaged genetic map, scaled so the sum is the pair's `shared_cm`
  (3,471.5 for DEMO-001, 3,474.2 for DEMO-002). chr1 is the longest
  (283.4 and 283.9 cM, the pair's `longest_cm`).
- The partners DEMO-001 and DEMO-002: three short stretches of 4.1, 3.2 and
  2.5 cM (9.8 cM in all), the size two unrelated people of one population
  can share by chance.

Positions are 1-based and inclusive, as step 38 writes them. Every value is
invented for the demo; nothing was measured on a genome.
