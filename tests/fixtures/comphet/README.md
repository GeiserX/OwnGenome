# Made-up reads for the compound-het phase (step 31)

`bin/og dev fixture comphet OUT_DIR [--swap]` writes the fixture
(`rust/crates/og-dev/src/fixture.rs`): read pairs of 100 bp
from 500 bp fragments on a made-up 80 kb contig (`chrP`, seeded random
sequence), a VEP VCF of six heterozygous variants for step 31, the three
pairs as slivar names them, and the contig as `reference.fa` with its
`reference.fa.fai`: `og comphet phase` reads the base after an indel there to
tell whether the indel can move right along a repeat. The reads and variants are made up; they describe
no person. The same arguments give the same files. The e2e case
`tests/e2e/comphet-phasing-1-reads.sh` builds the BAM from `reads.sam` with
samtools. The `og comphet phase` parity cases keep the BAMs an older version gave, plain and
`--swap`, in `rust/crates/og-bam/tests/data/reads/in/` (made by
`make_reads_parity.py` at commit 182811a7). That version put GENEC's deletion at
1003 (`TGT>T`, the record `ATG>A` at 1002 written one base right), which can move
along a repeat, so og no longer phases it there and those cases want `unknown`
(`og/phase-fixture`, `og/phase-swap`, `og/phase-gz`).

| Gene | Variants | Copies | Expected phase |
|---|---|---|---|
| GENEC | SNV at 1000, 2-base deletion at 1004 (`GTA>G`, which cannot move along a repeat) | both on copy 1 | cis, from 22 single reads |
| GENET | SNVs at 5000 and 5400 | one on each copy | trans, from 20 read pairs (no single read covers both) |
| GENEF | SNVs at 20000 and 70000 | one on each copy | unknown: 50 kb apart, no read pair covers both |

`--swap` moves GENEC's deletion to copy 2: the same positions then read
trans. That is the control that the cis verdict comes from the alleles in the
reads, not from the distance.
