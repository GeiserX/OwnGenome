- The live site has a 3D genome explorer beside the 2D map (`/runs/<run>/explore.html`, `docs/genome-explorer.md`). It zooms without a break from the nucleus and its chromosome territories to a chromosome, its bands, a gene and its exons, chromatin, the double helix and single bases. At the bases, it shows the person's own alleles beside the reference, for example the UGT1A1 promoter TA repeat behind Gilbert syndrome. Search a gene, band, finding or place to fly there; a click on a mark opens what the pipeline concluded. It also draws:
  - structural variants as arcs, pharmacogenes, repeat loci and runs of homozygosity;
  - the mitochondrial genome as a ring;
  - the stretches shared with a family member (step 38), with the share overall and per chromosome.

  The explorer keeps the map's closed results closed. It is hand-written WebGL2 and fetches nothing from outside the site. `og explore build` writes its extra layers (`rust/crates/og-explore/README.md`), and `og explore seq` reads reference bases for it.
