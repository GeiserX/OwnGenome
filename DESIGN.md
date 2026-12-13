# Genome explorer

A person should be able to follow a finding from plain language to the evidence behind it without losing their place. An analyst should be able to work in the opposite direction. Both see the same report, gates and assembly.

## Views

* **Explore** opens on a dark, interactive karyotype. Chromosome length, cytobands and finding positions share a linear scale. The existing map takes over for the chromosome, region, GENCODE gene and merged exon blocks. Keep one camera and the existing Back, keyboard and reduced-motion behaviour. A list offers the same choices as the picture.
* **Guided review** groups visible findings by the report's own levels, with separate entry points for medicines, carrier results, ancestry and traits when available. Use the original explanation, caveats and source links. An absent result does not establish a negative test.
* **Evidence** keeps the selected change, zygosity, source fields, review status, inheritance when recorded, medication context and discussion plan together. [ClinVar review status](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/) describes the support for a classification. Predictions and rarity do not establish a diagnosis. Filters, local gene, rsID and HGVS search and export operate on visible records. Show the scope and missing fields.
* **Region** aligns findings, gene models and annotations on GRCh38. For base detail use the local [IGV alignment and coverage tracks](https://igv.org/doc/desktop/UserGuide/tracks/alignments/viewing_alignments_basics/) within the reads window, only with verified indexes. No calls are inferred from a lack of coverage.
* **Structure** lets a reader rotate a predicted reference backbone, inspect residue neighbours and see confidence. Require an unambiguous protein accession and sequence mapping, position and matching reference amino acid. Decline uncertain mappings. Show provenance and pLDDT, never a simulated effect of a mutation.

* **Explore 3D** starts in [Dip-C GM12878 cell 5](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3314363). Explain [cell-to-cell variation](https://www.nature.com/articles/nature12593) next to the model. Only chromosome names cross the boundary between the hg19 cell and the report. A camera flight leads to a schematic chromosome, band ruler, gene interval and, when verified, a protein. A separate public example in replay always says it is unrelated. Expert mode adds linked reference tracks and a base-pair ruler. Guided playback visits visible results and can be stopped at any scale.

## Rendering and data flow

Use WebGL2 for batched chromosome bands and depth-tested protein geometry, with ordinary HTML controls and a readable fallback. It works on more devices than [WebGPU](https://developer.mozilla.org/en-US/docs/Web/API/WebGPU_API). Use requestAnimationFrame only while moving or dirty. Keep text and precise tracks in the existing map. A focused backbone renderer keeps the reference cache and code smaller than a general [Mol*](https://molstar.org/) installation. No runtime CDN or new framework.

The authenticated person page supplies visible results and the map's already filtered rows. Refresh invalidates selection, search and export together. Genomic intervals stay zero-based, half-open internally. Show one-based inclusive positions. Reuse the snapshot-bound map and chromosome gene files. Keep whole-genome VCFs out of the browser. Limit detail to the current interval, discard superseded responses and never trust adjacent index files. Search text stays in memory. Load reference geometry only from a local installation built from a [bulk human proteome release](https://alphafold.ebi.ac.uk/download), with its attribution and version. No gene-specific external lookup.

## Delivery and verification

Separate changes cover navigation and evidence, regional data, offline protein preparation and the structure viewer. Tests cover coordinate boundaries, closed results and refresh, ambiguous mappings, keyboard and GPU fallback, and a synthetic whole-genome workload. Use synthetic or public demo data for reproducible browser checks. Verify the private preview separately, with read-only results.

## Reproducing the cell model

Use the [GSM3314363 archive](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3314nnn/GSM3314363/suppl/GSM3314363_gm12878_05.tar.gz) with SHA-256 `4b1297d1fc4a4bd28ae2b16b2299668ee6d7599a19570841708bf5cb5542fb4e`. Pipe the decompressed 3DG member into `node tests/explorer/territories.cjs` as shown in that file. Keep only the mean XYZ per occupied 500 kb bin for each homolog. The browser receives no hg19 base positions or phase labels. The [GEO terms](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) and the source are in NOTICE.
