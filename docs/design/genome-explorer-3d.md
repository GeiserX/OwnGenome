# Design: the 3D genome explorer

The 3D explorer is a second view of the genome map on the live site. One page, `/runs/<run>/explore.html`, draws a person's genome in WebGL2 and zooms without a break from the whole nucleus down to single bases. It reads the same files as the 2D map, plus one more document for the layers the 2D map does not draw yet.

## Rules it keeps

- **Offline and local.** Every byte comes from the site itself: no CDN, no font service, no outside call. The page runs under the site's CSP (`script-src 'self'; connect-src 'self'`). The renderer is hand-written WebGL2 with no third-party library, so there is nothing to vendor or download.
- **The veil.** The explorer draws only what the 2D map would draw. A closed result has no mark, no arc, no search hit and no card, by the same rule as `docs/genome-map.md` "Closed results": the page applies the veil tags of `map.json` and of `explore.json` exactly as `map.js` does.
- **Dark.** One dark palette, shared with `live.css`.
- **Same address scheme.** The hash is the 2D map's (`#chr2:233759001-233761000`), so a link opens the same place in either view, and each view has a button to the other.

## The continuous zoom

The camera state is a genome place and a scale: `(chrom, centre, bpPerPx)`. Every visual is a function of that one state, so there are no mode switches, only cross-fades. `bpPerPx` runs over about nine decades:

| Scale (bases per pixel) | What fades in |
|---|---|
| > 2,000,000 | the nucleus: a translucent envelope with the 23 or 24 chromosome territories, each a coiled fibre packed by a seeded fractal-globule walk; gene-rich chromosomes (19, 17, 22, 1) sit towards the centre and gene-poor ones (18, 4, 13, X) towards the edge, as in real nuclei |
| 200,000 to 2,000,000 | the chosen chromosome unfolds out of its territory into a ribbon along the screen, banded with its G-band stain, the centromere pinched; the other territories dim and fall back |
| 2,000 to 200,000 | the ribbon thickens into chromatin; genes rise as sleeves with strand chevrons, exons as bright blocks; finding markers stand on stalks |
| 20 to 2,000 | the fibre becomes a double helix (10.5 bases per turn); base pairs are rungs coloured A, C, G, T; the person's own variants glow |
| < 20 | letters on every rung; a variant shows reference and the person's allele side by side |

The unfold is one blend: each point of the fibre has a folded place (in its territory) and a straight place (on the ribbon). The blend weight depends on the scale and on the point's distance from the centre of view, so the part you look at straightens first and the rest stays packed. That is what makes the zoom feel continuous.

Detail loads by level: the nucleus needs only `map.json`; a chromosome's genes come from `/map/genes/<chrom>.json` the first time the view reaches 200,000 bases per pixel; bases come from `/map/seq/...` in 4 kb tiles below 2,000 bases per pixel. Nothing blocks a frame: a tile that has not arrived draws as the level above it.

## Data

| File | Built by | Holds |
|---|---|---|
| `/runs/<run>/map.json` | `og map build` (exists) | bands, chromosomes, findings with veil tags, runs of homozygosity |
| `/map/genes/<chrom>.json`, `/map/genes/names.json` | `og map genes` (exists) | gene models and names |
| `/runs/<run>/explore.json` | `og explore build` (new, crate `og-explore`) | structural variants, repeat loci, pharmacogenes, the mitochondrial genome, haplogroups, ancestry stretches, and the stretches shared with each family member; every row a finding could come from carries a veil tag (`og_map::veil`) |
| `/map/seq/<chrom>/<start>-<end>.txt` | `og explore seq` (new) | the reference bases of a window of at most 4,096 bp, from the installed `REF_FASTA` and its `.fai`; 404 with a reason when no reference is installed |

`explore.json` is gzip-wrapped JSON, columnar like `map.json`. Its schema lives in `rust/crates/og-explore/README.md`.

## Page files

All under `assets/live/`, as flat names (the site serves only flat asset names):

| File | Role |
|---|---|
| `explore.html` | the page template |
| `explore.css` | the page style |
| `explore-main.js` | boot, loading, the camera state, the address, wiring |
| `explore-gl.js` | WebGL2 helpers: shaders, buffers, instancing, the picking buffer, vector and matrix maths |
| `explore-scene.js` | the nucleus, the territories, the unfold, the ribbon, bands |
| `explore-fibre.js` | genes, exons, the helix, bases and letters |
| `explore-layers.js` | findings, runs of homozygosity, structural-variant arcs, repeat loci, pharmacogenes, the mito ring, ancestry paint, shared stretches |
| `explore-ui.js` | search and fly-to, the finding card, the breadcrumb, the compare panel, the guided tour, the screenshot, keys |
