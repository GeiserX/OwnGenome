# Explorer checks

From the repository root, run the pure transform and lookup budget tests with `node --test tests/explorer/*.test.cjs`. The benchmark measures interval lookups over five million simulated point positions. It excludes file decoding, network time and painting.

The Rust browser suite runs the real demo and checks navigation. Build `og` and run `cargo test --locked -p og-browser --test live_map explorer_opens` from `rust/`.

For GPU and fallback coverage, use Node 22 or newer. Populate the local test cache once with `npm ci --prefix tests/explorer` and `tests/explorer/node_modules/.bin/playwright install chromium`. With a cached browser and dependencies the checks work offline.

```sh
og live demo --records 2000 --out /tmp/og-demo --work /tmp/og-demo-work
node tests/explorer/render.cjs /tmp/og-demo
```

Use synthetic demo output only. The driver serves files directly from the fixture in Playwright, rejects outside requests, disables WebGPU, counts opaque pixels and repeats the interaction with WebGL2 disabled.

### Public missense case

On a GRCh38 replay, open **Explore 3D** and select **HFE · Cys282Tyr · public teaching case**. This item is separate from the sample and does not enter the finding list or export. The six intervals are the exons of ENST00000357618.10 in the GENCODE v50 basic GTF, pinned by `scripts/ci/build-sv-rule-regions.sh`. The positive-strand coding intervals before exon 4 contribute 76 + 264 + 276 bases. The 229th coding base of exon 4 is therefore c.845 at chr6:26092913. The G>A change is rs1800562 in `assets/genotype_rules.tsv`, and the corresponding Cys282Tyr change is listed in `assets/acmg_sf.tsv`.

The reference sequence for ENSP00000417404.1 was matched end to end to AlphaFold DB Q30201 in the human v6 archive. The marker identifies the reference cysteine. The cartoon does not model the substituted protein. Tests reject a different allele or build. The static replay does not make a live query.
