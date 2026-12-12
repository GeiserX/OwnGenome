# Explorer checks

From the repository root, run the pure transform and lookup budget tests with `node --test tests/explorer/overview.test.cjs`. The benchmark measures interval lookups over five million simulated point positions. It excludes file decoding, network time and painting.

The Rust browser suite runs the real demo and checks navigation. Build `og` and run `cargo test --locked -p og-browser --test live_map explorer_opens` from `rust/`.

For GPU and fallback coverage, use Node 22 or newer. Populate the local test cache once with `npm ci --prefix tests/explorer` and `tests/explorer/node_modules/.bin/playwright install chromium`. With a cached browser and dependencies the checks work offline.

```sh
og live demo --records 2000 --out /tmp/og-demo --work /tmp/og-demo-work
node tests/explorer/render.cjs /tmp/og-demo
```

Use synthetic demo output only. The driver serves files directly from the fixture in Playwright, rejects outside requests, disables WebGPU, counts opaque pixels and repeats the interaction with WebGL2 disabled.
