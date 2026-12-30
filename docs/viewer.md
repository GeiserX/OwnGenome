# Genome Viewer: See the Reads Behind a Finding

## What it does

`scripts/owngenome-view.sh` opens a sample in [igv.js](https://github.com/igvteam/igv.js), the web version of the Integrative Genomics Viewer, served from your own computer. One page shows:

- the reference genome (`REF_FASTA`),
- the sample's reads (the BAM, or the CRAM from step 34),
- its small variants (the VCF from step 3),
- its structural variants (Manta's diploid SVs from step 4, else step 22's consensus).

Manta comes first: step 22's consensus keeps only the calls two callers agree on, and the reads are where you check a call that only one caller made.

It opens at the locus you give. Every findings table of the HTML report (step 24) ends with a Viewer column: the ClinVar hits, the secondary-findings genes, the mitochondrial variants, the deep intronic sites, the cDNA scan, the AnnotSV class 4 and 5 SVs, slivar's pairs in trans, the mosaic alterations and Exomiser's ranked variants. With the viewer running, a click on a row's link opens the reads at that row.

The [live site](live-site.md) serves the same viewer for each run, behind its password, so the report's links work from any device that can reach the site (see "From the live site" below).

## Why

A variant call is a summary of the reads. Before you act on a finding, look at the reads under it: how many there are, how many carry the change, whether they are low-quality or mapped at MAPQ 0 (common in genes with a close copy elsewhere, such as PMS2 or CYP2D6), and whether they all start at the same place (a sign of PCR duplicates). Several report notes say "check the reads". This is where you do that.

## Tool

- **igv.js** 3.8.10 (`IGV_JS_VERSION` and `IGV_JS_SHA256` in `versions.env`, shared with the live site) draws the reads and variants in the browser.
- **`og view serve`** (OwnGenome's Rust binary, through `bin/og`) serves the page and the sample's files on `127.0.0.1`.

## Docker Image

None. The viewer runs on the host as `og`, so it needs no image and no port publishing.

## Command

```bash
GENOME_DIR=/path/to/data ./scripts/owngenome-view.sh <sample> [locus]
```

`locus` is `chr17`, `chr17:43045000` or `chr17:43044000-43046000`. Without one the viewer opens the first chromosome of the reference. A locus on a contig the reference does not have, past the contig's end, or with its end before its start (`chr17:43046000-43044000`) stops the script with exit 2 and the reason. Zoom in to a few kilobases or less to see the reads. The script prints the address to open:

```
Viewer for your_name: http://127.0.0.1:8765/#chr17:43045000
Press Ctrl-C to stop it.
```

Open it in a browser. To jump somewhere else, type a locus in igv.js's search box, or change the part after `#` in the address. Gene names do not work in the search box: looking a name up would need igv.org (see Privacy below).

The page is dark. Its heading names the sample. The line under it says what the tracks are, that the search box takes coordinates and not gene names, and that reads show at a few kilobases or less. igv.js draws its tracks on white, in a framed panel. On a narrow screen such as a phone, that panel scrolls sideways and the page keeps the width of the screen. If the viewer cannot start (the server stopped, or igv.js did not load), the page says what failed and what to check, and **Try again** loads it again. Screen readers announce that message.

In a viewport at most 330 px tall, such as the map's reads panel, the viewer hides the service and orientation text to leave room for the tracks.

| Variable | Default | Meaning |
|---|---|---|
| `OWNGENOME_VIEW_PORT` | `8765` | The port. The report's links use 8765, so keep it unless the port is taken. |
| `READS` | `<sample>/aligned/<sample>_sorted.bam`, else `..._sorted.cram` | The reads; `none` leaves them out. `ALIGN_DIR` picks another folder, as in the steps. |
| `VCF` | `<sample>/vcf/<sample>.vcf.gz` | The small-variant VCF (`VCF_DIR` as in the steps). |
| `SV_VCF` | `<sample>/manta/results/variants/diploidSV.vcf.gz`, else `<sample>/sv_merged/<sample>_sv_consensus.vcf.gz` | The structural-variant VCF. |
| `REF_FASTA` | as in every step | The reference. Its `.fai` must sit beside it. |
| `OG` | `bin/og` | The `og` binary to run. |

The script leaves out a file it does not find, and says so.

The reads (a BAM or a CRAM) are read through an index the viewer builds from them. The viewer never sends the `.bai`, `.crai` or `.csi` beside the reads: a stale one makes igv.js seek to the wrong places, and reads silently go missing from the view. It does not change those files.

- **Built per version of the file.** A version is the file's device, inode, size, mtime and ctime. While a version stays in the cache it is built once (eviction, a removed temporary file, or two processes starting at once can trigger another build). A normal write or rename moves the ctime, and no user can set it, so a rewrite of the same size with its mtime put back is still a new version. A same-size rewrite through a writable memory map leaves device, inode, size, mtime and ctime unchanged and is not detected by the viewer: the kept index stays in use until the file's metadata changes or the cache entry is removed. The viewer starts the build in the background when it starts (`og view serve`, and the live site for each run), one build at a time, once the file's last change is 2 seconds old. A change time later than the clock counts as a change when the viewer first sees that version: a BAM or CRAM build starts about 2 seconds after that, while a small VCF is served at once and the 2-second age only decides whether its built index is kept in the cache. Server startup and config requests start a build: a request for the reads or their index never does. htslib builds it, the same code as `samtools index`, from the bytes of the open file. A CRAM's `.crai` needs no reference.
- **The reads wait; the rest works.** While the build runs, the reads track is left out, and the page says how far the build is ("preparing the reads index (n%)"). The page asks again every 5 seconds and adds the reads when the index is ready; if the session expires or the server refuses the configuration, polling stops and the page shows why. Reads are never shown through a partial index or through a stale `.bai`, `.crai` or `.csi` beside them (subject to the writable memory-map limit above).
- **What it costs.** On a synthetic BAM of one tenth of a 30x genome (3.3 GB), the build took 35 to 45 seconds with 4 threads, and 216 seconds once when other jobs kept the disk busy. That is about 6 to 8 minutes for a 30x BAM on a quiet machine, once per version of the file. A CRAM build is one read of the file.
- **Where it is kept.** In the per-user cache folder: `~/Library/Caches/owngenome/reads-index` on macOS, `$XDG_CACHE_HOME/owngenome/reads-index` (else `~/.cache/owngenome/reads-index`) elsewhere. The folder is private (mode 0700), outside the run folder, and keeps up to 1 GiB of indexes (the least recently used go first; a single index larger than 1 GiB is kept alone). A later start finds the index there with one `stat`.
- **When the reads change.** The URLs of the reads and of their index carry a generation, a hash of the version. After a change, both answer 409 and the page says to reload; the reload builds the index of the new version.
- **What is refused.** Reads no index can be built for (not sorted by coordinate, or not BAM or CRAM) and a file that ends before its end-of-file marker (cut short, or still being written) are left out, and the page says why.
- **A stale index beside a BAM is named.** When the `.bai` beside a BAM (up to 256 MiB) has htslib's per-reference counts and they differ from the build's, the page says the file beside the BAM does not match it. A valid index from another tool can differ byte for byte, so the viewer makes no such claim from the bytes alone.

A VCF is read in pieces through a `.tbi` the viewer builds in memory from that VCF. The viewer never sends the `.tbi` or `.csi` beside a VCF, which may be stale or belong to another file, and it does not change them. A VCF with only a `.csi` beside it gets a built `.tbi` too, when one can be built.

- **Building takes time.** The first view of a VCF reads all of it once. For a calls VCF that takes seconds. A multi-GB gVCF passed with `VCF=` can take a minute or more: one 2.23 GB gVCF took 55 to 85 seconds on our test machine. The viewer keeps the last 8 indexes it built. It builds again after one of them is dropped, after an answer finds the VCF changed, and for a VCF changed less than 2 seconds before its build started or during it. It never keeps a refusal: a VCF no index can be built for is read again on every request. One build runs at a time in a server: on the live site, a cold build delays the other runs' viewers until it ends. A request for the reads or the reference reads no VCF.
- **A changed VCF needs a reload.** The URLs of a VCF and of its index carry a generation: a hash of the bytes the index was built from. While it builds the index, the viewer records a SHA-256 of each 1 MiB block of the VCF, from the same read. The digests cover exactly the bytes the index parser read: a request whose VCF grows or shrinks between the moment the request opened it and the end of the build gets no build (503), and the next request builds again. A request never gets a prefix of the file under the generation of the whole file. For each answer the viewer reads the whole blocks that hold the range into memory, hashes them, and sends the range from that same buffer only if each of those blocks matches the build. Otherwise the answer is 409 ("reload the page") and the build is dropped, so the next request builds the index again. This holds for any write: in place, through a shared mapping, or within one tick of the clock, on any filesystem. An answer checks only its own blocks: when another block changed, an answer whose blocks did not is still sent, and the change is found by the first answer that reads a changed block. The file's device, inode, size, mtime and ctime only find a kept build quickly; they prove nothing. A reload builds again when the VCF's metadata changed; after a change that left it as it was (a shared mapping), the first answer that reads a changed block drops the build. igv.js does not retry a failed request: the track fails, and the page says to zoom in (413) or to reload (any other failure, such as 404, 409 or 503).
- **What this costs and what it cannot do.** A build reads the whole VCF once; a refusal reads it twice, on every request, because it is never kept. Each answer, and each HEAD, reads and hashes the whole blocks that hold its range: at most 17 blocks for a 16 MiB range, plus a send buffer of up to 1 MiB. Kept indexes, concurrent requests and the live site's config add to that. The generation is 64 bits of a hash of the size and the block digests. A page keeps the index it fetched: after the VCF changes, the next range it asks for answers 409, and only a reload shows the new records. A reload builds again only when the VCF's metadata changed. A write that leaves it as it was (through a shared mapping) is found only by an answer that reads a changed block: until then a reload gets the kept index, and a new record in a region that index does not list is not shown. The viewer writes nothing beside the VCF.
- **A VCF no index can be built for** (not bgzipped, not sorted, or with a position past what a `.tbi` can hold) is loaded whole when it is at most 16 MiB as stored. igv.js then reads it in one request and keeps every record in the page's memory. In our measurement, a 16 MiB gzip VCF of synthetic calls (68 MB of text, 773,000 records) took 445 MB of the tab's JavaScript heap, and the heap grew in step with the file. A VCF that compresses better takes more. A larger one is left out, and the page and `og view serve` say why, without quoting the file. The server refuses an answer of more than 16 MiB of any VCF, whole or as a range (413). igv.js asks for each chunk of the index in one range, so an indexed view whose chunk would be larger gets 413, and the page says to zoom in. igv.js joins chunks only up to 5 MB. It also shows the variants of an indexed VCF only in views no wider than the genome length divided by the file size, times 10,000: views that hold about 10 kB of the file on average (about 0.7 Mb for a 42 MB whole-genome VCF). On a public whole-genome truth VCF (GIAB HG002 v5.0q), even views of whole chromosomes, asked for directly, needed at most 3.3 MiB in one range, and on a real VEP-annotated 30x whole-genome VCF (1.2 GB) at most 4.8 MiB: igv.js's own 5 MB join limit plus one block. A VCF the viewer cannot read right now (it changed during the read, or a read failed) is never loaded whole: its requests answer 503, and the index is built again after a reload. When all three builds a config tries find it so, its track is left out and the page says to reload in a moment, without naming the file. A range that starts past the end of a VCF answers 416 and builds no index. A refusal to index is given only when a second read of the VCF gives the same bytes, and it is never kept: a VCF repaired after a refusal, even through a shared mapping, shows on the next load. Zooming in cannot help when one chunk of the index is itself larger than 16 MiB.

The command needs `og` built for this machine (`scripts/setup.sh --og`; on macOS that is the native build `bin/og` picks), but no `python3` and no Docker. The first run downloads igv.js (version 3.8.10, the `IGV_JS_VERSION` line in `versions.env`) into `GENOME_DIR/tools/igv.js-3.8.10/` and checks its sha256. After that it needs no network.

## Privacy

Nothing is uploaded:

- The server (`og view serve`) listens on `127.0.0.1` only. Other machines on your network cannot reach it.
- It has no login and no token. Every account on this computer can reach `127.0.0.1`, so while the viewer runs, anyone logged in to the same machine can read the sample through it. On a shared machine, stop it when you are done.
- It serves only the page, igv.js and the files listed above. It sends nothing else from `GENOME_DIR`.
- Every response carries a Content-Security-Policy that lets the page talk to this server and nowhere else. igv.js has features that call outside services: the genome list and gene-name search on igv.org, and BLAT. The browser blocks those calls. The viewer turns off the genome list, which igv.js would otherwise fetch at start.
- It refuses a request whose `Host` header is not `127.0.0.1` or `localhost`. That stops a web page from reaching the server through a domain name that points at your own machine.
- It refuses a request a proxy forwarded (one with a `Forwarded`, `X-Real-IP` or any `X-Forwarded-*` header, such as `X-Forwarded-For` or `X-Forwarded-Port`; the live site refuses the same headers) with 403. Without a password, a reverse proxy in front of the viewer would hand the sample to anyone who reaches the proxy. An ssh port forward adds no such header, so it keeps working.

The only download is igv.js itself, once, from jsDelivr's copy of the npm release. It is checked against the pinned sha256 before use.

## On a remote machine

If the data and the pipeline are on another machine (a server, a NAS), run the viewer there and forward the port over ssh from the computer you browse on:

```bash
# on your computer: forward local port 8765 to the remote machine's 127.0.0.1:8765
ssh -N -L 8765:127.0.0.1:8765 user@remote-machine

# on the remote machine (a second ssh session)
GENOME_DIR=/path/to/data ./scripts/owngenome-view.sh your_name chr17:43045000
```

Then open `http://127.0.0.1:8765/` on your computer. The report's links work the same way. The reads travel inside the ssh connection, and only the ranges igv.js asks for. Do not expose the port any other way: the server has no login, so anyone who can reach it can read the sample. It refuses requests that come through a reverse proxy for that reason.

## From the live site

`scripts/owngenome-live.sh` starts the [live site](live-site.md) with the viewer: each run has it at `/runs/<run>/viewer/`, behind the site's password, and the report the site serves points its Viewer links there. The site's viewer (`rust/crates/og-live/src/viewer.rs`) uses the same page and the files `owngenome-view.sh` picks by default (the run folder's BAM or CRAM, its VCF and its SV VCF, each with the index the viewer builds for it, and `REF_FASTA`). The `READS`, `VCF`, `SV_VCF`, `ALIGN_DIR` and `VCF_DIR` overrides do not apply there, and a reads track whose file is a symlink out of `GENOME_DIR` is left out, as is a VCF that is such a symlink. A VCF whose `.tbi` or `.og-index` marker is such a symlink is left out too: the viewer never reads those files, but the site keeps that stricter rule. The first start downloads igv.js the same way. `OWNGENOME_LIVE_VIEWER=off` starts the site without it.

On the genome map, zoom below 50 kb and press **R** or select **See the reads**. The **Reads** gauge opens a 2 kb view. A finding's map card also offers **See the reads**, centred on its position with 50 bases on each side. The panel otherwise starts at the nearest open finding in view, or at the view itself. Moving the map updates the viewer's locus. Alignments are visible up to 50 kb.

Back follows the map's history. Moving the map creates no extra history entry for the iframe, and the Reads gauge adds one camera view. Resizing the viewer keeps the requested locus. Once you pan, zoom or type a locus inside the viewer, a resize keeps your place instead, until the map moves again.

The panel takes the place of the In view table. Press **Esc**, including from inside the viewer, or select **Back to the map** to close it. Focus returns to the map at the same view. Closing the panel clears its previous locus, title, and link to the full viewer. **Open full viewer** opens that locus in a new tab. A closed result has no reads button, and closing an opened result removes its reads panel. When the viewer is off, the panel shows the server's reason. The static demo explains that it has no viewer.

The live viewer allows framing only by the same origin: it sends `frame-ancestors 'self'` and `X-Frame-Options: SAMEORIGIN`. Live pages allow `frame-src 'self'`. Other routes keep `frame-ancestors 'none'` and `X-Frame-Options: DENY`. The standalone local viewer keeps its original policy, which blocks all framing.

This differs from the local viewer in one way that matters: the reads now cross the network, to whatever browser logged in. Only the byte ranges igv.js asks for travel, and only after the login, but they are the sample's reads. Off loopback, use TLS (`--tls-cert` and `--tls-key`, or a proxy that ends TLS), or keep the site on loopback and forward it over ssh. Opening the viewer writes one row in the site's access log; the byte ranges write none.

## Output

Nothing is written to the run folder. On the first run igv.js is downloaded into `GENOME_DIR/tools/`, and the viewer keeps its built reads indexes in the private per-user cache folder (`~/Library/Caches/owngenome/reads-index` on macOS, `$XDG_CACHE_HOME/owngenome/reads-index` or `~/.cache/owngenome/reads-index` elsewhere, capped at 1 GiB; a single index larger than 1 GiB is kept alone). Stop the viewer with Ctrl-C.

## Runtime estimate

The server starts at once. How fast a view loads depends on the disk and the read depth: igv.js reads only the part of the BAM or CRAM under the view.

## Tested by

`rust/crates/og-live/tests/port_viewer.rs`, in the Guard job `chrome`, on a synthetic sample it writes itself (a random 3 kb reference, 30 reads, one variant, one deletion). It checks that:

- the page's config names the sample's files and the locus, and a locus that is not on the reference, or ends before it starts, is refused;
- Manta's diploid SVs come before step 22's consensus;
- the server listens on 127.0.0.1 and not on the machine's other address;
- it answers byte ranges of the BAM exactly, and refuses unknown paths, a foreign `Host` and a forwarded request;
- the index of each VCF is built from that VCF: a stale `.tbi`, a `.csi` of another file, or a `.csi` alone beside it is never sent, on `og view serve` and on the live site;
- the index of the reads is built from them: a stale `.bai` beside a BAM is never sent on `og view serve` or on the live site, a stale `.crai` beside a CRAM is never sent on `og view serve`, and htslib finds every read through the index that is sent; a BAM rewritten in place with its size and mtime kept gets a new index, and the old URLs answer 409; a cut-short or unsorted BAM is left out with the reason; while the index builds, the reads are left out with a note and their index answers 503; the live site starts the build when it starts; and only a `.bai` whose htslib counts differ is called stale;
- a VCF replaced while a page is open is never read through the old index (409), and a reload gets the new VCF and its index;
- a VCF touched while its index is built is never loaded whole, and the next build is used;
- a VCF no index can be built for is loaded whole at 16 MiB and left out, with the reason, at one byte more;
- a VCF changed less than 2 seconds before its build started is built again on the next request;
- in headless Chrome, igv.js starts on the config, the policy blocks nothing it needs, and it reads the BAM, its index, the reference and the VCF through the served index; a VCF loaded whole shows its variants, and a VCF left out shows its reason. A control with an empty igv.js must not reach that state.

`rust/crates/og-browser/tests/rv_viewer_shell.rs`, in the same job, checks the page itself in headless Chrome, at 1440x900 and on a 390x844 phone, with igv.js started on a synthetic reference and VCF. The page is dark, one `h1` names the sample, one `main` holds the error box and igv.js, and the page says what search takes. On the phone the page is no wider than the screen. When `config.json` answers 500, the error box has `role="alert"`, says what failed and what to check, and offers Try again, which starts the viewer once the server answers. A stub serves the page with the policy of `og view serve`, and the test keeps that policy equal to og-live's.

The browser checks also measure the contrast of the igv.js search input and variant track label. At 600x260 and 900x260, the variant track must fit without vertical scrolling.

`tests/test_owngenome_view.sh` checks the script with `og`: igv.js is the release `versions.env` pins, with its sha256, and the script sets no pin of its own; it prints the address, picks Manta's SV VCF, refuses a foreign `Host`, a forwarded request and a reversed locus, and never calls `python3`.

`rust/crates/og-render/tests/port_live_switch.rs` (`every_findings_table_ends_each_row_with_a_viewer_link`) checks that every findings table of the report ends with a Viewer cell that links each row to its position, with the note under it; a control with the links taken out must fail that check for every table.

`rust/crates/og-browser/tests/live_map.rs` (`live_site_genome_viewer`) checks the live site's viewer on the same sample: the login, the policy, the byte ranges, the files it refuses, the report's links pointed at the site, the access log, a BAM symlinked out of `GENOME_DIR`, a site started without the viewer, and the page in headless Chrome.

## Notes

- **The report links assume port 8765.** With another `OWNGENOME_VIEW_PORT`, type the locus into the viewer yourself. On the live site the links go to the site's viewer, whatever its port.
- **CRAM** is decoded in the browser against the same reference. It must be the FASTA the CRAM was written with.
- **Gene names** are not searchable (see Privacy). Use the coordinates the report shows.
- igv.js is MIT-licensed. Reference: Robinson JT, Thorvaldsdottir H, Turner D, Mesirov JP. igv.js: an embeddable JavaScript implementation of the Integrative Genomics Viewer (IGV). *Bioinformatics* 39(1), btac830 (2023). https://doi.org/10.1093/bioinformatics/btac830
