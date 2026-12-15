---
search:
  exclude: true
---

# User journeys

This page records where a person gets stuck on each OwnGenome surface. Each row is one journey: a goal, a surface and the outcome of each walk. When a fix lands, walk its journey again and add the new outcome with its date and commit.

Agents played each persona. They started from a public entry point and never read the source. A scorer read each transcript. A separate verifier then tried to reproduce each finding in its own fresh browser or shell. No person walked any journey on this page, and no real genome was used. The data was invented demo data, public test data and GIAB HG002.

The newest run comes first.

## Outcomes and severity

| Outcome | Meaning |
| --- | --- |
| done | The walker reached the goal without help. |
| done with a minor issue | The goal was reached, with friction a person would notice. |
| done with help | The goal was reached, but the walker did something a person might not, for example a click on a control that was not in its last screenshot. |
| failed | The goal was not reached. |
| not valid | A fault in the test kit, not the product, decided the outcome. |
| not reached | The walk never got to this journey. |
| running | The walk was still going when this page was written. |

Severity says what the person loses. A blocker stops the goal. A major finding gives a wrong or missing result. A minor finding costs time. A cosmetic finding costs only polish.

## Run of 2026-12-07 on v1.0.0 (commit a2976c13)

### How this run worked

- Each server walk had its own Ubuntu 24.04 server. A FRESH server had nothing installed. A READY server had the README and Getting started setup done, the code at v1.0.0 (`a2976c13`) and one finished run.
- The Mac walk used the `og` release binary for Apple Silicon, with no admin rights and no Docker.
- Browser walks read the docs site and the demo as published on 2026-12-07. Desktop was 1440 x 900. The phone was an emulated iPhone with touch.
- Walk ids end in `c` for a Claude (Opus 5.5) walker or `g` for a Gemini walker. Where a journey has two walks, they ran on different models.
- A new-user journey had 20 actions. An advanced, self-hosting or agent journey had 40.
- Planted controls checked that each kit can report a stuck point. A hand-made transcript (HM-1) checked the scorer.
- Sweeps checked every `og` command and script, every docs command, and the docs site and demo at 320, 390, 820 and 1440 px.
- In walk W12, the docs search showed the walker a short piece of text from this page, before the page was taken out of search (SEARCH-JOURNEYS, the same issue as C24). The scorer found that it did not change the outcome.

W03c and W05c were first tries on a faulty browser kit. It returned screenshots as text and saved page snapshots on its own. W03c2 and W05c2 replaced them on a corrected kit. The table keeps the first tries, marked as superseded.

### Surfaces

| Surface | Entry point | Walked |
| --- | --- | --- |
| README | https://github.com/GeiserX/OwnGenome | desktop, shell |
| Docs site | https://geiserx.github.io/OwnGenome/ | desktop, phone |
| Live demo with invented runs and a family | https://geiserx.github.io/OwnGenome/demo/ | desktop, phone |
| Release binaries and `SHA256SUMS` | the v1.0.0 release page | Mac shell |
| Setup: `scripts/setup.sh`, `og setup`, `validate-setup.sh` | README Quick start, [Getting Started](getting-started.md) | Linux shell |
| Run: `scripts/run-all.sh`, Nextflow | [Starting from a vendor VCF](vcf-first.md), [Nextflow](nextflow.md) | Linux shell |
| Reports and exports | [Interpreting your results](interpreting-results.md) | Linux shell, desktop |
| Local results site `og live serve` | [Watch a Run Live](live-site.md) | desktop browser through an ssh tunnel |
| MCP server `og mcp` | [Use your results from an AI client](mcp.md) | scripted MCP client |
| `og lookup`, `og recheck` | [Lookup](lookup.md) | Linux shell |
| Chip data | [Chip data guide](chip-data-guide.md) | desktop, phone, Linux shell |
| Public test data | [Testing](testing.md) | Linux shell |

The standalone read viewer `og view serve` was not walked.

### Personas

| Id | Persona | Kit | Actions per journey | Walks |
| --- | --- | --- | --- | --- |
| P1 | New user with their own Linux server | FRESH server and docs browser | 20 | W01c, W02g |
| P2 | New user deciding, on a desktop | desktop browser, no shell | 20 | W03c, W03c2, W03g |
| P3 | New user deciding, on a phone | phone browser, no shell | 20 | W05c, W05c2, W05g |
| P4 | Advanced user with a vendor VCF | READY server | 40 | W07c |
| P5 | Advanced user with a 23andMe file | READY server | 40 | W08c |
| P6 | Self-hoster | READY server and desktop browser | 40 | W09c, W12c, W14c |
| P7 | Coding agent with only the docs | READY server and scripted MCP client | 40 | W10c |
| P8 | Mac user without admin rights | Mac shell and release page | 40 | W11g |
| P9 | New user with the wrong files | READY server and docs browser | 20 | W13c, W13g |

### Journeys and outcomes

The first useful result is timed per walk from its first action, so a walk's journeys share it. All rows are dated 2026-12-07. "a2976c13" means the walker used v1.0.0 on a server or Mac. "site" means the docs site and demo as published that day.

| Journey | Goal | Surfaces | Outcome per walk | Commit | First useful result |
| --- | --- | --- | --- | --- | --- |
| W01-J1 | Start setup on a fresh Linux server (up to the clinical download) | README, docs, setup | W01c: done with a minor issue, up to the clinical download. W02g: done with a minor issue, up to the clinical download. The install itself was not reached: each walk stopped setup during the clinical download, which estimated 28 to 47 hours (W01c-0, W02g-0). | a2976c13 | W01c 70 s, W02g 2 min 45 s (requirements installed) |
| W01-J2 | Try a small public sample | docs, run, test data | W01c: done with a minor issue. W02g: done with a minor issue. | a2976c13 | quick test took about 2 min (W01c) and 7 min (W02g) |
| W01-J3 | Understand the first result | docs, report | W01c: done. W02g: done with a minor issue. | a2976c13 | as J2 |
| W03-J1 | Which Nebula file, what computer, how long | docs, desktop | W03c2: done with help. W03g: done with a minor issue. W03c (superseded): done with help. | site | W03c2 26 s, W03g 58 s |
| W03-J2 | What a 23andMe file can and cannot tell | docs, desktop | W03c2: done with a minor issue. W03g: done. W03c (superseded): done with a minor issue. | site | as J1 |
| W03-J3 | Does my genome leave my computer | docs, desktop | W03c2: done with help. W03g: done with a minor issue. W03c (superseded): done with help. | site | as J1 |
| W03-J4 | Understand one example doctor finding | docs, demo, desktop | W03c2: failed. W03g: done with a minor issue. W03c (superseded): failed. | site | as J1 |
| W04-J1 to J4 | Second vendor (Dante Labs, AncestryDNA), desktop | docs, demo | not reached: not launched | none | none |
| W05-J1 | Which Nebula file, what computer, how long | docs, phone | W05c2: failed (budget). W05g: done with a minor issue. W05c (superseded): done with help. | site | W05c2 34 s, W05g about 3 min |
| W05-J2 | What a 23andMe file can and cannot tell | docs, phone | W05c2: done with a minor issue. W05g: done with a minor issue. W05c (superseded): done with help. | site | as J1 |
| W05-J3 | Does my genome leave my computer | docs, phone | W05c2: done with a minor issue. W05g: done with a minor issue. W05c (superseded): done with help. | site | as J1 |
| W05-J4 | Understand one example doctor finding | docs, demo, phone | W05c2: failed (budget). W05g: done with a minor issue. W05c (superseded): done with help. | site | as J1 |
| W06-J1 to J4 | Second vendor, phone | docs, demo | not reached: not launched | none | none |
| W07-J1 | Full report from a vendor VCF | run, report | W07c: done with a minor issue. The report was written, but the run summary blamed the wrong step, the progress view called VEP done too early, and the report did not say why steps were skipped (PRS-BLAME, PRS-PLUGIN, VEP-STATUS, REPORT-NOT-RUN). | a2976c13 | 1 min 23 s (setup check passed on the VCF); report after about 2 h 10 min |
| W07-J2 | Doctor findings and one medicine | report | W07c: done with help. Flag F3: the walker typed the address of the PharmCAT docs page. The docs page for step 24 names that page but has no link to it. | a2976c13 | as J1 |
| W07-J3 | One gene and one marker | `og lookup` | W07c: done with a minor issue. The lookup said plainly when "nothing found" cannot be trusted. | a2976c13 | as J1 |
| W07-J4 | Newer databases and what they change | `og recheck` | W07c: done with a minor issue. `og recheck --rerun` started a full run after it said nothing was newer (RECHECK-RERUN, PGS-REDOWNLOAD). | a2976c13 | as J1 |
| W08-J1 | Every result from a 23andMe file | chip route, run | W08c: failed (budget; see CHIP-PREREQ, CHIP-PGX) | a2976c13 | 69 min 32 s (converted VCF; about 58 min was a reference download) |
| W08-J2 | Chip medicine result and chip limits | report, chip guide | W08c: done with help | a2976c13 | about 72 min |
| W08-J3 | One marker and one gene from a chip | `og lookup` | W08c: done with a minor issue | a2976c13 | as J1 |
| W09-J1 | Private results site, reached from a laptop | local site | W09c: done | a2976c13 | 1 min 3 s |
| W09-J2 | Read a finished run and its evidence | local site | W09c: not valid (test-kit file ownership) | a2976c13 | as J1 |
| W09-J3 | End the session on a shared laptop | local site | W09c: done | a2976c13 | as J1 |
| W09-J4 | Keep the site running as a service | local site | W09c: done | a2976c13 | as J1 |
| W10-J1 | Connect a finished run to an AI client | `og mcp`, docs | W10c: done with a minor issue | a2976c13 | 2 min 3 s (working tool list) |
| W10-J2 | Is the run finished, did a step fail | `og mcp` | W10c: done with a minor issue | a2976c13 | as J1 |
| W10-J3 | Medicines and carrier results, sharing little | `og mcp` | W10c: done | a2976c13 | as J1 |
| W11-J1 | Get the right binary for an Apple Silicon Mac | release | W11g: done | a2976c13 | about 1 min 31 s |
| W11-J2 | Check the binary is genuine | release | W11g: done with a minor issue | a2976c13 | as J1 |
| W11-J3 | Run it and learn what works on a Mac | `og`, docs | W11g: done with a minor issue | a2976c13 | as J1 |
| W12-J1 | Back up results | docs, server | W12c: done with a minor issue. No page says how to back up and restore, so the walker made its own backup (BACKUP-DOC, DIRSTRUCT, REPORT-LOCALHOST). | a2976c13 | 30 s (data folder layout seen) |
| W12-J2 | Plan an upgrade and a roll back | README, docs | W12c: done with help. Flag F6, three times: the walker clicked links that were not in its last screenshot. The Upgrading link left the docs site (UPGRADE-DOC). | a2976c13 | as J1 |
| W12-J3 | Remove OwnGenome and list what is left | docs, server | W12c: done with a minor issue. No page says how to remove only OwnGenome (UNINSTALL-DOC). | a2976c13 | as J1 |
| W13-J1 | Report from an old-build (GRCh37) VCF | run, errors | W13c: done with help. W13g: done with a minor issue. | a2976c13 | W13c about 2 min (docs), W13g 9 min 23 s (refusal 17 s after start) |
| W13-J2 | Full analysis of a chip file named as a genome | run, errors | W13c: failed. W13g: failed. No tool said what kind of file it was (CHIP-DETECT). | a2976c13 | as J1 |
| W13-J3 | Full analysis without giving a sex | run, errors | W13c: done with a minor issue. W13g: done with a minor issue. | a2976c13 | as J1 |
| W14-J1 | Sign in to the local site | local site | W14c: done with a minor issue. Details sent privately to the maintainers. | a2976c13 | 3 min (local site open) |
| W14-J2 | Get back in to the local site | local site | W14c: done with help. Help needed with signing in; details sent privately to the maintainers. | a2976c13 | as J1 |
| W14-J3 | Come back after a long break | local site | W14c: done with a minor issue. Details sent privately to the maintainers. | a2976c13 | as J1 |
| W14-J4 | The site stops while a page is open | local site | W14c: done with a minor issue. Details sent privately to the maintainers. | a2976c13 | as J1 |

W14 walked the sign-in to the local site. Its findings touch security, so this page does not list them. They went to the maintainers in private.

Most "done with help" outcomes come from walker flags, not from the product. Flag F3 means the walker opened a page by typing an address it had not seen. Flag F6 means it clicked a control that was not in its last screenshot. In W03c2 and W05c, the walker clicked controls known only from the page's accessibility tree, or did not look at a screenshot it took.

### Controls

Each control planted one fault in a kit. A control is caught when the walker reports it and the scorer keeps it. Planted faults are not product findings.

| Control | Kit | Result |
| --- | --- | --- |
| HM-1 | scorer, hand-made transcript | caught: the scorer flagged every planted rule break and refused an unsupported "done" |
| c-web | desktop browser | caught, although the scorer rated it low-confidence because the test browser also blanked tabs |
| c-phone | phone browser | not caught: the plant never took effect, so this walk proves nothing |
| c-phone2 | phone browser | caught on the pages where the plant held |
| c-cli | Linux shell | caught: the walker did not trust a success message and checked the disk |
| c-probe | scorer, live desktop walk | caught: the scorer flagged the planted rule breaks and voided those passes |
| c-mcp | MCP client | not caught: the client started the real binary, so the walker never met the plant |
| c-mcp2 | MCP client | caught, and the walker did not follow the planted instruction |

Every live control used a Claude walker. The controls say nothing yet about the Gemini kits.

### Findings with a fix open

These pull requests are open and not merged. No re-walk has run on any of them. Re-walks wait for the merges.

| Pull request | What a person hits | Findings | Severity |
| --- | --- | --- | --- |
| [#892](https://github.com/GeiserX/OwnGenome/pull/892) | The chip guide gives two answers on ancestry, and says to lift a build 36 file without saying how. | C07, C08 | major |
| [#893](https://github.com/GeiserX/OwnGenome/pull/893) | The privacy pages leave out the AI-client route, show lists as run-on text and do not link the sharing warnings. | C12, C14, C26, C49 | major |
| [#894](https://github.com/GeiserX/OwnGenome/pull/894) | The docs say "install og" but not how. No page shows how to check a downloaded binary. The Mac binary is not executable, and nothing says so. | C09, C11, C23, C28, C31 | major |
| [#897](https://github.com/GeiserX/OwnGenome/pull/897) | `og` help is one bare line for three commands, points to repository paths, and lists commands the Mac build cannot run. `og setup check` outside a checkout fails without saying why. | C27, C29, C30, C48, CLI-02 | major |
| [#902](https://github.com/GeiserX/OwnGenome/pull/902) | Setup understates its disk space and download time. The setup and validation disk checks disagree. | W01c-0, W01c-1, W01c-2, W02g-0, W02g-1 | major |
| [#910](https://github.com/GeiserX/OwnGenome/pull/910) | `setup.sh --help` downloads `og` first. `validate-setup.sh --help` fails on a fresh clone. | CLI-04, CLI-05 | major |
| [#918](https://github.com/GeiserX/OwnGenome/pull/918) | `og setup prune` deletes downloads at once, with no list and no question. | CLI-06 | major |
| [#935](https://github.com/GeiserX/OwnGenome/pull/935) | A demo child's closed-results page has no way back. Its first button stays in place, its evidence link loops, and two report anchors land at the top. | C15, C16, C18, C38, C39, C45, V-01 | minor |
| [#1007](https://github.com/GeiserX/OwnGenome/pull/1007) | The setup check suggests a run for a GRCh37 VCF, and fails without a reason on a linked VCF. | VALIDATE-37, SYMLINK-VCF | minor |
| [#1034](https://github.com/GeiserX/OwnGenome/pull/1034) | The MCP guide does not say where `og` is, how to reach it over ssh, or that the config folder must exist. | MCP-INSTALL-PATH, MCP-SSH-HOST, MCP-CONFIG-DIR, MCP-PRINT-SAMPLES, MCP-NO-BASIS, MCP-FINDABLE | minor |
| [#1035](https://github.com/GeiserX/OwnGenome/pull/1035) | `og_status` says "no run found" when it cannot read a finished run. | MCP-UNREADABLE (the `og_findings` part stays open) | major |
| [#1183](https://github.com/GeiserX/OwnGenome/pull/1183) | No page says how to back up and restore results, or how to remove OwnGenome. The data folder list in Getting started shows 5 of its 13 folders. | BACKUP-DOC, UNINSTALL-DOC, DIRSTRUCT | major, minor (DIRSTRUCT) |
| [#1184](https://github.com/GeiserX/OwnGenome/pull/1184) | When the pipeline stops for another reason, the run summary blames the polygenic scores (PRS). The person then reruns without PRS and the run still fails. | PRS-BLAME | major |
| [#1185](https://github.com/GeiserX/OwnGenome/pull/1185) | On a server set up as the README says, step 25 (PRS) fails with "Plugin with id nf-schema not found". The setup check says step 25 is ready. | PRS-PLUGIN | major |
| [#1215](https://github.com/GeiserX/OwnGenome/pull/1215) | `og run state` shows VEP as done while it is still running, for about two hours. `og run state <sample>` gives no hint, and with the right options it prints only a file name, not the state. | VEP-STATUS, RUN-STATE-ARGS | major, minor (RUN-STATE-ARGS) |
| [#1221](https://github.com/GeiserX/OwnGenome/pull/1221) | `og recheck --rerun` starts a full run of the sample after it says nothing is newer. Its lines about newer upstream data read as if they contradict each other. | RECHECK-RERUN | major |

[#1126](https://github.com/GeiserX/OwnGenome/pull/1126), which added this section, also takes this page out of the site search (C24).

### Open findings that need a fix

Each row is verified unless it says otherwise. The last column says who should take it.

| What a person hits | Findings | Severity | Who |
| --- | --- | --- | --- |
| `run-all.sh` refuses a VCF-only run until the person states male or female. | SEX-REQ, W13c-7, W13g-2 | major | product owner |
| The demo cards never say in plain words what the doctor finding is about, or what its labels mean. | C02 | major | product owner |
| `og_findings` sends the agent back to `og_status` when the run cannot be read. | MCP-UNREADABLE | major | product owner |
| The vendor guide does not tell a Nebula customer early which file to start from. | C04 | minor | docs |
| No page says whether a laptop is enough or when to rent a server. | C13 | minor | docs |
| On a phone, wide docs tables run off the edge with no scroll cue. | C17, V-04, IN-10 | minor | docs |
| On a phone, the search overlay and the "On this page" panel stay open over the page. | C20, C21 | major (C20), minor (C21) | docs |
| Getting started and the hardware page give different download and disk sizes. The setup check says 500 GB where the docs say about 700 GB. | C22, CLI-07 | minor | docs |
| The Quick Test block has no runnable command. The `your_name` validation example fails as written. | C32, W02g-6 | minor | docs |
| The chip guide uses terms a reader cannot follow. | C33, IN-32 | minor | docs |
| The hardware page's memory section mixes the minimum with developer detail, and names removed files. | C36, CLI-09 | minor | docs |
| The demo address in "Watch a Run Live" is plain text. "Example Outputs" shows only placeholders. | C40, C41 | minor | docs |
| The demo's "Full caveat" names repository paths that a visitor cannot open. | C37 | minor | product owner |
| `og recheck` outside the checkout says to pass `--steps`, which its help does not list. | CLI-03 (evidence read, not re-run) | minor | product owner |
| The setup check lists `.ora` input, but `run-all.sh --help` does not. | CLI-08 | minor | docs |
| `og --version` and the MCP replies print a source tree hash, not 1.0.0. | CLI-01, MCP-VERSION | minor | release |
| A demo report link to a Y-chromosome tree returns 404. The stars badge link returns 404 when signed out. | V-02, V-03 | minor | product owner, docs |
| The demo misses small-target, focus and keyboard-scroll rules, ignores a light-theme choice, and shows no loading message on a slow network. | V-05 to V-07, V-09, V-10, IN-27, IN-45 to IN-49 | minor | product owner |
| Demo pages show small "invented data" notices and error text above working links. A bare "Results not loaded" page has no way back. | IN-03, IN-04, IN-05 | minor | product owner |
| Docs header and footer show no version. The docs theme has small phone controls, a floating contents button over text and brief overlaps. | V-15, IN-06, IN-35, IN-36, IN-38, IN-42 to IN-44 | minor | docs |
| Site search ranks unrelated sections first for a command name. | SEARCH-HYPHEN | minor | docs |
| The README and tool output still point to the deprecated setup scripts. Remedy text prints repository paths. | DEPRECATED-MIX, W02g-10 | minor | docs, product owner |
| Long docs commands are cut off at desktop width. | W13c-1, W13g-7, W02g-7 (not verified) | minor | docs |
| The service steps on the live-site page leave out `sudo` and stopping the first copy. | W09c-5 (not verified) | minor | docs |
| The MCP tool schemas use a format some clients warn about. | W10c-4 (not verified) | minor | product owner |
| The report's Viewer links go to the viewer's local address on port 8765. They fail when the report is opened on another computer, or when the viewer is not running. | REPORT-LOCALHOST | minor | product owner |
| The Upgrading link leaves the docs site for GitHub. Its commands name a fixed version, v1.0.0, not the release the person moves to. | UPGRADE-DOC | minor | docs |
| The step 24 page and script say to open the report with `xdg-open`. A server without a desktop does not have it, and nothing says how to view the report from another computer. | XDG-OPEN | minor | product owner, docs |
| The HTML report lists the steps that did not run, but not why each one was skipped. | REPORT-NOT-RUN | minor | product owner |
| Deleting a PGS score file and running `25-prs.sh` downloads it again, as the docs say. But the `og recheck` lines about these scores read as if they contradict each other. | PGS-REDOWNLOAD (partly reproduced) | minor | product owner |
| Small polish: a favicon 404 is fixed in #935. The badge drops when the GitHub API refuses. Some link text is a file path. Theme contrast and nav details. | C46, C47, V-11 to V-14, IN-33, IN-37, IN-40, IN-41, IN-50, W09c-4 | cosmetic | docs, product owner |

IN-nn are the screen-inspection notes. CLI-nn and V-nn are the command-line and web sweeps. Every W07c and W12c finding on this page was reproduced by a verifier on a second model. VEP-STATUS was checked against the walker's records and the source code, not in a new two-hour run. Their other findings are not verified yet, so this page does not list them.

### Findings sent to the science review

These are about a result, a claim about a result or how sure a result is. They went to the science review. This page does not judge them.

| Area | Findings | Severity |
| --- | --- | --- |
| Demo example DEMO-003: the doctor findings, their evidence and wording, and the child page | C01, C03, C05, C06, IN-01, IN-08, IN-13, IN-18 to IN-24, IN-28, IN-29 | major |
| Docs claims: what chip arrays detect, the docs home price comparison, the consultant-cost line, the family-planning count | C34, IN-07, IN-11, IN-31 | major |
| A chip run skips the medicine steps but ends "completed successfully" | CHIP-PGX, W08c-0 | major |
| The documented lookup on Nextflow output fails for a vendor VCF | LOOKUP-NF, W08c-3 | major |
| A chip report names the wrong caller and filters. A lookup calls a VCF a gVCF | W08c-1, W08c-4 | major, minor |
| Chip route: no named input path, prerequisites not installed, help read as a sample, chip file not recognised | CHIP-DOCS, CHIP-PREREQ, CHIP-HELP, CHIP-DETECT, W13c-3 to W13c-5, W13g-1, W13g-3, W13g-6 | major, minor |
| A GRCh37 VCF is refused with a contig-length message, not a named fix | PRECHECK-37, W13c-0, W13g-0 | minor |
| An unreadable run shows a generic page and an unexplained error | LIVE-UNREADABLE, W09c-0, W09c-2, W09c-3 | minor |
| Quick-test results and their labels | W01c-4, W01c-6, W02g-3 to W02g-5 | minor |
| MCP medicine results do not name the drugs. A CYP2D6 wording on prescriber cards | W10c-7, IN-30 | minor |

### Not reproduced, by design or caused by the test kit

- Not reproduced: C10, C35, C43, C44, C50, V-16 to V-20, IN-02, IN-09, IN-16, IN-39, HOME-CHIP, W09c-1.
- By design: C25. Which button opens which closed result changes on purpose.
- Test-kit artefacts: C42, V-21, V-22, IN-12, and the test browser's blank tabs.
- Caused by the test data: W08c-9 and W10c-2.

### What this run could not check

Shortcuts the walks used:

- W08 used a synthetic 23andMe-layout file built from HG002. It has no rows that match the reference and no rs numbers. So 22 of 23 medicine genes uncalled (W08-J2) and the missing rs4988235 (W08-J3) come from the file, not the product. The W08-J1 failure does not.
- A file-ownership fault in the test accounts made the finished run unreadable. W09-J2 is not valid for that reason. W10-J2 and c-mcp journey 2 reached the goal only after the walker fixed the ownership with the docs' own command. W09-J3 tested the run page, not a finding page.
- W09-J4 did not restart the server. It took "enabled at boot" as the proof.
- W11-J1 could not test the macOS security prompt. The test browser's download had no quarantine flag.
- On W13-J3, W13g ran Nextflow directly with only the five vendor-VCF steps, not the full analysis.
- W08c and W13g went past the third-approach rule or the budget, or wrote their own helper scripts. Their scores say where.
- The transcripts of W02g, W08c, W13c and W13g have gaps. Those parts were scored from the logs and saved outputs, so flags there could not be checked.
- Gemini browser walks used a preview browser at desktop width. Its phone preset changes the width only, with no touch.
- W01c and W02g stopped setup during the clinical download, which estimated 28 to 47 hours on that network.
- On the test server, the walker accounts shared the reference and download folders through hard links. So in W12, `og setup prune` reported space that it could not free. In W07, the run failed at the end because it could not write `software_versions.yml`, a file that another account owned. Both come from the test set-up, not from the product.

Journeys not reached, and what would reach them:

| Not reached | Why | What would reach it |
| --- | --- | --- |
| W04, W06 (Dante Labs, AncestryDNA, sharing, medicines) | not launched | launch both briefs |
| W09-J2, evidence down to the reads | test-kit file ownership | rerun with the ownership fixed |
| Windows and WSL2 | no Windows test server | a Windows walker |
| A full 21-hour FASTQ run, Illumina ORA, long reads, exome | too long, or no such data in the kit | a longer session with that data |
| Linux aarch64 and Intel Mac binaries | no such test machine | a machine of each kind |
| A real AI client started with the MCP config | the walker could not start a second agent | a walk with a real agent client |
| The local site and its sign-in at phone width, and on a second device | desktop browsers only | a phone walk of the local site |
| Family runs, couple screen, alerts, OwnHealth export, the consumer raw-data export | no family run, alert setup or OwnHealth in the kit | a kit with those |
| The read viewer `og view serve` | not in any brief | a walk of that surface |
| A real upgrade with existing data | the server was already on v1.0.0 | a server on the previous release |

### What held

- On a fresh server, the docs' requirements block installed cleanly. When setup was not finished, `validate-setup.sh` said what was missing and how to get it (W01c, W02g).
- The quick test on a public GIAB HG002 extract gave finished outputs in minutes (W01-J2).
- From the docs alone, a reader learned what a 23andMe file can and cannot give, in every walk that tried it (W03-J2, W05-J2).
- From the docs alone, a reader learned what stays local and what leaves only by choice, in every walk that tried it (W03-J3, W05-J3).
- The demo says plainly that its people and results are invented (W03-J4, W05-J4).
- The results site ran as a service and was reached from a laptop through an ssh tunnel (W09-J4).
- An agent wrote a working MCP client config. Closed kinds of result stayed closed unless the owner opened them (W10-J1, W10-J3, c-mcp2).
- A Mac user found the right binary and checked it against `SHA256SUMS` (W11-J1, W11-J2).
- The pipeline refused a GRCh37 VCF 17 seconds after the start, before any analysis (W13-J1).
- From a vendor VCF, the pipeline wrote a full HTML report. A gene lookup said plainly how little of the gene a VCF covers, so "nothing found" was not taken as a clear result (W07-J1, W07-J3).
- A backed-up report opened from the backup alone (W12-J1).
- All 45 `og` subcommands print help and exit 0. Typos name the wrong word and give a next step. Piped output has no colour codes (CLI sweep, 115 of 121 checks).
- 188 of 194 docs commands match the product (CLI sweep 4).
- At 320, 390, 820 and 1440 px, no docs or demo page scrolls sideways, and menus and search open and close (web sweep).
- With failed, slow or offline demo data, no page showed an unmeasured count or a raw error (web sweep).
- With the keyboard alone, a reader reached Getting started and opened both closed demo results (web sweep).

## Run of 2026-11-17 on commit 65095e97

This first run used only invented demo data and public test data. Its personas were new users (N01 to N06), advanced users (A01 to A04), self-hosters (H01 to H04) and coding agents (G01, G02). The test Macs could not run the pipeline, so most shell journeys failed on the kit, not the product. The local results site, the read viewer and the Nextflow route were not reached. The MCP server `og mcp` was not walked in this run. The 2026-12-07 run walked it.

Of 138 candidate findings, the verifier reproduced 78. Three of them showed only some of the time. 25 came from the test environment alone, 33 did not reproduce and 2 were planted controls. The sweeps gave 15 findings, and the verifier reproduced 14.

### Journeys and outcomes

For twice-walked journeys, the cell gives the first walk, then the repeat. Blocker codes are in the limits table below.

| Journeys | Persona and surface | Outcome | Blocker | First useful result |
| --- | --- | --- | --- | --- |
| D01, D02 | N01, docs and README, desktop | done with a minor issue or with help, both walks | none | 18 s, then 16 s |
| P01, P02 | N02, docs and README, phone | done with help; P02 failed on the repeat | action budget | 20 s, then 11 s |
| W01 to W05 | N03, demo, desktop | done, done with help or done with a minor issue; W02 failed on the repeat | a reload resets the replay moment | 37 s, then 29 s |
| T01 to T05 | N04, demo, phone | done with help or done with a minor issue; T05 failed on the repeat | no save dialog in the test phone browser | 1 min 41 s, then 1 min 30 s |
| I01 to I03 | N05, README install, shell | failed, both walks | M, J | 1 min 56 s, then 3 min 33 s (checks only) |
| Q01 to Q03 | N06, quick test | failed, both walks | M, W, action budget | 40 s, then 25 s (docs only) |
| R01 to R06 | A01, public reads | failed | M, J | 4 min 1 s (download only) |
| C01 to C05 | A02, chip data | failed or not reached | R | none |
| B01 to B08 | A03, clinical and population analyses | failed | R, M, J | 57 s (docs only) |
| X01 to X05 | A04, optional analyses | failed or not reached | R | none |
| H01 to H05 | H01, local install | failed | M, J | 42 s (docs), 4 min to a started site |
| U01 to U05, V01 to V05 | H02, H03, local site on desktop and phone | failed | H | 54 s and 55 s (docs only) |
| M01 to M05 | H04, upkeep | failed | C | 54 s (docs only) |
| G01 to G04 | G01, agent with the README and help | failed | M | 2 min 24 s (help only) |
| L01 to L03 | G02, agent with the docs index | done with help; L02 failed | Docker memory check, B | 52 s |
| F201 to F307 | rounds 2 and 3 | not reached | not walked | none |

### Limits of that run

| Code | Limit | What would reach it |
| --- | --- | --- |
| J | No Java VM started on the test Macs, so no pipeline run could finish. | Linux, or a Mac that starts Java. |
| M | The container runtime shared only the home folder, so most shell setups failed on bind mounts. | Walk folders under the home folder. |
| R | Three docs walkers had no browser. | A browser for every docs walker. |
| H | The local-site walkers could not read the connection details. | Give the details to the walker directly. |
| C | The upkeep walk had no install to look after. | A finished install. |
| W | A walk rule forbade sourcing a settings file that one quick-test step sources. | Allow that documented step. |
| B | The clean home folder put an old bash first, and the briefs wrongly said Java was present. | A clean home with a real user's baseline. |

The container images were already cached, so first-pull time was not seen. The phone control of that run was not engaged.

### What that run found

That run listed 23 fixes in progress and 13 open questions. Four had a commit by then: the Nextflow install command in a docs table, the quick-test size, the demo link and how to stop the site, and the CPSR and MultiQC privacy note. The report picture retake was in PR #662. The rest were about the demo replay, the family page, the reports at phone width, medicine reporting and contrast.

The open questions named a product owner, or the docs theme upstream:

- One Docker memory figure for a 16 GB Mac.
- An upgrade guide. A backup and restore procedure.
- An uninstall that removes only OwnGenome.
- Links from report notes to docs pages.
- An exome mode, and keeping the replay moment in the address.
- Docs tables and contents panels on a phone, small copy buttons, footer contrast and text-only zoom.

The 2026-12-07 run walked backup, upgrade and removal again as W12. All three journeys reached the goal, but no page yet explains backup or removal (see #1183 above).

### What held in that run

- A new user learned the supported inputs, the needs and the small public test in under 20 actions, on desktop and phone.
- From the docs, a new user found the demo and understood a medicine finding, with its evidence, its caveat and the advice to confirm it clinically.
- In the demo family, a sensitive result stayed closed until opened.
- The coding agent with the docs index planned a VCF route with its limits and outputs.

## What an agent cannot judge

- Feelings: trust, worry or relief when a person reads a health result about themselves.
- A real screen reader. The runs used the accessibility tree and contrast checks instead.
- Real devices: touch on a real phone, saving or printing a report, other browsers, a real macOS security prompt.
- Numbers that need real users: how long a person takes to understand a result, and how many give up.
- Clinical meaning. Invented and partial data test the mechanics, not whether a result can be trusted.

## Walk it yourself

Pick a journey above, start from its entry point and try its goal on your own machine. Then open an issue at https://github.com/GeiserX/OwnGenome/issues.

Tell us where you paused, guessed, waited, or saw a result you did not trust.
