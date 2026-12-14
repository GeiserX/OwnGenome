# Why run locally?

## Cost Comparison

| Approach | Cost | What You Get | Data Privacy |
|---|---|---|---|
| **This pipeline** | $0 (free, open source) | Every step in the [pipeline overview](pipeline-overview.md#what-a-default-run-covers) | No step uploads your data (see below) |
| Clinical WGS interpretation | $500-5,000 | 1-page report, selected genes only | Lab retains your data |
| Nebula/Dante report | $0-200 (included/add-on) | Web dashboard, limited depth | Data on company servers |
| 23andMe Health | $229 | ~10 health reports from array data | Data shared with research partners |
| Genetic counselor consultation | $200-500/hour | Expert interpretation of specific findings | HIPAA-protected |

**The pipeline is complementary, not a replacement.** Use it for comprehensive self-analysis, then bring specific findings to a genetic counselor or physician for clinical interpretation.

## Privacy and Security

Your genome is the most permanent piece of personal data you have. Unlike a password, you cannot change it if it leaks.

**This pipeline keeps your data local:**

- No pipeline script sends your reads, alignments or variants anywhere, and the pipeline has no telemetry, analytics or tracking of its own. Every step runs its containers with networking turned off (`--network none`); only `setup.sh` gives a container network, to install data and the opt-in Cyrius.
- [Reference setup](00-reference-setup.md) downloads the databases and pulls the images once. After that, a run still makes the network calls below. None of these calls carries sample data.

**Your data leaves the machine only in these ways, and each happens only if you choose to:**

- **Imputation.** [Step 14](14-imputation-prep.md) and the [chip data guide](chip-data-guide.md#optional-imputation) prepare files for an imputation server. Uploading them is a separate step you take or skip.
- **An AI client connected to `og mcp`.** [`og mcp`](mcp.md) lets an AI client answer questions about your runs and your report. The server itself makes no network call. But every answer goes to the AI client, and from there to the client's model provider, which may keep it in its chat history. At the default level, `status`, an answer holds no finding: only run state, step names and the report's state. `og_status` also returns each sample's alias, and `--sample jane`, without an `ALIAS=`, uses the folder name as the alias, so pick a neutral alias such as `s1` if you do not want a name to reach the client. At the `findings` level an answer holds what your report says, and the server starts at that level only after you add `--acknowledge-disclosure` (or set it in the config file). [What leaves your computer](mcp.md#what-leaves-your-computer) says which results stay closed.
- **The live site opened to your network.** [`og live serve`](live-site.md) listens on `127.0.0.1` by default. If you [bind it to another address](live-site.md#deploy-it-on-a-server), every browser that logs in gets your results and the report, and the genome viewer sends it your reads. Without TLS they cross the network in clear.
- **A remote `OWNGENOME_LIVE_URL`.** This happens even when no live site on your machine listens beyond loopback. When [`OWNGENOME_LIVE_URL`](live-site.md) names another host, `run-all.sh` and the steps post the sample name and the run's progress to it over plain HTTP, with the ingest token as the password when one is set. Point it only at a host you control.
- **The raw-data export.** [Step 40](40-export-consumer.md) (opt-in) writes your genotypes in the 23andMe layout for genealogy and health services that read chip files. Uploading the file shares it with that service, under its own terms.
- **The report's haplogroup links.** The mitochondrial and Y haplogroup sections link to FamilyTreeDNA Discover and YFull with your haplogroup in the URL. Opening one of those links sends the haplogroup to that site.

### Before you share a result

The pipeline does not anonymise its outputs. A file can hold your sample name, the paths of your machine and the command lines of the tools that made it. The genotypes themselves can identify you and your relatives. Before you send a file to anyone, read [Before you share outputs](nextflow.md#before-you-share-outputs): it lists what the outputs hold and how to start from a neutral input.

### Network calls during a run

A run makes the network calls below, even after setup. None of them carries sample data.

The list was read from the scripts on 2026-10-05. The step containers have no network (`run_in` in `scripts/lib/common.sh`, and `--network none` for every Nextflow task), so these are downloads the scripts make themselves, outside a container.

| Where | What it fetches | When |
|---|---|---|
| Any step | its Docker image, from Docker Hub or quay.io | the first time an image is used, if `setup.sh` did not pull it |
| Step 13 (VEP) | the 26 GB VEP cache from Ensembl | when the script is run by hand without the cache (`run-all.sh` skips the step instead) |
| `setup.sh --cyrius` (step 21, opt-in) | `cyrius==1.1.1` and its dependencies from PyPI, every wheel checked against its sha256 in `scripts/cyrius-constraints.txt` | once, when you ask for it; step 21 itself downloads nothing |
| Step 25 (PRS) | PGS scoring files from the PGS Catalog (EBI) | the script's first run, then cached in `prs_scores/` (`run-all.sh` downloads nothing: it scores the files already there and skips the step without them) |
| `run-all.sh` | the Nextflow release `NXF_VER` names (`NEXTFLOW_VERSION` in `versions.env`), from GitHub | the first run, when that release is not installed yet |
| Step 26 (ancestry, opt-in) | 1000 Genomes sites and population labels | first run, then cached |
| Step 4b (GRIDSS, opt-in) | the ENCODE blacklist BED from GitHub | first run, then cached |

`setup.sh` installs the IPD-IMGT/HLA release step 8 types against (pinned, `HLA_DB_RELEASE`), and with `--parascopy-data` and `--kir-data` the data of the opt-in step 35 and of KIR typing; the steps read them and download nothing. MultiQC (step 28) runs with `--no-version-check`.

### Opening the reports

A report that loads a file from the internet tells that server your IP address and when you opened it, but nothing from the report. The [e2e test](testing.md) lists every external address in the HTML reports it produces. On 2026-10-02 it found:

- **Step 24 HTML report:** loads nothing; its only external address is a plain link to the project.
- **PharmCAT report (step 7):** loads a Font Awesome stylesheet from `maxcdn.bootstrapcdn.com` and two scripts from `oss.maxcdn.com`.
- **indexcov report (step 16):** loads Chart.js from `cdnjs.cloudflare.com` and jQuery from `code.jquery.com`. Offline, the page opens without its plots.
- **Nextflow report and timeline:** load nothing.

The test's address listing does not see a CPSR or MultiQC report: the test never builds a real CPSR report, and its MultiQC report is written in another job. On 2026-11-17 we opened one of each in a browser that blocked and logged every request to the internet:

- **CPSR report (step 17):** loads nothing. Its stylesheets, scripts and images are inside the HTML file. Its external addresses are plain links to the sources it cites (ClinVar, PanelApp, PubMed and others), which open only when you click them. We checked the CPSR project's own example reports of versions 2.3.0 and 2.4.0. Version 2.3.0 is the CPSR inside the pinned PCGR 2.3.2 image, and its report template embeds every resource.
- **MultiQC report (step 28):** loads nothing. Its external addresses are plain links to MultiQC, Seqera and the papers of the tools it reports. We checked a report from the pinned MultiQC 1.35 image, run with the step's options.

**Recommendations for securing your data:**

- Store genomic data on an encrypted filesystem (LUKS on Linux, FileVault on macOS, BitLocker on Windows)
- Never upload raw FASTQ/BAM/VCF files to unencrypted cloud storage
- If using a NAS, enable encryption at rest
- Be cautious with VCF files in particular — they are small enough to accidentally email or upload
- Consider who has physical access to the machine where your data is stored
- If you delete your data, use `shred` (Linux) or secure erase — standard file deletion leaves data recoverable

**GDPR note:** If you are in the EU, your genomic data is classified as "special category personal data" under GDPR Article 9. Processing it locally for personal use is lawful. Sharing it with third parties (including cloud services) may require explicit consent and appropriate safeguards.

