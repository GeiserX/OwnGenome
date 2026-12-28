# Use Your Results from an AI Client

**Experimental.** The tools and their answers may change in any minor release.

## What This Does

`og mcp` lets an AI client answer questions about your runs and your report. It works with Claude Code, Claude Desktop, Codex, Cursor, VS Code and Gemini CLI. It is an MCP server (Model Context Protocol), part of `og`, OwnGenome's one binary.

You can ask, for example:

- "Is my run done? Which step failed?"
- "What does my report say I should tell my prescriber?"
- "Which carrier results does my report list?"

The server reads what your run already wrote. It does not interpret variants again, so what it lists reads as in your report and on the [live site](live-site.md). It does not list everything they show:

> Read the report or the live site for these parts, which og_findings never covers, so that a total of 0 says nothing about them: mitochondrial variants, mobile element insertions, mosaic loss, gain or imbalance of chromosome Y or X, an unusual sex-chromosome pattern, sample identity and the other quality values, the full list of genes that could not be read, variant counts, prioritized variants, rows and gene lists that the report could not read, repeat loci with no flag because they could not be sized or assessed, flagged RFC1 loci whose repeat motif is benign (also when the call did not pass its filter), paralog genes other than SMN1, the couple screen, PharmCAT's own report, CYP2D6 callers that disagree, HLA types, the Locityper second opinion, ancestry and haplogroups, runs of homozygosity and uniparental disomy, traits, polygenic scores (including group and PCA-adjusted percentiles and weight coverage), blood groups, telomere content, viral DNA and the raw-data export.

It has two tools in this version:

| Tool | What it answers | Level |
|---|---|---|
| `og_status` | Where each sample's run and report stand: run state, failed steps, report state, ClinVar release, and which kinds of result are closed. No finding and no count of findings. | `status` |
| `og_findings` | The findings of the report, one page at a time, by level (`act`, `medicine`, `review`, `carrier`, `trust`) or by gene. Each finding comes with its text, its evidence, its full finding caveats (`caveats`) and the first sentence (`caveat_first`), and the response includes full per-section caveats (`section_caveats`). | `findings` |

## What leaves your computer

The server itself makes no network call, opens no port and never writes in your genome folder. But every answer goes to the AI client, and from there to the client's model provider. The provider may keep it in its chat history. A genome cannot be changed once it leaks. So:

- **The default level is `status`.** It shares no finding: only run state, step names and the report's state.
- **The `findings` level shares what your report says.** The server refuses to start at that level until you add `--acknowledge-disclosure` (or `"acknowledge_disclosure": true` in the config file).
- **Two kinds of result stay closed, even at the `findings` level, until you open them for one sample:**
    - `act`: results to take to a doctor.
    - `sensitive`: results in sensitive genes, which are APOE, the ACMG cancer and heart genes, prion and repeat genes, and the APOE polygenic score.
- **Some results never open.** When a run switched secondary findings off, or when the server cannot tell the setting, no finding in an ACMG SF gene is shared. The server reads the setting the way the pipeline does: the sample folder's saved choice first, then what the run recorded, then its command (`CPSR_SECONDARY_FINDINGS=` or `--cpsr_secondary_findings`). Where the pipeline would assume "on" because nothing is recorded, the server counts it as "cannot tell". A run limited with `TOOLS=` also counts as "cannot tell", unless it explicitly turned secondary findings on.
- **A child's results never open.** For a person a family lists with a parent, `open` is ignored. The same happens for every sample while a family folder cannot be read.

A closed result leaves no trace. It is not listed, not counted, and it changes no other answer. A closed deletion over several genes, for example, does not hide a separate finding in one of them. Instead, each answer lists which kinds are closed, so the agent can say "results to act on are closed by your settings" rather than "nothing to act on". These settings change only what this server shares. They do not change your report or the live site.

Only the samples you name are served, under names you pick (aliases). A folder you did not name is answered as if it did not exist. A result that names another sample, such as a match of two runs of the same person or the couple screen, is not shared. Neither is a row the report could not read.

## Install

`og mcp` is in the `og` you already have: `./scripts/setup.sh --og` installs it ([The Rust core](rust.md)). `og` is `bin/og` in your OwnGenome folder, the one `git clone` made. If you cloned into your home folder, it is `~/OwnGenome/bin/og`.

`og` is not on your PATH, so give its full path in every command below. A client must start it by its absolute path too. `og mcp --print-config` (below) prints the command with that path filled in.

## Set it up

Write a config file, for example `~/.config/owngenome/mcp.json`. `og` does not make that folder, so make it first:

```bash
mkdir -p ~/.config/owngenome
```

Then write the file:

```json
{
  "genome_dir": "/absolute/path/to/your/GENOME_DIR",
  "share": "findings",
  "acknowledge_disclosure": true,
  "samples": { "me": "FOLDER" },
  "open": { "me": [] }
}
```

- `samples` maps an alias to a sample folder under `genome_dir`. An alias starts with a lower-case letter or a digit, then lower-case letters, digits, `_` or `-`, up to 32 characters in all. Clients only ever see the alias.
- `open` lists, per alias, the kinds you open: `"act"`, `"sensitive"`, both, or none.
- The server refuses a config file that is not your own: it must be a regular file that the account running `og mcp` owns and that its group and others cannot write (`chmod go-w` it). The server opens the file once and makes these checks on the open file before it reads it.

Then print the line or block for your client:

```bash
~/OwnGenome/bin/og mcp --print-config claude-code --config ~/.config/owngenome/mcp.json
```

For Claude Code and Codex it prints the command that adds the server. For Claude Desktop, Cursor, Gemini CLI and VS Code it prints the JSON block for the client's MCP settings. The command in it holds the full path of the `og` binary (a file under `bin/.og/` in your OwnGenome folder). Use that path as it is.

It also lists the sample folders it finds in the genome folder, so you can pick aliases. It does so only when its error output (stderr) goes to a terminal, and only when it knows the genome folder (`genome_dir` in the config file, `--genome-dir` or `GENOME_DIR`). That list goes to the terminal only, never to a client or a file. Over ssh, a plain `ssh you@genome-server COMMAND` has no terminal, so the list does not show. Run the command in an interactive ssh session, or use `ssh -t`.

The same settings work as flags: `--genome-dir DIR`, `--share status|findings`, `--acknowledge-disclosure` and `--sample ALIAS=FOLDER`. These flags win over the config file, except `--sample`. It adds a sample to the config file's `samples`, and it refuses an alias that the config file gives to another folder. Prefer the config file: flags show in the process list.

## Open or close a kind of result

Edit `open` in the config file, then restart the client (or the server). For example, `"open": { "me": ["act"] }` opens the results to act on for `me`. The AI client cannot change this: no tool changes the settings.

To stop sharing findings, set `"share": "status"`, or remove the server from the client.

## The audit log

The server writes one line per call to `mcp-audit.jsonl` in its state folder (default `~/.local/state/owngenome/mcp/`, mode 0600). A line says when, which client, which tool, which alias and how the call ended. It never holds a gene, a finding or any part of an answer. If the line cannot be written, the call returns nothing. `--state-dir DIR` moves the folder. It must be outside the genome folder.

## Use it over ssh

When the genome is on another machine, the client can start the server there over ssh. The data stays on its machine and nothing new listens on the network:

```json
{ "mcpServers": { "owngenome": { "command": "ssh", "args": ["-o", "BatchMode=yes", "you@genome-server", "~/OwnGenome/bin/og", "mcp", "--config", "~/.config/owngenome/mcp.json"] } } }
```

Both paths are on the genome machine, and `~` there is your home folder on that machine: `ssh` hands the command to its shell, which expands it. Write the config file there, as in [Set it up](#set-it-up).

The client starts `ssh` with no terminal, so nobody can answer a prompt. Before you add the server:

- **Use a key that needs no typing.** A password prompt or a key passphrase prompt stops the server. Use a key without a passphrase, or one loaded in `ssh-agent`.
- **Connect once by hand** (`ssh you@genome-server true`) and accept the host key. The host must already be in `~/.ssh/known_hosts`.
- `BatchMode=yes` makes `ssh` fail at once instead of waiting for an answer that never comes.

To name the key file, put it in the args before the host. For example `"-i", "~/.ssh/genome_key", "you@genome-server"`: `ssh` expands the `~` of `-i` itself. Or add a host alias to `~/.ssh/config` on the client's computer:

```text
Host genome-server
    HostName genome-server.example.org
    User you
    IdentityFile ~/.ssh/genome_key
```

Then the args name only the alias: `"genome-server"` in place of `"you@genome-server"`.

## Answers in detail

- `og_findings` takes `sample`, `level`, `gene` (an uppercase HGNC symbol), `rsid`, `limit` (1 to 50, default 10), `offset` and `expected_generated_utc`. Counts per level come with the first page. Every page includes `assessment`, the gaps in this run and the pipeline's standing limits. Those standing limits alone do not make the run `partly_assessed`.
- When `gene` is given, `assessment.gene_status` describes that gene only. Every gene returns `closed` unless both `act` and `sensitive` are open and the run shows secondary findings. This keeps a hidden finding from changing the answer for a neighbouring gene. An open gene may be `not_read`, `outside_scope`, `not_measured`, `unreadable`, `not_assessed`, `partial` or `assessed`. A summary of an earlier version, whose step 16b measured another gene catalogue, gives `not_measured`: collect the summary again after step 16b has run with this version. An ACMG SF or CPIC gene such as TP53 is `assessed` only when step 16b read each of its own coding exons. The exception is a gene that is also in the catalogue of hard-to-read genes, such as BRCA1: step 16b measures its exons too, but a saved summary has only the count of those genes and the list of the unread ones. That count and that list show that such a gene was measured only when the count matches and the gene is not on the list. The other checks, such as the mean depth of the genome, must pass too before it is `assessed`. So for such a gene, `assessed` alone does not prove that each of its exons was read. When step 16b measured an exon of a `not_read` gene and that exon failed, `assessment.unread_exon` names the coding exon with the lowest share (`exon`, for example `TP53:exon5`) and gives that share from 0 to 1 (`callable_share`). A gene can also be `not_read` on its whole-gene coverage alone, and then the field is absent. A gene that is `closed` never has this field. This check gives no list of unread genes. An empty page never rules out a finding.
- When `gene` or `rsid` is given, `assessment.why` says why the report has no finding for it, in the words of [`owngenome-lookup.sh --why`](lookup.md#why-is-there-no-finding): what was held back, what was not read, and what was. While a setting closes any result, it is one fixed sentence for every gene and rsID, so it does not tell whether a closed result exists. `rsid` does not filter the findings. The answer names no called region and no file, and quotes no note or reason that a step wrote.
- `og_status` reports `report.state` of `unreadable` and an `unreadable_sections` count if any section cannot be read. A readable report with scope information carries `report.scope`, also returned as `assessment.scope` by `og_findings`. It describes the called autosomes, whether X was present, and whether the run was restricted or its scope uncertain. `intervals` is a flag. The server omits the actual regions and paths.
- Every `og_findings` answer identifies the saved report with `basis.generated_utc`, `basis.clinvar_release` and `basis.og_version` (the report's version, or `unknown`). `basis.server_version` identifies the running server. Pass the first page's timestamp as `expected_generated_utc` on later requests. A mismatch or absent timestamp returns `report_changed`. Restart at offset zero. `og_status` provides `report.generated_utc` and `databases.clinvar` when available.
- An `og_findings` answer is at most 64 KiB. That is the whole tool result: the structured object, its text copy and the fields around them. The JSON-RPC message that carries the result adds a few more bytes. A page that would be larger holds fewer findings and says `truncated: true`, with the number of missing findings in `left_out`. Ask for the next page with `next_offset`. Each finding always comes with all its caveats. `too_large` names a finding that does not fit even alone: read that one on the live site or in the report.
- Errors come back as `{code, message, next_steps}`: `unknown_sample`, `no_sample_selected`, `not_ready`, `updating`, `too_large`, `invalid_argument`, `report_changed` and `audit_unavailable`.

Why the server is built this way, and what later versions add: [the design](https://github.com/GeiserX/OwnGenome/blob/main/docs/design/mcp.md).
