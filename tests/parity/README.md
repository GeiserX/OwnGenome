# Rust parity cases

The parity harness runs each case in a fresh working directory and compares
its exit code, stdout, stderr, named outputs, and new files with committed
goldens. The goldens came from the archived implementations and the existing
goldens that recorded deliberate changes in the Rust ports.

| Path | Contents |
|---|---|
| `cases.tsv` | Tool, case, inputs, arguments, named outputs, comparison kind, and the words of the og command. |
| `inputs/` | Files staged by base name. If a staged file is named `stdin`, the tool reads it as standard input. |
| `gen/` | Generators that stage inputs. The large synthetic VEP, ClinVar, consumer, and IBD generators use fixed seeds. |
| `golden/fixtures/` | Small fixture archives captured from the retired generators and historical catalogs. |
| `golden/TOOL/CASE/` | Expected exit, stdout, stderr, and output files. |
| `known.tsv` | Frozen record of archived oracle differences and deliberate golden updates. It takes no new rows. |
| `known.d/` | New rows of that record, one `NAME.tsv` file per pull request, with the same four tab-separated columns: tool, case, item, reason. Name the file after the pull request's topic or number. |

Inputs are comma-separated. Use `gen:SCRIPT` for a generator, `fixture:NAME` for
a frozen input archive, or `-` for an empty input list. Name an in-place edit in
the outputs column so the harness compares it. The comparison kind for exit,
stdout, and stderr is bytes. An output uses the case's comparison kind or its
matching file glob. The [Rust comparator](../../rust/crates/og-dev/src/parity.rs) lists the supported comparison kinds.

An `ITEM.absent` file records that the tool must leave ITEM absent. An
`ITEM.sha256` file holds the SHA-256 of the canonical stream for that item's
comparison kind. Large output files and selected public or synthetic fixture
outputs use checksums. The checksum for a ZIP covers each member's name
and uncompressed contents. Each case can store up to 1,000,000 bytes across
its golden files. The Yleaf data-folder cases replace the temporary working
directory with `<case-dir>` in their diagnostic. The two known Paraphase
exception differences keep the diagnostic from og.

## Run and inspect cases

Run these commands from the repository root.

	scripts/ci/oracle-diff.sh
	scripts/ci/oracle-diff.sh setup-mask-fasta/overlap
	scripts/ci/oracle-diff.sh --self-test
	scripts/ci/oracle-diff.sh --check-goldens

Set `OG` to the absolute path of a prebuilt binary to use it. Set `PARITY_WORK` to
an absolute scratch directory to retain the case's files and actual results.
When a change intentionally alters an expectation, review the case output in
that directory and update the affected golden in the same pull request. Record
the changed case, output, and reason in a new `known.d/NAME.tsv` file when the current expectation
intentionally differs from the archived oracle. A pull request adds its own
file and never edits `known.tsv`: rows added to one shared file put every
other open pull request in conflict on GitHub. `tests/test_parity_known.sh`
checks the shape of every file and fails on a row that appears twice. To recompute a checksum, pass
the comparison kind and the actual filename to
`og dev parity-compare --canonical` and pipe the result to `sha256sum`.

The `report-render` goldens also cover scope marks and the `stale` case. Build
`og` from the checkout that contains the report change. These commands keep the
actual outputs for the stale case:

```bash
cargo build --release --locked --manifest-path rust/Cargo.toml -p og
PARITY_WORK=$(mktemp -d)
OG="$PWD/rust/target/release/og" PARITY_WORK="$PARITY_WORK" \
  scripts/ci/oracle-diff.sh report-render/stale
```

`mktemp -d` gives `PARITY_WORK` an absolute scratch directory. Inspect
`run/report-render/stale/files` beneath it. Copy intended changes into
`tests/parity/golden/report-render/stale`. Record the case, output and reason in a
`known.d/NAME.tsv` file when the expectation intentionally differs from the archived oracle.
For another affected report, replace the case selector and paths.

The `cn-engine` goldens come from the per-gene tools at
605645249e6762c52a84ac58a28968f269b16536. The E2E case checks HBA regions and
tables, the RhD rows, and the LPA table and interval against those results.
Its reads are public HG002 reference data at full depth and one eighth depth.

## Regenerate goldens for a landing train

Many pull requests edit the same goldens, such as
`report-render/all/all.txt`. A train that holds several of them can take
either side of each golden conflict, and then regenerate the goldens at its
tip:

```bash
scripts/ci/regen-goldens.sh MAIN TIP '#1057=refs/pull/1057/head' '#1694=refs/pull/1694/head'
```

Run it in a clean checkout of TIP. It builds `og` (or uses `OG`), runs every
case with `PARITY_REGEN=1` so each differing item's golden takes the new
result, and runs the regenerated cases again. Where the harness also accepts
the claimed text described below for og's output, for example where only a
masked timestamp differs, that text stays the golden. Then it runs the claim
check,
`og dev golden-claims`. The check replays each car's own golden diff, from
its merge base with MAIN to its head, on MAIN's goldens. The regenerated
goldens must equal the result byte for byte:

- a difference where the expected text is MAIN's is **unclaimed**: the
  train changes an output that no car changed;
- a difference where the expected text is a car's is **lost**: that car's
  change did not survive;
- a car whose change meets another change on the same lines, where the two
  cannot be combined line by line or character by character, is
  **contested**. Two cars that change one checksum golden differently are
  always contested.

The JSON result goes to stdout. Exit 0 means it passed, and the regenerated
goldens are one commit on TIP by GeiserX. Exit 1 means the check failed, and
the goldens stay staged. The rule and its limits are in
[golden_claims.rs](../../rust/crates/og-dev/src/golden_claims.rs).
