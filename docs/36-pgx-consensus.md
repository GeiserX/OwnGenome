# Step 36: PGx Consensus (PharmCAT Outside Calls)

## What This Does

Decides what the BAM-based callers tell PharmCAT. PharmCAT (step 7) reads a VCF, and from a VCF it types neither the HLA genes nor CYP2D6, so its drug guidance for them (abacavir, carbamazepine, allopurinol, codeine, tramadol, tamoxifen and many more) could never fire. This step writes PharmCAT's [outside-call file](https://pharmcat.org/using/Outside-Call-Format/):

- **HLA-A and HLA-B** from T1K (step 8), cut to two fields (`*57:01`), when every allele has a T1K quality above 0. T1K can print several equally likely candidates for one allele, comma-separated. When those candidates, or an allele with an expression suffix (`*57:01:01N`, a null allele), leave open whether one of the alleles PharmCAT acts on is there (HLA-A\*31:01, HLA-B\*15:02, \*57:01 or \*58:01), the gene is `indeterminate` and is not passed, with a reason such as `ambiguous: B*57:01 possible, B*58:01 possible (T1K ties *57:01 and *58:01 on one allele)`. The answer does not depend on the order T1K printed the candidates in, and an OptiType call that matches one candidate does not decide it. A tie or a null that names none of those alleles changes no PharmCAT answer: the gene is passed, the first candidate in sorted order stands in for the tie and a null goes without its suffix, and the reason says so. A null that names none of those alleles never holds back a sure B\*57:01 on the other copy. When step 8 also ran OptiType, the opt-in second caller (`HLA_QC=true`, `--hla_qc true` in Nextflow), a gene passes only when both callers give the same pair at two fields; OptiType never calls a null, so it is compared with the names PharmCAT reads (T1K's `*02:53N` against OptiType's `*02:53` agrees here); see [step 8](08-hla-typing.md#second-caller-optitype-opt-in). One reported allele is indeterminate unless OptiType calls two copies of it. T1K uses the same empty second slot for a homozygote and a missing second call.
- **CYP2D6** only when pypgx (step 32) and Cyrius (step 21, once `setup.sh --cyrius` installed it) give the same diplotype (a repeated copy counts the same whether written `*36x2+*10`, as pypgx does, or `*36+*36+*10`, as Cyrius does; pypgx's spelling goes to PharmCAT) **and** the [CYP2D6 depth check](32-pypgx.md#cyp2d6-depth-check) passed. The depth check passes only when the flanks of CYP2D6 have 10x or more at MAPQ >= 1 and the reads are not multi-mapped. One caller alone, a disagreement, multi-mapped reads or flanks under 10x leave CYP2D6 `indeterminate`, and nothing reaches PharmCAT.

It also writes a consensus table that says, for each of the three genes, what every caller said and what was passed on. Step 27 copies it into the CPIC recommendations.

## Why

A single depth-based CYP2D6 call can be wrong in ways that change a prescription: on a BAM aligned to a reference with ALT contigs, the depth at CYP2D6 drops and pypgx can report a whole-gene deletion that is not there ([lessons learned](lessons-learned.md)). Two distinct callers agreeing, on depth that passed its check, is the bar for letting a call steer drug guidance. They are not independent checks: both read copy number from the depth of the same alignment, so an alignment artefact can make them agree. PharmCAT 3.4 makes no CYP2D6 call of its own from a VCF (its report gives CYP2D6 `callSource` `NONE`), so it cannot be the second caller.

## Tool

- `og pgx outside-calls` (`rust/crates/og-steps/src/pgx_rules.rs`), the same code as the `PGX_CONSENSUS` Nextflow module. It writes the outside calls and the consensus table together or not at all: a failure leaves neither file, so PharmCAT never reads outside calls without the table that explains them.

## Docker Image

- `OG_IMAGE`

## Input

Each one is read when it exists, and the table says when it does not:

| File | From |
|---|---|
| `${SAMPLE}/hla_t1k/${SAMPLE}_hla_genotype.tsv` | step 8 |
| `${SAMPLE}/pypgx/${SAMPLE}_pypgx_summary.tsv` | step 32 |
| `${SAMPLE}/cyrius/${SAMPLE}_cyp2d6.tsv` | step 21 (after `setup.sh --cyrius`) |
| `${SAMPLE}/pypgx/${SAMPLE}_cyp2d6_depth_check.tsv` (else step 21's) | the CYP2D6 depth check of step 32 or 21 |

## Command

```bash
./scripts/08-hla-typing.sh your_name
./scripts/32-pypgx.sh your_name
./scripts/21-cyrius.sh your_name          # setup.sh --cyrius first
./scripts/36-pgx-consensus.sh your_name
./scripts/07-pharmacogenomics.sh your_name   # reads the outside calls
./scripts/27-cpic-lookup.sh your_name        # lists them
```

The Nextflow pipeline (and so `run-all.sh`) runs `PGX_CONSENSUS` for every sample with a BAM when `pharmcat` and any of `hla_typing`, `pypgx` or `cyrius` are in `--tools`, and PharmCAT waits for it.

## Output

All output is written to `${GENOME_DIR}/${SAMPLE}/pgx_consensus/`.

| File | Contents |
|---|---|
| `${SAMPLE}_outside_calls.tsv` | PharmCAT's outside-call file: `gene<TAB>diplotype`, one line per gene passed on; empty when none was. Step 7 passes it with `-po` when it is not empty. |
| `${SAMPLE}_pgx_consensus.tsv` | `Gene`, `Result` (the diplotype, `indeterminate` or `not typed`), `Outside_call` (`yes` or `no`), `Reason`, `Evidence` (what each caller said) |

For CYP2D6 the `Reason` is one of: the depth check's message (multi-mapped reads, or `agreement not counted (depth)` for flanks under 10x), `no caller made a call`, `one caller only: a second caller must agree (Cyrius: setup.sh --cyrius)`, `pypgx and Cyrius disagree`, `the CYP2D6 depth check did not run`, `the CYP2D6 depth check gives more than one status`, `a status row of the CYP2D6 depth check has no value`, or `pypgx and Cyrius agree; the depth check passed`.

## Runtime

1 to 7 seconds, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)). PharmCAT (step 7) then took 6 to 16 seconds in the pipeline.

## Notes

- Without Cyrius, CYP2D6 is always `indeterminate` here: that is the point, not a fault. Install Cyrius (`setup.sh --cyrius`, non-commercial licence) to get an agreed call; `run-all.sh` then runs step 21 in a default run.
- **One CYP2D6 row of pypgx, with the status `called`.** Step 32 writes one CYP2D6 row and the status `called` beside every diplotype it called. Step 36 reads every CYP2D6 row of the summary. Rows that differ in any cell, also one step 36 does not use (`Min_GQ`, `Defining_variants`), are no call of pypgx, whatever their order, and the evidence column says so. The gene's name is the one cell compared without its spaces and in upper case, so two rows that are the same but for `cyp2d6` and `CYP2D6` are one row. A row with a diplotype and another status (`failed`, `no call`, an empty cell) is no call either, also when Cyrius gives the same diplotype. The column is `Status` whatever spaces or case its name has in the header. A header that names a column twice gives no call, and the evidence column names the column. Two names that differ only in case are one name, so `ActivityScore` beside `activityscore` is a column named twice. A summary from before the `Status` column is read by its diplotype alone. Its header shows that it is one: every column has a name step 32 has written (`Gene`, `Diplotype`, `Phenotype`, `ActivityScore`, `SV_detected`, `CNV_call`, `Source`, `Defining_variants`, `Core_dosage`), and no row has a filled cell past the header, however far past it. Any other header with no `Status` column gives no call: a blank or misspelled name (`Statu`), or a column that came with `Status` (`Min_GQ`, `Weakest_variant`, `Defining_filter`, `Quality`). The evidence column says which. Step 27 (`og pgx cpic-report`) and the summary reader (`og summary`) read the rows with the same code, so the three give the same answer for one table.
- **One status of the depth check.** The depth check file holds one `status`. When its status rows differ (`unreliable` and `ok`, or `ok` beside any other text), step 36 passes nothing, whichever row comes last, and the reason says that the check gives more than one status. The key of a row counts without the spaces around it and in any case, so a status under `status ` or `STATUS` is a status of the file. A status row with no value (the line ends at the key, or the value is empty) is a damaged row. The check then has no status to trust: step 36 passes nothing and the reason says that a status row has no value, also when that row is the only one. The summary reads the file with the same reader, so it gives no probable call either. A key or a status in quotes is read without them (`"status"` is the status row), and one that opens a quote and does not close it is a damaged row too.
- **A diplotype is two haplotypes.** Every reader takes a diplotype as a call only when it has exactly two parts around one `/`, each an allele or a tandem of alleles joined by `+` (`*36x2+*10`), and no part is a no-call text (`N/A`, `na`, `.`, `?`, `none`, `unknown`, `indeterminate`, `no_call`, `no call`, `uncalled`, `missing`, an empty part). So `*4/N/A` and `*4/*4/*4` are no call of pypgx or of Cyrius, and the two cannot agree on them.
- **`yes` only beside a call.** A row of the consensus table that says `yes` beside a result that is no call of its gene (a no-call text, a pair with a no-call in the place of an allele, a CYP2D6 allele that is no star allele, an HLA allele that is no name of numeric fields) is a damaged row. Step 27, the summary and the health-facts export read it as they read a row cut short: it confirms no outside call, nothing is passed to PharmCAT, and an HLA drug allele does not read absent on it.
- **An allele is a name by its gene's grammar.** A CYP2D6 allele is `*`, a number, at most two capital letters, at most one suballele number after a dot and at most one copy count (`*4`, `*4A`, `*4.013`, `*2x2`, `*2xN`, `*1x≥3`). A copy count is a whole number of 1 or more with no zero in front: `*4x0` and `*4x02` are no alleles. A haplotype is one allele or a tandem of alleles joined by `+`, and a diplotype is two haplotypes. The spaces around a haplotype or around an allele of a tandem are not read and are not passed on (Cyrius's `*2/ *1` is `*2/*1`); a space inside an allele (`* 4`) makes it no allele. An HLA allele is `*` and two to four fields of digits joined by `:`, with at most one expression suffix (`*57:01`, `*02:53N`). Step 36 asks this rule before it passes a result on, and every reader of the table and of PharmCAT's report asks it again. A text the rule does not know is no call, whatever it stands for: when pypgx and Cyrius both give `*4/*?`, `*4/*Unknown`, `*4/*4|*5` or `4/4`, the reason is `no caller made a call`. A T1K allele such as `HLA-A*?`, or a name of one field (`*02`), holds the gene back with the reason `a caller's allele is no HLA allele name of two fields or more`. Every candidate of a T1K allele is read whole before a tie is cut to one name or a name to two fields: a third field that is no number (`HLA-B*57:01:xx`), a field of one digit, an empty field, a tie with a text that is none (`HLA-B*07:01:01,HLA-B*?`) and an allele of another gene hold the gene back for the same reason. An OptiType call that is no allele name agrees with nothing. The candidates T1K lists for one allele are read as they were written: an empty candidate (a comma first, last or twice) or a bare `HLA-` is no allele name, so the gene is held back. An OptiType cell holds one allele; a cell with several, comma-separated, is kept as it is and agrees with no T1K pair.
- **A quote at one end damages the depth check.** A cell of the depth check that holds a quote is read without it only when the cell is one whole text between two quotes, after the spaces around it are cut. Any other cell with a quote (`status"`, ` "status`, `sta"tus`) is damaged, in a status row or in another row. The check then has no status to trust, and step 36 passes nothing.
- **A probable call, never an outside call.** When PyPGx is the sole usable CYP2D6 caller, both reports can show its diplotype and a predicted phenotype from OwnGenome's dated CPIC activity table. This requires an explicit passing depth check and complete sample genotypes containing every defining ALT at a passing site and at or above the GQ floor. It also requires a plain two-copy call whose ALT copies fit it (step 32's `Defining_filter`). A plain allele is written as `*`, a number and at most one suballele number (`*4`, `*4.013`); every other spelling is refused, also a copy count that CPIC's allele table writes as `*1x≥3`. Among plain calls: a call with one star allele on both sides over a `0/1` genotype of its defining variant stays indeterminate, and so does a call with a duplication, a hybrid or tandem, or `*5`, because a diploid genotype cannot count its copies. Predictions containing a reference allele such as `*1` remain indeterminate in this path because missing variants cannot establish a reference allele. An older summary without genotype verification also stays indeterminate, and so does one whose `Quality` is the earlier `ok (defining ALT genotypes verified)`: run step 32 again to count the ALT copies. The consensus table still says `indeterminate` for a lone caller. PharmCAT receives no call from this path.
- A Cyrius call counts only with Filter `PASS`; `None`, an ambiguous call (two diplotypes) or `CYP2D6_depth_unreliable` is no call.
- When pypgx and Cyrius agree and the depth check passed, CYP2D6 is passed whatever step 32's `Defining_filter` and `Quality` columns say: Cyrius calls from the BAM on its own, so its agreement is the second line of evidence. Weak evidence is shown, not hidden: when `Defining_filter` is not `PASS` (or `none`) or `Quality` reports weak evidence, the `Evidence` column reads `pypgx: *1/*4, weak evidence (<Defining_filter>; <Quality>)`, naming only the column that is weak, whether the call was passed or not. A summary from before those columns gets no flag. Both reports show those columns as a flag beside the call. The cargo test `rust/crates/og-steps/tests/i411_hla_ties.rs` pins this rule, and the unit test `weak_pypgx_evidence_is_flagged_not_withheld` in `pgx_rules.rs` pins the flag.
- CYP2D6 agreement between pypgx and Cyrius is extra evidence, not an independent check: both read copy number from the depth of the same alignment, so a mapping or coverage problem at CYP2D6/CYP2D7 can make them agree on a wrong deletion or duplication. The depth check lowers that risk but does not remove it.
- HLA agreement between T1K and OptiType is extra evidence, not an independent check: both read the same alignment, so reads that never reach the HLA windows (an allele that drops out or maps elsewhere) can make them agree on the wrong pair, most often a false homozygote. The consensus table names the callers that decided each gene.
- The two diplotypes must be the same up to the order of the alleles. The one passed to PharmCAT is pypgx's.
- PharmCAT turns the HLA alleles into its own phenotypes (`*57:01 positive`, `*58:01 negative` and so on) and gives the drug guidance for them; step 27 marks those genes `[outside call]`.
- Step 7 run before this step gives a report without the outside calls. Run step 7 again after it, as the command order above does.
- Steps 8, 21 and 32 delete this step's two files when they start: a call made from an earlier result never reaches PharmCAT. After running any of them again, run this step and step 7 again.
- This step stops when a result of step 8, 21 or 32 is older than `aligned/${SAMPLE}_sorted.bam`: it was made from other reads. It names the file and the step to run again. The check compares file times. When the BAM holds the same reads and only got a new time (a copy, for example), set its time back with the `touch -r` command of the message. Without a BAM there is no check. Nextflow reads only the results of its own run, so the check does not apply there.
