# Step 8: HLA Typing (T1K)

## What This Does
Determines your HLA genotype (Human Leukocyte Antigen) from WGS data — the immune system genes that control tissue compatibility and drug hypersensitivity reactions.

## Why
HLA alleles determine transplant compatibility, predisposition to autoimmune diseases, and severe adverse drug reactions (e.g., HLA-B*57:01 and abacavir, HLA-B*58:01 and allopurinol).

## Tool
- **T1K** v1.0.10 — efficient HLA genotyping from sequencing reads

## Docker Image
- `T1K_IMAGE` runs T1K.
- The Bash step runs `og pgx hla-concordance` in `OG_IMAGE` (stock Ubuntu).

Pinned in `versions.env`; [Image versions](versions.md) lists the current tags.

## Prerequisites
- Aligned BAM from step 2 (or set `ALIGN_DIR`, for example `ALIGN_DIR=aligned_bwamem2`)
- The IPD-IMGT/HLA release `HLA_DB_RELEASE` (3.66.0) and the GENCODE gene lines, both installed by `setup.sh` (see [reference setup](00-reference-setup.md#small-pinned-data-files)). Without them the step prints `SKIPPED` and the command that installs them.
- The step builds its T1K index on the first run, into `t1k_idx/t1k-<T1K version>_imgt-<release>_gencode-<release>/`. A new T1K image or another `HLA_DB_RELEASE` builds a new index.

## Command
```bash
export GENOME_DIR=/path/to/your/data
./scripts/08-hla-typing.sh your_sample
```

`THREADS` (default 4) sets the container's CPUs and T1K's `-t`.

The T1K call the script makes. It uses the DNA index with its coordinate file and the `hla-wgs` preset, which are the right inputs for whole-genome DNA reads. `IDX` is the index directory the script built:

```bash
source versions.env   # from the repository root
SAMPLE=your_sample
GENOME_DIR=/path/to/your/data
IDX=$(ls -d ${GENOME_DIR}/t1k_idx/t1k-*_imgt-3.66.0_gencode-* | head -n 1)
IDX=/genome/${IDX#${GENOME_DIR}/}

mkdir -p ${GENOME_DIR}/${SAMPLE}/hla_t1k

docker run --rm \
  --cpus 4 --memory 8g \
  -v ${GENOME_DIR}:/genome \
  "${T1K_IMAGE}" \
  run-t1k \
    -b /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam \
    -f ${IDX}/hla_dna_seq.fa \
    -c ${IDX}/hla_dna_coord.fa \
    --preset hla-wgs \
    -t 4 \
    --od /genome/${SAMPLE}/hla_t1k/ \
    -o ${SAMPLE}_hla
```

## Output
- `${SAMPLE}/hla_t1k/${SAMPLE}_hla_genotype.tsv` — HLA allele calls per locus (A, B, C, DRB1, DQB1, etc.)
- Up to two alleles per locus. A homozygote or an unresolved second copy is written once: T1K writes the placeholder `. 0 -1` in the second slot and does not tell the two cases apart. The report then adds `one allele type reported (homozygous or a copy not detected)` to the locus line (for HLA-A or HLA-B without step 36's table, the reason it is not passed to PharmCAT says so instead), and a table allele that the one allele does not match reads uncertain with that reason. DRB3, DRB4 and DRB5 are carried on only some DR haplotypes, so zero, one or two copies of them are normal. T1K reports each allele at its allele-series level, not at a fixed resolution; step 36 cuts HLA-A and HLA-B to two fields
- `${SAMPLE}/hla_t1k/database_release.txt` — the IPD-IMGT/HLA release the calls come from (read from `hla.dat`), the T1K version and the GENCODE release of the gene positions

HLA-A and HLA-B go on to PharmCAT: [step 36](36-pgx-consensus.md) cuts them to two fields (`*57:01`) and writes them as PharmCAT's outside calls, so step 7 gives the drug guidance for them (abacavir, allopurinol, carbamazepine, oxcarbazepine, phenytoin and others) and step 27 lists it. When either allele of HLA-A or HLA-B has a T1K quality of 0 or below, step 36 passes neither allele of that gene: the whole gene is withheld from PharmCAT. The report shows each allele's quality, marks such a gene low confidence and says it was not passed to PharmCAT. When T1K ties candidates for one allele, or calls an allele with an expression suffix (`N` for null), and that leaves open whether HLA-A\*31:01, HLA-B\*15:02, \*57:01 or \*58:01 is there, step 36 holds the gene back as ambiguous, whatever order T1K printed the tie in; see [step 36](36-pgx-consensus.md) for the rule. Step 36 also holds back a gene T1K reports with one allele (homozygous or a missing second copy) unless OptiType calls two copies of it, and a gene T1K and OptiType disagree on. The report follows step 36's table (`pgx_consensus/${SAMPLE}_pgx_consensus.tsv`) when it exists and gives its reason; without it, it marks a one-allele HLA-A or HLA-B as not passed. In the allele table below, an allele with the suffix `S` (secreted), `C` (cytoplasmic) or `A` (aberrant), like `N` and `Q`, makes its group uncertain, not present; `L` (low expression) still counts.
With the opt-in second caller below, step 36 also requires OptiType to give the same two alleles at two fields.

## KIR Genes (opt-in)

`KIR=true` adds a second T1K pass over the KIR genes (killer-cell immunoglobulin-like receptors, chr19), with T1K's `kir-wgs` preset, against the IPD-KIR release `KIR_DB_RELEASE` names in `versions.env` (2.15.0). Install the database once:

```bash
./scripts/setup.sh --kir-data "$GENOME_DIR"     # kir/IPD-KIR_2.15.0/kir.dat, md5-checked
KIR=true ./scripts/08-hla-typing.sh your_sample
```

The index is built once per T1K version, IPD-KIR release and GENCODE release (`t1k_idx/t1k-<version>_kir-<release>_gencode-<release>`). Several KIR genes (KIR2DL2, KIR2DL5, KIR2DS1-3, KIR2DS5, KIR3DS1) are not on the GRCh38 primary assembly and get no coordinates; T1K types them from the reads of the genes that are. Output, in `${SAMPLE}/kir_t1k/`:

- `${SAMPLE}_kir_genotype.tsv` — the KIR genotypes in T1K's layout; when no gene was typed, one line that says why instead: the BAM has too few reads at the KIR genes, or T1K named KIR alleles but resolved none (each at quality 0 or below, which T1K's README says to ignore; KIR genes are alike and vary in copy number, so this happens at normal depth);
- `database_release.txt` — the IPD-KIR release (read from `kir.dat`), the T1K version and the GENCODE release.

With Nextflow: `--kir true --kir_dat ${GENOME_DIR}/kir/IPD-KIR_2.15.0/kir.dat` with `hla_typing` in `--tools` (processes `KIR_BUILD` and `KIR_TYPING`); with `run-all.sh`: `KIR=true`. No step interprets the KIR genotypes yet: they matter for transplant matching and some immune conditions, not for drug guidance. The HTML and text reports list them in the HLA section, bash and Nextflow alike: each gene T1K gave an allele, with its alleles and qualities (as for HLA, an allele of quality 0 or below marks the gene low confidence, and one with more than three tied candidates reads `no confident call`), the genes it gave none (absent, or too few reads; T1K does not tell the two apart), or the line that says why no gene was typed, and that caveat.

## Second Caller: OptiType (opt-in)

T1K alone decides HLA-A and HLA-B for PharmCAT by default. `HLA_QC=true` adds a second caller for the class I genes, with a different algorithm that reads the same BAM: OptiType, `OPTITYPE_IMAGE` (1.5.0, BSD-3-Clause), which types reads against the HLA sequences bundled in its image with integer linear programming (GLPK solver).

```bash
HLA_QC=true ./scripts/08-hla-typing.sh your_sample
./scripts/36-pgx-consensus.sh your_sample
```

After T1K, OptiType types the read pairs T1K extracted from the BAM, which `run-t1k` keeps beside its genotypes (`${SAMPLE}/hla_t1k/${SAMPLE}_hla_candidate_1.fq` and `_2.fq`). That extraction is the reads over every HLA gene and their mates, wherever the mates map, plus the unmapped read pairs and the reads on ALT, decoy and other unplaced contigs that match HLA sequence. OptiType keeps the reads that match its class I sequences. So both callers judge the same reads, and a read that maps off the gene or not at all counts for both. The step prints the number of pairs (`HLA read pairs T1K extracted, OptiType's input: N`), then compares the two callers at two fields. Output, in `${SAMPLE}/hla_optitype/`:

- `${SAMPLE}_optitype_result.tsv`: OptiType's result (`A1 A2 B1 B2 C1 C2 Reads Objective`). When T1K extracted no HLA read pairs (or the BAM has single-end reads), or called no allele of HLA-A, HLA-B or HLA-C (its reads are class II only, so OptiType would have nothing to align), one line that says so instead; when OptiType fails, a line that says that, and the step fails.
- `${SAMPLE}_hla_concordance.tsv`: per gene (HLA-A, HLA-B, HLA-C) T1K's pair, OptiType's pair and `Agree`: `yes`, `no`, or `not compared` (a caller made no call, T1K gives an allele quality of 0 or below, or T1K's call is ambiguous for PharmCAT as step 36 rules). T1K's pair keeps tied candidates comma-separated (`*57:01/*07:02,*08:01`) and an expression suffix (`*02:53N`), so a T1K null does not agree with OptiType's expressed `*02:53`; OptiType never calls a null, and the note says that step 36 still passes such a pair without the suffix. OptiType agrees with a tie when its pair is one of T1K's choices.

Step 36 reads OptiType's result whenever it exists. HLA-A or HLA-B then reaches PharmCAT only when the two callers give the same pair at two fields, in either order (if T1K reports one allele, OptiType must report two copies of it; a T1K null is compared without its suffix, since OptiType never calls one). Otherwise the gene stays `indeterminate` in step 36's table with the reason (`T1K and OptiType disagree at two fields`, or `OptiType, the second caller, made no call`), both calls in the Evidence column, and step 27 says it was not passed on. `HLA_QC=true` on step 36 as well holds both genes back when there is no OptiType result. A run of step 08 without `HLA_QC` removes an older OptiType result, so step 36 never mixes runs. HLA-C is compared but never passed to PharmCAT. The HTML and text reports print the concordance table in the HLA section, one line per gene: `agree`, `disagree` or `not compared`, both calls, and the table's note; when OptiType did not run, the reason its result file gives. The Nextflow report does the same from the files `HLA_QC` publishes. An OptiType cell with more than one allele (`B*57:01:01,B*15:02`) is not cut to its first one: it agrees with nothing, the concordance table does not say `yes`, and the gene stays out of PharmCAT.

With Nextflow: `--hla_qc true` with `hla_typing` in `--tools` (processes `HLA_QC_READS`, which takes `HLA_TYPING`'s candidate reads, and `HLA_QC`, published to `<sample>/hla_optitype/`; the candidate reads are not published); `PGX_CONSENSUS` then applies the same rule and holds both genes back for a sample without an OptiType result. With `run-all.sh`: `HLA_QC=true`.

OptiType's bundled sequences are an older IPD-IMGT/HLA release than `HLA_DB_RELEASE`, so a rare or recently named allele can make the callers disagree; that keeps the gene out of PharmCAT, which is the intended outcome. CI checks the step on the HG002 fixture: OptiType's HLA-A pair is HG002's published A\*01:01 and A\*26:01, both callers agree at HLA-A and HLA-B, a planted disagreement is held back, and reads simulated from B\*57:01 and B\*07:02 in place of HG002's HLA-B reads are called by both and passed on (`tests/e2e/hla-second-caller-1-bash.sh`, `-2-nextflow.sh`). How often the two agree on a full-depth genome is not measured here. Both callers read the same extracted reads, so a read T1K's extraction misses (one that maps far from the HLA genes and does not match HLA sequence it knows) is missed by both, and they can agree on the wrong pair, most often a false homozygote. Agreement is extra evidence, not clinical validation.

## Alternative: HLA-LA

> **Known issue:** in this pipeline's tests the image below crashes during graph alignment, and HLA-LA is still unsolved (see [Troubleshooting](troubleshooting.md#hla-typing-step-8-known-difficulties)). The command is kept for reference; use T1K for results.

Do not use it as a second opinion: it does not run here. The pipeline's working second caller is OptiType (`HLA_QC=true`, above). Both callers read the same extracted reads, so their agreement is extra evidence, not independent confirmation.

```bash
docker run --rm \
  --cpus 8 --memory 16g \
  -v ${GENOME_DIR}:/genome \
  jiachenzdocker/hla-la@sha256:ecca23de6635aa85e60b4ee39dd4e15341b5febb514e5478f2b2a086f05a447c \
  HLA-LA.pl \
    --BAM /genome/${SAMPLE}/aligned/${SAMPLE}_sorted.bam \
    --graph PRG_MHC_GRCh38_withIMGT \
    --sampleID ${SAMPLE} \
    --maxThreads 8 \
    --workingDir /genome/${SAMPLE}/hla_la
```

- Docker image is 4.5GB (includes pre-built graph)
- Slower and uses a different algorithm, but it does not run in this pipeline (see the known issue above)

## What the Report Derives

The report (step 24 and the text report) lists each T1K row and then derives three things from it. The code is the HLA section of `og summary collect` (`rust/crates/og-summary/src/collect/group_c/hla.rs`); `rust/crates/og-render/tests/port_report_pgx.rs` checks every rule on synthetic T1K rows. The genotypes are unphased: T1K gives two alleles per gene, not which chromosome each sits on.

**Coeliac DQ.** From the DQA1 and DQB1 rows:

| Line | Rule |
|---|---|
| DQ2.5 | a DQA1\*05 allele and a DQB1\*02 allele. Two copies of one of them beside one or two of the other put both on one chromosome, so the line says "cis" and does not read DRB1. When the other gene has one typed allele of the pair and its second allele is not typed, the line says "cis for at least one copy": the copy that was seen shares a chromosome with one of the two, and the number of copies is not known. With one copy of each: "likely cis" when DRB1\*03 is present (the two usually sit together on that haplotype), "possible trans" when it is not, "phase unknown" when DRB1 has no confident call |
| DQ2.2 | a DQA1\*02 allele and a DQB1\*02 allele (usually DQA1\*02:01 with DQB1\*02:02, in cis or trans) |
| DQ8 | a DQA1\*03 allele and DQB1\*03:02 |
| DQB1\*02 copies | how many DQB1 alleles are DQB1\*02: 0, 1 or 2 when both copies are resolved. With one reported allele, the dose is undetermined |
| DQA1\*05 copies | the same count for DQA1\*05, the other half of DQ2.5. With one reported allele that is DQA1\*05, the line reads "at least 1, the other copy not resolved". DQA1\*05 alone is common and carries little risk |

The rules follow Sollid 1989 (J Exp Med, PMID 2909659), which tied coeliac disease to the DQA1\*05/DQB1\*02 heterodimer in cis or trans, and Karell 2003 (Hum Immunol, PMID 12651074), which names DQ8 as DQA1\*03-DQB1\*03:02 and found that 57 of the 61 patients with neither DQ2.5 nor DQ8 carried one half of DQ2.5, either DQA1\*05 or DQB1\*02. The DQ2.2 rule follows the UK NEQAS and BSHI coeliac guideline (Pritchard 2024, Int J Immunogenet, doi:10.1111/iji.12649), which defines DQ2.2 as DQA1\*02 with DQB1\*02. Each line reads present, absent or uncertain (only some of T1K's tied candidates fit). When DQA1 or DQB1 is missing or low confidence (a quality of 0 or below), the line says "not determined" and why.

**Alleles present or absent.** `bin/hla_alleles.tsv` lists each allele with what it is associated with and the primary paper (PubMed id and citation), and, for a common allele of a rare condition, how common it is (the `context` column, with its own source). An allele group matches at a field boundary: `B*27` matches `B*27:05:02`, `B*57:01` matches `B*57:01:01`. A call with fewer fields than the listed allele (`B*57` against `B*57:01`) can be that allele or another subtype, so its row reads uncertain, never absent. A text in the place of an allele that is no allele name (`B*?`, `B*57:xx`) stands for a copy nobody typed, so no allele of that gene reads absent; an allele T1K did type there stays present. One rule reads an allele name for step 36, this report and the health-facts export: the locus of the row, `*`, one to four fields of two to four digits, and at most one expression suffix at the end. Every tied candidate is read whole, so `B*57:1`, `B*57:01:`, a tie with `B*?` and a `C` allele in the row of `B` are no allele names. The fields are compared after the suffix is taken off: `B*57:01N` (and `S`, `C`, `A`, `Q`) leaves `B*57:01` uncertain at two fields as at three, and `L` stays an expressed allele. The export reads the saved alleles again by this rule and writes no negative beside an allele that does not rule the marker out. The same holds when step 36 withholds HLA-A or HLA-B for a reason other than the ones T1K's own table shows (no allele, one allele, a quality of 0 or below, a tie or suffix on a drug allele, conflicting rows, or a second caller that is missing or made no full call): a reason the report does not know is read as doubt about the pair. A one-field group's line names the subtypes the call carries, such as `B*27 present (B*27:05)`, because an association can differ by subtype. For `B*27:06` and `B*27:09` the line adds that they showed little or no association with ankylosing spondylitis in the populations studied (López-Larrea 1995, PMID 7761976; D'Amato 1995, PMID 7489765). When the other HLA-B allele is unresolved (T1K quality 0 or below, or not reported), the same line says that it could be an associated subtype. The `B*27` group call stays. The table sits in `bin/` because the report containers mount only that folder.

| Allele | Kind | Association | Source |
|---|---|---|---|
| HLA-A\*31:01 | drug | carbamazepine hypersensitivity reactions (found in Japanese and in Europeans; CPIC applies to any carrier, whatever the ancestry) | Ozeki 2011 (Japanese), PMID 21149285; McCormack 2011 (Europeans), PMID 21428769; Phillips 2018 (CPIC), PMID 29392710 |
| HLA-B\*15:02 | drug | carbamazepine, oxcarbazepine, phenytoin and fosphenytoin Stevens-Johnson syndrome and toxic epidermal necrolysis (found for carbamazepine in Han Chinese; CPIC applies to any carrier, whatever the ancestry) | Chung 2004 (Han Chinese, carbamazepine), PMID 15057820; Phillips 2018 (CPIC), PMID 29392710; Karnes 2021 (CPIC), PMID 32779747 |
| HLA-B\*57:01 | drug | abacavir hypersensitivity; flucloxacillin liver injury (rare even in carriers; routine testing before flucloxacillin is not recommended) | Mallal 2008, PMID 18256392; Daly 2009, PMID 19483685 |
| HLA-B\*58:01 | drug | allopurinol severe skin reactions | Hung 2005, PMID 15743917 |
| HLA-B\*15:08, \*15:11, \*15:21 | drug-limited | carbamazepine Stevens-Johnson syndrome reported (HLA-B75 group with B\*15:02); limited evidence, no CPIC prescribing recommendation | Phillips 2018 (CPIC), PMID 29392710; Kaniwa 2010, PMID 21204807 (\*15:11); Jaruthamsophon 2017, PMID 28358139 (\*15:21) |
| HLA-B\*27 | disease | ankylosing spondylitis | Brewerton 1973, PMID 4123836; Schlosstein 1973, PMID 4688372 |
| HLA-C\*06:02 | disease | psoriasis | Nair 2006, PMID 16642438 |
| HLA-DQB1\*06:02 | disease | narcolepsy with cataplexy. A present or uncertain line adds: common, about 12-38% of people carry it, depending on ancestry, and narcolepsy with cataplexy affects about 0.02-0.18% of people, so most carriers never develop it | Mignot 2001, PMID 11179016; frequency: Kadotani 1998, PMID 9582188 |
| HLA-DRB1\*15:01 | disease | multiple sclerosis | Barcellos 2003, PMID 12557126 |
| HLA-DRB1\*01:01, \*04:01, \*04:04, \*04:05, \*04:08, \*14:02 | disease | rheumatoid arthritis, shared epitope alleles | Gregersen 1987, PMID 2446635 |

Each row reads present, absent, uncertain (the second allele is unresolved, some tied candidates fit, or the allele is a null or questionable-expression form such as `B*57:01:01N`) or not determined (the gene is missing, or every allele T1K typed there has quality 0). When only one allele of a gene has quality 0, the row is judged on the other allele: present when that allele carries it, uncertain when not, with the reason `other HLA-<gene> allele low confidence (T1K quality 0)` (the weak allele's own quality, which can also be below 0). The health-facts export keeps such a present drug-risk allele as an observation with an unresolved partner: it lists only the well-typed allele, and the gene stays partly assessed. The gene is still not passed to PharmCAT, so a present drug-risk allele there gets no drug guidance from step 27 and needs a clinical HLA test. When OptiType ran and types another pair than T1K at the gene (step 36 withholds it, or the comparison table above says the two disagree at two fields), an allele T1K did not call does not read absent: the row reads uncertain and gives the disagreement, with OptiType's pair, as the reason. Either caller can be the one that is right. A difference of T1K's expression suffix alone is not a disagreement. Step 36 writes one row for a gene: when its table holds rows of the gene that differ (one passes a result on and another holds it back, or they give other results), no row stands for the gene, whatever their order, and an allele T1K did not call there reads uncertain too. Rows that both hold the gene back, for other reasons, differ too. A reason is read without the spaces around it, so two rows that differ only in such a space are one result. A row that is not one step 36 writes (it is cut short, or its outside-call value is neither `yes` nor `no`) says nothing of the gene, and the allele reads uncertain with that reason. When the table's header names `Gene` twice, a row says nothing of any gene it names, under either column: the markers of HLA-A and of HLA-B both read uncertain, whichever column holds which gene. A gene name in quotes is the gene. A `drug-limited` row is listed only when it reads present or uncertain from T1K's own call. This is information about alleles, not a diagnosis: carrying one does not mean the condition or reaction will happen, and not carrying one does not rule it out.

**Rows the report shortens or labels.**

- A quality-0 allele with more than three tied candidates prints as `no confident call (N candidates, quality 0)`; `summary.json` keeps the first three and the count, the TSV keeps them all. This is common for DRB3, DRB4 and DRB5, which only some DR haplotypes carry.
- The HLA-HFE row is a T1K sequence allele of the HFE gene. The report labels it so it is not read as the haemochromatosis genotype: C282Y and H63D come from the variant calls. They appear with the ClinVar hits, and the HFE rule of [step 42](42-traits.md) reads the two sites together as one genotype (wt, C282Y, H63D on each copy).

## Important Notes
- HLA typing from WGS is **approximate** — clinical HLA typing for transplant or critical drug decisions uses dedicated high-resolution panels (sequence-based typing)
- WGS-based HLA typing is a preliminary research call: it can flag a risk allele for clinical follow-up. An absent call does not replace a clinical HLA test before prescribing carbamazepine, abacavir or allopurinol (HLA-A\*31:01, HLA-B\*15:02, \*57:01, \*58:01): two callers can agree on a false homozygote, and how often T1K misses these alleles on a full-depth genome is not measured here
- `scripts/08-hla-typing.sh` runs `t1k-build.pl` itself when the index for its T1K version and database release is missing (a few minutes). The gene positions come from GENCODE's annotation, not from the FASTA: built from the FASTA or its `.fai`, every gene gets `-1 -1` coordinates and T1K extracts no reads. The step stops when one of the six typed genes has no coordinates
- For a second caller, use OptiType (`HLA_QC=true`); it shares T1K's extracted reads, so the two can agree on the same wrong pair. A drug decision needs a clinical HLA test
- HLA region is the most polymorphic in the human genome — ambiguous calls are expected for rare alleles
