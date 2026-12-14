# Image tests

Every container image in `versions.env` runs a real command on the e2e fixture
here, and the test checks what the tool wrote. The **Container Test** workflow
(`.github/workflows/container-test.yml`) runs the rows a pull request
changes, and every row once a month.

- `commands.tsv`: the rows, one or more per `*_IMAGE` variable.
- `*.sh`, `*.vcf.in`, `*.toml`: files a row needs, mounted at `/smoke` (`*.vcf` is git-ignored, so a VCF here is named `.vcf.in`).
- `scripts/ci/image-smoke.sh`: prepares the inputs, runs the rows, checks them.
- `scripts/ci/changed-images.sh`: picks the rows a change must run.

An image with no row fails the workflow, so a new image cannot be added
untested.

## Which rows a pull request runs

- Every row of an image whose value in `versions.env` changed, or that is new.
- Each row that names a changed variable with `also=`: a coupled data
  variable, or another image the row reads. A row that reads another
  `versions.env` variable (an image or a data variable) in its command, its
  checks or a script of this folder it runs must name it with `also=`
  (`changed-images.sh --check` fails otherwise): the `MINIMAP2_SAMTOOLS_IMAGE`
  row compares its tools with `SAMTOOLS_IMAGE` and `MINIMAP2_IMAGE`, and
  `yleaf.sh` reads `YLEAF_DATA_VERSION`, so a change of any of them runs the
  row.
- Each row that is new or changed here, and each row that reads a changed file
  of this folder, directly or through another file here. A changed file that
  no row reads runs every image.
- When the test itself changed (`commands.tsv`, a file here other than this
  README, `image-smoke.sh`, `changed-images.sh` or the workflow): four cheap
  canary rows as well, named with the reason for each in `changed-images.sh`
  (`CANARY`). On a batch tip (a `lander/` or `review/` branch of this repo)
  such a change runs every image instead, and so does the label `smoke-full`
  on a pull request, from its next push.

A job runs one image. When only some of its rows are picked, the job is named
`smoke (VAR rows K)` (K counts the image's rows from 1), and the other rows
of that image are left out of the table it runs; each row keeps its line
number in the log.

## Run it

```bash
scripts/ci/image-smoke.sh --check            # table only, no docker
scripts/ci/image-smoke.sh PYPGX_IMAGE        # the rows of one image (docker, gh)
scripts/ci/image-smoke.sh --full ANNOTSV_IMAGE
```

To run images on a branch in CI, start the Container Test workflow by hand
with `images` set to `all`, `changed` or a list of variable names.

## Columns

Five columns, tab separated. A line starting with `#` is a comment.

| Column | Meaning |
|---|---|
| var | The `*_IMAGE` variable of `versions.env`. |
| opts | `-`, or a comma list: `root` (run as root), `net` (allow network), `full` (monthly and dispatch only), `also=VAR` (a coupled data variable, or another `*_IMAGE` variable the row reads: a change to it runs this row too), `rw=INPUT` (that input is writable). |
| needs | `-`, or a comma list of inputs (below). |
| command | Runs as `sh -c` in the image, in an empty `/out`, inputs at `/in` (read-only), this folder at `/smoke`, every `versions.env` variable in the environment, no network unless `net`. |
| expect | Bash, run on the host in the row's output folder after the command exits 0. Every check prints `[PASS]` or `[FAIL]`. |

Checks: `at_least NAME VALUE MIN`, `between NAME VALUE LO HI`,
`same NAME VALUE WANT`, `has NAME VALUE ERE`, `contains NAME FILE ERE`,
`nonempty NAME FILE`, `py NAME CODE`. Values: `vcf_records`, `mapped_pct`,
`snv_recall` (share of the GIAB truth SNVs a VCF calls), `sv_near` (records
at the planted deletion), `vcf_field`, `tsv_cell`, `tsv_count`, `csv_cell`,
`pharmcat_called`. An exit code alone is never the check.

## Inputs

| Name | What it is |
|---|---|
| ref | `mini.fa`: chr20:10.0-10.5 Mb of the fixture reference, with 3,000 random bases inserted after position 450,000, so the sample shows a 3 kb deletion there. `orig.fa` is the slice without them. |
| reads | Read pairs of that slice, `reads_R1.fq.gz` and `reads_R2.fq.gz`. |
| bam | Those reads aligned to `mini.fa` with minimap2: `mini.bam`. |
| truth | The GIAB v4.2.1 calls of the slice up to position 449,000 (`truth.vcf.gz`, `truth.bed`), and `query90.vcf.gz`, the truth without every tenth SNV. |
| longreads, longbam | Synthetic HiFi reads from both truth haplotypes, and their alignment. |
| fullref | The whole fixture reference, `ref.fa`. |
| slice | The fixture's GIAB BAM, `HG002_slice.bam`, with a read group for sample HG002 added. |
| telobam | `telo.bam`: `slice` plus 1,100 unmapped telomeric reads (`PLANTED=0` plants none), and `cytoBand.hg38.txt`, the repository's GRCh38 bands. |
| vcf, vcf50 | The fixture's VEP-annotated VCF, and its first 50 records without CSQ. |
| pgxvcf | Every site of chr10:94.7-95.0 Mb (CYP2C19, CYP2C9) called from `slice` with bcftools, reference sites included: PharmCAT counts a missing position as missing, not as reference. |
| revel, sv, cyrius | Fixture files: synthetic REVEL scores, the ten-record SV VCF, the Cyrius BAM. |
| dels | Two deletions for duphold: the planted one and a control. |
| bundle | The pypgx-bundle tag `PYPGX_BUNDLE_VERSION` names, unpacked from its checked archive in the fixture release. |
| mito | chrM calls from the slice BAM. |
| hlareads | Read pairs of the HLA slice (chr6:29.9-33.1 Mb). |
| qc | samtools flagstat and stats of `mini.bam`. |
| ehcatalog | A one-locus ExpansionHunter catalog for a CA repeat in `mini.fa`. |
| chain | A chain file that maps `mini.fa` onto itself. |
| annotsv | AnnotSV's annotation data (5.3 GB download). |

## Files from the fixture release

Two rows read a file that used to come from EBI at run time. An EBI outage
then failed the row for hours. Each file is now a checked copy in the fixture
release, listed in `tests/fixtures/mirrors.tsv` with its sha256 and
`smoke:VAR` in its `cases` column:

- `SAMTOOLS_HTTPS_IMAGE` reads, over https, a CRAM with the header of the
  1000 Genomes 30x NA12878 alignment that `docs/quick-test.md` uses, and no
  reads. Its only job is fetching over https, so it still runs with `net`. It
  checks the 3,366 `@SQ` lines and the line of chr22 with its GRCh38 length.
  `tests/fixtures/mirror-build/na12878-header-cram.sh` makes that CRAM from
  the EBI file, with a samtools image pinned by digest, and gives the same
  bytes on every run. samtools reads the 95 KB file in one plain GET, so the
  row does not test HTTP range reads.
- `T1K_IMAGE` builds its HLA index from `hla.dat.zip` of IPD-IMGT/HLA
  release 3.66.0 (the release `HLA_DB_RELEASE` pins). Its source is the
  versioned file in the ANHIG/IMGTHLA repository, tag `v3.66.0-alpha`, which
  `setup.sh` installs too. EBI serves only the latest release, so a pin on
  EBI's copy would break when the next release ships. The bytes are the
  same ones `t1k-build.pl --download IPD-IMGT/HLA` took from EBI for 3.66.0.
  It runs without network.

Four more rows take a fixed download from the release the same way, so
they run without network: `YLEAF_IMAGE` (the Yleaf data archive),
`PARASCOPY_IMAGE` (its two GRCh38 data files), `PARAPHASE_IMAGE` (the HG01175
SMN BAM and its index) and `PYPGX_IMAGE` (the `bundle` input).

Before a row runs, `image-smoke.sh` calls `scripts/ci/mirror.sh seed
smoke:VAR`. The file goes to `/in/mirror/smoke/`, or to
`/in/mirror/fetch/sha256-HEX` for a `fetch/` row, checked against its sha256.
A copy that matches in neither the fixture release nor its source fails the
row before its image starts. A file made by a recipe (`build:` source) comes
from the release only. The container gets `SMOKE_MIRROR`, the folder URL of
the release assets. A row that reads an asset over https names it as
`${SMOKE_MIRROR}/ASSET`, and `--check` fails unless a `mirrors.tsv` row of
that image lists the asset. The build-fixture job of the E2E workflow uploads
an asset the release lacks (`mirror.sh publish`). A change to a `smoke:` row
of `mirrors.tsv`, or to `mirror.sh`, runs the rows of those images.

## What the runner cannot test

- VEP runs with `--database` on 50 variants. The offline cache (about 26 GB)
  does not fit a runner.
- PCGR: the CPSR report needs the PCGR data bundle and the VEP cache of
  `PCGR_VEP_CACHE_RELEASE` (about 31 GB together). The row runs what the image
  carries: `cpsr --version`, its VEP on 50 variants with `--database`, the R
  package that writes the report, and a check that `cpsr --help` lists every
  flag step 17 passes.
- AnnotSV annotates only in the monthly and dispatched runs (5.3 GB of data).
  A pull request that changes it gets a warning to start the workflow by hand.
- MEGAnE builds its k-mer set of `mini.fa` and prints the options step 50
  passes. Its call needs a whole chromosome (on 500 kb it stops with an
  IndexError in its own code), so the call is tested by the e2e case
  `tests/e2e/mei-1.sh` on HG002's chr20.
