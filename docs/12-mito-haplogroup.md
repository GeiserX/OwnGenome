# Step 12: Mitochondrial Haplogroup

## What This Does
Determines the maternal lineage from mitochondrial DNA (mtDNA) variants, and checks the mtDNA for a second person's reads (contamination).

## Why
The mitochondrial haplogroup reveals deep maternal ancestry. The step gives no health reading for a haplogroup: the reported links between haplogroups and disease come mostly from small case-control studies, which population structure in mtDNA easily misleads, and many did not replicate (Salas and Elson, J Genet Genomics 2015, PMID 25953355). [What the pipeline does not report](not-reported.md) lists this with the other results left out on purpose.

A sample with DNA of two people shows two mtDNA haplogroups at once: the variants of the second one appear as heteroplasmies at a similar level. haplocheck looks for that pattern. It is a check of the sample, not of the person: `YES` means the calls of this sample, above all its heterozygous ones, may mix two people.

## Tool
- **haplogrep3** (Medical University of Innsbruck): the haplogroup
- **haplocheck** 1.3.3 (Weissensteiner et al., Genome Res 2021): the contamination check

## Docker Image
- `HAPLOGREP3_IMAGE`, `HAPLOCHECK_IMAGE`, and `BCFTOOLS_IMAGE` to prepare the calls

Pinned in `versions.env`; [Image versions](versions.md) lists the current tags.

> The image is the Bioconda build of haplogrep3 3.2.2. It classifies without a network: the image test runs it with `--network none`. It replaced a digest-pinned build of 3.2.1 from a personal Docker Hub account; on the image test's chrM calls of the HG002 fixture both give H5a7 with quality 1.0000 and the same found and remaining polymorphisms.

## Input

The step reads, first match:

1. `${SAMPLE}/mito/${SAMPLE}_chrM_filtered.vcf.gz`, step 20's Mutect2 calls in mitochondrial mode. Mutect2 reports each allele's fraction. haplocheck reads these fractions to check for contamination. The step keeps the PASS records (possible NuMTs are filtered by step 20), splits multi-allelic records, and drops each alternate allele that Mutect2 failed on its own (its `AS_FilterStatus`), so a failed allele at a PASS site does not reach haplogrep3 or haplocheck. An allele is kept only when its status is `SITE` or `PASS`. An unresolved status (`.`, as in `PASS|.`) drops that allele as well, and when `AS_FilterStatus` gives a different number of statuses than the record has ALT alleles, every ALT at the site is dropped. A missing allele is therefore not always one that Mutect2 failed.
2. Otherwise the chrM records of `${SAMPLE}/vcf/${SAMPLE}.vcf.gz` (step 03). DeepVariant calls chrM as a diploid nuclear contig, so this is the fallback, and haplocheck does not run on it. Its heterozygous calls carry FORMAT/VAF, which haplogrep3 does not read. Only its homozygous ALT calls contribute variants to the profile.

haplogrep3 classifies with `--hetLevel 0.9` in both the script and Nextflow. For heterozygous calls with FORMAT/AF, it keeps ALT alleles at a fraction of 0.9 or more. Lower fractions do not enter its haplogroup profile. Homozygous ALT calls are kept regardless of AF. The threshold does not change haplocheck's contamination check or step 20's heteroplasmy report. It does change the haplogroup when the reads hold two mtDNA lineages: with a second person's mtDNA at a fraction c of the reads, the sample's own lineage alleles are read at about 1 - c, so above c = 0.1 they fall under 0.9 and leave the profile. haplogrep3 then classifies what the two lineages share, an older branch or a wrong one. So when haplocheck says `YES`, the reports and the live card mark the haplogroup "unreliable: two mtDNA lineages in the reads", add the major and minor haplogroups haplocheck found, and leave out the explore links.

Run step 20 before step 12 for the Mutect2 input. The Nextflow pipeline does the same: with `mito_variants` in `--tools` (it is in the default set), `mito_haplogroup` reads `MITO_VARIANTS`' calls and runs `HAPLOCHECK`.

## Command
```bash
./scripts/12-mito-haplogroup.sh your_sample
```

By hand, on step 20's calls:

```bash
source versions.env   # from the repository root
SAMPLE=your_sample
GENOME_DIR=/path/to/your/data
M=/genome/${SAMPLE}/mito

# PASS records, one allele per record, without the alleles Mutect2 failed one by one
# (scripts/lib/mito-pass-alleles.awk reads AS_FilterStatus before the split, as the script does)
docker run --rm --network none -v "${GENOME_DIR}:/genome" \
  -v "${PWD}/scripts/lib/mito-pass-alleles.awk:/mito-pass-alleles.awk:ro" "${BCFTOOLS_IMAGE}" bash -euo pipefail -c \
  "gzip -dc ${M}/${SAMPLE}_chrM_filtered.vcf.gz | awk -f /mito-pass-alleles.awk | bcftools norm -m-any -Ou \
     | bcftools view -i 'INFO/OG_MITO_PASS=1' -Ou \
     | bcftools annotate -x INFO/OG_MITO_PASS -Oz -o ${M}/${SAMPLE}_chrM_for_haplogroup.vcf.gz"

docker run --rm --network none -v "${GENOME_DIR}:/genome" "${HAPLOGREP3_IMAGE}" \
  haplogrep3 classify --tree phylotree-fu-rcrs@1.2 --hetLevel 0.9 \
    --input ${M}/${SAMPLE}_chrM_for_haplogroup.vcf.gz \
    --output ${M}/${SAMPLE}_haplogroup.txt --extend-report

docker run --rm --network none -v "${GENOME_DIR}:/genome" "${HAPLOCHECK_IMAGE}" \
  haplocheck --raw --out ${M}/${SAMPLE}_haplocheck.txt ${M}/${SAMPLE}_chrM_for_haplogroup.vcf.gz
```

## Output

| File | Contents |
|---|---|
| `mito/${SAMPLE}_haplogroup.txt` | haplogrep3's haplogroup and quality |
| `mito/${SAMPLE}_haplocheck.txt` | haplocheck's report (Mutect2 input only): `Contamination Status` (`YES`, `NO` or `ND`, not determined), `Contamination Level` |
| `mito/${SAMPLE}_haplocheck.raw.txt` | haplocheck's raw report (`--raw`, Mutect2 input only): the same columns, plus the `Major Haplogroup` and `Minor Haplogroup` it found. The standard report does not name them |
| `mito/${SAMPLE}_chrM_for_haplogroup.vcf.gz` | the chrM calls both tools read |
| `mito/${SAMPLE}_chrM.fasta` | the mtDNA sequence, the file the services below read (about 17 kB). The Nextflow pipeline publishes the same file there (`MITO_EXTRACT_CHRM`) |

When it ends, the step prints the haplogroup and its quality, with the reports' one-line note under it (a haplogroup follows the direct maternal line only), and the Nextflow task does the same (`bin/haplogrep3-call`). An empty or header-only table, or a haplogroup that is empty, `.` or `NA`, prints "Haplogroup: not called" and no note.

Both reports (step 24 and the text report) show the haplogroup and the contamination status, or "not checked" when the input was the step 03 VCF, and the links of the next section built from the haplogroup.

The FASTA is the reference chrM (the rCRS, in GRCh38) with the sample's majority alleles applied: the Mutect2 calls with an allele fraction of 0.5 or more, or the haploid and homozygous ALT calls of the step 03 VCF. A position without a call reads as the reference only where the BAM has 10 or more reads over it (mapping quality 20, base quality 10): every other position is `N`, so a base the reads did not cover is not written as an rCRS base. Without a BAM (a run from a VCF only) the depth is not known, and a position without a call reads as the reference whether it was read or not. The file says so itself: its record is named `<sample>_chrM_reference_filled`, with the description `read depth unknown (no BAM): a position without a call is the reference base, whether reads covered it or not`. Treat such a sequence as reference-filled: do not read an uncalled position as an observed base. With no call to apply (no chrM record, only no-calls, or no majority allele), no FASTA is written. A chip (array) VCF from `chip-to-vcf.sh` types too few chrM positions, so the step skips it and writes no haplogroup and no FASTA (see the [chip data guide](chip-data-guide.md)). A heteroplasmy below 0.5 is not in it. Mutect2 alleles at AF 0.5 to below 0.9 can therefore appear in the FASTA while absent from the haplogroup profile.

## Explore your branch further

A haplogroup is a branch of the maternal family tree. The routes below are free first. Each was checked on its own pages on 2026-10-25; prices and policies change, so read the service's page before you send anything.

**This pipeline never uploads anything.** An upload shares the file with that service, under its own terms. An mtDNA sequence is your maternal line, and through it your mother's, siblings' and maternal relatives' too.

| Route | Cost | What you send | What you get | Checked 2026-10-25 |
|---|---|---|---|---|
| FamilyTreeDNA Discover, `https://discover.familytreedna.com/mtdna/<haplogroup>` | free, no account | no file: the haplogroup name goes in the link | the branch's age, the countries its testers name, ancient DNA samples on it, a migration map | the page loads its data from `https://discover.familytreedna.com/resources/mtdna/<haplogroup>.json`, which answered for `H5a7` with no login; its search (`/HaplogroupSearchMt/<name>`) found `H5a7` exactly |
| YFull MTree, `https://www.yfull.com/mtree/<haplogroup>/` | free to browse | no file: the haplogroup name goes in the link | the branch on YFull's mtDNA tree, with its age estimates | `/mtree/H5a7/` answers 200 |
| Decoding Us Navigator, `https://decoding-us.com/download` | free | nothing: the app runs on your computer and reads your BAM or CRAM | haplogroup placement and coverage metrics; you choose later whether to publish anonymised summaries | an alpha (v0.1.0-beta.1, 2026-09-03); its mtDNA tree is on T2T-CHM13 coordinates, not the rCRS names haplogrep3 uses; we have not run it on a GRCh38 BAM |
| YFull mtDNA analysis | free after a paid YFull Y analysis (step 37) | the FASTA above | your branch on the MTree, your mutations against the rCRS and the RSRS | YFull's FAQ says it analyses FASTA files of the full mtDNA sequence; its order page says the free mtDNA analysis opens only after payment for the Y. We found no mtDNA-only order on its site |

Names differ between trees. haplogrep3 uses the names of PhyloTree 17 Forensic Update (`phylotree-fu-rcrs@1.2`; [Dür et al. 2021](https://doi.org/10.3390/ijms22115747)), which keeps PhyloTree 17's names and adds subclades; FamilyTreeDNA Discover uses its own Mitotree (release 2026.10.07 on the day we checked), and YFull its MTree, which started from PhyloTree 17. If a link shows no page, type the haplogroup into the service's search: Discover offers the nearest branch it has.

## Runtime
4 to 22 seconds for the chrM extraction, haplogrep3 and haplocheck together, measured in three 30-40x WGS runs ([runtime](hardware-requirements.md#runtime-per-step)).

## Interpretation
- Common European haplogroups: H, U, J, T, K, V, W, X
- The output includes HaploGrep's quality score (0 to 1): how well the sample's variants fit the branch on the tree, a [Kulczynski measure](https://haplogrep.readthedocs.io/en/stable/kulczynski/), not a probability. Both reports show it as "Fit to the tree (HaploGrep quality)", with the tree. HaploGrep's own bands: over 0.90 fine, 0.80 to 0.90 moderate, 0.80 or less low. At moderate or low the reports call the haplogroup tentative. A report from before the score was kept says "not recorded". It does not rule out a second branch that fits as well: the step asks for one hit, so a tie between two branches is not shown.
- Discordant variants alone do not establish heteroplasmy. Read step 20's allele fractions and haplocheck's contamination report alongside the haplogroup.
- Contamination `YES` with a level of a few percent: compare with step 33's VerifyBamID2 estimate, which reads the nuclear genome. The two can differ when the mtDNA copy number differs between the two people's cells.
