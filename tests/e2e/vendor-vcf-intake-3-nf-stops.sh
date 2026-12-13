#!/usr/bin/env bash
# VCF_PRECHECK stops a vendor VCF the steps would misread, before any analysis,
# naming the samplesheet row and the fix:
#   - Ensembl contig names (1, MT): without the stop, a run without clinvar
#     ended with exit 0, an empty haplogroup file and a wrong ROH summary. The
#     printed rename command, run as printed, gives the chr slice's ROH and
#     haplogroup outputs (case 2) exactly;
#   - a gVCF (reference blocks, ALT <*> or <NON_REF> with INFO/END) in the
#     vcf column: INTAKE_FORMAT, the intake gate, reads a block among its
#     first records and stops it there, before VCF_PRECHECK or PharmCAT
#     reads it (it used to die inside PHARMCAT_PREPROCESS);
#   - a plain VCF named *.g.vcf.gz with pharmcat selected: PharmCAT refuses the
#     name, so the message says to rename the file;
#   - a VCF in the companion gVCF column: INTAKE_FORMAT, the intake gate,
#     stops it before GVCF_PRECHECK's validator reads it;
#   - two samples in one VCF, merged with real bcftools: the steps would mix
#     their genotypes;
#   - a ##contig chr1 length that is GRCh37's: every position would be read on
#     the wrong build.
# And validate-setup.sh, on a VCF whose header has no ##contig lines: its REF
# spot-check runs real bcftools norm against the reference, passes the
# fixture VCF and fails a copy whose positions are shifted off its REF bases.
. "$(dirname "$0")/lib.sh"
. "$(dirname "$0")/vendor-vcf-intake.inc"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

# only_checks PROCESS: true when the run started no task but the input checks
# (VCF_PRECHECK and the sample identity binding, IDENTITY_*, which every
# supplied VCF passes first: docs/design/sample-identity.md), and PROCESS
# among them: no analysis task started.
# shellcheck disable=SC2329  # called through check
only_checks() {
  local others
  others=$(trace_names | grep -vE 'INTAKE_FORMAT|VCF_PRECHECK|IDENTITY_(ROSTER|BIND|COHORT)' | paste -sd' ' -)
  [ -z "$others" ] || { echo "    tasks besides the input checks: ${others}"; return 1; }
  grep -q "$1" <<<"$(trace_names)"
}
# shellcheck disable=SC2329  # called through check
only_precheck() { only_checks VCF_PRECHECK; }

# --- Ensembl contig names --------------------------------------------------------
mkdir -p "${INTAKE}/ensembl"
{ for c in $(seq 1 22) X Y; do echo "chr$c $c"; done; echo "chrM MT"; } > "${INTAKE}/to_ensembl.txt"
bcf annotate --no-version --rename-chrs intake/to_ensembl.txt -Oz -o "intake/ensembl/${SAMPLE}.vcf.gz" "${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
bcf index -f -t "intake/ensembl/${SAMPLE}.vcf.gz"
check "the Ensembl copy has no chr-named contig with records" \
  lacks '^chr' "$(bcf index -s "intake/ensembl/${SAMPLE}.vcf.gz" | cut -f1)"

sheet "${CASE_TMP}/ensembl.csv" "${INTAKE}/ensembl/${SAMPLE}.vcf.gz"
nf_run ensembl "${CASE_TMP}/ensembl.csv" roh,mito_haplogroup
LOG=$(cat "$NF_LOG")
check_eq "Ensembl names: pipeline normalizes the aliases" "$NF_RC" 0
R="${NF_OUT}/${SAMPLE}"
roh="${R}/roh/${SAMPLE}_roh.txt"
chr_roh="${INTAKE}/chr-run/${SAMPLE}_roh.txt"
haplogroup="${R}/mito/${SAMPLE}_haplogroup.txt"
chr_haplogroup="${INTAKE}/chr-run/${SAMPLE}_haplogroup.txt"
check "Ensembl names: ROH output is nonempty" test -s "$roh"
check "chr slice: ROH output is nonempty" test -s "$chr_roh"
check_eq "Ensembl names: ROH segments match the chr slice's" \
  "$(grep -v '^#' "$roh" 2>/dev/null | md5sum)" \
  "$(grep -v '^#' "$chr_roh" 2>/dev/null | md5sum)"
check "Ensembl names: haplogroup output is nonempty" test -s "$haplogroup"
check "chr slice: haplogroup output is nonempty" test -s "$chr_haplogroup"
check_eq "Ensembl names: haplogroup matches the chr slice's" \
  "$(md5sum < "$haplogroup" 2>/dev/null)" \
  "$(md5sum < "$chr_haplogroup" 2>/dev/null)"

# --- gVCF with pharmcat --------------------------------------------------------------
# The chr slice plus three reference blocks: one before its first record, so
# the file opens with a block as a real gVCF does, and one per common style.
mkdir -p "${INTAKE}/gvcf"
read -r FIRST_CHROM FIRST_POS <<<"$(bcf view -H "${SAMPLE}/vcf/${SAMPLE}.vcf.gz" | awk -F'\t' 'NR == 1 { print $1, $2; exit }')"
check "the slice's first record is past position 100" test "${FIRST_POS:-0}" -gt 100
{
  bcf view -h "${SAMPLE}/vcf/${SAMPLE}.vcf.gz" | grep '^##' | grep -v '^##INFO=<ID=END,'
  echo '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the reference block">'
  bcf view -h "${SAMPLE}/vcf/${SAMPLE}.vcf.gz" | grep '^#CHROM'
  bcf view -H "${SAMPLE}/vcf/${SAMPLE}.vcf.gz"
  printf '%s\t%s\t.\tN\t<*>\t0\t.\tEND=%s\tGT\t0/0\n' "$FIRST_CHROM" "$((FIRST_POS - 100))" "$((FIRST_POS - 1))"
  printf 'chr20\t10000001\t.\tN\t<*>\t0\t.\tEND=10000050\tGT\t0/0\n'
  printf 'chr10\t94700001\t.\tN\t<NON_REF>\t.\t.\tEND=94700100\tGT\t0/0\n'
} > "${INTAKE}/gvcf/unsorted.vcf"
in_genome "$BCFTOOLS_IMAGE" sh -c "set -e
  bcftools sort -Oz -o intake/gvcf/${SAMPLE}.g.vcf.gz intake/gvcf/unsorted.vcf
  bcftools index -f -t intake/gvcf/${SAMPLE}.g.vcf.gz"
check_eq "the gVCF has three reference blocks" \
  "$(vcf_count -i 'INFO/END!="."' "intake/gvcf/${SAMPLE}.g.vcf.gz")" 3
check "and opens with one" has $'\tEND=' "$(bcf view -H "intake/gvcf/${SAMPLE}.g.vcf.gz" | head -n 1)"

sheet "${CASE_TMP}/gvcf.csv" "${INTAKE}/gvcf/${SAMPLE}.g.vcf.gz"
nf_run gvcf "${CASE_TMP}/gvcf.csv" pharmcat,roh
LOG=$(cat "$NF_LOG")
check "gVCF: the run fails" test "$NF_RC" -ne 0
check "gVCF: the message names the row and the column, and says the bytes are a gVCF" \
  has "samplesheet row 1, column vcf: the file was given as a VCF, but its bytes are a gVCF; nothing was bound" "$LOG"
check "gVCF: not the precheck's later words" lacks "the row's VCF is a gVCF" "$LOG"
check "gVCF: stopped in INTAKE_FORMAT, before VCF_PRECHECK and PHARMCAT_PREPROCESS" only_checks INTAKE_FORMAT
check "gVCF: VCF_PRECHECK never ran" lacks 'VCF_PRECHECK' "$(trace_names)"

# --- A plain VCF named like a gVCF ---------------------------------------------------
mkdir -p "${INTAKE}/named"
cp "$CHR_VCF" "${INTAKE}/named/${SAMPLE}.g.vcf.gz"
cp "${CHR_VCF}.tbi" "${INTAKE}/named/${SAMPLE}.g.vcf.gz.tbi"
sheet "${CASE_TMP}/named.csv" "${INTAKE}/named/${SAMPLE}.g.vcf.gz"
nf_run named "${CASE_TMP}/named.csv" pharmcat
LOG=$(cat "$NF_LOG")
check "gVCF name only: the run fails" test "$NF_RC" -ne 0
check "gVCF name only: the message says to rename the file" \
  has "samplesheet row 1: the row's VCF has no reference blocks, but its name contains .g.vcf.*Rename the file" "$LOG"
check "gVCF name only: stopped in the precheck" only_precheck

# --- A VCF in the companion gVCF column ---------------------------------------------
# The intake gate: INTAKE_FORMAT reads each file's format from its bytes
# before any other task reads it, so a plain VCF in the gvcf column stops
# there, naming the row and column, and GVCF_PRECHECK's validator never runs
# on it.
mkdir -p "${INTAKE}/misplaced"
cp "$CHR_VCF" "${INTAKE}/misplaced/${SAMPLE}.vcf.gz"
cp "${CHR_VCF}.tbi" "${INTAKE}/misplaced/${SAMPLE}.vcf.gz.tbi"
cp "$CHR_VCF" "${INTAKE}/misplaced/companion.vcf.gz"
cp "${CHR_VCF}.tbi" "${INTAKE}/misplaced/companion.vcf.gz.tbi"
printf 'OwnGenome-call-pair-v1\n' > "${INTAKE}/misplaced/companion.pair.tsv"
printf 'sample,vcf,vcf_index,gvcf,gvcf_index,gvcf_provenance\n%s,%s,%s,%s,%s,%s\n' "$SAMPLE" \
  "${INTAKE}/misplaced/${SAMPLE}.vcf.gz" "${INTAKE}/misplaced/${SAMPLE}.vcf.gz.tbi" \
  "${INTAKE}/misplaced/companion.vcf.gz" "${INTAKE}/misplaced/companion.vcf.gz.tbi" \
  "${INTAKE}/misplaced/companion.pair.tsv" > "${CASE_TMP}/misplaced.csv"
nf_run misplaced "${CASE_TMP}/misplaced.csv" roh
LOG=$(cat "$NF_LOG")
check "VCF as a gVCF: the run fails" test "$NF_RC" -ne 0
check "VCF as a gVCF: the message names the row and the column" \
  has "samplesheet row 1, column gvcf: the file was given as a gVCF, but its bytes are a VCF" "$LOG"
check "VCF as a gVCF: stopped in INTAKE_FORMAT, before any other check" only_checks INTAKE_FORMAT
check "VCF as a gVCF: GVCF_PRECHECK's validator never ran" lacks 'GVCF_PRECHECK' "$(trace_names)"

# --- Two samples in one VCF ---------------------------------------------------------
# The fixture call plus a copy of it under another sample name, merged.
mkdir -p "${INTAKE}/joint"
FIRST=$(bcf query -l "${SAMPLE}/vcf/${SAMPLE}.vcf.gz" | head -n 1)
in_genome "$BCFTOOLS_IMAGE" sh -c "set -e
  echo '${SAMPLE}_B' > intake/joint/rename.txt
  bcftools reheader -s intake/joint/rename.txt -o intake/joint/b.vcf.gz ${SAMPLE}/vcf/${SAMPLE}.vcf.gz
  bcftools index -f -t intake/joint/b.vcf.gz
  bcftools merge -Oz -o intake/joint/${SAMPLE}.vcf.gz ${SAMPLE}/vcf/${SAMPLE}.vcf.gz intake/joint/b.vcf.gz
  bcftools index -f -t intake/joint/${SAMPLE}.vcf.gz"
check_eq "the merged VCF holds two samples" \
  "$(bcf query -l "intake/joint/${SAMPLE}.vcf.gz" | paste -sd, -)" "${FIRST},${SAMPLE}_B"

sheet "${CASE_TMP}/joint.csv" "${INTAKE}/joint/${SAMPLE}.vcf.gz"
nf_run joint "${CASE_TMP}/joint.csv" roh,mito_haplogroup
LOG=$(cat "$NF_LOG")
check "two samples: the run fails" test "$NF_RC" -ne 0
# The sample identity binding reads the VCF's sample column before
# VCF_PRECHECK does, and stops it in the same words.
check "two samples: the message names the row, the column and the count" \
  has "samplesheet row 1, column vcf: the file holds 2 samples" "$LOG"
check "two samples: the message prints the bcftools commands, with placeholders" \
  has "bcftools view -s NAME -a -c 1 -Oz -o NAME\.vcf\.gz FILE" "$LOG"
check "two samples: the message names neither sample" lacks "${SAMPLE}_B" "$LOG"
check "two samples: no analysis task started" only_checks IDENTITY_BIND

# --- A GRCh37 chr1 length in the header ------------------------------------------------
# The fixture call with only its chr1 ##contig line changed to GRCh37's length.
mkdir -p "${INTAKE}/grch37"
in_genome "$BCFTOOLS_IMAGE" sh -c "set -e
  bcftools view -h ${SAMPLE}/vcf/${SAMPLE}.vcf.gz \
    | sed 's/^##contig=<ID=chr1,length=248956422/##contig=<ID=chr1,length=249250621/' > intake/grch37/header.txt
  bcftools reheader -h intake/grch37/header.txt -o intake/grch37/${SAMPLE}.vcf.gz ${SAMPLE}/vcf/${SAMPLE}.vcf.gz
  bcftools index -f -t intake/grch37/${SAMPLE}.vcf.gz"
check "the copy's header gives GRCh37's chr1 length" \
  has '^##contig=<ID=chr1,length=249250621' "$(bcf view -h "intake/grch37/${SAMPLE}.vcf.gz")"

sheet "${CASE_TMP}/grch37.csv" "${INTAKE}/grch37/${SAMPLE}.vcf.gz"
nf_run grch37 "${CASE_TMP}/grch37.csv" roh,mito_haplogroup
LOG=$(cat "$NF_LOG")
check "GRCh37 length: the run fails" test "$NF_RC" -ne 0
check "GRCh37 length: the message names the row, column and build" \
  has "samplesheet row 1, column vcf: chr1 length 249250621" "$LOG"
check "GRCh37 length: the message gives both chr1 lengths" has 'chr1 length 249250621 differs from reference chr1 length 248956422' "$LOG"
check "GRCh37 length: no analysis task started" only_precheck
check "GRCh37 length: no ROH file published" test ! -e "${NF_OUT}/${SAMPLE}/roh"

# --- validate-setup.sh on VCFs without ##contig lines ----------------------------------
# nocontig38: the fixture call with its ##contig lines removed (same records).
# nocontig_shift: the same, every position moved 7 bases, so most REF bases
# no longer match the reference, as on another build.
for s in nocontig38 nocontig_shift; do mkdir -p "${G}/${s}/vcf"; done
in_genome "$BCFTOOLS_IMAGE" sh -c "set -e
  bcftools view -h ${SAMPLE}/vcf/${SAMPLE}.vcf.gz | grep -v '^##contig=' > intake/nocontig_header.txt
  bcftools reheader -h intake/nocontig_header.txt -o nocontig38/vcf/nocontig38.vcf.gz ${SAMPLE}/vcf/${SAMPLE}.vcf.gz
  bcftools index -f -t nocontig38/vcf/nocontig38.vcf.gz
  bcftools view ${SAMPLE}/vcf/${SAMPLE}.vcf.gz | awk -F'\t' -v OFS='\t' '/^#/ { print; next } { \$2 = \$2 + 7; print }' \
    | bcftools view -Oz -o intake/shifted.vcf.gz -
  bcftools reheader -h intake/nocontig_header.txt -o nocontig_shift/vcf/nocontig_shift.vcf.gz intake/shifted.vcf.gz
  bcftools index -f -t nocontig_shift/vcf/nocontig_shift.vcf.gz"
# Read the file itself: with a .tbi beside it, bcftools adds ID-only ##contig
# lines (no length) from the index, which validate-setup.sh then sees.
check "nocontig38 has no ##contig line in the file" lacks '^##contig' "$(gzip -dc "${G}/nocontig38/vcf/nocontig38.vcf.gz" | grep '^#')"
check_ge "nocontig38 has records" "$(vcf_count nocontig38/vcf/nocontig38.vcf.gz)" 100

for s in nocontig38 nocontig_shift; do
  echo "+ scripts/validate-setup.sh ${s}"
  "${REPO}/bin/og" setup check "$s" > "${CASE_TMP}/validate-${s}.log" 2>&1
  grep -E 'VCF|##contig' "${CASE_TMP}/validate-${s}.log" | sed 's/^/    | /'
done
V38=$(cat "${CASE_TMP}/validate-nocontig38.log")
VSH=$(cat "${CASE_TMP}/validate-nocontig_shift.log")
check "no ##contig lines: validate-setup says the header does not show the build" \
  has '\[WARN\].*VCF header has no (chr1 length|##contig lines), so it does not show the genome build' "$V38"
check "no ##contig lines, GRCh38 records: the REF spot-check passes (real bcftools norm)" \
  has '\[OK\].*VCF REF bases match the reference in all of the first [0-9]+ records' "$V38"
check "no ##contig lines, shifted records: the REF spot-check fails" \
  has '\[FAIL\].*VCF REF bases differ from the reference in [0-9]+ of the first [0-9]+ records: the VCF is not on GRCh38' "$VSH"
check "the spot-check ran on both (never a 'could not compare')" \
  lacks 'Could not compare the VCF' "${V38}${VSH}"

finish
