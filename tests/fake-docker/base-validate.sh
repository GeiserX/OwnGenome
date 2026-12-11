#!/usr/bin/env bash
# validate-setup.sh with Docker up, every required reference file present and
# a sample with a BAM and a VCF: all critical checks pass, exit 0.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1

run_expect 0 validate "${SCRIPTS}/validate-setup.sh" sample1
output_lacks validate 'unbound variable'
output_has validate 'Docker images are pulled'
output_has validate 'Whole pipeline:  \./scripts/run-all\.sh sample1 <male\|female>'
output_has validate 'or step by step, starting with:  \./scripts/06-clinvar-screen\.sh sample1'

# The optional Python image matters only after Cyrius is installed.
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
FAKE_DOCKER_MISSING_IMAGES='^python:' run_expect 0 cyrius-not-installed "${SCRIPTS}/validate-setup.sh"
output_lacks cyrius-not-installed 'Opt-in step 21:'
stamp="${GENOME_DIR}/tools/cyrius-${CYRIUS_VERSION}/INSTALLED"
mkdir -p "$(dirname "$stamp")"
printf 'installed\n' > "$stamp"
FAKE_DOCKER_MISSING_IMAGES='^python:' run_expect 0 cyrius-image-missing "${SCRIPTS}/validate-setup.sh"
output_has cyrius-image-missing '\[WARN\].*Opt-in step 21: its data is installed but its image is not pulled'
output_has cyrius-image-missing 'setup\.sh --cyrius '
run_expect 0 cyrius-image-present "${SCRIPTS}/validate-setup.sh"
output_has cyrius-image-present '\[OK\].*Opt-in step 21: its data and image '
rm -f "$stamp"

# --- free disk space, through a df in front of the fake one --------------------------
mkdir -p "${CASE_WORK}/df-bin"
cat > "${CASE_WORK}/df-bin/df" <<'SHIM'
#!/usr/bin/env bash
echo "Filesystem 1024-blocks Used Available Capacity Mounted on"
echo "fakefs 4294967296 0 $(( ${FAKE_FREE_GB:?} * 1048576 )) 0% /"
SHIM
chmod +x "${CASE_WORK}/df-bin/df"
with_free() { local gb=$1; shift; PATH="${CASE_WORK}/df-bin:${PATH}" FAKE_FREE_GB=$gb "$@"; }

# Under 200 GB on a fresh run: a FAIL, its text matches its threshold.
with_free 150 run_expect 1 disk-low "${SCRIPTS}/validate-setup.sh" sample1
output_has disk-low '\[FAIL\].*Free disk space: 150 GB, under the 200 GB minimum'
output_lacks disk-low 'Need 500 GB'

# The same space with the sample's Nextflow work directory, its cache and its last log naming that directory: a resume,
# so a WARN.
mkdir -p "${GENOME_DIR}/sample1/nextflow/work/ab" "${GENOME_DIR}/sample1/nextflow/.nextflow/cache/5e55-10n/db"
printf 'Nov-27 04:40:42.300 [main] DEBUG nextflow.Session - Work-dir: %s [ext2/ext3]\n' "${GENOME_DIR}/sample1/nextflow/work" \
  > "${GENOME_DIR}/sample1/nextflow/.nextflow.log"
with_free 150 run_expect 0 disk-resume "${SCRIPTS}/validate-setup.sh" sample1
output_has disk-resume "\[WARN\].*Free disk space: 150 GB, under the 200 GB minimum, but .*/sample1/nextflow/work exists"
output_has disk-resume 'a redone alignment'
output_lacks disk-resume '\[FAIL\].*Free disk space'
rm -rf "${GENOME_DIR}/sample1/nextflow"

# --- a FASTQ-only sample: a FASTQ start needs more space than a BAM start ------------
mkdir -p "${GENOME_DIR}/fq1/fastq"
for r in R1 R2; do printf 'placeholder\n' | gzip -c > "${GENOME_DIR}/fq1/fastq/fq1_${r}.fastq.gz"; done
with_free 300 run_expect 0 fastq-low "${SCRIPTS}/validate-setup.sh" fq1
output_has fastq-low '\[WARN\].*FASTQ start with 300 GB free: alignment alone can write about 450 GB'
output_has fastq-low 'Whole pipeline:  \./scripts/run-all\.sh fq1 <male\|female>'
output_has fastq-low 'starting with:  \./scripts/02-alignment\.sh fq1'
with_free 600 run_expect 0 fastq-ok "${SCRIPTS}/validate-setup.sh" fq1
output_lacks fastq-ok 'FASTQ start with'
# A BAM start with the same 300 GB gets no FASTQ warning.
with_free 300 run_expect 0 bam-300 "${SCRIPTS}/validate-setup.sh" sample1
output_lacks bam-300 'FASTQ start with'

# --- the VCF's genome build when its header does not show it -------------------------
# The hook answers `bcftools view -h` with header.txt. The REF check is the
# intake's own: the hook runs the scripts/lib/input-validation.sh that
# validate-setup mounts at /pgp-input-validation.sh, with a fake bcftools
# that gives spot-records.txt as the records and drops, as bcftools norm -c x
# drops a record whose REF is not the reference's, those spot-wrong.txt names
# (a contig, or contig:pos). No spot-records.txt: the run fails.
mkdir -p "${CASE_WORK}/fake-bcftools"
cat > "${CASE_WORK}/fake-bcftools/bcftools" <<'FAKE'
#!/usr/bin/env bash
case "$1 $2" in
  "view -h") cat "${CASE_WORK}/header.txt" ;;
  "view -H") cat "${CASE_WORK}/spot-records.txt" ;;
  "norm -c")
    [ "$3 $4 $6" = "x -f -o" ] || { echo "fake bcftools: unexpected norm call: $*" >&2; exit 2; }
    awk -F'\t' 'NR == FNR { w[$0] = 1; next } /^#/ || !(($1 in w) || (($1 ":" $2) in w))' \
      "${CASE_WORK}/spot-wrong.txt" "$8" > "$7" ;;
  *) echo "fake bcftools: no answer for: $*" >&2; exit 2 ;;
esac
FAKE
chmod +x "${CASE_WORK}/fake-bcftools/bcftools"
cat > "${CASE_WORK}/vcf-hook" <<'HOOK'
#!/usr/bin/env bash
shift   # the image
if [ "${1:-}" = bcftools ] && [ "${2:-}" = view ] && [ "${3:-}" = -h ]; then
  cat "${CASE_WORK}/header.txt"
elif [ "${1:-}" = sh ] && [[ "${3:-}" == *"/pgp-input-validation.sh refcheck "* ]]; then
  echo "$3" > "${CASE_WORK}/spot.cmd"
  printf '%s\n' "$5" "$6" > "${CASE_WORK}/spot.args"
  sh -n -c "$3" || exit
  [ -f "${CASE_WORK}/spot-records.txt" ] || exit 1
  validator=$(tr ' ' '\n' <<<"${FAKE_DOCKER_VOLUMES:-}" | sed -n 's#^\(.*\):/pgp-input-validation\.sh:ro$#\1#p')
  [ -f "$validator" ] || { echo "no validator mounted at /pgp-input-validation.sh" >&2; exit 1; }
  echo "$validator" > "${CASE_WORK}/spot.validator"
  fasta="${GENOME_DIR}${6#/genome}"
  PATH="${CASE_WORK}/fake-bcftools:${PATH}" bash "$validator" refcheck "$5" "$fasta" "${fasta}.fai" VCF 2>&1
  exit
fi
exit 0
HOOK
chmod +x "${CASE_WORK}/vcf-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/vcf-hook"
COLS=$'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1'
vcf_header() { { echo '##fileformat=VCFv4.2'; for l in "$@"; do [ -z "$l" ] || echo "$l"; done; echo "$COLS"; } > "${CASE_WORK}/header.txt"; }
# spot_records N1 [N2]: N1 chr1 records, then N2 chr2 records; spot_wrong
# KEY...: the records whose REF is not the reference's.
spot_records() {
  awk -v a="$1" -v b="${2:-0}" 'BEGIN { OFS = "\t"
    for (i = 1; i <= a; i++) print "chr1", 1000 + i, ".", "A", "G", 50, "PASS", ".", "GT", "0/1"
    for (i = 1; i <= b; i++) print "chr2", 1000 + i, ".", "A", "G", 50, "PASS", ".", "GT", "0/1" }' > "${CASE_WORK}/spot-records.txt"
}
spot_wrong() { printf '%s\n' "$@" > "${CASE_WORK}/spot-wrong.txt"; }
# The reference has chr2 and chrM as well.
printf 'chr2\t242193529\t253105752\t60\t61\nchrM\t16569\t499291315\t60\t61\n' >> "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"

# GRCh38 chr1 length: OK by the header, and the REF check runs anyway, on
# up to 100 records of each contig.
vcf_header '##contig=<ID=chr1,length=248956422>'
rm -f "${CASE_WORK}/spot.cmd"
spot_records 1000; spot_wrong ''
run_expect 0 build-38 "${SCRIPTS}/validate-setup.sh" sample1
output_has build-38 '\[OK\].*VCF genome build: GRCh38'
output_has build-38 '\[OK\].*VCF REF bases match the reference: they differ in 0 of 100 records sampled across 1 contig\(s\) \(0\.0%\)'
[ -f "${CASE_WORK}/spot.cmd" ] || fail "build-38: the REF check did not run"
[ "$(cat "${CASE_WORK}/spot.validator")" = "${REPO_ROOT}/scripts/lib/input-validation.sh" ] \
  || fail "build-38: validate-setup does not run the intake's own REF check: $(cat "${CASE_WORK}/spot.validator")"

# A GRCh37 file given GRCh38 lengths (bcftools reheader --fai, no liftover):
# the header says GRCh38, the REF bases do not. FAIL, naming the contig.
spot_wrong chr1
run_expect 1 build-38-relabeled "${SCRIPTS}/validate-setup.sh" sample1
output_has build-38-relabeled '\[FAIL\].*VCF REF bases: its REF bases differ from the reference in more than 5% of the records sampled on'
output_has build-38-relabeled '1 of 1 contig\(s\): chr1 \(100 of 100\)\.'

# One wrong contig after 1000 records that match: the first records alone
# pass; per contig, chr2 differs in every record and validate-setup fails,
# as the run's intake does. A sparse one (3 records) the same.
spot_records 1000 100; spot_wrong chr2
run_expect 1 build-late-contig "${SCRIPTS}/validate-setup.sh" sample1
output_has build-late-contig 'differ from the reference in more than 5% of the records sampled on'
output_has build-late-contig '1 of 2 contig\(s\): chr2 \(100 of 100\)\.'
spot_records 1000 3
run_expect 1 build-sparse-contig "${SCRIPTS}/validate-setup.sh" sample1
output_has build-sparse-contig '1 of 2 contig\(s\): chr2 \(3 of 3\)\.'

# GRCh38 lengths, matching REF bases, but the header names hg19: FAIL.
spot_records 1000; spot_wrong ''
vcf_header '##reference=file:///data/hg19.fa' '##contig=<ID=chr1,length=248956422>'
run_expect 1 build-38-declared-37 "${SCRIPTS}/validate-setup.sh" sample1
output_has build-38-declared-37 '\[FAIL\].*VCF header declares GRCh37/hg19 \(##reference=file:///data/hg19\.fa\)'
# A GRCh38 reference name with "hg19" nowhere and "GRCh38" in it passes.
vcf_header '##reference=file:///data/GRCh38_no_alt_analysis_set.fasta' '##contig=<ID=chr1,length=248956422>'
run_expect 0 build-38-declared-38 "${SCRIPTS}/validate-setup.sh" sample1
output_lacks build-38-declared-38 'declares GRCh37'

# GRCh37 chr1 length: FAIL.
vcf_header '##contig=<ID=chr1,length=249250621>'
run_expect 1 build-37 "${SCRIPTS}/validate-setup.sh" sample1
output_has build-37 '\[FAIL\].*VCF genome build: GRCh37/hg19'

# A supported Ensembl alias warns on GRCh38. The same name on GRCh37 still fails.
# The REF check reads the records on 1 and MT as chr1 and chrM, as the run's
# intake does once it has normalized the names: OK when their bases match,
# FAIL naming the contig when they differ.
vcf_header '##contig=<ID=1,length=248956422>' '##contig=<ID=MT,length=16569>'
awk 'BEGIN { OFS = "\t"
  for (i = 1; i <= 1000; i++) print "1", 1000 + i, ".", "A", "G", 50, "PASS", ".", "GT", "0/1"
  for (i = 1; i <= 5; i++) print "MT", 100 + i, ".", "A", "G", 50, "PASS", ".", "GT", "1/1" }' > "${CASE_WORK}/spot-records.txt"
run_expect 0 build-ensembl-38 "${SCRIPTS}/validate-setup.sh" sample1
output_has build-ensembl-38 '\[WARN\].*VCF uses chromosome aliases .*pipeline normalizes supported aliases and rejects collisions'
output_has build-ensembl-38 '\[OK\].*VCF genome build: GRCh38'
output_has build-ensembl-38 '\[OK\].*VCF REF bases match the reference: they differ in 0 of 105 records sampled across 2 contig\(s\) \(0\.0%\)'
output_lacks build-ensembl-38 'likely GRCh37'
spot_wrong chr1
run_expect 1 build-ensembl-38-wrong "${SCRIPTS}/validate-setup.sh" sample1
output_has build-ensembl-38-wrong '1 of 2 contig\(s\): chr1 \(100 of 100\)\.'
# Records under both names of chr1, 100 on chr1 that match and then 3 on 1
# that do not: the REF check stops on the alias collision, as the run's
# normalize does, before its 100-record cap could merge them and never
# sample the 1 records.
vcf_header '##contig=<ID=chr1,length=248956422>' '##contig=<ID=1,length=248956422>'
awk 'BEGIN { OFS = "\t"
  for (i = 1; i <= 100; i++) print "chr1", 1000 + i, ".", "A", "G", 50, "PASS", ".", "GT", "0/1"
  for (i = 1; i <= 3; i++) print "1", 5000 + i, ".", "C", "G", 50, "PASS", ".", "GT", "0/1" }' > "${CASE_WORK}/spot-records.txt"
spot_wrong 1:5001 1:5002 1:5003 chr1:5001 chr1:5002 chr1:5003
run_expect 1 build-alias-collision "${SCRIPTS}/validate-setup.sh" sample1
output_has build-alias-collision '\[FAIL\].*VCF REF bases: contig alias collision: chr1 and 1 both name chr1'
output_lacks build-alias-collision 'VCF REF bases match the reference'
spot_records 1000; spot_wrong ''
vcf_header '##contig=<ID=1,length=249250621>'
run_expect 1 build-ensembl-37 "${SCRIPTS}/validate-setup.sh" sample1
output_has build-ensembl-37 '\[FAIL\].*VCF genome build: GRCh37/hg19'

# An unknown chr1 length: WARN, then the REF check decides. All REF bases match: OK.
vcf_header '##contig=<ID=chr1,length=12345>'
run_expect 0 build-unknown "${SCRIPTS}/validate-setup.sh" sample1
output_has build-unknown "\[WARN\].*VCF chr1 length \(12345\) is neither GRCh38's"
output_has build-unknown '\[OK\].*VCF REF bases match the reference: they differ in 0 of 100 records'
[ "$(cat "${CASE_WORK}/spot.args")" = "/genome/sample1/vcf/sample1.vcf.gz
/genome/reference/GRCh38_no_alt_analysis_set.fasta" ] \
  || fail "build-unknown: wrong REF check paths: $(cat "${CASE_WORK}/spot.args")"
# shellcheck disable=SC2016 # literal "$1" and "$2" inside the generated sh -c script
grep -qF 'bash /pgp-input-validation.sh refcheck "$1" "$2" "$2.fai" VCF' "${CASE_WORK}/spot.cmd" \
  || fail "build-unknown: the REF check is not the intake's refcheck on the VCF and the reference"

# No ##contig lines and most REF bases differ: FAIL.
vcf_header ''
spot_wrong chr1
run_expect 1 build-none-wrong "${SCRIPTS}/validate-setup.sh" sample1
output_has build-none-wrong '\[WARN\].*VCF header has no ##contig lines'
output_has build-none-wrong '\[FAIL\].*VCF REF bases: its REF bases differ from the reference in more than 5%'

# A few differ (5% or less of each contig): WARN only.
spot_wrong chr1:1001 chr1:1002
run_expect 0 build-none-few "${SCRIPTS}/validate-setup.sh" sample1
output_has build-none-few '\[WARN\].*VCF REF bases differ from the reference in 2 of 100 records sampled across 1 contig\(s\) \(2\.0%\)$'

# Contig lines without chr1: WARN; the REF check cannot run: WARN, never a silent pass.
vcf_header '##contig=<ID=chr20,length=64444167>'
rm -f "${CASE_WORK}/spot-records.txt"
run_expect 0 build-nochr1 "${SCRIPTS}/validate-setup.sh" sample1
output_has build-nochr1 '\[WARN\].*VCF header has no chr1 length'
output_has build-nochr1 "\[WARN\].*Could not compare the VCF's REF bases with the reference"
