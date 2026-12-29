#!/usr/bin/env bash
# Regression checks for scripts/04d-pangenie.sh:
# 1. Substituted panel file fails MD5 verification before any container runs.
# 2. Missing/failing og sv pangenie-biallelic preflight fails before indexing.
# 3. Symlinked sample or sv_pangenie output directories are rejected (exit 2).
# 4. Contigs run in ${REF}.fai order, bcftools uses --no-version, samtools omits
#    block_size, and only the private workspace is mounted writable.
# 5. Concurrent publishers serialize VCF + .tbi renames and a failed second
#    rename leaves no stale index beside a new VCF.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1

# Seed a reference .fai with all 23 required panel contigs (chr1-22, chrX) in
# non-standard order (chrX before chr2 before chr1) plus excluded chrY and chrM.
{
  printf 'chrX\t1000\t0\t50\t51\n'
  printf 'chr2\t1000\t0\t50\t51\n'
  printf 'chrY\t1000\t0\t50\t51\n'
  printf 'chrM\t1000\t0\t50\t51\n'
  printf 'chr1\t1000\t0\t50\t51\n'
  for n in {3..22}; do
    printf 'chr%d\t1000\t0\t50\t51\n' "$n"
  done
} > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"

mkdir -p "${GENOME_DIR}/reference/pangenie"
printf 'panel-multiallelic\n' > "${GENOME_DIR}/reference/pangenie/cactus_filtered_ids.vcf.gz"
printf 'panel-biallelic\n' > "${GENOME_DIR}/reference/pangenie/cactus_filtered_ids_biallelic.vcf.gz"

md5_of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | awk '{print $1}'
  elif command -v md5 >/dev/null 2>&1; then md5 -q "$1"
  else openssl md5 -r "$1" | awk '{print $1}'; fi
}
GOOD_PANEL_MD5=$(md5_of "${GENOME_DIR}/reference/pangenie/cactus_filtered_ids.vcf.gz")
GOOD_BI_MD5=$(md5_of "${GENOME_DIR}/reference/pangenie/cactus_filtered_ids_biallelic.vcf.gz")

step="${SCRIPTS}/04d-pangenie.sh"

# 1. Substituted panel fails checksum before any container runs.
: > "$FAKE_DOCKER_LOG"
run_expect 1 bad-panel "$step" sample1
grep -Fq "PanGenie panel checksum mismatch" "${CASE_WORK}/bad-panel.out" || {
  cat "${CASE_WORK}/bad-panel.out"
  fail "substituted panel did not report checksum mismatch"
}
[ ! -s "$FAKE_DOCKER_LOG" ] || fail "container ran despite bad panel checksum"

# Shim md5sum so the synthetic panel files match the pinned MD5s from versions.env
# without altering any other file's digest.
mkdir -p "${CASE_WORK}/shims"
REAL_MV=$(command -v mv)
REAL_MKDIR=$(command -v mkdir)
REAL_SLEEP=$(command -v sleep)
REAL_OPENSSL=$(command -v openssl)
export REAL_MV REAL_MKDIR REAL_SLEEP REAL_OPENSSL
# Read pinned MD5s from versions.env so the test uses the real values.
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
export GOOD_PANEL_MD5 GOOD_BI_MD5 PANGENIE_PANEL_MD5 PANGENIE_PANEL_BIALLELIC_MD5

cat > "${CASE_WORK}/shims/md5sum" <<'SHIM'
#!/usr/bin/env bash
set -euo pipefail
file=${*: -1}
got=$("$REAL_OPENSSL" md5 -r "$file" | awk '{print $1}')
if [ "$got" = "$GOOD_PANEL_MD5" ]; then
  printf '%s  %s\n' "$PANGENIE_PANEL_MD5" "$file"
elif [ "$got" = "$GOOD_BI_MD5" ]; then
  printf '%s  %s\n' "$PANGENIE_PANEL_BIALLELIC_MD5" "$file"
else
  printf '%s  %s\n' "$got" "$file"
fi
SHIM
chmod +x "${CASE_WORK}/shims/md5sum"
export PATH="${CASE_WORK}/shims:${PATH}"

use_output_hook
cat > "${CASE_WORK}/pangenie-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# Reject preflight when asked: behave like main's older og binary, whose help
# dispatcher prints the other sv subcommands and exits 0 for an unknown sv verb.
if [ "${FAIL_OG_PREFLIGHT:-0}" = 1 ] && [ "${2:-}" = "/pgp-bin/og" ]; then
  printf 'og sv svlen-fix [args]\nog sv inv-filter [args]\n'
  exit 0
fi
if [ "${2:-}" = "/pgp-bin/og" ]; then
  printf 'og sv pangenie-biallelic --panel BIALLELIC.vcf[.gz] IN.vcf[.gz]|- OUT.vcf|-\n'
  exit 0
fi
# Respond to BAM integrity check (`samtools quickcheck`).
if [ "${2:-}" = "samtools" ] && [ "${3:-}" = "quickcheck" ]; then
  if [ "${FAIL_QUICKCHECK:-0}" = 1 ]; then
    echo "samtools quickcheck: /genome/sample1/aligned/sample1_sorted.bam had no EOF block (fake)" >&2
    exit 1
  fi
  exit 0
fi
# Respond to BAM header contig check (`samtools view -H`).
if [ "${2:-}" = "samtools" ] && [ "${3:-}" = "view" ] && [ "${4:-}" = "-H" ]; then
  contigs=${FAKE_BAM_CONTIGS:-"chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM"}
  for c in $contigs; do
    printf '@SQ\tSN:%s\tLN:1000\n' "$c"
  done
  exit 0
fi
# Respond to private BAM index build (`samtools index -@ N -b -o /pangenie-work/reads.bam.bai BAM`).
if [ "${2:-}" = "samtools" ] && [ "${3:-}" = "index" ]; then
  if [ "${FAIL_BAM_INDEX:-0}" = 1 ]; then
    echo "samtools index: failed to create index (unsorted or damaged BAM, fake)" >&2
    exit 1
  fi
  out_idx=""
  prev=""
  for arg in "${@:4}"; do
    if [ "$prev" = "-o" ]; then out_idx=$arg; break; fi
    prev=$arg
  done
  if [ "$out_idx" != "/pangenie-work/reads.bam.bai" ]; then
    echo "fake samtools index: expected -o /pangenie-work/reads.bam.bai, got '${out_idx}'" >&2
    exit 2
  fi
  printf 'private-bai\n' > "$(host_path "$out_idx")"
  exit 0
fi
# Record chromosome order on each PanGenie-index/PanGenie call and emit the final VCF/index on concat.
if [ "${2:-}" = "bash" ] && [ "${3:-}" = "-c" ]; then
  script_body=${4:-}
  case "$script_body" in
    *"samtools view -F"*"awk"*)
      # Run the script's real read-check body against a fake samtools that
      # applies the real -F <hex> bitmask filter and requires explicit -X with
      # the private workspace index.
      mkdir -p "${CASE_WORK}/fake-samtools"
      cat > "${CASE_WORK}/fake-samtools/samtools" <<'ST'
#!/usr/bin/env bash
set -euo pipefail
if [ "${FAIL_READ_CHECK:-0}" = 1 ]; then
  echo "samtools view: failed to read BAM (fake)" >&2
  exit 1
fi
mask=0
idx=""
contig=""
if [ "${1:-}" = "view" ] && [ "${2:-}" = "-F" ] && [ "${4:-}" = "-X" ]; then
  mask=$(( ${3} ))
  idx=${6:-}
  contig=${7:-}
fi
if [ "$idx" != "/pangenie-work/reads.bam.bai" ]; then
  echo "fake samtools view: expected -X <bam> /pangenie-work/reads.bam.bai, got '${idx}'" >&2
  exit 2
fi
zero=" ${FAKE_BAM_ZERO_CONTIGS:-} "
supp=" ${FAKE_BAM_SUPP_ONLY_CONTIGS:-} "
if [[ "$zero" == *" ${contig} "* ]]; then
  exit 0
fi
if [[ "$supp" == *" ${contig} "* ]]; then
  # Only reads excluded by -F 0xD04 (supplementary 0x800, duplicate 0x400, secondary 0x100, unmapped 0x4).
  flags=(2048 1024 256 4)
  for f in "${flags[@]}"; do
    if (( (f & mask) == 0 )); then
      printf 'r_bad\t%d\t%s\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n' "$f" "$contig"
    fi
  done
  exit 0
fi
# Healthy contig: emit enough proper mapped reads (flag 99) to exercise early stop / SIGPIPE.
if (( (99 & mask) == 0 )); then
  for i in $(seq 1 200); do
    printf 'r%d\t99\t%s\t%d\t60\t10M\t=\t%d\t100\tACGTACGTAC\tIIIIIIIIII\n' "$i" "$contig" "$i" "$((i + 50))"
  done
fi
ST
      chmod +x "${CASE_WORK}/fake-samtools/samtools"
      PATH="${CASE_WORK}/fake-samtools:${PATH}" bash -c "$script_body" "${@:5}"
      exit $?
      ;;
    *"bcftools view --no-version -r"*)
      printf '%s\n' "$9" >> "${CASE_WORK}/chrom-order.log"
      printf '%s\n' "$9" > "${CASE_WORK}/current-chrom"
      ;;
    *"PanGenie-index"*)
      work_host=$(host_path "$6")
      cur_chrom=$(cat "${CASE_WORK}/current-chrom" 2>/dev/null || echo "chr1")
      geno="${work_host}/genotypes.vcf"
      {
        printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
        if [ "$cur_chrom" = "${EMPTY_GENOTYPES_CHROM:-}" ]; then
          :
        elif [ "$cur_chrom" = "${MISSING_GENOTYPES_CHROM:-}" ]; then
          printf '%s\t100\tv1\tA\t%s\t.\tPASS\tID=v1\tGT:GQ\t./.:20\n' \
            "$cur_chrom" "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
        elif [ "$cur_chrom" = "${PARTIAL_GENOTYPES_CHROM:-}" ]; then
          printf '%s\t100\tv1\tA\t%s\t.\tPASS\tID=v1\tGT:GQ\t./1:20\n' \
            "$cur_chrom" "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
        elif [ "$cur_chrom" = "${WRONG_CHROM_GENOTYPES_CHROM:-}" ]; then
          other="chr1"
          [ "$cur_chrom" != "chr1" ] || other="chr2"
          printf '%s\t100\tv1\tA\t%s\t.\tPASS\tID=v1\tGT:GQ\t0/1:40\n' \
            "$other" "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
        elif [ "$cur_chrom" = "${REF_ONLY_GENOTYPES_CHROM:-}" ]; then
          printf '%s\t100\tv1\tA\t%s\t.\tPASS\tID=v1\tGT:GQ\t0/0:30\n' \
            "$cur_chrom" "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
        else
          printf '%s\t100\tv1\tA\t%s\t.\tPASS\tID=v1\tGT:GQ\t0/1:40\n' \
            "$cur_chrom" "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
        fi
      } > "$geno"
      ;;
    *"bcftools concat --no-version"*)
      out=$(host_path "$6")
      tag=${CALL_TAG:-run1}
      if [ "${CORRUPT_OUTPUT_GZ:-0}" = 1 ]; then
        {
          printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
          printf '\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03CORRUPT_MIDDLE_BLOCK'
          # Keep the valid 28-byte BGZF EOF trailer so have_output passes and gzip -t catches the damaged middle block.
          printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
        } > "$out"
      else
        {
          printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchrX\t100\t%s\tA\t%s\t.\tPASS\tID=%s\tGT\t0/1\n' \
            "$tag" "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA" "$tag" | gzip -c
          printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
        } > "$out"
      fi
      printf '%s\n' "$tag" > "${out}.tbi"
      ;;
  esac
fi
HOOK
chmod +x "${CASE_WORK}/pangenie-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/pangenie-hook"

# 1b. Only the second (biallelic) panel file has a wrong checksum.
printf 'panel-biallelic-tampered\n' > "${GENOME_DIR}/reference/pangenie/cactus_filtered_ids_biallelic.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 1 bad-panel-second "$step" sample1
grep -Fq "PanGenie panel checksum mismatch" "${CASE_WORK}/bad-panel-second.out" || {
  cat "${CASE_WORK}/bad-panel-second.out"
  fail "substituted second panel did not report checksum mismatch"
}
grep -Fq "cactus_filtered_ids_biallelic.vcf.gz" "${CASE_WORK}/bad-panel-second.out" || {
  cat "${CASE_WORK}/bad-panel-second.out"
  fail "checksum mismatch did not name the second panel file"
}
[ ! -s "$FAKE_DOCKER_LOG" ] || fail "container ran despite bad second panel checksum"
printf 'panel-biallelic\n' > "${GENOME_DIR}/reference/pangenie/cactus_filtered_ids_biallelic.vcf.gz"

# 2. Missing/outdated og binary fails preflight before [1/3].
: > "$FAKE_DOCKER_LOG"
FAIL_OG_PREFLIGHT=1 run_expect 1 bad-og "$step" sample1
grep -Fq "og sv pangenie-biallelic is unavailable" "${CASE_WORK}/bad-og.out" || {
  cat "${CASE_WORK}/bad-og.out"
  fail "missing og did not fail preflight"
}
if grep -Fq "bcftools index" "$FAKE_DOCKER_LOG"; then
  fail "indexing ran despite failed og preflight"
fi

# 2b. Cut .fai missing panel contigs fails before any container runs, naming missing contigs.
fai="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
cp "$fai" "${CASE_WORK}/full.fai"
printf 'chr1\t1000\t0\t50\t51\n' > "$fai"
: > "$FAKE_DOCKER_LOG"
run_expect 1 cut-fai "$step" sample1
grep -Fq "missing required PanGenie panel contig(s)" "${CASE_WORK}/cut-fai.out" || {
  cat "${CASE_WORK}/cut-fai.out"
  fail "cut .fai did not report missing panel contigs"
}
if ! grep -Fq "chr2" "${CASE_WORK}/cut-fai.out" || ! grep -Fq "chrX" "${CASE_WORK}/cut-fai.out"; then
  cat "${CASE_WORK}/cut-fai.out"
  fail "cut .fai did not name the missing contigs"
fi
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then
  fail "container ran despite cut .fai"
fi
cp "${CASE_WORK}/full.fai" "$fai"

# 2c. BAM header using non-chr names (`1..22, X`) fails before indexing, naming missing contigs.
: > "$FAKE_DOCKER_LOG"
FAKE_BAM_CONTIGS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X" \
  run_expect 1 non-chr-bam "$step" sample1
grep -Fq "header is missing required PanGenie panel contig(s)" "${CASE_WORK}/non-chr-bam.out" || {
  cat "${CASE_WORK}/non-chr-bam.out"
  fail "BAM without chr contigs did not fail header check"
}
if ! grep -Fq "chr1" "${CASE_WORK}/non-chr-bam.out" || ! grep -Fq "chrX" "${CASE_WORK}/non-chr-bam.out"; then
  cat "${CASE_WORK}/non-chr-bam.out"
  fail "BAM header error did not name missing contigs"
fi
if grep -Fq "bcftools index" "$FAKE_DOCKER_LOG"; then
  fail "indexing ran despite BAM missing required contigs"
fi

# 2d. Sliced BAM with a full header (0 reads on chr2/chrX) fails before
#     indexing and names the empty contigs.
: > "$FAKE_DOCKER_LOG"
FAKE_BAM_ZERO_CONTIGS="chr2 chrX" run_expect 1 sliced-bam "$step" sample1
grep -Fq "has no usable mapped reads" "${CASE_WORK}/sliced-bam.out" || {
  cat "${CASE_WORK}/sliced-bam.out"
  fail "sliced BAM with 0 reads on chr2/chrX did not fail read check"
}
if ! grep -Fq "chr2" "${CASE_WORK}/sliced-bam.out" || ! grep -Fq "chrX" "${CASE_WORK}/sliced-bam.out"; then
  cat "${CASE_WORK}/sliced-bam.out"
  fail "sliced BAM error did not name missing-read contigs"
fi
if grep -Fq "bcftools index" "$FAKE_DOCKER_LOG"; then
  fail "indexing ran despite sliced BAM with no reads on required contigs"
fi

# 2e. Contig with only supplementary/duplicate/secondary/unmapped reads fails
#     before indexing and names the contig.
: > "$FAKE_DOCKER_LOG"
FAKE_BAM_SUPP_ONLY_CONTIGS="chr2" run_expect 1 supp-only-bam "$step" sample1
grep -Fq "has no usable mapped reads" "${CASE_WORK}/supp-only-bam.out" || {
  cat "${CASE_WORK}/supp-only-bam.out"
  fail "contig with only supplementary reads did not fail read check"
}
grep -Fq "chr2" "${CASE_WORK}/supp-only-bam.out" || {
  cat "${CASE_WORK}/supp-only-bam.out"
  fail "supplementary-only error did not name chr2"
}
if grep -Fq "bcftools index" "$FAKE_DOCKER_LOG"; then
  fail "indexing ran despite contig having only supplementary reads"
fi

# 2f. samtools fails while looking for reads -> stops before indexing.
: > "$FAKE_DOCKER_LOG"
FAIL_READ_CHECK=1 run_expect 1 fail-read-check "$step" sample1
grep -Fq "samtools failed while checking reads" "${CASE_WORK}/fail-read-check.out" || {
  cat "${CASE_WORK}/fail-read-check.out"
  fail "samtools failure while checking reads did not stop the step"
}
if grep -Fq "bcftools index" "$FAKE_DOCKER_LOG"; then
  fail "indexing ran despite samtools failure while checking reads"
fi

# 2g. Private BAM index build failure (unsorted or damaged BAM) stops before
#     panel indexing and publishes nothing.
: > "$FAKE_DOCKER_LOG"
FAIL_BAM_INDEX=1 run_expect 1 fail-bam-index "$step" sample1
grep -Fq "could not build private BAM index" "${CASE_WORK}/fail-bam-index.out" || {
  cat "${CASE_WORK}/fail-bam-index.out"
  fail "failed BAM index build did not stop the step"
}
if grep -Fq "bcftools index" "$FAKE_DOCKER_LOG"; then
  fail "panel indexing ran despite failed BAM index build"
fi
[ ! -e "${GENOME_DIR}/sample1/sv_pangenie/sample1_sv.vcf.gz" ] || fail "failed BAM index build published a VCF"

# 3. Symlinked sample or output directory rejected with exit 2.
rm -rf "${GENOME_DIR}/sample1/sv_pangenie"
mkdir -p "${CASE_WORK}/elsewhere"
ln -s "${CASE_WORK}/elsewhere" "${GENOME_DIR}/sample1/sv_pangenie"
run_expect 2 sym-out "$step" sample1
grep -Fq "refusing a symlinked or inaccessible PanGenie output directory" "${CASE_WORK}/sym-out.out" || {
  cat "${CASE_WORK}/sym-out.out"
  fail "symlinked output dir was not rejected"
}
rm "${GENOME_DIR}/sample1/sv_pangenie"

mkdir -p "${CASE_WORK}/elsewhere_sample/aligned"
cp "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam" "${CASE_WORK}/elsewhere_sample/aligned/sample_link_sorted.bam"
cp "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam.bai" "${CASE_WORK}/elsewhere_sample/aligned/sample_link_sorted.bam.bai"
ln -s "${CASE_WORK}/elsewhere_sample" "${GENOME_DIR}/sample_link"
run_expect 2 sym-sample "$step" sample_link
grep -Fq "refusing a symlinked sample directory" "${CASE_WORK}/sym-sample.out" || {
  cat "${CASE_WORK}/sym-sample.out"
  fail "symlinked sample dir was not rejected"
}
rm "${GENOME_DIR}/sample_link"

assert_private_index_used() {
  local log=$1 label=$2 n_idx n_x
  grep -Fq "samtools quickcheck /genome/sample1/aligned/sample1_sorted.bam" "$log" \
    || fail "${label}: did not run samtools quickcheck on the BAM"
  grep -Fq "samtools index -@ " "$log" || fail "${label}: did not build private BAM index"
  grep -Fq -- "-o /pangenie-work/reads.bam.bai /genome/sample1/aligned/sample1_sorted.bam" "$log" \
    || fail "${label}: samtools index did not write private index to /pangenie-work/reads.bam.bai"
  # shellcheck disable=SC2016  # literal shell snippet inside logged bash -c argument
  grep -Fq -- '-X "$bam" "$idx" "$c"' "$log" || fail "${label}: read check did not use -X with private index"
  # shellcheck disable=SC2016  # literal shell snippet inside logged bash -c argument
  grep -Fq -- '-X "$1" "$5" "*"' "$log" || fail "${label}: unplaced read extraction did not use -X with private index"
  # shellcheck disable=SC2016  # literal shell snippet inside logged bash -c argument
  grep -Fq -- '-X "$2" "$7" "$4"' "$log" || fail "${label}: per-contig read extraction did not use -X with private index"
  n_idx=$(grep -c '/pangenie-work/reads.bam.bai' "$log" || true)
  [ "$n_idx" -eq 26 ] || fail "${label}: expected 26 logged calls naming /pangenie-work/reads.bam.bai (1 index + 1 read-check + 1 unplaced + 23 contigs), got ${n_idx}"
  n_x=$(grep -c ' -X ' "$log" || true)
  [ "$n_x" -eq 25 ] || fail "${label}: expected 25 logged samtools view -X calls (1 read-check + 1 unplaced + 23 contigs), got ${n_x}"
}

# 4. Normal run: .fai contig order, --no-version, no block_size, genome mounted ro,
#    private index used for every samtools call, and any stale .csi index removed on publication.
mkdir -p "${GENOME_DIR}/sample1/sv_pangenie"
printf 'stale-csi\n' > "${GENOME_DIR}/sample1/sv_pangenie/sample1_sv.vcf.gz.csi"
: > "$FAKE_DOCKER_LOG"
: > "${CASE_WORK}/chrom-order.log"
CALL_TAG=run1 run_expect 0 good-run "$step" sample1
assert_private_index_used "$FAKE_DOCKER_LOG" good-run
[ ! -e "${GENOME_DIR}/sample1/sv_pangenie/sample1_sv.vcf.gz.csi" ] || fail "stale .csi index survived publication"
got_order=$(tr '\n' ',' < "${CASE_WORK}/chrom-order.log")
want_order="chrX,chr2,chr1,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,"
[ "$got_order" = "$want_order" ] || fail "expected .fai order ${want_order}, got: ${got_order}"
if grep -Fq "block_size" "$FAKE_DOCKER_LOG"; then
  fail "samtools command still passes block_size"
fi
grep -Fq "bcftools view --no-version" "$FAKE_DOCKER_LOG" || fail "bcftools view missing --no-version"
grep -Fq "bcftools concat --no-version" "$FAKE_DOCKER_LOG" || fail "bcftools concat missing --no-version"
grep -Fq "${GENOME_DIR}:/genome:ro" "$FAKE_DOCKER_LOG" || fail "genome directory was not mounted read-only"
if grep -Fq "${GENOME_DIR}/sample1:/genome/sample1" "$FAKE_DOCKER_LOG"; then
  fail "sample directory was mounted writable"
fi

# 4b. Damaged gzip middle block fails the step and must not replace the earlier good result.
CORRUPT_OUTPUT_GZ=1 CALL_TAG=broken run_expect 1 corrupt-gz "$step" sample1
grep -Fq "failed gzip integrity check" "${CASE_WORK}/corrupt-gz.out" || {
  cat "${CASE_WORK}/corrupt-gz.out"
  fail "damaged gzip output did not fail integrity check"
}
prev_vcf="${GENOME_DIR}/sample1/sv_pangenie/sample1_sv.vcf.gz"
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = run1 ] || fail "damaged gzip overwrote earlier good VCF"
[ "$(cat "${prev_vcf}.tbi")" = run1 ] || fail "damaged gzip overwrote earlier good index"

# 4c. A chromosome whose genotypes.vcf has no variant records stops, names the
#     chromosome, and leaves the earlier good result untouched.
EMPTY_GENOTYPES_CHROM=chr2 CALL_TAG=empty-chr2 run_expect 1 empty-chrom "$step" sample1
grep -Fq "wrote no variant records for chr2" "${CASE_WORK}/empty-chrom.out" || {
  cat "${CASE_WORK}/empty-chrom.out"
  fail "empty genotypes.vcf for chr2 did not fail naming chr2"
}
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = run1 ] || fail "empty chromosome overwrote earlier good VCF"
[ "$(cat "${prev_vcf}.tbi")" = run1 ] || fail "empty chromosome overwrote earlier good index"

# 4d. A chromosome whose genotypes.vcf has only missing (./.) genotypes stops,
#     names the chromosome, and leaves the earlier good result untouched.
MISSING_GENOTYPES_CHROM=chr2 CALL_TAG=missing-chr2 run_expect 1 missing-chrom "$step" sample1
grep -Fq "wrote no fully called genotypes for chr2" "${CASE_WORK}/missing-chrom.out" || {
  cat "${CASE_WORK}/missing-chrom.out"
  fail "all-missing genotypes.vcf for chr2 did not fail naming chr2"
}
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = run1 ] || fail "all-missing chromosome overwrote earlier good VCF"
[ "$(cat "${prev_vcf}.tbi")" = run1 ] || fail "all-missing chromosome overwrote earlier good index"

# 4e. A chromosome whose genotypes.vcf has only partial (./1) genotypes stops,
#     names the chromosome, and leaves the earlier good result untouched.
PARTIAL_GENOTYPES_CHROM=chr2 CALL_TAG=partial-chr2 run_expect 1 partial-chrom "$step" sample1
grep -Fq "wrote no fully called genotypes for chr2" "${CASE_WORK}/partial-chrom.out" || {
  cat "${CASE_WORK}/partial-chrom.out"
  fail "partial-only (./1) genotypes.vcf for chr2 did not fail naming chr2"
}
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = run1 ] || fail "partial-only chromosome overwrote earlier good VCF"
[ "$(cat "${prev_vcf}.tbi")" = run1 ] || fail "partial-only chromosome overwrote earlier good index"

# 4f. A chromosome whose genotypes.vcf contains a record from another chromosome
#     stops, names the chromosome, and leaves the earlier good result untouched.
WRONG_CHROM_GENOTYPES_CHROM=chr2 CALL_TAG=wrong-chrom run_expect 1 wrong-chrom "$step" sample1
grep -Fq "from another chromosome while genotyping chr2" "${CASE_WORK}/wrong-chrom.out" || {
  cat "${CASE_WORK}/wrong-chrom.out"
  fail "wrong-chromosome record for chr2 did not fail naming chr2"
}
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = run1 ] || fail "wrong-chromosome record overwrote earlier good VCF"
[ "$(cat "${prev_vcf}.tbi")" = run1 ] || fail "wrong-chromosome record overwrote earlier good index"

# 4g. BAM with no index at all runs normally, uses the private index, and never
#     writes an index beside the BAM.
bam_path="${GENOME_DIR}/sample1/aligned/sample1_sorted.bam"
rm -f "${bam_path}.bai" "${bam_path}.csi"
: > "$FAKE_DOCKER_LOG"
CALL_TAG=no-index-ok run_expect 0 no-bam-index "$step" sample1
assert_private_index_used "$FAKE_DOCKER_LOG" no-bam-index
[ ! -e "${bam_path}.bai" ] || fail "step created a .bai beside the BAM when none existed"
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = no-index-ok ] || fail "unindexed BAM did not publish"
[ "$(cat "${prev_vcf}.tbi")" = no-index-ok ] || fail "unindexed BAM did not publish index"

# 4h. BAM with an older .bai beside it runs normally and uses the private index.
printf 'old-bai\n' > "${bam_path}.bai"
touch -t 202001010000 "${bam_path}.bai"
: > "$FAKE_DOCKER_LOG"
CALL_TAG=old-index-ok run_expect 0 old-bam-index "$step" sample1
assert_private_index_used "$FAKE_DOCKER_LOG" old-bam-index
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = old-index-ok ] || fail "BAM with old .bai did not publish"

# 4i. BAM whose .bai lacks optional statistics runs normally and uses the private index.
printf 'no-stats-bai\n' > "${bam_path}.bai"
: > "$FAKE_DOCKER_LOG"
CALL_TAG=no-stats-ok run_expect 0 no-stats-bam-index "$step" sample1
assert_private_index_used "$FAKE_DOCKER_LOG" no-stats-bam-index
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = no-stats-ok ] || fail "BAM with no-stats .bai did not publish"

# 4j. BAM with a .csi index beside it runs normally and uses the private index.
rm -f "${bam_path}.bai"
printf 'user-csi\n' > "${bam_path}.csi"
: > "$FAKE_DOCKER_LOG"
CALL_TAG=csi-index-ok run_expect 0 csi-bam-index "$step" sample1
assert_private_index_used "$FAKE_DOCKER_LOG" csi-bam-index
[ ! -e "${bam_path}.bai" ] || fail "step created a .bai beside a .csi-indexed BAM"
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = csi-index-ok ] || fail "BAM with .csi did not publish"
rm -f "${bam_path}.csi"

# 4k. Index build failure after an earlier good run stops and leaves the prior
#     published VCF and index untouched.
FAIL_BAM_INDEX=1 CALL_TAG=broken-idx run_expect 1 fail-bam-index-prior "$step" sample1
grep -Fq "could not build private BAM index" "${CASE_WORK}/fail-bam-index-prior.out" || {
  cat "${CASE_WORK}/fail-bam-index-prior.out"
  fail "failed BAM index build did not report error"
}
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = csi-index-ok ] || fail "failed BAM index overwrote earlier good VCF"
[ "$(cat "${prev_vcf}.tbi")" = csi-index-ok ] || fail "failed BAM index overwrote earlier good index"

# 4k2. BAM cut at a BGZF block boundary fails samtools quickcheck before index
#      build, publishes nothing, and leaves the earlier good result untouched.
: > "$FAKE_DOCKER_LOG"
FAIL_QUICKCHECK=1 CALL_TAG=cut-bam run_expect 1 cut-bam-quickcheck "$step" sample1
grep -Fq "fails samtools quickcheck" "${CASE_WORK}/cut-bam-quickcheck.out" || {
  cat "${CASE_WORK}/cut-bam-quickcheck.out"
  fail "cut BAM did not fail samtools quickcheck"
}
if grep -Fq "samtools index" "$FAKE_DOCKER_LOG"; then
  fail "private BAM index build ran despite failed samtools quickcheck"
fi
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = csi-index-ok ] || fail "cut BAM overwrote earlier good VCF"
[ "$(cat "${prev_vcf}.tbi")" = csi-index-ok ] || fail "cut BAM overwrote earlier good index"

# 4l. Good control: a chromosome with real 0/0 calls (and no carried SV) passes
#     and publishes normally.
REF_ONLY_GENOTYPES_CHROM=chr2 CALL_TAG=ref-only-ok run_expect 0 ref-only-chrom "$step" sample1
[ "$(gzip -dc "$prev_vcf" | awk '!/^#/ {print $3}')" = ref-only-ok ] || fail "0/0-only chromosome did not publish new VCF"
[ "$(cat "${prev_vcf}.tbi")" = ref-only-ok ] || fail "0/0-only chromosome did not publish new index"

# 5. Concurrent publication race + stale lock + failed second rename cleanup.
cat > "${CASE_WORK}/shims/mv" <<'SHIM'
#!/usr/bin/env bash
set -euo pipefail
if [ "${FAIL_TBI_MV:-0}" = 1 ] && [ "${*: -1}" = ./sample1_sv.vcf.gz.tbi ]; then
  exit 1
fi
"$REAL_MV" "$@"
if [ "${CALL_TAG:-}" = first ] && [ "${*: -1}" = ./sample1_sv.vcf.gz ]; then
  touch "${CASE_WORK}/first-vcf"
  for ((i=0; i<200; i++)); do
    [ ! -e "${CASE_WORK}/release-first" ] || exit 0
    sleep 0.05
  done
  exit 1
fi
SHIM
cat > "${CASE_WORK}/shims/mkdir" <<'SHIM'
#!/usr/bin/env bash
set -euo pipefail
if "$REAL_MKDIR" "$@"; then exit 0; else rc=$?; fi
if [[ "${*: -1}" == *pangenie-publish.lock ]] && [ -d "${*: -1}" ]; then exit 0; fi
exit "$rc"
SHIM
cat > "${CASE_WORK}/shims/sleep" <<'SHIM'
#!/usr/bin/env bash
if [ "${CALL_TAG:-}" = second ]; then touch "${CASE_WORK}/second-blocked"; fi
exec "$REAL_SLEEP" "$@"
SHIM
chmod +x "${CASE_WORK}"/shims/{mv,mkdir,sleep}

wait_for() {
  local i
  for ((i=0; i<200; i++)); do
    [ ! -e "${CASE_WORK}/$1" ] && [ ! -e "${CASE_WORK}/${2:-unused}" ] || return 0
    sleep 0.05
  done
  fail "timed out waiting for $*"
}

CALL_TAG=first "$step" sample1 > "${CASE_WORK}/first.out" 2>&1 &
first=$!
second=
trap 'touch "${CASE_WORK}/release-first"; wait "$first" || true; if [ -n "$second" ]; then wait "$second" || true; fi' EXIT
wait_for first-vcf
(
  CALL_TAG=second "$step" sample1 > "${CASE_WORK}/second.out" 2>&1
  touch "${CASE_WORK}/second-done"
) &
second=$!
wait_for second-blocked second-done
touch "${CASE_WORK}/release-first"
wait "$first" || { cat "${CASE_WORK}/first.out"; fail "first publisher failed"; }
wait "$second" || { cat "${CASE_WORK}/second.out"; fail "second publisher failed"; }
trap - EXIT

vcf="${GENOME_DIR}/sample1/sv_pangenie/sample1_sv.vcf.gz"
vcf_tag=$(gzip -dc "$vcf" | awk '!/^#/ {print $3}')
idx_tag=$(cat "${vcf}.tbi")
[ "$vcf_tag" = "$idx_tag" ] || fail "mixed PanGenie pair: VCF from ${vcf_tag}, index from ${idx_tag}"
[ "$vcf_tag" = second ] || fail "waiting publisher did not win: got ${vcf_tag}"

# Failed second rename must not leave the old index beside the new VCF.
FAIL_TBI_MV=1 CALL_TAG=third run_expect 1 fail-tbi "$step" sample1
[ ! -e "${vcf}.tbi" ] || fail "stale index survived failed second rename"

# Dead lock directory stops before containers run.
lock="${GENOME_DIR}/sample1/sv_pangenie/.pangenie-publish.lock"
(exit 0) & gone=$!
wait "$gone"
mkdir "$lock"
echo "$gone" > "${lock}/pid"
: > "$FAKE_DOCKER_LOG"
run_expect 1 stale-lock "$step" sample1
if grep -q '^run ' "$FAKE_DOCKER_LOG"; then
  fail "containers ran despite stale publish lock"
fi
rm -rf "$lock"

# The lock of another user's active call: process 1 is one, except for root.
# Stops before containers run, says another user holds the lock, and gives no Remove advice.
if ! kill -0 1 2>/dev/null; then
  mkdir "$lock"
  echo 1 > "${lock}/pid"
  : > "$FAKE_DOCKER_LOG"
  CALL_TAG=other run_expect 1 other-user "$step" sample1
  grep -Fq 'ERROR: a run of another user (process 1) holds the PanGenie publication lock' "${CASE_WORK}/other-user.out" \
    || { cat "${CASE_WORK}/other-user.out"; fail "the message does not say that another user holds the lock"; }
  if grep -q 'Remove ' "${CASE_WORK}/other-user.out"; then
    fail "the message says to remove an active lock of another user"
  fi
  if grep -q '^run ' "$FAKE_DOCKER_LOG"; then
    fail "containers ran with the lock of another user"
  fi
  [ "$(cat "${lock}/pid")" = 1 ] || fail "a call took the lock of another user"

  # An unreadable lock directory (as another user's private lock is).
  chmod 000 "$lock"
  : > "$FAKE_DOCKER_LOG"
  CALL_TAG=unreadable run_expect 1 unreadable "$step" sample1
  chmod 700 "$lock"
  grep -Fq 'ERROR: a run of another user holds the PanGenie publication lock' "${CASE_WORK}/unreadable.out" \
    || { cat "${CASE_WORK}/unreadable.out"; fail "the message does not say that the unreadable lock is another user's"; }
  grep -Fq 'This user may not read whether it still goes on.' "${CASE_WORK}/unreadable.out" \
    || { cat "${CASE_WORK}/unreadable.out"; fail "the message does not explain why the lock could not be checked"; }
  if grep -q '^run ' "$FAKE_DOCKER_LOG"; then
    fail "containers ran with an unreadable lock"
  fi
  [ "$(cat "${lock}/pid")" = 1 ] || fail "a call took an unreadable lock"
  rm -rf "$lock"

  # An unreadable claim file.
  echo 1 > "${lock}.claim"
  chmod 000 "${lock}.claim"
  : > "$FAKE_DOCKER_LOG"
  CALL_TAG=unreadable-claim run_expect 1 unreadable-claim "$step" sample1
  chmod 600 "${lock}.claim"
  grep -Fq 'ERROR: a run of another user holds the PanGenie publication lock' "${CASE_WORK}/unreadable-claim.out" \
    || { cat "${CASE_WORK}/unreadable-claim.out"; fail "the message does not say that the unreadable claim is another user's"; }
  rm -f "${lock}.claim"
fi

# Full disk: exercises publish_pangenie -> make_new_dir -> publish_lock_error
# directly under ulimit -f 0 (runs whether or not the caller is root). Pipe to
# cat outside the subshell so ulimit -f 0 never blocks writing the captured log.
rm -f "${CASE_WORK}"/shims/{mv,mkdir,sleep}
set +e
(
  set -euo pipefail
  SAMPLE=sample1
  # shellcheck source=/dev/null
  . "${SCRIPTS}/lib/common.sh"
  OUTPUT_DIR="${GENOME_DIR}/${SAMPLE}/sv_pangenie"
  cd "$OUTPUT_DIR"
  publish_lock=.pangenie-publish.lock
  # shellcheck disable=SC2034  # used by eval'd publish_owner/publish_lock_error/publish_pangenie
  publish_claim="${publish_lock}.claim"
  # shellcheck disable=SC2034  # used by eval'd publish_pangenie
  WORK=.full-disk-work
  # shellcheck disable=SC2034  # used by eval'd publish_pangenie
  VCF="${SAMPLE}_sv.vcf.gz"
  eval "$(sed -n '/^publish_owner() {$/,/^}$/p' "$step")"
  eval "$(sed -n '/^publish_lock_error() {$/,/^}$/p' "$step")"
  eval "$(sed -n '/^publish_pangenie() ($/,/^)$/p' "$step")"
  # shellcheck disable=SC2329  # invoked by eval'd publish_pangenie
  sleep() { :; }
  trap '' XFSZ
  ulimit -f 0
  publish_pangenie
) 2>&1 | cat > "${CASE_WORK}/uncreatable-lock.out"
rc=${PIPESTATUS[0]}
set -e
[ "$rc" -eq 1 ] || fail "publish_pangenie on full disk exited ${rc}, expected 1"
grep -Fq 'ERROR: cannot make the PanGenie publication lock' "${CASE_WORK}/uncreatable-lock.out" \
  || { cat "${CASE_WORK}/uncreatable-lock.out"; fail "missing full-disk/read-only lock message"; }
grep -Fq 'Is the disk full, or the folder read-only?' "${CASE_WORK}/uncreatable-lock.out" \
  || { cat "${CASE_WORK}/uncreatable-lock.out"; fail "missing full-disk/read-only hint"; }
[ ! -e "$lock" ] && [ ! -e "${lock}.claim" ] || fail "full-disk lock failure left lock or claim behind"
