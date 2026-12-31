#!/usr/bin/env bash
# Real-container Nextflow acceptance suite for auto-realign recovery:
# - Retry/resume: retry/resume with calls from the same recovery generation vs unrelated/tampered calls
# - Uncommitted pending cleanup: corrupt uncommitted .pending-* discarded & replaced vs corrupt committed generation fails
# - Archive retry: unfinished archive attempt (uncommitted & committed gen) retries vs tampered sealed archive fails
# - Recovered CRAM archival: recovered CRAM archived against target reference; matching CRAM skips CRAM_ARCHIVE
# - Archive publish mode: realigned archive publishes regular files under --publish_dir_mode symlink and rellink
# - Real-container minimap2, BWA-MEM2, cram_archive, and direct-path matching BAM bypass
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
WORK_BASE=$(mktemp -d)
trap 'rm -rf "$WORK_BASE"' EXIT
cd "$WORK_BASE"

command -v nextflow >/dev/null || { echo 'FAIL: nextflow is required' >&2; exit 1; }
command -v docker >/dev/null || { echo 'FAIL: docker is required' >&2; exit 1; }
command -v samtools >/dev/null || { echo 'FAIL: samtools is required' >&2; exit 1; }

mkdir -p refs inputs wrappers fail-flags

# 40 kb non-canonical contigs satisfy both goleft indexcov (16 kb bins) and VCF_PRECHECK.
awk 'BEGIN {
  bases = "ACGT"
  x = 1234567
  for (c = 1; c <= 2; c++) {
    print ">chr9" c
    s = ""
    for (i = 0; i < 40000; i++) {
      x = (x * 1103515245 + 12345) % 2147483648
      s = s substr(bases, int(x / 65536) % 4 + 1, 1)
      if (length(s) == 80) { print s; s = "" }
    }
    if (length(s) > 0) print s
  }
}' > refs/target.fa
samtools faidx refs/target.fa

cp refs/target.fa refs/vendor.fa
printf '>unused_alt\n%s\n' "$(printf 'ACGT%.0s' {1..50})" >> refs/vendor.fa
samtools faidx refs/vendor.fa

make_bam() {
  local sm=$1 out=$2 seq1 seq2 q i p1 p2 r1 r2_raw r2
  seq1=$(awk '/^>chr91/{f=1;next}/^>/{f=0}f' refs/target.fa | tr -d '\n')
  seq2=$(awk '/^>chr92/{f=1;next}/^>/{f=0}f' refs/target.fa | tr -d '\n')
  q=$(printf 'I%.0s' {1..100})
  {
    printf '@HD\tVN:1.6\tSO:coordinate\n'
    printf '@SQ\tSN:chr91\tLN:40000\n'
    printf '@SQ\tSN:chr92\tLN:40000\n'
    printf '@RG\tID:rg0\tSM:%s\tPL:ILLUMINA\n' "$sm"
    for i in $(seq 1 20); do
      p1=$((200 + (i - 1) * 1800))
      p2=$((p1 + 200))
      r1=${seq1:$((p1 - 1)):100}
      r2_raw=${seq1:$((p2 - 1)):100}
      r2=$(printf '%s' "$r2_raw" | rev | tr 'ACGT' 'TGCA')
      printf 'c1r%02d\t99\tchr91\t%d\t60\t100M\t=\t%d\t300\t%s\t%s\tRG:Z:rg0\n' "$i" "$p1" "$p2" "$r1" "$q"
      printf 'c1r%02d\t147\tchr91\t%d\t60\t100M\t=\t%d\t-300\t%s\t%s\tRG:Z:rg0\n' "$i" "$p2" "$p1" "$r2" "$q"
    done
    for i in $(seq 1 20); do
      p1=$((200 + (i - 1) * 1800))
      p2=$((p1 + 200))
      r1=${seq2:$((p1 - 1)):100}
      r2_raw=${seq2:$((p2 - 1)):100}
      r2=$(printf '%s' "$r2_raw" | rev | tr 'ACGT' 'TGCA')
      printf 'c2r%02d\t99\tchr92\t%d\t60\t100M\t=\t%d\t300\t%s\t%s\tRG:Z:rg0\n' "$i" "$p1" "$p2" "$r1" "$q"
      printf 'c2r%02d\t147\tchr92\t%d\t60\t100M\t=\t%d\t-300\t%s\t%s\tRG:Z:rg0\n' "$i" "$p2" "$p1" "$r2" "$q"
    done
  } | samtools sort -o "$out" -
  samtools index "$out"
}

make_bam S1 inputs/match.bam
make_bam S2 inputs/match_s2.bam

samtools view -H --no-PG inputs/match.bam |
  awk '!added && !/^@HD|^@SQ/ {print "@SQ\tSN:unused_alt\tLN:200"; added=1} {print}' > inputs/vendor.hdr
samtools reheader -P inputs/vendor.hdr inputs/match.bam > inputs/vendor.bam
samtools index inputs/vendor.bam

samtools view -C -T refs/target.fa -o inputs/match_s2.cram inputs/match_s2.bam
samtools index inputs/match_s2.cram
samtools view -C -T refs/vendor.fa -o inputs/vendor.cram inputs/vendor.bam
samtools index inputs/vendor.cram

# Lightweight run_deepvariant inside staphb/bcftools so modules/local/deepvariant/main.nf
# runs its real script, record-pair provenance, and publishDir verbatim.
cat > wrappers/run_deepvariant <<'DV'
#!/usr/bin/env bash
set -euo pipefail
out_vcf="" out_gvcf="" sample=""
for arg in "$@"; do
  case "$arg" in
    --output_vcf=*) out_vcf=${arg#*=} ;;
    --output_gvcf=*) out_gvcf=${arg#*=} ;;
    --sample_name=*) sample=${arg#*=} ;;
  esac
done
if [ -f /fail-flags/fail-deepvariant ]; then
  echo "INJECTED DEEPVARIANT FAILURE" >&2
  exit 1
fi
{
  printf '##fileformat=VCFv4.2\n'
  printf '##contig=<ID=chr91,length=40000>\n'
  printf '##contig=<ID=chr92,length=40000>\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$sample"
  printf 'chr91\t500\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'
} | bgzip -c > "$out_vcf"
tabix -p vcf "$out_vcf"
{
  printf '##fileformat=VCFv4.2\n'
  printf '##contig=<ID=chr91,length=40000>\n'
  printf '##contig=<ID=chr92,length=40000>\n'
  printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$sample"
  printf 'chr91\t1\t.\tA\t<*>\t0\t.\tEND=40000\tGT\t0/0\n'
} | bgzip -c > "$out_gvcf"
tabix -p vcf "$out_gvcf"
DV
chmod +x wrappers/run_deepvariant

cat > suite.config <<CFG
executor {
    queueSize = 1
    cpus = 2
    memory = '8 GB'
}
docker {
    runOptions = '--memory=2g --cpus=2'
}
process {
    cpus = 1
    memory = '2 GB'
    withName: 'DEEPVARIANT' {
        container = 'staphb/bcftools:1.25@sha256:45d072bc4dc375d7905cefae9572643d98151661be38f82ee6d93d842f9e4c02'
        containerOptions = '-v ${WORK_BASE}/wrappers/run_deepvariant:/opt/deepvariant/bin/run_deepvariant:ro -v ${WORK_BASE}/fail-flags:/fail-flags:ro'
    }
    withName: 'VCF_PRECHECK' {
        beforeScript = 'if [ -f ${WORK_BASE}/fail-flags/fail-post-dv ]; then echo INJECTED_POST_DV_FAILURE >&2; exit 1; fi'
    }
    withName: 'CRAM_ARCHIVE' {
        beforeScript = 'if [ -f ${WORK_BASE}/fail-flags/fail-cram-archive ]; then echo INJECTED_CRAM_ARCHIVE_FAILURE >&2; exit 1; fi'
    }
}
CFG

nf_run() {
  local dir=$1 work=$2; shift 2
  mkdir -p "$dir"
  (cd "$dir" && nextflow run "$REPO/main.nf" -profile docker -c "$WORK_BASE/suite.config" \
    -ansi-log false -work-dir "$work" --reference "$WORK_BASE/refs/target.fa" \
    --model_type WGS --sex_check warn --max_cpus 2 --max_memory 4.GB "$@")
}

check_complete_ok() {
  local log=$1 nflog=$2 label=$3
  if grep -q 'Failed to invoke.*workflow\.onComplete' "$log" "$nflog" 2>/dev/null; then
    echo "FAIL: $label: workflow.onComplete failed" >&2
    grep -E 'Failed to invoke|Caused by' "$nflog" | tail -n 5 >&2
    exit 1
  fi
}

fail() { echo "FAIL: $*" >&2; exit 1; }
pass() { echo "PASS: $*"; }

# ---------- 1. resume/retry after DeepVariant publishes calls ----------
rm -rf case_retry_calls fail-flags/*
mkdir -p case_retry_calls
cat > case_retry_calls/input.csv <<CSV
sample,sex,bam,bam_index
S1,male,${WORK_BASE}/inputs/vendor.bam,${WORK_BASE}/inputs/vendor.bam.bai
CSV
touch fail-flags/fail-post-dv
if nf_run "$WORK_BASE/case_retry_calls" "$WORK_BASE/case_retry_calls/work" \
    --input "$WORK_BASE/case_retry_calls/input.csv" --outdir "$WORK_BASE/case_retry_calls/out" \
    --tools cram_archive > case_retry_calls/run1.log 2>&1; then
  fail "retry_calls setup: run1 should have failed in VCF_PRECHECK"
fi
[ -s case_retry_calls/out/S1/vcf/S1.vcf.gz ] || fail "retry_calls setup: DeepVariant did not publish S1.vcf.gz"
rm -f fail-flags/fail-post-dv
nf_run "$WORK_BASE/case_retry_calls" "$WORK_BASE/case_retry_calls/work" -resume \
  --input "$WORK_BASE/case_retry_calls/input.csv" --outdir "$WORK_BASE/case_retry_calls/out" \
  --tools cram_archive > case_retry_calls/run2.log 2>&1 || fail "retry_calls: -resume failed with recovery calls"
check_complete_ok case_retry_calls/run2.log case_retry_calls/.nextflow.log "retry_calls -resume"
key_dir=$(find case_retry_calls/out/S1/aligned/realigned -mindepth 1 -maxdepth 1 -type d | head -n1)
key=$(basename "$key_dir")
gen_dir=$(find "$key_dir" -mindepth 1 -maxdepth 1 -type d -name 'g.*' | head -n1)
gen=$(basename "$gen_dir")
[ -s "$key_dir/complete" ] || fail "retry_calls: missing complete record after -resume"
[ -s "$gen_dir/S1_sorted.bam" ] || fail "retry_calls: missing published S1_sorted.bam"
[ -s "$key_dir/.calls-$gen.tsv" ] || fail "retry_calls: missing call provenance receipt"
# Fresh workdir retry with committed generation + proven calls still in vcf/
nf_run "$WORK_BASE/case_retry_calls" "$WORK_BASE/case_retry_calls/work_fresh" \
  --input "$WORK_BASE/case_retry_calls/input.csv" --outdir "$WORK_BASE/case_retry_calls/out" \
  --tools cram_archive > case_retry_calls/run3.log 2>&1 || fail "retry_calls: fresh workdir retry failed with proven calls"
check_complete_ok case_retry_calls/run3.log case_retry_calls/.nextflow.log "retry_calls fresh retry"
pass "retry_calls: -resume and fresh retry succeed with calls from the same recovery generation"

# Control: tampered byte in vcf/ must fail closed
cp case_retry_calls/out/S1/vcf/S1.vcf.gz case_retry_calls/S1.vcf.gz.orig
printf 'X' >> case_retry_calls/out/S1/vcf/S1.vcf.gz
if nf_run "$WORK_BASE/case_retry_calls" "$WORK_BASE/case_retry_calls/work_fresh" \
    --input "$WORK_BASE/case_retry_calls/input.csv" --outdir "$WORK_BASE/case_retry_calls/out" \
    --tools cram_archive > case_retry_calls/run4.log 2>&1; then
  fail "retry_calls control: accepted tampered VCF in vcf/"
fi
grep -q 'Recovery requires an empty call directory' case_retry_calls/.nextflow.log || fail "retry_calls control: wrong error on tampered VCF"
mv case_retry_calls/S1.vcf.gz.orig case_retry_calls/out/S1/vcf/S1.vcf.gz
# Control: unrelated vendor calls with no provenance must fail closed
rm -rf case_retry_calls_ctl
mkdir -p case_retry_calls_ctl/out/S1/vcf
cp case_retry_calls/input.csv case_retry_calls_ctl/input.csv
printf 'unrelated\n' > case_retry_calls_ctl/out/S1/vcf/S1.vcf.gz
if nf_run "$WORK_BASE/case_retry_calls_ctl" "$WORK_BASE/case_retry_calls_ctl/work" \
    --input "$WORK_BASE/case_retry_calls_ctl/input.csv" --outdir "$WORK_BASE/case_retry_calls_ctl/out" \
    --tools cram_archive > case_retry_calls_ctl/run.log 2>&1; then
  fail "retry_calls control: accepted unrelated vendor calls in vcf/"
fi
grep -q 'Recovery requires an empty call directory' case_retry_calls_ctl/.nextflow.log || fail "retry_calls control: wrong error on unrelated calls"
pass "retry_calls controls: tampered and unrelated calls fail closed"

# ---------- 2. corrupt .pending-* discarded; corrupt committed fails closed ----------
rm -rf case_pending_cleanup
mkdir -p "case_pending_cleanup/out/S1/aligned/realigned/$key"
cp case_retry_calls/input.csv case_pending_cleanup/input.csv
cp -a "$gen_dir" "case_pending_cleanup/out/S1/aligned/realigned/$key/$gen"
rm -rf "case_pending_cleanup/out/S1/aligned/realigned/$key/$gen/archive" "case_pending_cleanup/out/S1/aligned/realigned/$key/$gen/.archive-pending"
cp "$key_dir/complete" "case_pending_cleanup/out/S1/aligned/realigned/$key/.pending-$gen"
chmod u+w "case_pending_cleanup/out/S1/aligned/realigned/$key/$gen/S1_sorted.bam"
printf 'TRUNCATED' > "case_pending_cleanup/out/S1/aligned/realigned/$key/$gen/S1_sorted.bam"
nf_run "$WORK_BASE/case_pending_cleanup" "$WORK_BASE/case_pending_cleanup/work" \
  --input "$WORK_BASE/case_pending_cleanup/input.csv" --outdir "$WORK_BASE/case_pending_cleanup/out" \
  --tools cram_archive > case_pending_cleanup/run.log 2>&1 || fail "pending_cleanup: failed on corrupt .pending-$gen"
check_complete_ok case_pending_cleanup/run.log case_pending_cleanup/.nextflow.log "pending_cleanup corrupt pending"
[ ! -e "case_pending_cleanup/out/S1/aligned/realigned/$key/.pending-$gen" ] || fail "pending_cleanup: stale .pending-$gen was not removed"
[ ! -e "case_pending_cleanup/out/S1/aligned/realigned/$key/$gen" ] || fail "pending_cleanup: corrupt generation directory $gen was not removed"
[ -s "case_pending_cleanup/out/S1/aligned/realigned/$key/complete" ] || fail "pending_cleanup: no new complete record"
pass "pending_cleanup: corrupt uncommitted .pending-$gen discarded and replaced"

rm -rf case_pending_cleanup_ctl
mkdir -p "case_pending_cleanup_ctl/out/S1/aligned/realigned/$key"
cp case_retry_calls/input.csv case_pending_cleanup_ctl/input.csv
cp -a "$gen_dir" "case_pending_cleanup_ctl/out/S1/aligned/realigned/$key/$gen"
rm -rf "case_pending_cleanup_ctl/out/S1/aligned/realigned/$key/$gen/archive"
cp "$key_dir/complete" "case_pending_cleanup_ctl/out/S1/aligned/realigned/$key/complete"
chmod u+w "case_pending_cleanup_ctl/out/S1/aligned/realigned/$key/$gen/S1_sorted.bam"
printf 'TRUNCATED' > "case_pending_cleanup_ctl/out/S1/aligned/realigned/$key/$gen/S1_sorted.bam"
if nf_run "$WORK_BASE/case_pending_cleanup_ctl" "$WORK_BASE/case_pending_cleanup_ctl/work" \
    --input "$WORK_BASE/case_pending_cleanup_ctl/input.csv" --outdir "$WORK_BASE/case_pending_cleanup_ctl/out" \
    --tools cram_archive > case_pending_cleanup_ctl/run.log 2>&1; then
  fail "pending_cleanup control: accepted corrupt committed generation"
fi
grep -q 'Changed recovery bundle' case_pending_cleanup_ctl/.nextflow.log || fail "pending_cleanup control: wrong error on corrupt committed bundle"
pass "pending_cleanup control: corrupt committed generation fails closed"

# ---------- 3. unfinished archive attempt vs tampered sealed archive ----------
# 4a: DeepVariant fails leaving unsealed archive/ -> retry succeeds
rm -rf case_archive_retry fail-flags/*
mkdir -p case_archive_retry
cp case_retry_calls/input.csv case_archive_retry/input.csv
touch fail-flags/fail-deepvariant
if nf_run "$WORK_BASE/case_archive_retry" "$WORK_BASE/case_archive_retry/work" \
    --input "$WORK_BASE/case_archive_retry/input.csv" --outdir "$WORK_BASE/case_archive_retry/out" \
    --tools cram_archive > case_archive_retry/run1.log 2>&1; then
  fail "archive_retry_unsealed setup: run1 should have failed in DEEPVARIANT"
fi
rm -f fail-flags/fail-deepvariant
nf_run "$WORK_BASE/case_archive_retry" "$WORK_BASE/case_archive_retry/work" -resume \
  --input "$WORK_BASE/case_archive_retry/input.csv" --outdir "$WORK_BASE/case_archive_retry/out" \
  --tools cram_archive > case_archive_retry/run2.log 2>&1 || fail "archive_retry_unsealed: retry failed after unsealed archive"
check_complete_ok case_archive_retry/run2.log case_archive_retry/.nextflow.log "archive_retry_unsealed retry"
arch_rcpt=$(find case_archive_retry/out/S1/aligned/realigned -name archive.sha256 | head -n1)
[ -s "$arch_rcpt" ] || fail "archive_retry_unsealed: missing sealed archive.sha256"
[ ! -e "${arch_rcpt%/archive/archive.sha256}/.archive-pending" ] || fail "archive_retry_unsealed: leftover .archive-pending after seal"
pass "archive_retry_unsealed: retry after unsealed archive succeeds and seals archive.sha256"

# 4b: Committed generation whose first archive attempt fails -> retry succeeds
rm -rf case_archive_retry_committed fail-flags/*
mkdir -p "case_archive_retry_committed/out/S1/aligned/realigned/$key"
cp case_retry_calls/input.csv case_archive_retry_committed/input.csv
cp -a "$gen_dir" "case_archive_retry_committed/out/S1/aligned/realigned/$key/$gen"
rm -rf "case_archive_retry_committed/out/S1/aligned/realigned/$key/$gen/archive" "case_archive_retry_committed/out/S1/aligned/realigned/$key/$gen/.archive-pending"
cp "$key_dir/complete" "case_archive_retry_committed/out/S1/aligned/realigned/$key/complete"
touch fail-flags/fail-cram-archive
if nf_run "$WORK_BASE/case_archive_retry_committed" "$WORK_BASE/case_archive_retry_committed/work" \
    --input "$WORK_BASE/case_archive_retry_committed/input.csv" --outdir "$WORK_BASE/case_archive_retry_committed/out" \
    --tools cram_archive > case_archive_retry_committed/run1.log 2>&1; then
  fail "archive_retry_committed setup: run1 should have failed in CRAM_ARCHIVE"
fi
rm -f fail-flags/fail-cram-archive
nf_run "$WORK_BASE/case_archive_retry_committed" "$WORK_BASE/case_archive_retry_committed/work" -resume \
  --input "$WORK_BASE/case_archive_retry_committed/input.csv" --outdir "$WORK_BASE/case_archive_retry_committed/out" \
  --tools cram_archive > case_archive_retry_committed/run2.log 2>&1 || fail "archive_retry_committed: retry failed on committed gen after failed archive"
check_complete_ok case_archive_retry_committed/run2.log case_archive_retry_committed/.nextflow.log "archive_retry_committed committed gen retry"
[ -s "case_archive_retry_committed/out/S1/aligned/realigned/$key/$gen/archive/archive.sha256" ] || fail "archive_retry_committed: missing archive.sha256"
pass "archive_retry_committed: committed generation retries after failed first archive attempt"

# 4c: Deleted receipt on sealed archive -> fails closed
rm -f "$arch_rcpt"
if nf_run "$WORK_BASE/case_archive_retry" "$WORK_BASE/case_archive_retry/work" -resume \
    --input "$WORK_BASE/case_archive_retry/input.csv" --outdir "$WORK_BASE/case_archive_retry/out" \
    --tools cram_archive > case_archive_retry/run3.log 2>&1; then
  fail "archive_deleted_receipt control: accepted sealed archive with deleted receipt"
fi
grep -q 'Missing or invalid archive receipt' case_archive_retry/.nextflow.log || fail "archive_deleted_receipt control: wrong error"
# 4d: Tampered CRAM byte (preserving size & mtime) on sealed archive -> fails closed
cram_4b="case_archive_retry_committed/out/S1/aligned/realigned/$key/$gen/archive/S1_sorted.cram"
cp "$cram_4b" "$cram_4b.mod"
printf 'X' | dd of="$cram_4b.mod" bs=1 count=1 conv=notrunc status=none
touch -r "$cram_4b" "$cram_4b.mod"
mv "$cram_4b.mod" "$cram_4b"
if nf_run "$WORK_BASE/case_archive_retry_committed" "$WORK_BASE/case_archive_retry_committed/work" -resume \
    --input "$WORK_BASE/case_archive_retry_committed/input.csv" --outdir "$WORK_BASE/case_archive_retry_committed/out" \
    --tools cram_archive > case_archive_retry_committed/run3.log 2>&1; then
  fail "archive_tampered_cram control: accepted tampered sealed CRAM"
fi
grep -q 'Archive digest mismatch for S1' case_archive_retry_committed/run3.log case_archive_retry_committed/.nextflow.log || fail "archive_tampered_cram control: wrong error on tampered CRAM"
pass "archive_retry controls: deleted receipt and tampered sealed CRAM both fail closed"

# ---------- 4. Recovered CRAM archived; matching CRAM skipped ----------
rm -rf case_cram_recovery fail-flags/*
mkdir -p case_cram_recovery
cat > case_cram_recovery/input.csv <<CSV
sample,sex,cram,crai,cram_ref
S1,male,${WORK_BASE}/inputs/vendor.cram,${WORK_BASE}/inputs/vendor.cram.crai,${WORK_BASE}/refs/vendor.fa
S2,male,${WORK_BASE}/inputs/match_s2.cram,${WORK_BASE}/inputs/match_s2.cram.crai,
CSV
nf_run "$WORK_BASE/case_cram_recovery" "$WORK_BASE/case_cram_recovery/work" \
  --input "$WORK_BASE/case_cram_recovery/input.csv" --outdir "$WORK_BASE/case_cram_recovery/out" \
  --tools cram_archive > case_cram_recovery/run.log 2>&1 || fail "cram_recovery: workflow failed"
check_complete_ok case_cram_recovery/run.log case_cram_recovery/.nextflow.log "cram_recovery recovered CRAM"
s1_cram=$(find case_cram_recovery/out/S1/aligned/realigned -name 'S1_sorted.cram' | head -n1 || true)
s1_rcpt=$(find case_cram_recovery/out/S1/aligned/realigned -name 'archive.sha256' | head -n1 || true)
s2_cram=$(find case_cram_recovery/out/S2 -name 'S2_sorted.cram' 2>/dev/null | head -n1 || true)
[ -s "$s1_cram" ] && [ -s "$s1_rcpt" ] || fail "cram_recovery: recovered CRAM was not archived"
[ -z "$s2_cram" ] || fail "cram_recovery: matching CRAM should not have been archived ($s2_cram)"
pass "cram_recovery: recovered CRAM archived against target ref and matching CRAM skipped"

# ---------- 5. --publish_dir_mode symlink and rellink with cram_archive ----------
for pmode in symlink rellink; do
  rm -rf "case_publish_mode_${pmode}" fail-flags/*
  mkdir -p "case_publish_mode_${pmode}"
  cp case_retry_calls/input.csv "case_publish_mode_${pmode}/input.csv"
  nf_run "$WORK_BASE/case_publish_mode_${pmode}" "$WORK_BASE/case_publish_mode_${pmode}/work" \
    --input "$WORK_BASE/case_publish_mode_${pmode}/input.csv" --outdir "$WORK_BASE/case_publish_mode_${pmode}/out" \
    --tools cram_archive --publish_dir_mode "$pmode" > "case_publish_mode_${pmode}/run.log" 2>&1 \
    || fail "publish_mode ($pmode): workflow failed"
  check_complete_ok "case_publish_mode_${pmode}/run.log" "case_publish_mode_${pmode}/.nextflow.log" "publish_mode ($pmode)"
  cdir=$(find "case_publish_mode_${pmode}/out/S1/aligned/realigned" -type d -name archive | head -n1)
  comp=$(find "case_publish_mode_${pmode}/out/S1/aligned/realigned" -name complete | head -n1)
  [ -n "$cdir" ] && [ -s "$comp" ] || fail "publish_mode ($pmode): missing archive dir or complete"
  for ext in '' .crai .flagstat .checksum; do
    f="$cdir/S1_sorted.cram$ext"
    [ -f "$f" ] && [ ! -L "$f" ] && [ -s "$f" ] || fail "publish_mode ($pmode): $f is missing or symlink"
  done
  [ -s "$cdir/archive.sha256" ] && [ ! -L "$cdir/archive.sha256" ] || fail "publish_mode ($pmode): missing archive.sha256"
  pass "publish_mode ($pmode): realigned archive published as regular files and committed cleanly"
done

# ---------- 6. BWA-MEM2 recovery + direct-path matching BAM ----------
rm -rf case_bwa fail-flags/*
mkdir -p case_bwa
cat > case_bwa/input.csv <<CSV
sample,sex,bam,bam_index
S1,male,${WORK_BASE}/inputs/vendor.bam,${WORK_BASE}/inputs/vendor.bam.bai
S2,male,${WORK_BASE}/inputs/match_s2.bam,${WORK_BASE}/inputs/match_s2.bam.bai
CSV
REALIGN_ALIGNER=bwamem2 nf_run "$WORK_BASE/case_bwa" "$WORK_BASE/case_bwa/work" \
  --input "$WORK_BASE/case_bwa/input.csv" --outdir "$WORK_BASE/case_bwa/out" \
  --tools cram_archive > case_bwa/run.log 2>&1 || fail "BWA-MEM2 + direct path failed"
check_complete_ok case_bwa/run.log case_bwa/.nextflow.log "BWA-MEM2 + direct path"
grep -q $'\tS1\tmiss\t' case_bwa/alignment-route.tsv || fail "BWA-MEM2: S1 did not route as miss"
grep -q $'\tS2\tbam\t' case_bwa/alignment-route.tsv || fail "Direct path: S2 did not bypass recovery as bam"
bwa_comp=$(find case_bwa/out/S1/aligned/realigned -name complete | head -n1)
bwa_rcpt=$(find case_bwa/out/S1/aligned/realigned -name archive.sha256 | head -n1)
[ -s "$bwa_comp" ] && [ -s "$bwa_rcpt" ] || fail "BWA-MEM2: missing complete or archive.sha256"
[ -s case_bwa/out/S2/aligned/S2_sorted.cram ] || fail "Direct path: S2 non-realigned CRAM_ARCHIVE did not publish S2_sorted.cram"
[ ! -e case_bwa/out/S2/aligned/realigned ] || fail "Direct path: S2 created unexpected aligned/realigned dir"
pass "BWA-MEM2 recovery + cram_archive + direct-path matching BAM all passed"
