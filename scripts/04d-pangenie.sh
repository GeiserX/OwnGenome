#!/usr/bin/env bash
# PanGenie: genotype the structural variants of the human pangenome (optional)
# Short reads rarely show an insertion to a caller like Manta. PanGenie looks
# instead for the k-mers of variants already known from 44 long-read
# assemblies (HPRC), so it finds only variants those 44 people carry: it
# adds to Manta's calls and does not replace them. See docs/04d-pangenie.md.
# Input: sorted BAM, GRCh38 reference, the panel in $GENOME_DIR/reference/pangenie
# Output: $GENOME_DIR/<sample>/sv_pangenie/<sample>_sv.vcf.gz (SVs of 50 bp or more)
# Runtime: about 10 hours per 30X genome, one chromosome at a time
# PANGENIE_MEM: container memory limit in GiB (default 16).
# PANGENIE_KEEP_WORK=true: keep a failed call's workspace for debugging.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
PANGENIE_MEM=${PANGENIE_MEM:-16}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
# shellcheck source=lib/resource-preflight.sh
. "$(dirname "$0")/lib/resource-preflight.sh"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
ALIGN_DIR=${ALIGN_DIR:-aligned}
BAM="${SAMPLE_DIR}/${ALIGN_DIR}/${SAMPLE}_sorted.bam"
REF="$REF_FASTA"
OUTPUT_DIR="${SAMPLE_DIR}/sv_pangenie"
VCF="${SAMPLE}_sv.vcf.gz"
PANEL_DIR="${GENOME_DIR}/reference/pangenie"
PANEL="${PANEL_DIR}/cactus_filtered_ids.vcf.gz"
PANEL_BIALLELIC="${PANEL_DIR}/cactus_filtered_ids_biallelic.vcf.gz"

echo "=== PanGenie SV genotyping: ${SAMPLE} ==="
echo "Input BAM: ${BAM}"
echo "Reference: ${REF}"
echo "Output: ${OUTPUT_DIR}"

for f in "$PANEL" "$PANEL_BIALLELIC"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: PanGenie panel file not found: ${f}" >&2
    echo "  Download it (about 2.9 GB for both files) as docs/04d-pangenie.md says:" >&2
    echo "  ${PANGENIE_PANEL_URL}/${f##*/}" >&2
    exit 1
  fi
done
check_panel_md5() {
  local file=$1 want=$2 got
  got=$(_digest md5 "$file")
  if [ "$got" != "$want" ]; then
    echo "ERROR: PanGenie panel checksum mismatch for ${file}" >&2
    echo "  expected md5: ${want}" >&2
    echo "  actual md5:   ${got}" >&2
    echo "  Download it as docs/04d-pangenie.md says: ${PANGENIE_PANEL_URL}/${file##*/}" >&2
    exit 1
  fi
}
check_panel_md5 "$PANEL" "$PANGENIE_PANEL_MD5"
check_panel_md5 "$PANEL_BIALLELIC" "$PANGENIE_PANEL_BIALLELIC_MD5"

for f in "$BAM" "$REF" "${REF}.fai"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done
check_step_memory "$CONTAINER_ENGINE" PanGenie PANGENIE_MEM "$PANGENIE_MEM"

# The HPRC v1.0 panel covers all 23 contigs chr1-22 and chrX (chrY and chrM are
# not in the panel). Require every one of them in ${REF}.fai and keep ${REF}.fai
# order so bcftools concat matches bcftools reheader -f "${REF_FASTA_C}.fai".
REQUIRED_CHROMS=(chr{1..22} chrX)
CHROMS=()
while IFS= read -r c; do
  [ -n "$c" ] && CHROMS+=("$c")
done < <(awk -F'\t' '$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X)$/ && !seen[$1]++ { print $1 }' "${REF}.fai")
MISSING_FAI=()
for c in "${REQUIRED_CHROMS[@]}"; do
  if [[ " ${CHROMS[*]} " != *" ${c} "* ]]; then
    MISSING_FAI+=("$c")
  fi
done
if [ "${#MISSING_FAI[@]}" -gt 0 ]; then
  echo "ERROR: ${REF}.fai is missing required PanGenie panel contig(s): ${MISSING_FAI[*]}. The HPRC v1.0 panel requires chr1-22 and chrX (chrY and chrM are not in the panel)." >&2
  exit 1
fi

# Anchor relative workspace and publication paths in the real output directory.
# Reject sample and output symlinks before creating anything inside them.
genome_root=$(cd -P -- "$GENOME_DIR" && pwd -P)
if [ -L "${genome_root}/${SAMPLE}" ] || ! cd -P -- "${genome_root}/${SAMPLE}" || [ "$PWD" != "${genome_root}/${SAMPLE}" ]; then
  echo "ERROR: refusing a symlinked sample directory: ${SAMPLE_DIR}" >&2
  exit 2
fi
if [ ! -e sv_pangenie ] && [ ! -L sv_pangenie ]; then
  mkdir -- sv_pangenie 2>/dev/null || [ -d sv_pangenie ] || {
    echo "ERROR: could not create PanGenie output directory: ${OUTPUT_DIR}" >&2
    exit 2
  }
fi
if [ -L sv_pangenie ] || ! cd -P -- sv_pangenie || [ "$PWD" != "${genome_root}/${SAMPLE}/sv_pangenie" ]; then
  echo "ERROR: refusing a symlinked or inaccessible PanGenie output directory: ${OUTPUT_DIR}" >&2
  exit 2
fi
publish_lock=.pangenie-publish.lock
# make_new_dir's claim on the lock directory. It is there only while a call makes the directory, or after a killed one.
publish_claim="${publish_lock}.claim"
# publish_owner: the PID in the lock, or before there is a lock in the claim on it. Fails when none can be read.
publish_owner() {
  local owner pid_file="${publish_lock}/pid"
  [ -d "$publish_lock" ] || pid_file=$publish_claim
  [ -f "$pid_file" ] && [ ! -L "$pid_file" ] && IFS= read -r owner 2>/dev/null < "$pid_file" \
    && [[ "$owner" =~ ^[1-9][0-9]*$ ]] && printf '%s\n' "$owner"
}
publish_lock_error() {
  local remove="this lock directory" owner
  if owner=$(publish_owner) && ! kill -0 "$owner" 2>/dev/null && process_runs "$owner"; then
    echo "ERROR: a run of another user (process ${owner}) holds the PanGenie publication lock ${OUTPUT_DIR}/${publish_lock}. Wait until it ends, then run this again." >&2
    return 1
  fi
  if lock_unreadable "$publish_lock" || { [ -f "$publish_claim" ] && [ ! -r "$publish_claim" ]; }; then
    echo "ERROR: a run of another user holds the PanGenie publication lock ${OUTPUT_DIR}/${publish_lock}. This user may not read whether it still goes on." >&2
  elif [ ! -e "$publish_lock" ] && [ ! -L "$publish_lock" ] && [ ! -e "$publish_claim" ] && [ ! -L "$publish_claim" ]; then
    echo "ERROR: cannot make the PanGenie publication lock ${OUTPUT_DIR}/${publish_lock}. Is the disk full, or the folder read-only?" >&2
    return 1
  fi
  if [ -e "$publish_claim" ] || [ -L "$publish_claim" ]; then
    if [ -e "$publish_lock" ] || [ -L "$publish_lock" ]; then remove+=" and"; else remove="the file"; fi
    remove+=" ${OUTPUT_DIR}/${publish_claim}"
  fi
  echo "ERROR: cannot acquire PanGenie publication lock ${OUTPUT_DIR}/${publish_lock}. Remove ${remove} only if no other PanGenie call is running." >&2
  return 1
}
check_publish_lock() {
  local attempt owner
  # Give a publisher time to record its PID after mkdir. A live publisher
  # can finish while this call is still working in its private directory.
  for ((attempt=0; attempt<=10; attempt++)); do
    if [ -L "$publish_lock" ] || [ -L "$publish_claim" ]; then break; fi
    if [ ! -e "$publish_lock" ]; then
      if [ ! -e "$publish_claim" ]; then return 0; fi
    elif [ ! -d "$publish_lock" ]; then break; fi
    if owner=$(publish_owner) && kill -0 "$owner" 2>/dev/null; then return 0; fi
    [ "$attempt" -eq 10 ] || sleep 0.1
  done
  publish_lock_error
}
check_publish_lock

# With SAMPLE unset, run_in mounts the genome read-only. Only the workspace is writable.
run_sample=$SAMPLE
unset SAMPLE
BAM_C="/genome/${run_sample}/${ALIGN_DIR}/${run_sample}_sorted.bam"
PANEL_C=$(cpath "$PANEL")
PANEL_BIALLELIC_C=$(cpath "$PANEL_BIALLELIC")

# Fail before hours of PanGenie work if the container og binary is missing or old.
# Main's older og help dispatcher exits 0 for an unknown sv verb and prints the
# other sv lines, so require pangenie-biallelic in the help output itself.
if ! preflight_out=$(run_in --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
    "$PANGENIE_IMAGE" /pgp-bin/og sv pangenie-biallelic --help 2>&1) \
    || ! grep -Fq 'pangenie-biallelic' <<< "$preflight_out"; then
  echo "ERROR: /pgp-bin/og sv pangenie-biallelic is unavailable in ${PANGENIE_IMAGE} (build og with scripts/setup.sh --og)." >&2
  [ -z "$preflight_out" ] || printf '%s\n' "$preflight_out" >&2
  exit 1
fi

# The header of a BAM cut at a clean BGZF block boundary is whole, so checks
# below would pass on incomplete input without samtools quickcheck.
if ! run_in --cpus 1 --memory 1g "$SAMTOOLS_IMAGE" samtools quickcheck "$BAM_C"; then
  echo "ERROR: ${BAM}: fails samtools quickcheck. It is cut short (a copy or a write that did not end), names no reference sequence, or is not a BAM or CRAM. Copy it again and compare the checksums, or make it again." >&2
  exit 1
fi

# Verify the BAM header declares every required panel contig (chr1-22 and chrX).
# samtools view only warns on missing contigs, so its exit code alone is not proof.
if ! bam_header=$(run_in --cpus 1 --memory 1g "$SAMTOOLS_IMAGE" samtools view -H "$BAM_C"); then
  echo "ERROR: could not read BAM header from ${BAM}" >&2
  exit 1
fi
BAM_CONTIGS=$(awk -F'\t' '$1 == "@SQ" { for (i = 2; i <= NF; i++) if ($i ~ /^SN:/) { print substr($i, 4); break } }' <<< "$bam_header")
MISSING_BAM=()
for c in "${CHROMS[@]}"; do
  if ! grep -Fxq "$c" <<< "$BAM_CONTIGS"; then
    MISSING_BAM+=("$c")
  fi
done
if [ "${#MISSING_BAM[@]}" -gt 0 ]; then
  echo "ERROR: ${BAM} header is missing required PanGenie panel contig(s): ${MISSING_BAM[*]}. The HPRC v1.0 panel requires GRCh38 'chr' names (chr1-22 and chrX; chrY and chrM are not in the panel)." >&2
  exit 1
fi

WORK=$(mktemp -d ./.pangenie.XXXXXXXX)
cleanup_workspace() {
  local status=$?
  if [ "$status" -ne 0 ] && [[ "${PANGENIE_KEEP_WORK:-}" =~ ^(true|1)$ ]]; then
    echo "PanGenie kept its failed workspace at ${OUTPUT_DIR}/${WORK#./}." >&2
  else
    rm -rf -- "$WORK"
  fi
}
trap cleanup_workspace EXIT
WORK_C=/pangenie-work
MOUNT="${PWD}/${WORK#./}:${WORK_C}"
BAM_IDX_C="${WORK_C}/reads.bam.bai"

# Build a private BAI index inside the workspace (never beside the read-only
# BAM) so every samtools call has full index statistics and unplaced-read
# counts regardless of any index beside the user's BAM.
echo "Building private BAM index..."
if ! run_in -v "$MOUNT" --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" \
    samtools index -@ "$THREADS" -b -o "$BAM_IDX_C" "$BAM_C"; then
  echo "ERROR: could not build private BAM index for ${BAM} (is the BAM coordinate-sorted and intact?)." >&2
  exit 1
fi

# Verify every required panel contig has at least one read passing the
# extraction filter plus not-unmapped (0xD04), using the private index.
# Stopping at the first matching read keeps the check fast; SIGPIPE (141) is
# accepted only when a matching read was actually produced.
PANGENIE_READ_EXCLUDE=0xD00
PANGENIE_MAPPED_EXCLUDE=$(printf '0x%X' "$(( PANGENIE_READ_EXCLUDE | 0x4 ))")
# shellcheck disable=SC2016  # inner bash expands its own positional arguments
if ! read_check_out=$(run_in -v "$MOUNT" --cpus 1 --memory 1g "$SAMTOOLS_IMAGE" bash -c '
  set -euo pipefail
  bam=$1
  idx=$2
  excl=$3
  shift 3
  err=$(mktemp /tmp/pangenie-readcheck.XXXXXX)
  trap "rm -f -- \"$err\"" EXIT
  missing=()
  for c in "$@"; do
    : > "$err"
    set +e
    hit=$(samtools view -F "$excl" -X "$bam" "$idx" "$c" 2>"$err" | awk "NR == 1 { print; exit }")
    st=${PIPESTATUS[0]}
    set -e
    if [ -n "$hit" ] && { [ "$st" -eq 0 ] || [ "$st" -eq 141 ] || { [ -s "$err" ] && ! grep -qv "Broken pipe" "$err"; }; }; then
      continue
    fi
    if [ -z "$hit" ] && [ "$st" -eq 0 ]; then
      missing+=("$c")
      continue
    fi
    cat "$err" >&2
    exit 2
  done
  if [ "${#missing[@]}" -gt 0 ]; then
    printf "MISSING %s\n" "${missing[*]}"
    exit 4
  fi
' bash "$BAM_C" "$BAM_IDX_C" "$PANGENIE_MAPPED_EXCLUDE" "${CHROMS[@]}"); then
  case "$read_check_out" in
    MISSING\ *)
      echo "ERROR: ${BAM} has no usable mapped reads (filter -F ${PANGENIE_MAPPED_EXCLUDE}) on required PanGenie panel contig(s): ${read_check_out#MISSING }. All 23 panel contigs (chr1-22 and chrX) must have reads." >&2
      exit 1
      ;;
    *)
      echo "ERROR: samtools failed while checking reads on required PanGenie panel contigs in ${BAM}." >&2
      exit 1
      ;;
  esac
fi

echo "[1/3] Indexing the panel and collecting the unmapped reads..."
# shellcheck disable=SC2016  # inner bash expands its own positional arguments
run_in -v "$MOUNT" --cpus "$THREADS" --memory 4g "$BCFTOOLS_IMAGE" bash -c '
  set -euo pipefail
  bcftools index -f -t -o "$3/panel.tbi" "$1"
  bcftools index -f -t -o "$3/biallelic.tbi" "$2"
' bash "$PANEL_C" "$PANEL_BIALLELIC_C" "$WORK_C"
# Reads with no position: an inserted sequence the reference lacks can leave
# its reads unmapped, so every chromosome counts k-mers in these too.
# shellcheck disable=SC2016  # inner bash expands its own positional arguments
run_in -v "$MOUNT" --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" bash -c '
  set -euo pipefail
  samtools view -u -F "$4" -X "$1" "$5" "*" | samtools fasta -@ "$2" - > "$3/unmapped.fa"
' bash "$BAM_C" "$THREADS" "$WORK_C" "$PANGENIE_READ_EXCLUDE" "$BAM_IDX_C"

echo "[2/3] Genotyping ${#CHROMS[@]} chromosome(s), one at a time..."
PARTS=()
for c in "${CHROMS[@]}"; do
  echo "  ${c}"
  # shellcheck disable=SC2016  # inner bash expands its own positional arguments
  run_in -v "$MOUNT" --cpus "$THREADS" --memory 4g "$BCFTOOLS_IMAGE" bash -c '
    set -euo pipefail
    bcftools view --no-version -r "$4" "$1##idx##$3/panel.tbi" -Ov -o "$3/panel.vcf"
    bcftools view --no-version -r "$4" "$2##idx##$3/biallelic.tbi" -Ov -o "$3/biallelic.vcf"
  ' bash "$PANEL_C" "$PANEL_BIALLELIC_C" "$WORK_C" "$c"
  # shellcheck disable=SC2016  # inner bash expands its own positional arguments
  run_in -v "$MOUNT" --cpus "$THREADS" --memory 4g "$SAMTOOLS_IMAGE" bash -c '
    set -euo pipefail
    samtools faidx "$1" "$4" > "$3/ref.fa"
    samtools view -u -@ "$5" -F "$6" -X "$2" "$7" "$4" |
      samtools fasta -@ "$5" - > "$3/reads.fa"
    cat "$3/unmapped.fa" >> "$3/reads.fa"
  ' bash "$REF_FASTA_C" "$BAM_C" "$WORK_C" "$c" "$THREADS" "$PANGENIE_READ_EXCLUDE" "$BAM_IDX_C"
  # shellcheck disable=SC2016  # inner bash expands its own positional arguments
  run_in -v "$MOUNT" --cpus "$THREADS" --memory "${PANGENIE_MEM}g" -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
    "$PANGENIE_IMAGE" bash -c '
      set -euo pipefail
      cd "$1"
      PanGenie-index -v panel.vcf -r ref.fa -o idx -t "$2" -e 1000000000 > index.log 2>&1 ||
        { tail -n 20 index.log >&2; exit 1; }
      PanGenie -f idx -i reads.fa -o out -s "$3" -j "$2" -t "$2" -e 1000000000 > genotype.log 2>&1 ||
        { tail -n 20 genotype.log >&2; exit 1; }
      /pgp-bin/og sv pangenie-biallelic --panel biallelic.vcf out_genotyping.vcf genotypes.vcf
    ' bash "$WORK_C" "$THREADS" "$run_sample"
  # Check genotypes.vcf before the GT="alt" filter: every record must belong to
  # this chromosome, and at least one record with a fully called genotype (every
  # allele called, so ./1 does not count) must be present. A chromosome with real
  # 0/0 calls and no carried SV passes; an empty, wrong-chromosome, or only
  # partial/missing one stops before publish.
  if [ ! -s "${WORK}/genotypes.vcf" ]; then
    echo "ERROR: PanGenie wrote no genotypes VCF for ${c}." >&2
    exit 1
  fi
  g_counts=$(awk -F'\t' -v contig="$c" '
    /^#/ { next }
    $1 != contig { other++; next }
    {
      total++
      if (NF >= 10 && ($9 == "GT" || index($9, "GT:") == 1)) {
        gt = $10
        sub(/:.*/, "", gt)
        if (gt ~ /^([\/|]?[0-9]+([\/|][0-9]+)*)$/) called++
      }
    }
    END { print total + 0, called + 0, other + 0 }
  ' "${WORK}/genotypes.vcf")
  read -r g_total g_called g_other <<< "$g_counts"
  if [ "$g_other" -gt 0 ]; then
    echo "ERROR: PanGenie wrote ${g_other} record(s) from another chromosome while genotyping ${c}." >&2
    exit 1
  fi
  if [ "$g_total" -eq 0 ]; then
    echo "ERROR: PanGenie wrote no variant records for ${c}." >&2
    exit 1
  fi
  if [ "$g_called" -eq 0 ]; then
    echo "ERROR: PanGenie wrote no fully called genotypes for ${c} (${g_total} record(s))." >&2
    exit 1
  fi
  # PanGenie writes no ##contig lines; keep the SVs the sample carries.
  # shellcheck disable=SC2016  # inner bash expands its own positional arguments
  run_in -v "$MOUNT" --cpus 1 --memory 4g "$BCFTOOLS_IMAGE" bash -c '
    set -euo pipefail
    bcftools reheader -f "$2" "$1/genotypes.vcf" |
      bcftools view --no-version -i "GT=\"alt\" && (ILEN>=50 || ILEN<=-50)" -Ou |
      bcftools sort -T "$1/sort" -Oz -o "$1/$3.sv.vcf.gz"
    cd "$1"
    rm -f panel.vcf biallelic.vcf ref.fa reads.fa idx* out_* genotypes.vcf
  ' bash "$WORK_C" "${REF_FASTA_C}.fai" "$c"
  PARTS+=("${WORK_C}/${c}.sv.vcf.gz")
done

echo "[3/3] Joining the chromosomes..."
# shellcheck disable=SC2016  # inner bash expands its own positional arguments
run_in -v "$MOUNT" --cpus 1 --memory 4g "$BCFTOOLS_IMAGE" bash -c '
  set -euo pipefail
  out=$1
  shift
  bcftools concat --no-version "$@" -Oz -o "$out"
  bcftools index -f -t "$out"
' bash "${WORK_C}/${VCF}" "${PARTS[@]}"
if ! have_output "${WORK}/${VCF}" "${WORK}/${VCF}.tbi"; then
  echo "ERROR: PanGenie wrote no VCF." >&2
  exit 1
fi
if ! gzip -t "${WORK}/${VCF}"; then
  echo "ERROR: PanGenie output VCF failed gzip integrity check: ${WORK}/${VCF}" >&2
  exit 1
fi
SV_COUNT=$(gzip -cd "${WORK}/${VCF}" | awk '!/^#/ { n++ } END { print n + 0 }')

# Hold the lock only while publishing. Remove any old .tbi or .csi index before
# replacing the VCF so a failed rename or stale CSI cannot leave a mismatched pair.
publish_pangenie() (
  for ((attempt=0; attempt<100; attempt++)); do
    if make_new_dir "$publish_lock"; then
      trap 'rc=$?; rm -f -- "${publish_lock}/pid"; rmdir -- "$publish_lock" 2>/dev/null || true; exit "$rc"' EXIT
      printf '%s\n' "${BASHPID:-$$}" > "${publish_lock}/pid"
      for file in "$VCF" "${VCF}.tbi"; do
        if [ -L "${WORK}/${file}" ] || [ -d "./${file}" ] || [ -L "./${file}" ]; then
          echo "ERROR: cannot publish PanGenie output: ${OUTPUT_DIR}/${file}" >&2
          return 1
        fi
      done
      if [ -d "./${VCF}.csi" ] || [ -L "./${VCF}.csi" ]; then
        echo "ERROR: cannot publish PanGenie output: ${OUTPUT_DIR}/${VCF}.csi" >&2
        return 1
      fi
      rm -f -- "./${VCF}.tbi" "./${VCF}.csi"
      mv -f -- "${WORK}/${VCF}" "./${VCF}"
      mv -f -- "${WORK}/${VCF}.tbi" "./${VCF}.tbi"
      return 0
    fi
    if [ -L "$publish_lock" ] || { [ -e "$publish_lock" ] && [ ! -d "$publish_lock" ]; }; then break; fi
    sleep 0.1
  done
  publish_lock_error
)
publish_pangenie

echo "=== PanGenie complete ==="
echo "SVs genotyped as carried: ${SV_COUNT}"
echo "Results: ${OUTPUT_DIR}/${VCF}"
