#!/usr/bin/env bash
# Synthetic step 03, including the durable generation and both aligner commands.
set -euo pipefail
export PATH="${REPO_ROOT:?}/scripts/ci/fake-docker:$PATH"
export GENOME_DIR="${CASE_WORK:?}/data" OG="$CASE_WORK/og" THREADS=1 CONTAINER_ENGINE=docker
export FAKE_DOCKER_LOG
: > "${FAKE_DOCKER_LOG:?}"
[[ $(command -v docker) == "$REPO_ROOT/scripts/ci/fake-docker/docker" ]]
# shellcheck source=../../versions.env
. "$REPO_ROOT/versions.env"
sample="$GENOME_DIR/s1"
source_bam="$sample/aligned/s1_sorted.bam"
mkdir -p "$sample/aligned" "$GENOME_DIR/reference"
printf 'vendor\n' > "$source_bam"
printf 'index\n' > "$source_bam.bai"
ref="$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
printf '>chr1\nACGT\n' > "$ref"
printf 'chr1\t4\t6\t4\t5\n' > "$ref.fai"
printf 'stale\n' > "${ref%.fasta}.sr.mmi"

probe() { docker run --rm --network none -v "$GENOME_DIR:/genome:ro" "$SAMTOOLS_IMAGE" bash "$1" "$2" data ref fai "" WGS WGS; }
die() { echo "FAIL: $*" >&2; exit 1; }
reject() {
  local rc=0 expected=$1
  shift
  "$@" > "$CASE_WORK/out" 2> "$CASE_WORK/err" || rc=$?
  if [ "$rc" != "$expected" ]; then
    cat "$CASE_WORK/out" "$CASE_WORK/err" >&2
    die "wanted exit $expected, got $rc"
  fi
}

cat > "$OG" <<'MOCK'
#!/usr/bin/env bash
set -eu
case "$1 ${2-}" in
  "--tree-hash ") echo fixture ;;
  "setup take-name")
    shift 2
    if [ "$1" = --new ]; then shift; [ ! -e "$2" ]; fi
    [ -z "${NO_RENAME-}" ] || [ "${2##*/}" != "$NO_RENAME" ] || exit 1
    mv -f "$1" "$2" ;;
  "setup flush") ;;
  "cache token")
    echo token
    stage=
    previous=
    for arg in "$@"; do
      case $previous in
        --stage) stage=$arg ;;
        --out|--out-opt)
          file=${arg#*=}
          if [ -n "$stage" ]; then mkdir -p "${file%/*}/$stage"; fi ;;
      esac
      previous=$arg
      case $arg in
        source=*|pairs=*|index_proof=*) echo "present ${arg%%=*}" ;;
        target=*|target_fai=*) echo "present res/${arg%%=*}" ;;
      esac
    done ;;
  "cache hit") echo token; exit 1 ;;
  "cache seal")
    while [ "$1" != --stage ]; do shift; done
    stage=$2
    while (( $# )); do
      if [ "$1" = --out ]; then
        file=${2#*=}
        mv "${file%/*}/$stage/${file##*/}" "$file"
      fi
      shift
    done ;;
  *) exit 99 ;;
esac
MOCK
chmod +x "$OG"
export FAKE_DOCKER_RUN_HOOK="$CASE_WORK/hook"
cat > "$FAKE_DOCKER_RUN_HOOK" <<'HOOK'
#!/usr/bin/env bash
set -eu
shift
host() { printf '%s%s' "$GENOME_DIR" "${1#/genome}"; }
case "$*" in
  *"classify "*)
    [[ $FAKE_DOCKER_VOLUMES == *:/genome:ro* ]]
    echo hook-stderr >&2
    printf '%s' "${REPLY_TEXT-}"
    exit "${REPLY_RC-0}" ;;
  *"alignment data"*) echo strict; exit 17 ;;
  *"samtools collate"*)
    cat >/dev/null
    dir=$(host "$7")
    mkdir "$dir/g00"
    for n in 1 2; do printf x > "$dir/g00/R$n.fq.gz"; done
    hash=2d711642b726b04401627ca9fbac32f5c8530fb1903cc4db02258717921a4881
    printf 'g00\t0\t@RG\\tID:g00\\tSM:s1\t0:\t4\t2\t1\t0\t0\tg00/R1.fq.gz\t%s\tg00/R2.fq.gz\t%s\n' "$hash" "$hash" ;;
  "minimap2 -x sr"*) printf index > "$(host "$7")" ;;
  "bwa-mem2 index"*) for e in 0123 amb ann pac bwt.2bit.64; do printf index > "$(host "$4").$e"; done ;;
  *"samtools fixmate"*) cat >/dev/null; printf shard > "$(host "${!#}")" ;;
  *"samtools markdup"*)
    bam=$(host "$8")
    printf aligned > "$bam"
    printf bai > "$bam.bai"
    touch -t 200101010000 "$bam.bai" ;;
  "samtools view -c -F"*) echo "${PRIMARY-2}" ;;
  "samtools view -h "*) printf '@RG\tID:g00\tSM:s1\nx\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tRG:Z:g00\tZL:Z:0\nx\t141\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tRG:Z:g00\tZL:Z:0\n' ;;
  "samtools index"*) printf bai > "$(host "${!#}").bai" ;;
  "htsfile --copy"*)
    [[ $FAKE_DOCKER_VOLUMES != *'/genome'* && $FAKE_DOCKER_VOLUMES == *:/fetch* ]] || exit 33
    printf '%s' "${BASES-ACGT}" > "${FAKE_DOCKER_VOLUMES%%:/fetch*}/${4##*/}" ;;
  "/opt/deepvariant/bin/run_deepvariant "*)
    echo "$*" > "$CASE_WORK/dv"
    [ -n "${CALL-}" ] || exit 23
    for arg in "$@"; do
      case $arg in --output_vcf=*|--output_gvcf=*)
        file=$(host "${arg#*=}")
        printf '##fileformat=VCFv4.2\n#CHROM\n' | gzip -nc > "$file"
        printf '\037\213\010\004\0\0\0\0\0\377\006\0\102\103\002\0\033\0\003\0\0\0\0\0\0\0\0\0' >> "$file"
        echo index > "$file.tbi" ;;
      esac
    done ;;
esac
HOOK
chmod +x "$FAKE_DOCKER_RUN_HOOK"
step() { bash "$REPO_ROOT/scripts/03-deepvariant.sh" s1 female; }
validator=/pgp-input-validation.sh
unset FAKE_CLASSIFY
for path in "$validator" /pgp/input-validation.sh; do
  [ "$(probe "$path" classify)" = match ]
  [ "$(FAKE_CLASSIFY=match probe "$path" classify)" = match ]
  reject 17 probe "$path" alignment
  grep -qx strict "$CASE_WORK/out"
done
FAKE_CLASSIFY=hook FAKE_DOCKER_RUN_HOOK="" reject 2 probe "$validator" classify
FAKE_CLASSIFY=hook REPLY_TEXT=match REPLY_RC=19 reject 19 probe "$validator" classify
[ "$(cat "$CASE_WORK/out")" = match ]
grep -qx hook-stderr "$CASE_WORK/err"
FAKE_CLASSIFY=hook reject 0 probe "$validator" classify
[ ! -s "$CASE_WORK/out" ]
FAKE_CLASSIFY=hook REPLY_TEXT=bad reject 1 step
FAKE_CLASSIFY=hook REPLY_TEXT=match REPLY_RC=19 reject 19 step
FAKE_CLASSIFY=empty reject 1 step
FAKE_CLASSIFY=corrupt reject 1 step
grep -q quickcheck "$CASE_WORK/err"
FAKE_CLASSIFY=unknown reject 2 step
[ ! -e "$CASE_WORK/dv" ]
echo "ok: typed verdicts and exact hook forwarding"

reject 23 step
grep -Fq -- '--reads=/genome/s1/aligned/s1_sorted.bam' "$CASE_WORK/dv"
[ ! -e "$sample/aligned/.work" ]
mv "$source_bam.bai" "$source_bam.saved"
reject 23 step
grep -q '/private/s1_sorted.bam' "$CASE_WORK/dv"
[ ! -e "$source_bam.bai" ]
mv "$source_bam.saved" "$source_bam.bai"
echo "ok: direct and private-index routes"

export FAKE_CLASSIFY=recover
REALIGN_TRIM=true SKIP_TRIM=1 reject 1 step
grep -q conflicts "$CASE_WORK/err"
mkdir -p "$sample/vcf"
ln "$source_bam" "$sample/vcf/s1.vcf.gz"
before=$(wc -l < "$FAKE_DOCKER_LOG")
reject 1 step
[ "$before" = "$(wc -l < "$FAKE_DOCKER_LOG")" ]
rm -f "$sample/vcf/s1.vcf.gz"
PRIMARY=1 READ_COUNT_CHECK=warn REALIGN_ALIGNER=bwamem2 reject 1 step
grep -q '1 primary records' "$CASE_WORK/out" "$CASE_WORK/err"
grep -q 'bwa-mem2 mem' "$FAKE_DOCKER_LOG"
echo "ok: VCF alias, contradictory options and count override refused"
reject 23 step
grep -q 'aligned/realigned/.*s1_sorted.bam' "$CASE_WORK/dv"
grep -q 'minimap2 -x sr' "$FAKE_DOCKER_LOG"
grep -q 'barcode-tag.*ZL' "$FAKE_DOCKER_LOG"
[ "$(cat "$source_bam")" = vendor ] && [ "$(cat "$source_bam.bai")" = index ]
[ "$(cat "${ref%.fasta}.sr.mmi")" = stale ]
before=$(grep -c 'samtools.*collate' "$FAKE_DOCKER_LOG")
reject 23 step
[ "$before" = "$(grep -c 'samtools.*collate' "$FAKE_DOCKER_LOG")" ]
# A rename that fails takes back what this run published, so the next run is not stopped by it.
for file in .og-written.sha256 s1.g.vcf.gz.tbi s1.vcf.gz s1.vcf.gz.tbi; do
  CALL=1 NO_RENAME=$file reject 1 step
  left=$(ls -A "$sample/vcf")
  [ -z "$left" ] || die "the rename of $file failed and left: $left"
done
# A file that came in between is not ours. It stays, and it stops the next run.
sed "s|^    mv -f |    [ \"\${2##*/}\" != s1.vcf.gz ] \|\| echo lab > \"\$2.tbi\"\n&|" "$OG" > "$OG.lab"
chmod +x "$OG.lab"
CALL=1 OG="$OG.lab" reject 1 step
[ "$(ls -A "$sample/vcf")" = s1.vcf.gz.tbi ] && [ "$(cat "$sample/vcf/s1.vcf.gz.tbi")" = lab ] || die "removed the file of somebody else"
rm "$sample/vcf/s1.vcf.gz.tbi"
CALL=1 reject 0 step
[ -s "$sample/vcf/s1.vcf.gz" ] && [ -s "$sample/vcf/.og-written.sha256" ] || die "no calls after the failed renames"
rm -r "$sample/vcf"
# If an earlier rename succeeds and another file replaces that destination before a later rename fails,
# rollback must preserve the replacement and still remove untouched files from this attempt.
cat > "$OG.replace" <<'WRAP'
#!/usr/bin/env bash
set -eu
if [ "${1:-} ${2:-}" = "setup take-name" ]; then
  dest=${5:-${4:-}}
  if [ "${dest##*/}" = s1.vcf.gz.tbi ]; then
    d=${dest%/*}
    rm -f "$d/s1.g.vcf.gz" "$d/.og-written.sha256"
    printf 'other-gvcf\n' > "$d/s1.g.vcf.gz"
    printf 'other-receipt\n' > "$d/.og-written.sha256"
    exit 1
  fi
fi
exec "__REAL_OG__" "$@"
WRAP
sed -i.bak "s|__REAL_OG__|$OG|g" "$OG.replace" && rm -f "$OG.replace.bak"
chmod +x "$OG.replace"
CALL=1 OG="$OG.replace" reject 1 step
[ "$(cat "$sample/vcf/s1.g.vcf.gz")" = other-gvcf ] || die "rollback deleted a replaced gVCF"
[ "$(cat "$sample/vcf/.og-written.sha256")" = other-receipt ] || die "rollback deleted a replaced receipt"
for untouched in s1.g.vcf.gz.tbi s1.g.vcf.gz.pair.tsv s1.vcf.gz s1.vcf.gz.tbi; do
  [ ! -e "$sample/vcf/$untouched" ] || die "rollback left untouched publication file: $untouched"
done
grep -q 'rollback kept' "$CASE_WORK/err" || die "rollback did not report preserved replacement files"
rm -rf "$sample/vcf"
echo "ok: a failed publication is taken back, replacements are preserved, and the retry passes"
for index in "$sample"/aligned/realigned/*/*/*.bam.bai; do
  [ ! "$index" -ot "${index%.bai}" ] || die "published BAI is older than its BAM"
  printf bad > "$index"
done
reject 1 step
grep -q 'Changed recovery bundle' "$CASE_WORK/err"
echo "ok: durable hit skips extraction and rejects a changed BAI"

# shellcheck source=../../scripts/lib/common.sh
. "$REPO_ROOT/scripts/lib/common.sh"
mkdir "$CASE_WORK/fetch"
fetch_cram_sequence "$CASE_WORK/fetch" 0123456789abcdef0123456789abcdef
reject 2 fetch_cram_sequence "$CASE_WORK/fetch" malformed
awk '/^run image=/ && /htsfile --copy/ { if (/\/genome|\/downloads/) exit 1; fetch++; next }
     /^run image=/ && !/--network none/ { exit 1 }
     END {if (fetch!=1) exit 1}' "$FAKE_DOCKER_LOG"
echo "ok: isolated digest-only fetch and offline analysis"

# shellcheck source=../../scripts/lib/realign.sh
. "$REPO_ROOT/scripts/lib/realign.sh"
(
  REF=$ref REALIGN_ALIGNER=bwamem2 RA_IMAGE=$BWAMEM2_IMAGE RA_PRESET=mem-K100000000
  RA_EXT=(.0123 .amb .ann .pac .bwt.2bit.64)
  prefix=$CASE_WORK/bwa
  for ext in "${RA_EXT[@]}"; do printf index > "$prefix$ext"; done
  reject 1 realign_index_proof "$prefix"
  [ ! -s "$CASE_WORK/err" ]
  _digest md5 "$REF" > "$prefix.digest"
  ln -s "$prefix.digest" "$prefix.bwa-mem2.md5"
  reject 1 realign_index_proof "$prefix"
  [ ! -s "$CASE_WORK/err" ]
  rm -f "$prefix.bwa-mem2.md5"
  mv "$prefix.digest" "$prefix.bwa-mem2.md5"
  realign_index_proof "$prefix" > /dev/null
)
echo "ok: stale BAI refreshed and missing or linked BWA digest refused"

# A successful local decode and a corrupt one must both keep the network off.
realign_decode() {
  case "${DECODER:-missing}" in
    embedded) return 0 ;;
    corrupt) echo "CRC mismatch" >&2; return 1 ;;
    missing) echo "Failed to populate reference for id 0" >&2; return 1 ;;
  esac
}
probe_dir="$CASE_WORK/reference-probe"
mkdir -p "$probe_dir/md5"
digest=f1f8f4bf413b16ad135722aa4591043e
printf 'chr1\t%s\n' "$digest" > "$probe_dir/required"
DECODER=embedded realign_prefetch "$probe_dir"
prefetch() ( realign_prefetch "$probe_dir"; )
DECODER=corrupt reject 1 prefetch
printf 'chr2\tbad\n' >> "$probe_dir/required"
reject 1 prefetch
[ "$(grep -c 'htsfile --copy' "$FAKE_DOCKER_LOG")" = 1 ]
printf 'chr1\t%s\n' "$digest" > "$probe_dir/required"
BASES=ACGA reject 1 prefetch
[ ! -e "$probe_dir/md5/$digest" ]
realign_prefetch "$probe_dir"
[ "$(cat "$probe_dir/md5/$digest")" = ACGT ]
printf 'wrong' > "$probe_dir/md5/$digest"
reject 1 prefetch
[ "$(grep -c 'htsfile --copy' "$FAKE_DOCKER_LOG")" = 3 ]
echo "ok: embedded, corrupt, malformed, wrong digest and modified cache controls"

RA_ROOT=$sample
space_check() ( realign_space 1000000000000; )
reject 1 space_check
grep -q 'KiB available' "$CASE_WORK/err"
echo "ok: insufficient space stops recovery"

printf 'vendor\n' > "$sample/aligned/s1_sorted.cram"
cp "$ref" "$CASE_WORK/vendor.fa"
gzip -nc "$ref" > "$CASE_WORK/vendor.fa.gz"
cp "$ref.fai" "$CASE_WORK/vendor.fa.fai"
cp "$ref.fai" "$CASE_WORK/vendor.fa.gz.fai"
INPUT=cram CRAM_REF="$CASE_WORK/vendor.fa.gz" reject 1 step
grep -q 'vendor.fa.gz is compressed' "$CASE_WORK/err" || die "did not name the compressed CRAM_REF"
cp "$CASE_WORK/vendor.fa.gz" "$CASE_WORK/packed.fa"
INPUT=cram CRAM_REF="$CASE_WORK/packed.fa" reject 1 step
grep -q 'packed.fa is compressed' "$CASE_WORK/err" || die "did not name a compressed CRAM_REF without its .fai"
for missing in "$CASE_WORK/none.fa" "$CASE_WORK/noindex.fa"; do
  [ "$missing" = "$CASE_WORK/none.fa" ] || cp "$ref" "$missing"
  INPUT=cram CRAM_REF="$missing" reject 1 step
  grep -q 'Supply CRAM_REF and its FAI' "$CASE_WORK/err" || die "did not ask for $missing and its .fai"
done
if grep -q 's1_sorted.cram:/source/reads.cram' "$FAKE_DOCKER_LOG"; then die "decoded with a refused CRAM_REF"; fi
INPUT=cram CRAM_REF="$CASE_WORK/vendor.fa" reject 23 step
grep -q 's1_sorted.cram:/source/reads.cram' "$FAKE_DOCKER_LOG" || die "did not decode with a plain CRAM_REF"
echo "ok: a compressed CRAM reference is refused before decoding"
