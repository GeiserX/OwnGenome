#!/usr/bin/env bash
# The masked and the default GRCh38 share every contig name and length, and
# minimap2 and BWA write no M5, so the shared alignment check
# (scripts/lib/input-validation.sh alignment, run by Nextflow's
# ALIGNMENT_PRECHECK and step 03) reads the aligner's @PG command line to tell
# which reference a BAM was aligned to. A fake samtools on PATH prints each
# synthetic header, so no BAM or real samtools is needed.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
CHECKER="${REPO}/scripts/lib/input-validation.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

mkdir -p "${WORK}/bin"
# samtools view -H --no-PG FILE: FILE holds the header text.
# samtools dict FASTA: FASTA.dict beside it.
# samtools quickcheck: every FILE is whole.
cat > "${WORK}/bin/samtools" <<'EOF'
#!/usr/bin/env bash
case "$1" in
  view) cat "${!#}" ;;
  dict) cat "$2.dict" ;;
  quickcheck) ;;
  *) echo "fake samtools: $*" >&2; exit 1 ;;
esac
EOF
chmod +x "${WORK}/bin/samtools"

DEFAULT=GRCh38_no_alt_analysis_set.fasta
MASKED=GRCh38_no_alt_analysis_set_maskedGRC.fasta
for ref in "$DEFAULT" "$MASKED"; do
  printf 'chr21\t46709983\t7\t60\t61\n' > "${WORK}/${ref}.fai"
  : > "${WORK}/${ref}"
done
SQ=$'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983'
# The masked copy's chr21 has other bases, so another M5.
printf '@HD\tVN:1.6\n@SQ\tSN:chr21\tLN:46709983\tM5:%s\n' 11111111111111111111111111111111 > "${WORK}/${DEFAULT}.dict"
printf '@HD\tVN:1.6\n@SQ\tSN:chr21\tLN:46709983\tM5:%s\n' 22222222222222222222222222222222 > "${WORK}/${MASKED}.dict"

# header NAME LINE...: a header file of the @HD/@SQ lines and the given lines.
header() {
  local name=$1
  shift
  { printf '%s\n' "$SQ"; printf '%s\n' "$@"; } > "${WORK}/${name}.bam"
}
mm2() { printf '@PG\tID:%s\tPN:minimap2\tVN:2.28\tCL:minimap2 -ax sr -t 8 %s reads_1.fq.gz reads_2.fq.gz' "${2:-minimap2}" "$1"; }

# check NAME REFERENCE WANT_RC PATTERN DESCRIPTION [DICT]
check() {
  local name=$1 ref=$2 want=$3 pattern=$4 what=$5 dict=${6:-} out rc
  set +e
  out=$(cd "$WORK" && PATH="${WORK}/bin:${PATH}" bash "$CHECKER" alignment "${name}.bam" "${ref}" "${ref}.fai" "${dict}" 2>&1)
  rc=$?
  set -e
  if [ "$rc" -eq "$want" ] && grep -q -- "$pattern" <<<"$out"; then
    pass "$what"
  else
    fail "${what}: rc=${rc} (want ${want}), output: ${out}"
  fi
}

header default-aligned "$(mm2 "/data/reference/${DEFAULT}")"
header masked-aligned "$(mm2 "/data/reference/${MASKED%.fasta}.mmi")"
header masked-merged "$(mm2 "'/data/reference/${MASKED}'" minimap2.1)"
header bwa-masked $'@PG\tID:bwa-mem2\tPN:bwa-mem2\tCL:bwa-mem2 mem -t 8 '"/genome/${MASKED} r1.fastq.gz r2.fastq.gz"
header both "$(mm2 "/data/${DEFAULT}")" "$(mm2 "/data/${MASKED}" minimap2.1)"
header no-pg $'@PG\tID:samtools\tPN:samtools\tCL:samtools sort -o x.bam'
header reads-named-masked "$(mm2 "/data/${DEFAULT}" | sed 's/reads_1.fq.gz/sample_maskedGRC_1.fq.gz/')"

check default-aligned "$DEFAULT" 0 '' "a BAM aligned to the default reference passes with the default reference"
check masked-aligned "$MASKED" 0 '' "a BAM aligned to the masked .mmi passes with the masked reference"
check masked-merged "$MASKED" 0 '' "a merged @PG id (minimap2.1) and a quoted path are read"
check bwa-masked "$MASKED" 0 '' "a bwa-mem2 BAM aligned to the masked reference passes with it"
check default-aligned "$MASKED" 1 'is the masked one, but this BAM was aligned to the default one' \
  "a BAM aligned to the default reference stops under the masked reference"
check masked-aligned "$DEFAULT" 1 'was aligned to the masked reference' \
  "a BAM aligned to the masked reference stops under the default reference"
check bwa-masked "$DEFAULT" 1 'was aligned to the masked reference' \
  "a bwa-mem2 BAM aligned to the masked reference stops under the default reference"
check both "$MASKED" 1 'name both the masked and the default reference' \
  "a BAM merged from reads aligned to both stops"
check no-pg "$MASKED" 0 'WARNING: .*cannot show it was aligned to the masked reference' \
  "a BAM with no aligner command line under the masked reference passes with a warning"
check no-pg "$DEFAULT" 0 '' "a BAM with no aligner command line under the default reference passes"
check reads-named-masked "$MASKED" 1 'aligned to the default one' \
  "a read file name with _maskedGRC in it does not count as the reference"

# Only the reference operand counts: an option's value, here an output or a
# read group name with _maskedGRC in it, does not.
header mm2-output-named-masked $'@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 -a -o sample_maskedGRC '"/ref/${DEFAULT%.fasta}.sr.mmi reads.fq.gz"
header bwa-output-named-masked $'@PG\tID:bwa-mem2\tPN:bwa-mem2\tCL:bwa-mem2 mem -o sample_maskedGRC -t8 -R ID:run_maskedGRC '"/genome/${DEFAULT} r1.fastq.gz r2.fastq.gz"
header mm2-long-value $'@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 --split-prefix tmp_maskedGRC -ax sr '"/ref/${DEFAULT} reads.fq.gz"
header mm2-attached $'@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 -t8 -ax sr '"/ref/${MASKED} reads.fq.gz"
check mm2-output-named-masked "$DEFAULT" 0 '' \
  "a minimap2 output named _maskedGRC, aligned to the default index, passes with the default reference"
check mm2-output-named-masked "$MASKED" 1 'aligned to the default one' \
  "a minimap2 output named _maskedGRC, aligned to the default index, stops under the masked reference"
check bwa-output-named-masked "$DEFAULT" 0 '' \
  "bwa-mem2 -o and -R values named _maskedGRC do not count as the reference"
check mm2-long-value "$DEFAULT" 0 '' \
  "a long option's value (--split-prefix tmp_maskedGRC) does not count as the reference"
check mm2-attached "$MASKED" 0 '' \
  "an attached value (-t8) takes no next word, so the masked reference is still read"

# Every @SQ M5 matching the reference proves its bases: the @PG lines are not
# needed, except when they name both references.
m5=$(awk -F'\t' '$1 == "@SQ" { for (i = 2; i <= NF; i++) if ($i ~ /^M5:/) print $i }' "${WORK}/${MASKED}.dict")
SQ=$'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983\t'"$m5"
header m5-masked "$(mm2 "/data/${DEFAULT}")"
check m5-masked "$MASKED" 0 '' "matching M5s under the masked reference pass whatever @PG says"

# A dictionary is trusted only when it is not older than the FASTA: an older
# one may hold the M5s of bases the FASTA no longer has. Here the BAM's M5s
# match such a stale dictionary, and its @PG names the default reference.
SQ=$'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983\tM5:33333333333333333333333333333333'
header m5-stale "$(mm2 "/data/${DEFAULT}")"
printf '@HD\tVN:1.6\n@SQ\tSN:chr21\tLN:46709983\tM5:%s\n' 33333333333333333333333333333333 > "${WORK}/stale.dict"
touch -t 202001010000 "${WORK}/stale.dict"
check m5-stale "$MASKED" 1 'has M5 33333333333333333333333333333333 but the reference has 22222222222222222222222222222222' \
  "M5s that match only a dictionary older than the FASTA do not prove the bases" stale.dict
cp "${WORK}/${MASKED}.dict" "${WORK}/fresh.dict"
touch -t 203001010000 "${WORK}/fresh.dict"
SQ=$'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983\t'"$m5"
header m5-fresh "$(mm2 "/data/${DEFAULT}")"
check m5-fresh "$MASKED" 0 '' \
  "M5s matching a dictionary that is not older than the FASTA still prove the bases" fresh.dict

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
