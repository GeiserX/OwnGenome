#!/usr/bin/env bash
# Step 25 (scripts/25-prs.sh) and PRS_PREPARE (modules/local/prs/main.nf) must
# accept a BGZF-compressed REF_FASTA and stage an uncompressed copy for
# `og prs format --reference`, reaching scoring and cleaning up the copy.
# Requires neither Docker nor Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "${REPO}/versions.env"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

G="${WORK}/genome"
mkdir -p "${G}/reference" "${G}/sample1/vcf" "${G}/prs_scores" \
  "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}" \
  "${WORK}/nxf/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}"
: > "${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}/main.nf"

# Write a real BGZF-compressed FASTA (BC subfield + BGZF EOF block) and its .fai.
FASTA_PLAIN="${WORK}/plain.fasta"
BGZF_FA="${G}/reference/ref.fasta.gz"
printf '>chr20\nACGTACGTACGT\n' > "$FASTA_PLAIN"
printf 'chr20\t12\t7\t12\t13\n' > "${BGZF_FA}.fai"
python3 - "$FASTA_PLAIN" "$BGZF_FA" <<'PY'
import struct, sys, zlib

data = open(sys.argv[1], "rb").read()
comp = zlib.compressobj(6, zlib.DEFLATED, -15)
cdata = comp.compress(data) + comp.flush()
bsize = 18 + len(cdata) + 8 - 1
header = struct.pack("<BBBBIBBHHBBH", 0x1f, 0x8b, 8, 4, 0, 0, 255, 6, ord("B"), ord("C"), 2, bsize)
trailer = struct.pack("<II", zlib.crc32(data) & 0xffffffff, len(data))
eof = bytes([
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00,
    0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00,
])
with open(sys.argv[2], "wb") as f:
    f.write(header + cdata + trailer + eof)
PY

# Seed a minimal sample VCF and scoring files.
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchr20\t2\t.\tC\tG\t.\tPASS\t.\tGT:GQ\t0/1:40\n' \
  | gzip -c > "${G}/sample1/vcf/sample1.vcf.gz"
: > "${G}/sample1/vcf/sample1.vcf.gz.tbi"
while read -r id; do
  printf '#HmPOS_build=GRCh38\nhm_chr\thm_pos\teffect_allele\teffect_weight\n20\t2\tG\t1\n' \
    | gzip -c > "${G}/prs_scores/${id}.txt.gz"
done < <(awk -F'\t' '$1 ~ /^PGS[0-9]+$/ {print $1}' "${REPO}/assets/pgs_scores.tsv")

# Fake-docker hook that verifies og prs format receives an uncompressed FASTA + .fai.
HOOK="${WORK}/hook-prs"
FORMAT_SEEN="${WORK}/format-seen"
cat > "$HOOK" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
shift  # image
args=("$@")
host_path() {
  local p=$1
  printf '%s\n' "${p/#\/genome/${GENOME_DIR}}"
}
val() {
  local i
  for ((i = 0; i < ${#args[@]} - 1; i++)); do
    if [ "${args[i]}" = "$1" ]; then
      host_path "${args[i + 1]}"
      return
    fi
  done
  return 1
}
if [ "${1:-}" = bash ] && [ "${2:-}" = /pgp-input-validation.sh ]; then
  # normalize <in> <fai> <kind> <out> <idx_ext>
  out=$(host_path "$7")
  mkdir -p "$(dirname "$out")"
  cp "$(host_path "$4")" "$out"
  : > "${out}.${8}"
  exit 0
fi
case " $* " in
  *" bcftools view "*" -o "*)
    out=$(val -o)
    mkdir -p "$(dirname "$out")"
    cp "${GENOME_DIR}/sample1/vcf/sample1.vcf.gz" "$out"
    : > "${out}.tbi" ;;
  *" prs format "*)
    ref=$(val --reference)
    if [ ! -f "$ref" ]; then
      echo "FAIL: --reference does not exist: $ref" >&2
      exit 1
    fi
    magic=$(od -An -tx1 -N2 "$ref" | tr -d ' \t\n')
    if [ "$magic" = "1f8b" ]; then
      echo "FAIL: og prs format received a compressed reference: $ref" >&2
      exit 1
    fi
    if [ ! -f "${ref}.fai" ]; then
      echo "FAIL: missing .fai beside staged reference: ${ref}.fai" >&2
      exit 1
    fi
    cmp -s "$ref" "$EXPECTED_PLAIN_FASTA" || {
      echo "FAIL: staged reference contents differ from plain FASTA" >&2
      exit 1
    }
    printf '%s\n' "$ref" > "$FORMAT_SEEN_FILE"
    out=$(val --out)
    alleles=$(val --alleles)
    mkdir -p "$out"
    : > "${out}/PGS000018.txt.gz"
    printf 'chr20\t2\tC\tG\n' > "$alleles" ;;
  *" prs table "*)
    out=$(val --out)
    printf 'Condition\tPGS_ID\tScore_SUM\tVariants_Matched\tVariants_Total\tMatched_Pct\tPercentile\tAncestry_Group\tChrX\tAmbiguous\tApplies_To\tSex_Check\tInput\n' > "$out"
    printf 'Coronary artery disease\tPGS000018\t1\t1\t1\t100.0\tNA\tNA\t0\t0\t\t\tvcf\n' >> "$out" ;;
  *" bcftools view "*)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
    printf 'chr20\t2\t.\tC\tG\t.\tPASS\t.\tGT:GQ\t0/1:40\n' ;;
esac
exit 0
HOOK
chmod +x "$HOOK"

LOG="${WORK}/fake-docker.log"
: > "$LOG"
# Put scripts/ci/fake-docker ahead of system tools while preserving this bash.
BASH_BIN=$(command -v bash)
SHIM_DIR="${WORK}/shim"
mkdir -p "$SHIM_DIR"
ln -s "$BASH_BIN" "${SHIM_DIR}/bash"

rc=0
env \
  PATH="${REPO}/scripts/ci/fake-docker:${SHIM_DIR}:${PATH}" \
  GENOME_DIR="$G" \
  REF_FASTA="$BGZF_FA" \
  NXF_HOME="${WORK}/nxf" \
  FAKE_DOCKER_LOG="$LOG" \
  FAKE_DOCKER_RUN_HOOK="$HOOK" \
  EXPECTED_PLAIN_FASTA="$FASTA_PLAIN" \
  FORMAT_SEEN_FILE="$FORMAT_SEEN" \
  "$BASH_BIN" "${REPO}/scripts/25-prs.sh" sample1 > "${WORK}/step25.out" 2>&1 || rc=$?

if [ "$rc" -ne 0 ]; then
  cat "${WORK}/step25.out" >&2
  echo "FAIL: scripts/25-prs.sh exited ${rc} with BGZF REF_FASTA" >&2
  exit 1
fi
if [ ! -s "$FORMAT_SEEN" ]; then
  echo "FAIL: og prs format was not called" >&2
  exit 1
fi
staged=$(cat "$FORMAT_SEEN")
if [ -e "$staged" ] || [ -e "${staged}.fai" ]; then
  echo "FAIL: temporary staged reference was not cleaned up: $staged" >&2
  exit 1
fi
if ! grep -q '^nextflow :: ' "$LOG"; then
  echo "FAIL: step 25 did not reach pgsc_calc scoring" >&2
  cat "$LOG" >&2
  exit 1
fi
if [ ! -s "${G}/sample1/prs/sample1_prs_summary.tsv" ]; then
  echo "FAIL: PRS summary was not written" >&2
  exit 1
fi
grep -q '1f8b' "${REPO}/modules/local/prs/main.nf" \
  || { echo "FAIL: modules/local/prs/main.nf PRS_PREPARE does not decompress BGZF references" >&2; exit 1; }

echo "OK: BGZF REF_FASTA staged uncompressed for og prs format, reached scoring, and cleaned up"
