#!/usr/bin/env bash
# Run the real standalone steps on a two-contig fixture. An index made
# before the second BGZF block was appended still describes chr1 correctly.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
export ROOT OG="${OG:-$ROOT/bin/og}"
# shellcheck source=../versions.env
. "$ROOT/versions.env"
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
cd "$t"
t=$PWD
export GENOME_DIR="$t/data" REF_FASTA="$t/data/ref.fa" COMPANION_GVCF=none
export CONTAINER_ENGINE="$t/engine"
mkdir -p "$GENOME_DIR/X/vcf" "$GENOME_DIR/clinvar"
# Guard supplies a native og. Keep the pipelines intact and translate their
# container paths so the same test runs with native or pinned bcftools.
if ! command -v bcftools >/dev/null; then
  mkdir bin
  export BCFTOOLS_IMAGE
  cat > bin/bcftools <<'BCF'
#!/usr/bin/env bash
exec docker run --rm -i -u "$(id -u):$(id -g)" -v "${GENOME_DIR%/*}:${GENOME_DIR%/*}" \
  -w "$PWD" "$BCFTOOLS_IMAGE" bcftools "$@"
BCF
  chmod +x bin/bcftools
  export PATH="$t/bin:$PATH"
fi
cat > "$CONTAINER_ENGINE" <<'ENGINE'
#!/usr/bin/env bash
set -euo pipefail
while [ "$#" -gt 0 ]; do
  case "$1" in
    run|--rm|-i) shift ;;
    -w) cd "${2//\/genome/$GENOME_DIR}"; shift 2 ;;
    --network|--hostname|--user|-e|-v|--cpus|--memory) shift 2 ;;
    *) shift; break ;;
  esac
done
args=()
for x in "$@"; do
  x=${x//\/genome/$GENOME_DIR}
  x=${x//\/pgp-bin\/og/$OG}
  x=${x//\/pgp-assets/$ROOT\/assets}
  x=${x//\/pgp-input-validation.sh/$ROOT\/scripts\/lib\/input-validation.sh}
  args+=("$x")
done
exec "${args[@]}"
ENGINE
chmod +x "$CONTAINER_ENGINE"
awk 'BEGIN{for(i=1;i<=2;i++){print ">chr"i;for(j=1;j<=10;j++)print "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"}}' > "$REF_FASTA"
printf 'chr1\t600\t6\t60\t61\nchr2\t600\t622\t60\t61\n' > "$REF_FASTA.fai"
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=600>' '##contig=<ID=chr2,length=600>' > header.vcf
cat header.vcf > calls
printf '%s\n' '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' >>calls
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' >>calls
bcftools view --no-version -Oz -o part.gz calls
printf 'chr2\t200\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' >> calls
head -c "$(($(wc -c <part.gz)-28))" part.gz >full.gz
bcftools view --no-version -H -Oz -t chr2 calls >>full.gz
cv="$GENOME_DIR/clinvar/clinvar_pathogenic_chr.vcf.gz"
{ cat header.vcf;for tag in GENEINFO CLNSIG CLNREVSTAT;do echo "##INFO=<ID=$tag,Number=.,Type=String,Description=\"fixture\">";done
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t111\tA\tT\t.\tPASS\tGENEINFO=CONTROL:1;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\nchr2\t200\t222\tA\tG\t.\tPASS\tGENEINFO=TPO:2;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\n'
} |bcftools view -Oz -o "$cv"
bcftools index -t "$cv"
v="$GENOME_DIR/X/vcf/X.vcf.gz"
failed=0
for kind in tbi csi; do
  bcftools index "--$kind" part.gz
  cp full.gz "$v"
  rm -f "$v.tbi" "$v.csi"
  cp "part.gz.$kind" "$v.$kind"
  touch -r "$v" "$v.$kind"
  # Step 06 requires a TBI. htslib prefers a CSI, even over a valid TBI.
  if [ "$kind" = csi ]; then bcftools index --tbi "$v"; fi
  [ -z "$(bcftools view -H -r chr2 "$v")" ]
  rm -f "$GENOME_DIR/X/clinvar/X_clinvar_hits.tsv"
  bash "$ROOT/scripts/06-clinvar-screen.sh" X > clinical.log 2>&1 || { cat clinical.log >&2; exit 1; }
  hits="$GENOME_DIR/X/clinvar/X_clinvar_hits.tsv"
  if awk -F '\t' 'NR == 2 && $1 == "chr2" && $2 == 200 && $3 == "A" && $4 == "G" && $5 == "0/1" {found=1}
      END {exit !(NR == 2 && found)}' "$hits"; then
    echo "PASS 06 $kind exactly one chr2 hit"
  else
    echo "FAIL 06 $kind expected one chr2 hit, got $(($(wc -l < "$hits") - 1))" >&2
    failed=1
  fi
  if [ "$kind" = csi ]; then rm "$v.tbi"; fi
  out="$GENOME_DIR/X/imputation/mis_ready/X_chr2.vcf.gz"
  rm -f "$out" "$out.tbi"
  bash "$ROOT/scripts/14-imputation-prep.sh" X > impute.log 2>&1 || { cat impute.log >&2; exit 1; }
  if [ -s "$out" ] && [ "$(bcftools query -r chr2:200 -f '%CHROM:%POS %REF>%ALT [%GT]\n' "$out")" = 'chr2:200 A>G 0/1' ]; then
    echo "PASS 14 $kind retained the chr2 call"
  else
    echo "FAIL 14 $kind missing chr2 call" >&2
    failed=1
  fi
  cmp full.gz "$v"
  cmp "part.gz.$kind" "$v.$kind"
done
exit "$failed"
