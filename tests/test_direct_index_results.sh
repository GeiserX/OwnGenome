#!/usr/bin/env bash
# The same indexed input reaches the PyPGx loader, blood group analysis and
# mitochondrial fallback. Only chr1 existed when the supplied index was made.
# Exercise the real readers on the paths chosen by the standalone scripts.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
export call_pair=no
export ROOT OG="${OG:-$ROOT/bin/og}"
# shellcheck source=../versions.env
. "$ROOT/versions.env"
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
cd "$t"
t=$PWD
export GENOME_DIR="$t/data" REF_FASTA="$t/data/ref.fa" COMPANION_GVCF=none
export CONTAINER_ENGINE="$t/engine"
mkdir -p "$GENOME_DIR/X/vcf"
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
# Use the actual CLI and summary for the phased pair below. Skip only
# unrelated BAM checks. The first fixture tests import in isolation.
if [[ "$call_pair" == yes ]]; then
  if [[ ${args[0]} == "$OG" && ${args[2]:-} == pypgx-summary ]]; then
    if [[ -n ${PYPGX_TEST_BIN:-} ]]; then
      export PATH="${PYPGX_TEST_BIN}:$PATH"
      exec "${args[@]}"
    fi
    pypgx_data="${GENOME_DIR%/*}/pypgx-data"
    if [[ ! -s "$pypgx_data/allele-table.csv" || ! -s "$pypgx_data/gene-table.csv" ]]; then
      mkdir -p "$pypgx_data"
      docker run --rm --network none -u "$(id -u):$(id -g)" \
        -v "$pypgx_data:/out" --entrypoint bash "$PYPGX_IMAGE" -euo pipefail -c \
        'set -- /usr/local/lib/*/site-packages/pypgx/api/data; cp "$1/allele-table.csv" "$1/gene-table.csv" /out/'
    fi
    exec "${args[@]}" --pypgx-data "$pypgx_data"
  fi
  if [[ ${args[0]} == bash && ${args[1]} == -c ]]; then
    if [[ -n ${PYPGX_TEST_BIN:-} ]]; then
      export PATH="${PYPGX_TEST_BIN}:$PATH"
      args[2]=${args[2]//\/pypgx-writer.sh/$ROOT\/scripts\/lib\/pypgx-writer.sh}
      exec "${args[@]}"
    fi
    exec docker run --rm --network none -u "$(id -u):$(id -g)" \
      -e MPLBACKEND=Agg -e MPLCONFIGDIR=/tmp/mpl -w "$GENOME_DIR" \
      -v "$GENOME_DIR:$GENOME_DIR" -v "$ROOT/scripts/lib/pypgx-writer.sh:/pypgx-writer.sh:ro" \
      --entrypoint bash "$PYPGX_IMAGE" "${args[@]:1}"
  fi
fi
if [[ ${args[0]} == samtools || ${args[0]} == mosdepth ]]; then exit 0; fi
if [[ ${args[0]} == "$OG" && ${args[1]} != bloodtype ]]; then
  if [[ ${args[2]} == pypgx-summary ]]; then echo Gene > "${args[-1]}"; fi
  exit 0
fi
if [[ ${args[0]} == bash && ${args[1]} == -c ]]; then
  args[2]=${args[2]/. \/pypgx-writer.sh/:}
fi
if [[ ${args[1]:-} == bloodtype ]]; then args+=(--cn-loci "$ROOT/bin/cn_loci.tsv"); fi
if [[ ${args[0]} == haplogrep3 ]]; then exit 0; fi
exec "${args[@]}"
ENGINE
chmod +x "$CONTAINER_ENGINE"
export PGX_GENES="$t/genes" MPLCONFIGDIR="$t/mpl" PATH="$t/standin:$PATH" PYPGX_IMAGE
bundle="$GENOME_DIR/reference/pypgx-bundle"
mkdir -p standin "$GENOME_DIR/X/aligned" "$bundle"
git -C "$bundle" init -q
git -C "$bundle" -c core.hooksPath=/dev/null -c user.name=test -c user.email=test@example.invalid commit -q --allow-empty -m bundle
git -C "$bundle" tag "$PYPGX_BUNDLE_VERSION"
grep '^CYP2C19[[:space:]]' "$ROOT/assets/pgx_genes.tsv" > "$PGX_GENES"
# First exercise the import of an unphased record without a panel.
cat >standin/pypgx <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
[[ $1 == run-ngs-pipeline && $2 == CYP2C19 && $4 == --variants ]]
mkdir -p "$3"
archive="$3/imported.zip"
args=(import-variants "$2" "$5" "$archive" --assembly GRCh38)
if [ -n "${PYPGX_TEST_BIN:-}" ]; then
  "$PYPGX_TEST_BIN/pypgx" "${args[@]}"
else
  docker run --rm --network none -u "$(id -u):$(id -g)" -e MPLCONFIGDIR=/tmp/mpl \
    -v "$GENOME_DIR:$GENOME_DIR:ro" -v "$3:$3" --entrypoint pypgx "$PYPGX_IMAGE" "${args[@]}"
fi
unzip -p "$archive" '*/data.vcf' | awk -F'\t' '!/^#/ {print $2, $4, $5}' > "$GENOME_DIR/loaded"
STUB
chmod +x standin/pypgx
awk 'BEGIN{print ">chr1";for(j=1;j<=10;j++)print "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"}' > "$REF_FASTA"
printf 'chr1\t600\t6\t60\t61\n' > "$REF_FASTA.fai"
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=600>' '##contig=<ID=chr9,length=138394717>' '##contig=<ID=chr10,length=133797422>' '##contig=<ID=chrM,length=16569>' '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depth">' '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">' '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' > calls
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' >>calls
bcftools view --no-version -Oz -o part.gz calls
printf 'chr9\t133257521\t.\tT\tTC\t60\tPASS\t.\tGT\t0/1\nchr10\t94781859\t.\tG\tA\t60\tPASS\t.\tGT:AD:DP\t0/1:12,13:25\nchrM\t200\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' >>calls
v=$GENOME_DIR/X/vcf/X.vcf.gz
head -c "$(($(wc -c <part.gz)-28))" part.gz >"$v"
bcftools view --no-version -H -Oz -t chr9,chr10,chrM calls >>"$v"
cp "$v" original.gz
failures=0
check_result() {
  if [ "$2" = "$3" ]; then
    echo "PASS $kind $1"
  else
    echo "FAIL $kind $1" >&2
    failures=$((failures + 1))
  fi
}
step() {
  bash "$ROOT/scripts/$1" X "${@:2}" >step.log 2>&1 || { cat step.log >&2; exit 1; }
}
blood() {
  local label=$1
  shift
  step 41-bloodtype.sh "$@"
  check_result "$label" "$(awk -F'\t' '$2 == "ABO_261" {print $9, $10}' "$GENOME_DIR/X/bloodtype/X_bloodtype_evidence.tsv")" "called 1"
}
for kind in tbi csi; do
  bcftools index "--$kind" part.gz
  cp "part.gz.$kind" "$v.$kind"
  touch -r "$v" "$v.$kind"
  [ -z "$(bcftools view -H -r chr9,chr10,chrM "$v")" ]

  # Step 32 requires a TBI. A stale CSI can take priority over a good TBI.
  if [ "$kind" = csi ]; then bcftools index -t "$v"; fi
  rm -f "$GENOME_DIR/loaded"
  touch "$GENOME_DIR/X/aligned/X_sorted.bam" "$GENOME_DIR/X/aligned/X_sorted.bam.bai"
  step 32-pypgx.sh
  check_result "32 PyPGx import" "$(cat "$GENOME_DIR/loaded")" "94781859 G A"
  rm "$GENOME_DIR/X/aligned/X_sorted.bam" "$GENOME_DIR/X/aligned/X_sorted.bam.bai"
  if [ "$kind" = csi ]; then rm "$v.tbi"; fi

  blood "41 default"
  blood "41 explicit" "$v"
  step 12-mito-haplogroup.sh
  check_result "12 mitochondrial fallback" "$(bcftools query -f '%CHROM:%POS\n' "$GENOME_DIR/X/mito/X_chrM_for_haplogroup.vcf.gz")" chrM:200
  cmp original.gz "$v"
  cmp "$v.$kind" "part.gz.$kind"
  rm "$v.$kind"
  [ ! -e "$v.tbi" ] && [ ! -e "$v.csi" ] || exit 1
done
kind=stream
gzip -c calls >"$v"
blood "41 unindexed"

# A partial chr10 index leaves a callable allele on the first haplotype
# but can hide the second one. The input is already phased, so the real
# PyPGx caller needs no external panel. Verify its result and our summary.
export call_pair=yes
touch "$GENOME_DIR/X/aligned/X_sorted.bam" "$GENOME_DIR/X/aligned/X_sorted.bam.bai"
grep '^##' calls > pair
printf '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n' >>pair
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr10\t94762706\t.\tA\tG\t60\tPASS\t.\tGT:AD:DP:GQ\t1|0:12,13:25:60\n' >>pair
bcftools view --no-version -Oz -o first.gz pair
printf 'chr10\t94780653\t.\tG\tA\t60\tPASS\t.\tGT:AD:DP:GQ\t0|1:12,13:25:60\n' >>pair
head -c "$(($(wc -c <first.gz)-28))" first.gz >"$v"
bcftools view --no-version -H -Oz -t chr10:94780653 pair >>"$v"
cp "$v" pair.gz
out=$GENOME_DIR/X/pypgx
for kind in fresh tbi csi; do
  if [ "$kind" != tbi ]; then bcftools index -t "$v"; fi
  if [ "$kind" = fresh ]; then
    [ "$(bcftools view -H -r chr10 "$v" | cut -f2 | paste -sd, -)" = 94762706,94780653 ]
  else
    bcftools index "--$kind" first.gz
    cp "first.gz.$kind" "$v.$kind"
    touch -r "$v" "$v.$kind"
    [ "$(bcftools view -H -r chr10 "$v" | cut -f2)" = 94762706 ]
  fi
  rm -f "$out/CYP2C19/results.zip" "$out/X_pypgx_summary.tsv"
  step 32-pypgx.sh
  result=$(unzip -p "$out/CYP2C19/results.zip" '*/data.tsv' | awk -F'\t' '$1=="X" {print $2, $3}')
  summary=$(awk -F'\t' '$1=="CYP2C19" {print $2, $3, $6}' "$out/X_pypgx_summary.tsv")
  check_result "32 PyPGx call ($result)" "$result" "*3/*4 Poor Metabolizer"
  check_result "32 summary ($summary)" "$summary" "*3/*4 Poor Metabolizer called"
  cmp "$v" pair.gz
  if [ "$kind" != fresh ]; then cmp "$v.$kind" "first.gz.$kind"; fi
  rm -f "$v.tbi" "$v.csi"
done
[ "$failures" -eq 0 ]
