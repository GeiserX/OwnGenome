#!/usr/bin/env bash
# Steps 06 and 14 read an indexed VCF without a companion gVCF from a private
# copy in a random folder (.input-check.XXXXXX). No file a step leaves in its
# output folder may name that folder, and its VCFs must be the same from one
# run to the next, apart from the date bcftools adds to a command line. The
# VCFs of both steps must carry no bcftools command line at all.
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
cv="$GENOME_DIR/clinvar/clinvar_pathogenic_chr.vcf.gz"
{ cat header.vcf;for tag in GENEINFO CLNSIG CLNREVSTAT;do echo "##INFO=<ID=$tag,Number=.,Type=String,Description=\"fixture\">";done
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr2\t200\t222\tA\tG\t.\tPASS\tGENEINFO=TPO:2;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\n'
} | bcftools view --no-version -Oz -o "$cv"
bcftools index -t "$cv"
v="$GENOME_DIR/X/vcf/X.vcf.gz"
{ cat header.vcf; echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\nchr2\t200\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n'
} | bcftools view --no-version -Oz -o "$v"
# The supplied index makes the step read a private copy.
bcftools index -t "$v"
# command_lines FILE: the bcftools command lines in FILE's header.
command_lines() { gzip -cdf "$1" | grep -E '^##bcftools_[A-Za-z0-9_+-]*Command=' || true; }
# The fixtures record no command line, so any in an output came from a step.
for f in "$cv" "$v"; do
  if [ -n "$(command_lines "$f")" ]; then echo "FAIL fixture: ${f##*/} records a bcftools command line" >&2; exit 1; fi
done

# leaks FILE: the lines of FILE, decompressed when needed, that name a
# private staging folder.
leaks() {
  case "$1" in
    *.tbi|*.csi) return 0 ;;
    *.gz) gzip -dc "$1" ;;
    *) cat "$1" ;;
  esac | grep -F '.input-check.' || true
}
# undate [FILE]: drop only the date that bcftools adds to a command line.
undate() {
  sed -E 's/; Date=[A-Z][a-z]{2} [A-Z][a-z]{2} [ 0-9][0-9] [0-9]{2}:[0-9]{2}:[0-9]{2} [0-9]{4}$//' "$@"
}
# Controls: both helpers find what they look for, and nothing more.
printf '##bcftools_viewCommand=view /genome/X/clinvar/.input-check.Ab12Cd/raw/vcf/X.vcf.gz; Date=Sat Dec  5 09:07:03 2026\n' > planted.vcf
[ -n "$(leaks planted.vcf)" ]
[ -n "$(command_lines planted.vcf)" ]
[ "$(undate planted.vcf)" = '##bcftools_viewCommand=view /genome/X/clinvar/.input-check.Ab12Cd/raw/vcf/X.vcf.gz' ]

# clear_out DIR: remove a step's output folder before a run. On a Mac, a
# container's view of a shared folder is cached for a moment: a folder made
# again under the same name reads as empty there until the cache expires.
clear_out() {
  rm -rf "$1"
  if [ "$(uname -s)" = Darwin ] && [ -x "$t/bin/bcftools" ]; then sleep 3; fi
}

failed=0 leaked=0 commands=0
out="$GENOME_DIR/X/clinvar"
for run in 1 2; do
  clear_out "$out"
  bash "$ROOT/scripts/06-clinvar-screen.sh" X > "06-$run.log" 2>&1 || { cat "06-$run.log" >&2; exit 1; }
  if [ "$(grep -vc '^#' "$out/X_clinvar_hits.vcf" || true)" -ne 1 ]; then
    echo "FAIL 06 run $run: expected one hit" >&2
    failed=1
  fi
  vcfs=0
  for f in "$out"/* "$out"/.[!.]*; do
    [ -f "$f" ] || continue
    found=$(leaks "$f")
    if [ -n "$found" ]; then
      echo "FAIL 06 run $run: ${f##*/} names the private staging folder:" >&2
      printf '%s\n' "$found" >&2
      failed=1 leaked=1
    fi
    case "$f" in *.vcf|*.vcf.gz) ;; *) continue ;; esac
    vcfs=$((vcfs + 1))
    found=$(command_lines "$f")
    if [ -n "$found" ]; then
      echo "FAIL 06 run $run: ${f##*/} records a bcftools command line:" >&2
      printf '%s\n' "$found" >&2
      failed=1 commands=1
    fi
  done
  # At least the hits VCF and the filtered sample VCF.
  if [ "$vcfs" -lt 2 ]; then
    echo "FAIL 06 run $run: checked only $vcfs VCF files" >&2
    failed=1
  fi
  cp "$out/X_clinvar_hits.vcf" "hits-$run.vcf"
done
if cmp -s <(undate hits-1.vcf) <(undate hits-2.vcf); then
  echo "PASS 06 the hits VCF is the same in both runs, apart from command dates"
else
  echo "FAIL 06 the hits VCF differs between runs:" >&2
  diff <(undate hits-1.vcf) <(undate hits-2.vcf) >&2 || true
  failed=1
fi
if [ "$leaked" -eq 0 ]; then echo "PASS 06 no output names the private staging folder"; fi
if [ "$commands" -eq 0 ]; then echo "PASS 06 no output VCF records a bcftools command line"; fi

leaked=0 commands=0
out="$GENOME_DIR/X/imputation"
for run in 1 2; do
  clear_out "$out"
  bash "$ROOT/scripts/14-imputation-prep.sh" X > "14-$run.log" 2>&1 || { cat "14-$run.log" >&2; exit 1; }
  vcfs=0
  while IFS= read -r f; do
    case "$f" in *.vcf.gz) ;; *) continue ;; esac
    vcfs=$((vcfs + 1))
    found=$(leaks "$f")
    if [ -n "$found" ]; then
      echo "FAIL 14 run $run: ${f#"$out"/} names the private staging folder:" >&2
      printf '%s\n' "$found" >&2
      failed=1 leaked=1
    fi
    found=$(command_lines "$f")
    if [ -n "$found" ]; then
      echo "FAIL 14 run $run: ${f#"$out"/} records a bcftools command line:" >&2
      printf '%s\n' "$found" >&2
      failed=1 commands=1
    fi
  done < <(find "$out" -type f | LC_ALL=C sort)
  # One VCF per chromosome with a record: chr1 and chr2.
  if [ "$vcfs" -ne 2 ]; then
    echo "FAIL 14 run $run: expected 2 VCFs in mis_ready, found $vcfs" >&2
    failed=1
  fi
  for c in chr1 chr2; do
    gzip -dc "$out/mis_ready/X_$c.vcf.gz" > "mis-$run-$c.vcf" || failed=1
  done
done
for c in chr1 chr2; do
  if cmp -s <(undate "mis-1-$c.vcf") <(undate "mis-2-$c.vcf"); then
    echo "PASS 14 X_$c.vcf.gz is the same in both runs, apart from command dates"
  else
    echo "FAIL 14 X_$c.vcf.gz differs between runs:" >&2
    diff <(undate "mis-1-$c.vcf") <(undate "mis-2-$c.vcf") >&2 || true
    failed=1
  fi
done
if [ "$leaked" -eq 0 ]; then echo "PASS 14 no output names the private staging folder"; fi
if [ "$commands" -eq 0 ]; then echo "PASS 14 no mis_ready VCF records a bcftools command line"; fi
exit "$failed"
