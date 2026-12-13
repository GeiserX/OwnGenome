#!/usr/bin/env bash
# A VCF with records on chr1 and chr2 arrives beside a valid-looking index
# that lists only chr1, older than the VCF or with the same timestamp. Every
# standalone route that reads the VCF must still see chr2: step 06 (ClinVar
# targets come from the index), step 14 (one file per chromosome) and the
# genotype lookup (og reads the private copy the wrapper hands it), and og
# lookup run on the poisoned VCF itself. input-validation.sh lists contigs
# from the index of the file it is given, so every route must hand it the
# private copy, never the supplied file. The VCF
# arrives as bgzip, plain gzip and plain gzip with a bgzip end-of-file block
# appended, which every route must read in full, and as bgzip without its
# end-of-file block, which every route must refuse with a clear message.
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
export CONTAINER_ENGINE="$t/engine" TMPDIR="$t/data/tmp" VALIDATION_LOG="$t/validation.log"
mkdir -p "$GENOME_DIR/X/vcf" "$GENOME_DIR/clinvar" "$TMPDIR"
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
case " ${args[*]} " in
  *"/scripts/lib/input-validation.sh "*) printf '%s\n' "${args[*]}" >> "$VALIDATION_LOG" ;;
esac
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
# The poisoned index belongs to a bgzip copy that held only the chr1 record.
{ cat header.vcf; echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n'
} > calls
bcftools view --no-version -Oz -o partial.gz calls
bcftools index -t partial.gz
printf 'chr2\t200\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' >> calls
bcftools view --no-version -Oz -o bgzf.gz calls
gzip -c calls > plain.gz
head -c "$(($(wc -c < bgzf.gz) - 28))" bgzf.gz > noeof.gz
{ cat plain.gz; tail -c 28 bgzf.gz; } > fakeeof.gz
# Control: a reader that trusts the poisoned index sees no chr2.
cp bgzf.gz probe.gz
cp partial.gz.tbi probe.gz.tbi
touch -r probe.gz probe.gz.tbi
[ "$(bcftools index -s probe.gz | cut -f1)" = chr1 ]

failed=0
pass() { echo "PASS $*"; }
fail() { echo "FAIL $*" >&2; failed=1; }
v="$GENOME_DIR/X/vcf/X.vcf.gz"
for form in bgzf plain noeof fakeeof; do
  for age in older equal; do
    label="$form, index $age"
    cp "$form.gz" "$v"
    cp partial.gz.tbi "$v.tbi"
    if [ "$age" = older ]; then touch -t 202001010000 "$v.tbi"; else touch -r "$v" "$v.tbi"; fi

    if [ "$form" = noeof ]; then
      # bcftools refuses bgzip without its end-of-file block, which is how a
      # cut-short file looks. Each route stops and names the file instead
      # of reading part of it through the old index.
      rm -rf "$GENOME_DIR/X/clinvar" "$GENOME_DIR/X/imputation"
      for route in 06-clinvar-screen 14-imputation-prep owngenome-lookup; do
        if [ "$route" = owngenome-lookup ]; then set -- X chr2:200; else set -- X; fi
        if bash "$ROOT/scripts/$route.sh" "$@" > route.log 2>&1; then
          fail "$route $label: finished"
        elif ! grep -q "^ERROR: could not read $v to build a private indexed copy" route.log; then
          cat route.log >&2
          fail "$route $label: stopped without the expected message"
        else
          pass "$route $label: stopped with a clear message"
        fi
      done
      if [ -e "$GENOME_DIR/X/clinvar/X_clinvar_hits.vcf" ]; then fail "06 $label: left a hits file"; fi
      continue
    fi

    : > "$VALIDATION_LOG"
    out="$GENOME_DIR/X/clinvar"
    rm -rf "$out"
    if ! bash "$ROOT/scripts/06-clinvar-screen.sh" X > 06.log 2>&1; then
      cat 06.log >&2
      fail "06 $label: the step stopped"
    elif [ "$(grep -v '^#' "$out/X_clinvar_hits.vcf" | cut -f1,2)" != $'chr2\t200' ]; then
      # The step deletes its target list; the chr2 hit is the proof chr2 was a target.
      fail "06 $label: the chr2 hit is missing"
    else
      pass "06 $label: the chr2 hit is found"
    fi

    out="$GENOME_DIR/X/imputation"
    rm -rf "$out"
    if ! bash "$ROOT/scripts/14-imputation-prep.sh" X > 14.log 2>&1; then
      cat 14.log >&2
      fail "14 $label: the step stopped"
    elif [ "$(gzip -dc "$out/mis_ready/X_chr2.vcf.gz" 2>/dev/null | grep -v '^#' | cut -f1,2)" != $'chr2\t200' ]; then
      fail "14 $label: no chr2 file with the chr2 record"
    else
      pass "14 $label: the chr2 file holds the chr2 record"
    fi

    if ! bash "$ROOT/scripts/owngenome-lookup.sh" X chr2:200 > lookup.log 2>&1; then
      cat lookup.log >&2
      fail "lookup $label: the lookup failed"
    elif ! grep -q 'A/G' lookup.log; then
      cat lookup.log >&2
      fail "lookup $label: chr2:200 does not read A/G"
    else
      pass "lookup $label: chr2:200 reads A/G"
    fi

    # Every input check of the three routes read the private copy.
    if [ "$(grep -c ' normalize ' "$VALIDATION_LOG")" -ne 3 ]; then
      fail "input check $label: expected 3 normalize calls: $(cat "$VALIDATION_LOG")"
    elif grep ' normalize ' "$VALIDATION_LOG" | grep -v ' normalize [^ ]*/[.]input-check[.][^ ]*/raw/vcf/X[.]vcf[.]gz ' >&2; then
      fail "input check $label: a normalize call read a file other than the private copy"
    else
      pass "input check $label: every normalize call read the private copy"
    fi

    # og lookup on the poisoned VCF itself, beside its old index.
    if ! "$OG" lookup query --gvcf "$v" --table "$ROOT/assets/traits.tsv" -- chr2:200 > og.log 2>&1; then
      cat og.log >&2
      fail "og on the file $label: the lookup failed"
    elif ! grep -q 'A/G' og.log; then
      cat og.log >&2
      fail "og on the file $label: chr2:200 does not read A/G"
    else
      pass "og on the file $label: chr2:200 reads A/G"
    fi
    cmp "$form.gz" "$v"
    cmp partial.gz.tbi "$v.tbi"
  done
done
exit "$failed"
