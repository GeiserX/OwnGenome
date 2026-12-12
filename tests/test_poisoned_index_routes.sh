#!/usr/bin/env bash
# A VCF with records on chr1 and chr2 arrives beside a valid-looking index
# that lists only chr1, older than the VCF or with the same timestamp. Every
# standalone route that reads the VCF must still see chr2: step 06 (ClinVar
# targets come from the index), step 14 (one file per chromosome), the
# genotype lookup (og reads the private copy the wrapper hands it), og
# lookup run on the poisoned VCF itself, the region reads of steps 12 and
# 32, and step 41 by each of its routes, which needs chr9 for its ABO marker
# instead of chr2. input-validation.sh lists contigs from the index of the
# file it is given, so every route must hand it the private copy, never the
# supplied file. The VCF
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
if [[ ${args[0]} == samtools ]]; then exit 0; fi
if [[ ${args[1]:-} == bloodtype ]]; then args+=(--cn-loci "$ROOT/bin/cn_loci.tsv"); fi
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

# Steps 12 and 32 read regions of the VCF they are given through
# prepare_region_vcf; step 12 takes chrM with bcftools view -r, step 32 hands
# the copy to PyPGx. Their tools are not in this test, so read the region
# from the prepared copy the way step 12 does.
# A child shell, so the libraries cannot change this test's variables.
region_read() {
  # shellcheck disable=SC2016  # The child shell expands its own variables.
  bash -c '
    . "$ROOT/scripts/lib/common.sh"
    . "$ROOT/scripts/lib/companion-input.sh"
    trap cleanup_input_validation EXIT
    prepare_region_vcf "$1" "$GENOME_DIR/X/tmp" || exit
    [ "$CHECKED_VCF" != "$1" ] || { echo "read the supplied file" >&2; exit 1; }
    bcftools view --no-version -H -r chr2 "$CHECKED_VCF" | cut -f1,2
  ' region_read "$1"
}
for form in bgzf plain noeof fakeeof; do
  for age in older equal; do
    label="$form, index $age"
    cp "$form.gz" "$v"
    cp partial.gz.tbi "$v.tbi"
    if [ "$age" = older ]; then touch -t 202001010000 "$v.tbi"; else touch -r "$v" "$v.tbi"; fi
    mkdir -p "$GENOME_DIR/X/tmp"
    if ! got=$(region_read "$v" 2> region.err); then
      if [ "$form" = noeof ] && grep -q "^ERROR: could not read $v to build a private indexed copy" region.err; then
        pass "12/32 $label: stopped with a clear message"
      else
        fail "12/32 $label: preparation stopped: $(cat region.err)"
      fi
    elif [ "$form" = noeof ]; then
      fail "12/32 $label: read a bgzip file without its end-of-file block"
    elif [ "$got" != $'chr2\t200' ]; then
      fail "12/32 $label: the chr2 region read gave '${got}'"
    else
      pass "12/32 $label: the chr2 region read finds the chr2 record"
    fi
  done
done

# Step 41: the same poisoned index beside a VCF whose second chromosome is
# chr9, where its ABO marker lies, on its default, explicit-file and
# unpaired-companion routes. An earlier table must never survive.
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=600>' '##contig=<ID=chr9,length=138394717>' \
  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' > calls41
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n' >> calls41
bcftools view --no-version -Oz -o partial41.gz calls41
bcftools index -t partial41.gz
printf 'chr9\t133257521\t.\tT\tTC\t60\tPASS\t.\tGT\t0/1\n' >> calls41
bcftools view --no-version -Oz -o bgzf41.gz calls41
gzip -c calls41 > plain41.gz
head -c "$(($(wc -c < bgzf41.gz) - 28))" bgzf41.gz > noeof41.gz
{ cat plain41.gz; tail -c 28 bgzf41.gz; } > fakeeof41.gz
out="$GENOME_DIR/X/bloodtype"
table="$out/X_bloodtype.tsv"
for form in bgzf plain noeof fakeeof; do
  for age in older equal; do
    for route in default explicit companion; do
      label="$form, index $age, $route route"
      cp "$form"41.gz "$v"
      cp partial41.gz.tbi "$v.tbi"
      if [ "$age" = older ]; then touch -t 202001010000 "$v.tbi"; else touch -r "$v" "$v.tbi"; fi
      set -- X
      [ "$route" != explicit ] || set -- X "$v"
      # A gVCF with no pair record: the companion route reads the VCF alone.
      [ "$route" != companion ] || touch "$GENOME_DIR/X/vcf/X.g.vcf.gz"
      mkdir -p "$out"
      echo stale > "$table"
      if ! bash "$ROOT/scripts/41-bloodtype.sh" "$@" > 41.log 2>&1; then
        if [ "$form" = noeof ] && grep -q "^ERROR: could not read $v to build a private indexed copy" 41.log && [ ! -e "$table" ]; then
          pass "41 $label: stopped with a clear message and no earlier table"
        else
          cat 41.log >&2
          fail "41 $label: the step stopped"
        fi
      elif [ "$form" = noeof ]; then
        fail "41 $label: read a bgzip file without its end-of-file block"
      elif [ "$(cat "$table")" = stale ]; then
        fail "41 $label: the earlier table is still there"
      elif ! grep -q 'read through its index' 41.log; then
        fail "41 $label: the VCF was not read through a private index"
      elif [ "$(awk -F '\t' '$2 == "ABO_261" {print $9, $10}' "$out/X_bloodtype_evidence.tsv")" != "called 1" ]; then
        fail "41 $label: the chr9 ABO_261 call was not read"
      else
        pass "41 $label: the chr9 ABO_261 call was read"
      fi
      rm -f "$GENOME_DIR/X/vcf/X.g.vcf.gz"
      cmp "$form"41.gz "$v"
      cmp partial41.gz.tbi "$v.tbi"
    done
  done
done
exit "$failed"
