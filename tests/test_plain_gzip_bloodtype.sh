#!/usr/bin/env bash
# Step 41 with a VCF in plain gzip (not bgzip) and an older index beside it.
# The step never reads that index: on every route it reads a private bgzip
# copy through an index built from the copy. The results of an earlier run
# are gone before the input checks and any preparation that can fail, so a
# failed run never leaves an old table for the report to pick up.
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
if [[ ${args[0]} == samtools ]]; then exit 0; fi
if [[ ${args[1]:-} == bloodtype ]]; then args+=(--cn-loci "$ROOT/bin/cn_loci.tsv"); fi
exec "${args[@]}"
ENGINE
chmod +x "$CONTAINER_ENGINE"
awk 'BEGIN{print ">chr1";for(j=1;j<=10;j++)print "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"}' > "$REF_FASTA"
printf 'chr1\t600\t6\t60\t61\n' > "$REF_FASTA.fai"
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=600>' '##contig=<ID=chr9,length=138394717>' '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' > calls
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\nchr9\t133257521\t.\tT\tTC\t60\tPASS\t.\tGT\t0/1\n' >> calls
# The older index belongs to a bgzip copy made before the file was rewritten.
bcftools view --no-version -Oz -o bgzf.gz calls
bcftools index -t bgzf.gz
bcftools index -c bgzf.gz
v=$GENOME_DIR/X/vcf/X.vcf.gz
out=$GENOME_DIR/X/bloodtype
table=$out/X_bloodtype.tsv
gzip -c calls > plain.gz
failures=0
fail() {
  echo "FAIL $*" >&2
  failures=$((failures + 1))
}
old_table() {
  mkdir -p "$out"
  echo stale > "$table"
}
# run LABEL [VCF]: step 41 must finish, reading a private copy through its
# own index, and replace the earlier table.
run() {
  local label=$1
  shift
  old_table
  if ! bash "$ROOT/scripts/41-bloodtype.sh" X "$@" > step.log 2>&1; then
    cat step.log >&2
    fail "41 $label: the step stopped"
    if [ "$(cat "$table" 2> /dev/null)" = stale ]; then fail "41 $label: the earlier table is still there"; fi
    return
  fi
  local ok=1
  if ! grep -q 'read through its index' step.log; then fail "41 $label: the VCF was not read through a private index"; ok=0; fi
  if [ "$(cat "$table" 2> /dev/null)" = stale ]; then fail "41 $label: the earlier table is still there"; ok=0; fi
  if [ "$(awk -F '\t' '$2 == "ABO_261" {print $9, $10}' "$out/X_bloodtype_evidence.tsv")" != "called 1" ]; then
    fail "41 $label: the ABO_261 call was not read"
    ok=0
  fi
  if [ "$ok" -eq 1 ]; then echo "PASS 41 $label"; fi
}
for kind in tbi csi; do
  cp plain.gz "$v"
  cp "bgzf.gz.$kind" "$v.$kind"
  touch -r "$v" "$v.$kind"
  run "default, $kind"
  run "explicit, $kind" "$v"
  # A gVCF beside the VCF, with no pair record: the companion route reads
  # the VCF alone.
  touch "$GENOME_DIR/X/vcf/X.g.vcf.gz"
  run "unpaired companion, $kind"
  rm "$GENOME_DIR/X/vcf/X.g.vcf.gz"
  cmp plain.gz "$v"
  cmp "bgzf.gz.$kind" "$v.$kind"
  rm "$v.$kind"
done

# A file that ends like bgzip but holds no VCF stops the step, naming the
# file. The earlier table must be gone by then.
{ head -c 64 /dev/zero | tr '\0' x; tail -c 28 bgzf.gz; } > "$v"
cp bgzf.gz.tbi "$v.tbi"
old_table
if bash "$ROOT/scripts/41-bloodtype.sh" X > step.log 2>&1; then
  fail "41 unreadable input: the step finished"
elif ! grep -q "^ERROR: could not read $v to build a private indexed copy" step.log; then
  cat step.log >&2
  fail "41 unreadable input: the step stopped without naming the unreadable VCF"
elif [ -e "$table" ]; then
  fail "41 unreadable input: the earlier table survived the failed preparation"
else
  echo "PASS 41 unreadable input: the step stopped, named the VCF and left no earlier table"
fi

# A missing VCF or reference index stops the step before anything is read.
# The earlier table must be gone by then too.
for missing in "$v" "$REF_FASTA.fai"; do
  mv "$missing" "$missing.away"
  old_table
  if bash "$ROOT/scripts/41-bloodtype.sh" X > step.log 2>&1; then
    fail "41 missing ${missing##*/}: the step finished"
  elif ! grep -qF "ERROR: File not found: ${missing}" step.log; then
    cat step.log >&2
    fail "41 missing ${missing##*/}: the step stopped for another reason"
  elif [ -e "$table" ]; then
    fail "41 missing ${missing##*/}: the earlier table survived"
  else
    echo "PASS 41 missing ${missing##*/}: the step stopped with no earlier table left"
  fi
  mv "$missing.away" "$missing"
done
[ "$failures" -eq 0 ]
