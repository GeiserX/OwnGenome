#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# Every route that reads a supplied VCF, against a supplied index that og did
# not build: a TBI or a CSI that lists only chr1 for a file that also holds
# chr2, older than the VCF, with the same timestamp or newer. The routes are
# steps 06, 07, 14, 25, 26b, 38 and 41, the genotype lookup (the wrapper and
# og lookup on the file itself) and the APOL1 G2 call of og summary collect.
#
# The fake container engine checks every call a step makes, whatever the
# image: no call gets the supplied VCF or its index (the steps read a private
# copy), and every VCF a call gets that has an index beside it has an index
# that lists every chromosome of the file. bcftools and og calls run; calls to
# other images (PharmCAT, plink, GLnexus and so on) only pass the checks.
# Each step must reach a read of its private copy, or stop with its own
# message where it needs what the fixture lacks (07 needs a .tbi, 38 a
# verified pair). og on the file itself must read chr2 and the G2 call.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
export ROOT OG="${OG:-$ROOT/bin/og}"
if [ ! -x "$OG" ]; then
  [ "${OG_REQUIRED:-0}" = 1 ] && { echo "FAIL: OG_REQUIRED=1 but $OG is not built" >&2; exit 1; }
  echo "skip: $OG is not built"
  exit 0
fi
# shellcheck source=../versions.env
. "$ROOT/versions.env"
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
cd "$t"
t=$PWD
export GENOME_DIR="$t/gd" REF_FASTA="$t/gd/ref.fa" COMPANION_GVCF=none
export CONTAINER_ENGINE="$t/engine" TMPDIR="$t/gd/tmp" ENGINE_LOG="$t/engine.log"
export BCFTOOLS_IMAGE OG_IMAGE GLNEXUS_PRESET=DeepVariantWGS
# Step 26b runs only with its panel; the fake engine never reads the model.
panel="$GENOME_DIR/reference/ancestry_fine/${ANCESTRY_FINE_PANEL:?}"
mkdir -p "$GENOME_DIR/X/vcf" "$GENOME_DIR/clinvar" "$TMPDIR" "$panel/model" "$panel/panel"
printf 'done\n' > "$panel/model/DONE"
# Step 38 needs somalier's sites before it reads a member.
mkdir -p "$GENOME_DIR/reference/somalier"
: > "$GENOME_DIR/reference/somalier/sites.hg38.vcf.gz"
printf 'chr1\t100\nchr2\t200\n' > "$panel/panel/positions.tsv"
if ! command -v bcftools >/dev/null; then
  # shellcheck source=pinned-bcftools.sh
  . "$ROOT/tests/pinned-bcftools.sh"
  image_bcftools "$t"
  export PATH="$t/pinned-bin:$PATH"
fi

# The engine. SUPPLIED names the files no call may get.
cat > "$CONTAINER_ENGINE" <<'ENGINE'
#!/usr/bin/env bash
set -uo pipefail
maps=() wd=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    run|--rm|-i) shift ;;
    -w) wd=$2; shift 2 ;;
    -v) maps+=("$2"); shift 2 ;;
    --network|--hostname|--user|-e|--cpus|--memory|--platform|--entrypoint) shift 2 ;;
    *) break ;;
  esac
done
# Step 38 sizes GLnexus from the engine's memory.
if [ "$1" = info ]; then echo 68719476736; exit 0; fi
image=$1
shift
# Container paths to host paths, longest container path first, through
# placeholders so a host path is never translated twice.
pairs=$(for m in "${maps[@]}"; do
  IFS=: read -r h c _ <<< "$m"
  printf '%s\t%s\t%s\n' "${#c}" "$c" "$h"
done | sort -rn)
translate() {
  local x=$1 n=0 c h
  local -a hosts=()
  x=${x//\/pgp-bin\/og/$OG}
  while IFS=$'\t' read -r _ c h; do
    [ -n "$c" ] || continue
    x=${x//"$c"/$'\001'"$n"$'\002'}
    hosts+=("$h")
    n=$((n + 1))
  done <<< "$pairs"
  for ((n = 0; n < ${#hosts[@]}; n++)); do x=${x//$'\001'"$n"$'\002'/${hosts[$n]}}; done
  printf '%s' "$x"
}
args=() seen=() name=no
for x in "$@"; do
  x=$(translate "$x")
  args+=("$x")
  # og lookup's --gvcf-name is the path its messages show, never opened.
  [ "$name" = yes ] || seen+=("$x")
  name=no
  [ "$x" != --gvcf-name ] || name=yes
done
[ -z "$wd" ] || wd=$(translate "$wd")
printf 'CALL %s %s\n' "${image%%@*}" "${args[*]}" >> "$ENGINE_LOG"
checked=" " reach=()
for a in "${seen[@]}"; do
  for tok in $(printf '%s\n' "$a" | tr "\"'=:,;()|<>" ' '); do
    case "$tok" in /*) ;; *) continue ;; esac
    case "$checked" in *" $tok "*) continue ;; esac
    checked+="$tok "
    for s in $SUPPLIED; do
      case "$tok" in "$s"|"$s".tbi|"$s".csi) echo "VIOLATION the supplied file reached a container: $tok" >> "$ENGINE_LOG" ;; esac
    done
    [ -f "$tok" ] || continue
    # A private copy is read once it is complete: a file with the index
    # built from its own bytes beside it. The call that writes it does not
    # count, and neither does a call that fails.
    case "$tok" in */.input-check.*)
      if [ -f "$tok.tbi" ] || [ -f "$tok.csi" ]; then reach+=("$tok"); fi ;;
    esac
    for kind in tbi csi; do
      [ -f "$tok.$kind" ] || continue
      want=$(bcftools query -f '%CHROM\n' "$tok" 2>/dev/null | LC_ALL=C sort -u | tr '\n' ' ')
      have=$(bcftools index -s "$tok" 2>/dev/null | cut -f1 | LC_ALL=C sort -u | tr '\n' ' ')
      if [ "$want" != "$have" ]; then
        echo "VIOLATION $tok.$kind lists [$have] for a file that holds [$want]" >> "$ENGINE_LOG"
      fi
    done
  done
done
reached() {
  local r
  for r in ${reach[@]+"${reach[@]}"}; do echo "REACH $r" >> "$ENGINE_LOG"; done
}
case "${image%%@*}" in
  "${BCFTOOLS_IMAGE%%@*}"|"${OG_IMAGE%%@*}") ;;
  *) reached; exit 0 ;;
esac
[ -z "$wd" ] || cd "$wd"
"${args[@]}"
status=$?
[ "$status" -ne 0 ] || reached
exit "$status"
ENGINE
chmod +x "$CONTAINER_ENGINE"

awk 'BEGIN{for(i=1;i<=2;i++){print ">chr"i;for(j=1;j<=10;j++)print "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"}}' > "$REF_FASTA"
printf 'chr1\t600\t6\t60\t61\nchr2\t600\t622\t60\t61\n' > "$REF_FASTA.fai"
head='##fileformat=VCFv4.2
##contig=<ID=chr1,length=600>
##contig=<ID=chr2,length=600>
##contig=<ID=chr22,length=50818468>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	X'
cv="$GENOME_DIR/clinvar/clinvar_pathogenic_chr.vcf.gz"
{ printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=600>' '##contig=<ID=chr2,length=600>'
for tag in GENEINFO CLNSIG CLNREVSTAT;do echo "##INFO=<ID=$tag,Number=.,Type=String,Description=\"fixture\">";done
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr2\t200\t222\tA\tG\t.\tPASS\tGENEINFO=TPO:2;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\n'
} | bcftools view --no-version -Oz -o "$cv"
bcftools index -t "$cv"
chr1=$'chr1\t100\t.\tA\tG\t60\tPASS\t.\tGT:GQ\t0/1:40'
chr2=$'chr2\t200\t.\tA\tG\t60\tPASS\t.\tGT:GQ\t0/1:40'
g2=$'chr22\t36265995\t.\tAATAATT\tA\t60\tPASS\t.\tGT:GQ\t0/1:40'
# The poisoned indexes belong to a copy that held only the chr1 record.
printf '%s\n%s\n' "$head" "$chr1" | bcftools view --no-version -Oz -o partial.gz
bcftools index -t partial.gz
bcftools index -c partial.gz
printf '%s\n%s\n%s\n' "$head" "$chr1" "$chr2" | bcftools view --no-version -Oz -o calls.gz
printf '%s\n%s\n%s\n' "$head" "$chr1" "$g2" | bcftools view --no-version -Oz -o g2.gz
# Control: a reader that trusts the poisoned index sees no chr2.
cp calls.gz probe.gz
cp partial.gz.tbi probe.gz.tbi
[ "$(bcftools index -s probe.gz | cut -f1)" = chr1 ]

failed=0
pass() { echo "PASS $*"; }
fail() { echo "FAIL $*" >&2; failed=1; }
v="$GENOME_DIR/X/vcf/X.vcf.gz"
export SUPPLIED="$v $GENOME_DIR/X/vcf/X.g.vcf.gz"
# poison FILE SOURCE KIND AGE: FILE gets the bytes of SOURCE and the
# chr1-only KIND index beside it, older than FILE, as old or newer.
poison() {
  rm -f "$1" "$1.tbi" "$1.csi"
  cp "$2" "$1"
  cp "partial.gz.$3" "$1.$3"
  case "$4" in
    older) touch -t 202001010000 "$1.$3" ;;
    equal) touch -r "$1" "$1.$3" ;;
    newer) touch -t 203001010000 "$1.$3" ;;
  esac
}
# expect ROUTE LABEL LOG STATUS REFUSAL: judge one route from the engine log.
# REFUSAL is the message the route may stop with instead of reading.
expect() {
  local route=$1 label=$2 log=$3 status=$4 refusal=${5:-}
  if grep '^VIOLATION' "$ENGINE_LOG" >&2; then
    grep '^CALL' "$ENGINE_LOG" >&2
    fail "$route $label: a call got the supplied file or an index og did not build for its file"
  elif grep -q '^REACH ' "$ENGINE_LOG"; then
    pass "$route $label: read only its private copy, indexed from its own bytes (exit $status)"
  elif [ -n "$refusal" ] && grep -qF "$refusal" "$log"; then
    pass "$route $label: stopped before reading, with its own message"
  else
    cat "$log" "$ENGINE_LOG" >&2
    fail "$route $label: never read its private copy"
  fi
}

for kind in tbi csi; do
  for age in older equal newer; do
    label="$kind $age"
    for route in 06-clinvar-screen 07-pharmacogenomics 14-imputation-prep 25-prs 26b-ancestry-fine 41-bloodtype owngenome-lookup; do
      poison "$v" calls.gz "$kind" "$age"
      : > "$ENGINE_LOG"
      refusal=""
      # Steps 06, 07 and 26b need a .tbi beside the VCF and say so.
      case "$route:$kind" in 06-*:csi|07-*:csi|26b-*:csi) refusal="ERROR: File not found: ${v}.tbi" ;; esac
      if [ "$route" = owngenome-lookup ]; then set -- X chr2:200; else set -- X; fi
      status=0
      # Step 25 has read its copy before it asks for score files. No address answers here, so the test needs no network.
      PGS_BASE_URL=http://127.0.0.1:9 FETCH_TRIES=1 bash "$ROOT/scripts/$route.sh" "$@" > route.log 2>&1 < /dev/null || status=$?
      expect "${route%%-*}" "$label" route.log "$status" "$refusal"
      if [ "$route" = owngenome-lookup ] && ! grep -q 'A/G' route.log; then
        cat route.log >&2
        fail "lookup $label: chr2:200 does not read A/G"
      fi
      cmp calls.gz "$v"
    done

    # Step 38 reads a family only through verified pairs: two members with
    # a gVCF and a poisoned index each, and no pair record.
    for s in X Y; do
      mkdir -p "$GENOME_DIR/$s/vcf"
      poison "$GENOME_DIR/$s/vcf/$s.vcf.gz" calls.gz "$kind" "$age"
      poison "$GENOME_DIR/$s/vcf/$s.g.vcf.gz" calls.gz "$kind" "$age"
    done
    : > "$ENGINE_LOG"
    printf 'sample\tsex\tfather\tmother\tpartner\nX\tfemale\t.\t.\tY\nY\tmale\t.\t.\tX\n' > "$t/pedigree.tsv"
    status=0
    SUPPLIED="$SUPPLIED $GENOME_DIR/Y/vcf/Y.vcf.gz $GENOME_DIR/Y/vcf/Y.g.vcf.gz" \
      bash "$ROOT/scripts/38-family.sh" F "$t/pedigree.tsv" > route.log 2>&1 < /dev/null || status=$?
    rm -rf "$GENOME_DIR/Y" "$GENOME_DIR/X/vcf/X.g.vcf.gz"*
    if [ "$status" -eq 0 ]; then
      fail "38 $label: finished without a verified pair"
    else
      expect 38 "$label" route.log "$status" "no gVCF with its index and pair provenance"
    fi

    # og on the poisoned file itself.
    poison "$v" calls.gz "$kind" "$age"
    if "$OG" lookup query --gvcf "$v" --table "$ROOT/assets/traits.tsv" -- chr2:200 > og.log 2>&1 && grep -q 'A/G' og.log; then
      pass "og lookup $label: chr2:200 reads A/G"
    else
      cat og.log >&2
      fail "og lookup $label: chr2:200 does not read A/G"
    fi
    # og summary collect reads G2 for step 42's APOL1 rule line.
    g="$GENOME_DIR/X/vcf/X.g.vcf.gz"
    poison "$g" g2.gz "$kind" "$age"
    mkdir -p "$GENOME_DIR/X/traits"
    printf 'rsid\tgene\ttrait\tgenotype\tstatus\treading\tancestry\tnote\tpmids\nrs1\tX\tx\tA/A\tcalled\tr\ta\tn\tp\n' \
      > "$GENOME_DIR/X/traits/X_traits.tsv"
    { printf 'rule\tgene\ttrait\trsids\tchrom\tpos\tgenotypes\tgq\tphase\tresult\tstatus\treading\tancestry\tnote\tpmids\n'
      printf 'APOL1\tAPOL1\tkidney\trs73885319\tchr22\t36265860\tA/A\t40\t.\tG0/G0\tcalled\tr\ta\tn\tp\n'
    } > "$GENOME_DIR/X/traits/X_genotype_rules.tsv"
    if "$OG" summary collect --sample X --sample-dir "$GENOME_DIR/X" --out summary.json > summary.log 2>&1 &&
      grep -q 'G2 (rs71785313): 1 copy of the deletion called' summary.json; then
      pass "og summary APOL1 $label: the G2 call is read"
    else
      cat summary.log >&2
      grep -o 'G2 (rs71785313)[^"]*' summary.json >&2 || true
      fail "og summary APOL1 $label: the G2 call is missing"
    fi
    rm -rf "$g" "$g.tbi" "$g.csi" "$GENOME_DIR/X/traits"
  done
done
exit "$failed"
