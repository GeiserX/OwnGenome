#!/usr/bin/env bash
# The ClinVar screen says how many FILTER '.' calls it did not screen.
#
# A VCF with some PASS records is screened on PASS only (step 06 and the
# CLINVAR_SCREEN module), so its calls with FILTER '.' (no filter applied)
# are left out: GATK ApplyVQSR in SNP mode leaves every indel '.', so a
# vendor VCF can lose all its indels this way. Both entry points now count
# the '.' calls that carry an ALT allele on the shared contigs and write the
# count into the hits header as ##PGP_CLINVAR_DOT_OMITTED=<n>, which the
# summary and the reports read.
#
# The real step 2 and the real header writer of each entry point run here,
# with a bcftools stand-in for `view -H [-f LIST] [-T FILE] [-i 'GT~"[1-9]"']`
# on a plain-text VCF:
#   1. PASS and '.' calls mixed: the count is the '.' calls with an ALT
#      allele on the shared contigs (not a 0/0 call, not a call on a contig
#      left out), and the header holds it;
#   2. PASS calls only: no count, no header line;
#   3. '.' calls only (the '.,PASS' fallback screens them): no header line.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${ROOT}/scripts/06-clinvar-screen.sh"
MOD="${ROOT}/modules/local/clinvar_screen/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# The bcftools stand-in, an executable (step 06 runs it under sh -c).
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
set -euo pipefail
[ "$1" = view ] || { echo "stand-in: no answer for: $*" >&2; exit 1; }
shift
filters='' targets='' gt=no in=''
while [ $# -gt 0 ]; do
  case "$1" in
    -H) shift ;;
    -f) filters=$2; shift 2 ;;
    -T) targets=$2; shift 2 ;;
    -i) [ "$2" = 'GT~"[1-9]"' ] || { echo "stand-in: no answer for -i $2" >&2; exit 1; }
        gt=yes; shift 2 ;;
    -*) echo "stand-in: no answer for $1" >&2; exit 1 ;;
    *) in=$1; shift ;;
  esac
done
awk -F'\t' -v filters="$filters" -v targets="$targets" -v gt="$gt" '
  BEGIN {
    if (filters != "") { n = split(filters, f, ","); for (i = 1; i <= n; i++) keep[f[i]] = 1 }
    if (targets != "") while ((getline line < targets) > 0) { split(line, t, "\t"); contig[t[1]] = 1 }
  }
  /^#/ { next }
  filters != "" && !($7 in keep) { next }
  targets != "" && !($1 in contig) { next }
  gt == "yes" { split($10, s, ":"); if (s[1] !~ /[1-9]/) next }
  { print }
' "$in"
FAKE
chmod +x "${WORK}/bin/bcftools"
export PATH="${WORK}/bin:${PATH}"

HEAD=$(printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS')
rec() { printf 'chr%s\t%s\t.\tA\tG\t50\t%s\t.\tGT\t%s\n' "$1" "$2" "$3" "$4"; }
{
  echo "$HEAD"
  rec 7 100 PASS 0/1
  rec 7 200 . 0/1        # an unfiltered indel call: counted
  rec 7 300 . 0/0        # no ALT allele: not counted
  rec 7 400 LowQual 0/1  # filtered: never screened, not counted
  rec 7 500 . ./1        # a half call carries the ALT: counted
  rec Un 10 . 0/1        # a contig ClinVar lacks: left out anyway, not counted
} > "${WORK}/mixed.vcf"
{ echo "$HEAD"; rec 7 100 PASS 0/1; rec 7 400 LowQual 0/1; } > "${WORK}/pass.vcf"
{ echo "$HEAD"; rec 7 100 . 0/1; rec 7 200 . 0/1; } > "${WORK}/dot.vcf"
printf 'chr7\t1\t2147483647\n' > "${WORK}/sample_targets.tsv"
# A hits file as og clinvar join-adjacent leaves it.
{ echo "$HEAD"; rec 7 100 PASS 0/1; } > "${WORK}/hits.part"

# --- scripts/06-clinvar-screen.sh -----------------------------------------------------
awk '/^# Step 2: filter the sample/ { p = 1 } p && /^if \[ -n "\$SAMPLE_DROPPED" \]/ { exit } p' "$SCRIPT" > "${WORK}/s06-step2.sh"
grep -q 'HAS_PASS=' "${WORK}/s06-step2.sh" || fail "no step 2 found in ${SCRIPT}"
awk '/^awk -v gq="\$MIN_GQ"/ { p = 1 } p { print } p && /> "\$\{HITS\}\.header"$/ { exit }' "$SCRIPT" > "${WORK}/s06-header.sh"
grep -q 'PGP_CLINVAR_HIT_COUNT' "${WORK}/s06-header.sh" || fail "no header writer found in ${SCRIPT}"

s06() {   # s06 VCF: step 2 and the header writer; prints the header's PGP lines
  (
    cd "$WORK"
    # The sourced step reads these functions and variables.
    # shellcheck disable=SC2329
    run_in() { while [[ "$1" == --* ]]; do shift 2; done; shift; "$@"; }
    # shellcheck disable=SC2329
    cpath() { printf '%s' "$1"; }
    # shellcheck disable=SC2034
    VCF=$1 SAMPLE_TARGETS="${WORK}/sample_targets.tsv" BCFTOOLS_IMAGE=img
    # shellcheck disable=SC2034
    MIN_GQ=30 MIN_DP=10 HITS="${WORK}/hits"
    # shellcheck disable=SC1091
    . "${WORK}/s06-step2.sh" > /dev/null
    # shellcheck disable=SC1091
    . "${WORK}/s06-header.sh"
    grep '^##PGP_' "${HITS}.header"
  )
}

out=$(s06 "${WORK}/mixed.vcf")
grep -qx '##PGP_CLINVAR_DOT_OMITTED=2' <<< "$out" \
  || fail "step 06: a mixed PASS/'.' file should count 2 unscreened '.' calls, header was: ${out}"
for v in pass dot; do
  out=$(s06 "${WORK}/${v}.vcf")
  ! grep -q 'DOT_OMITTED' <<< "$out" || fail "step 06: the ${v} file should have no unscreened count: ${out}"
done
echo "step 06 counts the unscreened FILTER '.' calls: PASS"

# --- modules/local/clinvar_screen/main.nf ---------------------------------------------
# The module's step 2 and header writer, with the Groovy escapes undone.
# ${vcf}, ${floor_line} and ${meta.id} are Groovy's; the shell sets them.
# shellcheck disable=SC2016  # the dollar signs are the module's text
unescape() { sed -e 's/\\\$/$/g' -e 's/\\\\/\\/g' -e 's/\${meta\.id}/${meta_id}/g'; }
awk '/^process CLINVAR_SCREEN \{/ { on = 1 } on && /# Step 2: PASS records/ { p = 1 } on && p && /if \[ -s sample_dropped\.txt \]/ { exit } p' "$MOD" \
  | unescape > "${WORK}/nf-step2.sh"
grep -q 'HAS_PASS=' "${WORK}/nf-step2.sh" || fail "no step 2 found in ${MOD}"
awk '/^process CLINVAR_SCREEN \{/ { on = 1 } on && /awk -v l="\$\{floor_line\}"/ { p = 1 } p { print } p && /> \$\{meta\.id\}_clinvar_hits\.vcf$/ { exit }' "$MOD" \
  | unescape > "${WORK}/nf-header.sh"
grep -q 'PGP_CLINVAR_HIT_COUNT' "${WORK}/nf-header.sh" || fail "no header writer found in ${MOD}"

nf() {   # nf VCF: the module's step 2 and header writer; prints the header's PGP lines
  (
    cd "$WORK"
    set -euo pipefail   # the module's shell (conf/base.config)
    # shellcheck disable=SC2034  # the sourced blocks read these
    vcf=$1 floor_line='' meta_id=S
    cp hits.part hits_tagged.vcf
    # shellcheck disable=SC1091
    . "${WORK}/nf-step2.sh" > /dev/null
    # shellcheck disable=SC1091
    . "${WORK}/nf-header.sh"
    grep '^##PGP_' S_clinvar_hits.vcf
  )
}

out=$(nf "${WORK}/mixed.vcf")
grep -qx '##PGP_CLINVAR_DOT_OMITTED=2' <<< "$out" \
  || fail "module: a mixed PASS/'.' file should count 2 unscreened '.' calls, header was: ${out}"
for v in pass dot; do
  out=$(nf "${WORK}/${v}.vcf")
  ! grep -q 'DOT_OMITTED' <<< "$out" || fail "module: the ${v} file should have no unscreened count: ${out}"
done
echo "the module counts the unscreened FILTER '.' calls: PASS"
