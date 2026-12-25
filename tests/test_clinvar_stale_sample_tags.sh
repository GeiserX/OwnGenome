#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# shellcheck disable=SC2016 # the patterns name the scripts' literal ${...} and $(...)
# The ClinVar screen does not pass a sample's own ClinVar tags off as ClinVar's.
#
# A sample VCF annotated before (SnpSift, a vendor pipeline) can carry its
# own ID, GENEINFO, CLNSIG, CLNSIGCONF, CLNREVSTAT, CLNDN or CLNDISDB. Step 06
# and the CLINVAR_SCREEN module copy ClinVar's values onto the matched records
# with bcftools annotate -c, which leaves a tag in place when the ClinVar record
# has no value for it. The sample's old condition then read as the condition
# ClinVar asserts. Both entry points now strip those tags from the candidates
# (the records both the P/LP and the conflicting screens match) first.
#
#   1. Each entry point's tag list is ID plus the ClinVar tags the sample's
#      header defines (naming an undefined tag makes bcftools warn), and no
#      other tag;
#   2. each builds the candidates through bcftools annotate -x with that list,
#      and both screens match those candidates;
#   3. with a real bcftools on PATH, the chain shows the effect: a stale CLNDN
#      and ID on the sample survive the copy without the strip, and are gone
#      with it, while a ClinVar value still arrives. The og-musl job of
#      guard.yml runs this part with the pinned bcftools.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${ROOT}/scripts/06-clinvar-screen.sh"
MOD="${ROOT}/modules/local/clinvar_screen/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# --- 1. the tag list --------------------------------------------------------------------
# prog FILE START: the awk program of the tag list in FILE, from the line
# holding START to the end of the command substitution.
prog() {
  START="$2" awk 'index($0, ENVIRON["START"]) { on = 1 } on { print } on && /'"'"'\)"$/ { exit }' "$1" \
    | perl -0ne 'print $1 if /awk \x27(.*)\x27\)"\s*$/s'
}
BASH_PROG=$(prog "$SCRIPT" 'STALE_TAGS="ID$(')
NF_PROG=$(prog "$MOD" 'stale_tags="ID\$(' | sed 's/\\\(.\)/\1/g')
[ -n "$BASH_PROG" ] || fail "step 06: the tag list is not built from the sample's header"
[ -n "$NF_PROG" ] || fail "CLINVAR_SCREEN: the tag list is not built from the sample's header"

cat > "${WORK}/annotated.h" <<'EOF'
##fileformat=VCFv4.2
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth, not ,ID=CLNREVSTAT,">
##INFO=<Number=.,Type=String,Description="An old ClinVar condition",ID=CLNDN>
##INFO=<Number=.,ID=CLNSIG,Type=String,Description="An old ClinVar significance">
##INFO=<ID=GENEINFO,Number=1,Type=String,Description="An old gene">
##INFO=<ID=CLNDNINCL,Number=.,Type=String,Description="Not a tag the screen copies">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S
EOF
grep -v '^##INFO' "${WORK}/annotated.h" > "${WORK}/plain.h"
for name in step-06 CLINVAR_SCREEN; do
  if [ "$name" = step-06 ]; then p=$BASH_PROG; else p=$NF_PROG; fi
  got="ID$(awk "$p" "${WORK}/annotated.h")"
  [ "$got" = "ID,INFO/CLNDN,INFO/CLNSIG,INFO/GENEINFO" ] \
    || fail "${name}: tag list for an annotated sample is '${got}'"
  got="ID$(awk "$p" "${WORK}/plain.h")"
  [ "$got" = "ID" ] || fail "${name}: tag list for a plain sample is '${got}'"
done

# --- 2. the candidates go through the strip, and both screens match them ---------------
grep -Fq "| bcftools annotate --no-version -x '\${STALE_TAGS}' -Oz -o '\$(cpath \"\$CANDIDATES\")'" "$SCRIPT" \
  || fail "step 06: the candidates are not built through annotate -x"
[ "$(grep -c "bcftools isec --no-version -n=2 -w1 .*'\$(cpath \"\$CANDIDATES\")'" "$SCRIPT")" -eq 2 ] \
  || fail "step 06: the P/LP and conflicting screens do not both match the candidates"
grep -Fq '| bcftools annotate --no-version -x "\${stale_tags}" -Oz -o candidates.vcf.gz' "$MOD" \
  || fail "CLINVAR_SCREEN: the candidates are not built through annotate -x"
[ "$(grep -c 'bcftools isec --no-version -n=2 -w1 .* candidates\.vcf\.gz ' "$MOD")" -eq 2 ] \
  || fail "CLINVAR_SCREEN: the P/LP and conflicting screens do not both match the candidates"

# --- 3. the effect, with a real bcftools ------------------------------------------------
# shellcheck source=pinned-bcftools.sh
. "${ROOT}/tests/pinned-bcftools.sh"
pinned_bcftools "$WORK" "${BCFTOOLS:-}"
BCF=${BCFTOOLS:-$(command -v bcftools || true)}
if [ -z "$BCF" ] || ! "$BCF" --version 2>/dev/null | grep '^bcftools 1\.' > /dev/null; then
  [ -z "${OG_REQUIRED:-}" ] || fail "OG_REQUIRED is set and '${BCF}' is not a bcftools 1.x"
  echo "SKIP 3: no bcftools here for the effect (the og-musl job of guard.yml runs this part)"
  echo "OK: both entry points strip the sample's ClinVar tags"
  exit 0
fi
C=$'##contig=<ID=chr1,length=1000>'
{
  grep -v '^#CHROM' "${WORK}/annotated.h"; echo "$C"; grep '^#CHROM' "${WORK}/annotated.h"
  printf 'chr1\t100\trs1\tA\tG\t50\tPASS\tDP=30;CLNDN=Old_condition;CLNSIG=Benign;GENEINFO=OLD:1\tGT\t0/1\n'
} | "$BCF" view -Oz -o "${WORK}/candidates.vcf.gz" -
# The ClinVar record defines CLNDN in its header but has no value for it.
{
  printf '##fileformat=VCFv4.1\n%s\n' "$C"
  printf '##INFO=<ID=CLNDN,Number=.,Type=String,Description="ClinVar condition">\n'
  printf '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance">\n'
  printf '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="Gene">\n'
  printf '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="Review status">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  printf 'chr1\t100\t12345\tA\tG\t.\t.\tCLNSIG=Pathogenic;GENEINFO=NEW:2;CLNREVSTAT=criteria_provided\n'
} | "$BCF" view -Oz -o "${WORK}/clinvar.vcf.gz" -
"$BCF" index -t "${WORK}/candidates.vcf.gz"
"$BCF" index -t "${WORK}/clinvar.vcf.gz"
COLS=ID,INFO/GENEINFO,INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN
# screen CANDIDATES: the hit's ID and INFO after the copying annotate.
screen() {
  "$BCF" isec --no-version -n=2 -w1 -Oz -o "${WORK}/shared.vcf.gz" "$1" "${WORK}/clinvar.vcf.gz"
  "$BCF" index -f -t "${WORK}/shared.vcf.gz"
  "$BCF" annotate --no-version -a "${WORK}/clinvar.vcf.gz" --pair-logic exact -c "$COLS" "${WORK}/shared.vcf.gz" \
    | "$BCF" query -f '%ID\t%INFO/CLNDN\t%INFO/CLNSIG\t%INFO/GENEINFO\n'
}
before=$(screen "${WORK}/candidates.vcf.gz")
[ "$before" = "$(printf '12345\tOld_condition\tPathogenic\tNEW:2')" ] \
  || fail "bcftools: without the strip the stale condition was expected to survive, got '${before}'"
"$BCF" annotate --no-version -x "ID$(awk "$BASH_PROG" "${WORK}/annotated.h")" -Oz \
  -o "${WORK}/stripped.vcf.gz" "${WORK}/candidates.vcf.gz"
"$BCF" index -t "${WORK}/stripped.vcf.gz"
after=$(screen "${WORK}/stripped.vcf.gz")
[ "$after" = "$(printf '12345\t.\tPathogenic\tNEW:2')" ] \
  || fail "bcftools: with the strip the hit should carry ClinVar's values only, got '${after}'"
[ "$("$BCF" query -f '%INFO/DP\n' "${WORK}/stripped.vcf.gz")" = 30 ] \
  || fail "bcftools: the strip removed a tag that is not ClinVar's"

echo "OK: both entry points strip the sample's ClinVar tags; a stale condition no longer reads as ClinVar's"
