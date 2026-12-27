#!/usr/bin/env bash
# The depth filter of step 15 (scripts/15-duphold.sh and DUPHOLD_FILTER) on
# duplications in the pseudoautosomal regions (PARs), run with real bcftools.
#
# duphold's DHBFC divides the median depth of a call by that of the positions of its chromosome with a like GC content.
# A man has two copies of the PARs and one of the rest of chrX, so with at
# least half of a call in a PAR normal depth reads about 2 and a real gain
# about 3 (cut-off 2.6). With less than half in it, normal depth reads about 1
# and a real gain about 2 (cut-off 1.3). For a woman, or with no sex given,
# 1.3 holds everywhere. The rule lines of the two files must also be the same.
# Uses bcftools from PATH, else BCFTOOLS_IMAGE through docker.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "${REPO}/versions.env"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; fails=$((fails + 1)); }

# rule FILE: the filter's lines, with a Nextflow module's Groovy escapes undone
rule() {
  awk '/^ *DEL_DROP=/ {on = 1} on {sub(/^ +/, ""); print} /^ *FILTER_EXPR=/ {exit}' "$1" |
    case "$1" in *.nf) sed 's/\\\([\\$]\)/\1/g' ;; *) cat ;; esac
}
rule "${REPO}/scripts/15-duphold.sh" > "${WORK}/step"
rule "${REPO}/modules/local/duphold/main.nf" > "${WORK}/module"
[ -s "${WORK}/step" ] || { echo "FAIL: scripts/15-duphold.sh has no DEL_DROP to FILTER_EXPR lines"; exit 1; }
if cmp -s "${WORK}/step" "${WORK}/module"; then ok "both files have the same rule"; else
  bad "the rule differs:"; diff "${WORK}/step" "${WORK}/module" || true
fi
# The four regions in the rule are the rows of assets/par_grch38.bed.
while IFS=$'\t' read -r chrom s e; do
  lines=$(sed 's/\\"/"/g' "${WORK}/step" | grep -F "CHROM=\"${chrom}\"" || true)
  if grep -qF "ABS(POS-${s}) + ABS(INFO/END-${e}) <= $((e - s))" <<< "$lines"; then
    ok "the rule has ${chrom}:${s}-${e}"
  else
    bad "the rule has no ${chrom}:${s}-${e}"
  fi
done < "${REPO}/assets/par_grch38.bed"

# Signed SVLEN takes precedence over the coordinates. A second pass must
# leave one header and one tag, including when an old tag must be removed.
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1\tshort\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-300;END=502\n1\t2\tlong\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;SVLEN=301;DH_SMALL\n' |
  awk -f "$REPO/scripts/lib/duphold-small.awk" > "$WORK/tagged"
awk -f "$REPO/scripts/lib/duphold-small.awk" "$WORK/tagged" > "$WORK/again"
cmp "$WORK/tagged" "$WORK/again" || bad "tagging changed on a second pass"
awk -F'\t' '/^##INFO=<ID=DH_SMALL,/ {h++} $3=="short" && $8=="SVTYPE=DEL;SVLEN=-300;END=502;DH_SMALL" {s++}
  $3=="long" && $8=="SVTYPE=DUP;SVLEN=301" {l++} END {exit !(h==1 && s==1 && l==1)}' "$WORK/tagged" ||
  bad "expected exactly one signed short call and one untagged long call"

if command -v bcftools > /dev/null 2>&1; then
  filter() { bcftools view -H -e "$1" "${WORK}/in.vcf"; }
elif docker info > /dev/null 2>&1; then
  filter() { docker run --rm -v "${WORK}:/w:ro" "$BCFTOOLS_IMAGE" bcftools view -H -e "$1" /w/in.vcf; }
else
  [ "$fails" -eq 0 ] || exit 1
  echo "[SKIP] neither bcftools nor docker is here: the rule was compared, not run"
  exit 0
fi

# id, chrom, POS, END, type, DHFFC, DHBFC, kept for a man, kept without a sex
grep -v '^#' > "${WORK}/cases" <<'CASES'
tiny_del	chr1	1000	1299	DEL	0.9	1.0	yes	yes
edge_dup	chrX	1000000	1000300	DUP	1.0	1.0	yes	yes
long_del	chr1	1000	1301	DEL	0.9	1.0	no	no
in_false	chrX	1000000	1050000	DUP	1.0	2.0	no	yes
in_real	chrX	1000000	1050000	DUP	1.5	3.0	yes	yes
out_false	chrX	20000000	20050000	DUP	1.0	1.0	no	no
out_real	chrX	20000000	20050000	DUP	1.5	2.0	yes	yes
# most of the call lies outside PAR1
touch_false	chrX	2700000	4000000	DUP	1.0	1.0	no	no
touch_real	chrX	2700000	4000000	DUP	1.5	2.0	yes	yes
# most of the call lies in PAR1, and it crosses the border
cross_false	chrX	2000000	3000000	DUP	1.0	2.0	no	yes
cross_real	chrX	2000000	3000000	DUP	1.5	3.0	yes	yes
# exactly half in PAR1, then two bases fewer than that
half_false	chrX	2681479	2881479	DUP	1.0	2.0	no	yes
half_real	chrX	2681479	2881479	DUP	1.5	3.0	yes	yes
under_half	chrX	2681479	2881481	DUP	1.5	2.0	yes	yes
par2_false	chrX	155750000	155800000	DUP	1.0	2.0	no	yes
par2_real	chrX	155750000	155800000	DUP	1.5	3.0	yes	yes
par2_cross	chrX	155600000	155850000	DUP	1.0	2.0	no	yes
# holds both PARs whole, less than half of it
both_real	chrX	5000	156035000	DUP	1.5	2.0	yes	yes
y_par1	chrY	1000000	1050000	DUP	1.0	2.0	no	yes
y_par2	chrY	56900000	56950000	DUP	1.0	2.0	no	yes
autosome	chr1	1000000	1050000	DUP	1.5	2.0	yes	yes
no_value	chrX	1000000	1050000	DUP	.	.	yes	yes
deletion	chrX	1000000	1050000	DEL	0.5	1.0	yes	yes
CASES
{
  printf '##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##contig=<ID=chrX>\n##contig=<ID=chrY>\n'
  printf '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=DHFFC,Number=1,Type=Float,Description="f">\n##FORMAT=<ID=DHBFC,Number=1,Type=Float,Description="b">\n'
  printf '##ALT=<ID=DUP,Description="d">\n##ALT=<ID=DEL,Description="d">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
  awk -F'\t' '{printf "%s\t%s\t%s\tN\t<%s>\t.\tPASS\tSVTYPE=%s;END=%s\tGT:DHFFC:DHBFC\t0/1:%s:%s\n", $2, $3, $1, $5, $5, $4, $6, $7}' "${WORK}/cases"
} | awk -f "$REPO/scripts/lib/duphold-small.awk" > "${WORK}/in.vcf"
tagged=$(awk -F'\t' '$8 ~ /;DH_SMALL$/ {print $3}' "$WORK/in.vcf")
[ "$tagged" = $'tiny_del\nedge_dup' ] || bad "unexpected small calls: $tagged"

for f in step module; do
  for sex in male female ''; do
    expr=$(SEX="$sex" bash -c "$(cat "${WORK}/${f}")"'; printf "%s" "$FILTER_EXPR"')
    filter "$expr" | cut -f3 | sort > "${WORK}/got"
    awk -F'\t' -v c="$([ "$sex" = male ] && echo 8 || echo 9)" '$c == "yes" {print $1}' "${WORK}/cases" | sort > "${WORK}/want"
    if cmp -s "${WORK}/got" "${WORK}/want"; then
      ok "${f}, sex '${sex}': $(wc -l < "${WORK}/got" | tr -d ' ') of $(wc -l < "${WORK}/cases" | tr -d ' ') calls kept, the right ones"
    else
      bad "${f}, sex '${sex}': kept calls differ (< kept, > expected)"; diff "${WORK}/got" "${WORK}/want" || true
    fi
  done
done
[ "$fails" -eq 0 ] || exit 1
