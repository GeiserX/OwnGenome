#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# A variants-only VCF is compared at its exact panel calls only, by the
# real somalier 0.3.7.
#
# somalier 0.3.7 reads a VCF at each panel site through get_variant: the
# record that starts at the site with the site's two alleles, else the
# first "gVCF-like" record the query met (one allele, or an ALT that is `.`
# or symbolic). When the header declares AD and that record gives none,
# its DP becomes the reference depth: a PASS <DEL> spanning panel sites
# makes each of them a hom-ref call the VCF never made. og identity
# exact-sketch (scripts/lib/identity.sh runs it after somalier extract)
# keeps a VCF's sketch to its exact calls. This test runs identity_row with
# the real somalier and og on made-up files:
#
#   - a VCF anchor with exact SNV calls at panel sites 1-600 and a PASS
#     <DEL> (no AD, DP 30) spanning sites 301-1200, so the deletion
#     overlaps 300 exact calls; then the same person's gVCF, whose
#     reference blocks cover sites 601-1200. Both inputs called sites
#     1-600 only: the pairs table must count 600 sites, under the 1,000 a
#     check needs, and the row must be not checked, with the WARNING that
#     says 600 of 1,000. Before exact-sketch, somalier counted 1,200 sites
#     and the row was verified.
#   - three more anchors with exact calls at sites 1-600, and at sites
#     601-1200 a record somalier would read as a call: rv61's depth
#     fallback (ALT G,<DEL>, no GT and no AD, DP 30: somalier takes the DP
#     as a hom-ref depth); a FILTERed (LowQual) 0/0 call under a PASS <DEL>
#     spanning those sites; and a called 0/0 whose ALT lists G and <DEL>.
#     A site counts only when the record somalier reads there is PASS or
#     '.', called, lists the panel's REF and ALT and holds no symbolic
#     allele (exact.rs), so each must count 600 sites and be not checked,
#     never verified.
#   - two controls: the VCF with exact calls at all 1,200 sites (0/0 at
#     601-1200) and no deletion, and the same with ALT G,T (the panel's ALT
#     first, then another base): 1,200 sites, verified. Exact calls keep
#     their counts.
#   - rv64 and rvg99: the depth case again, its VCF's sample column renamed
#     to start with `exact-`, the mark the sketch name once carried after
#     the plan's prefix. somalier names a VCF's sketch after that column,
#     so the raw sketch carried the mark, and with exact-sketch left out the
#     row was verified on 1,200 sites. Made exact, it counts 600 and is not
#     checked; with exact-sketch left out it is refused, in either order of
#     the inputs, and never verified.
#
# somalier comes from $SOMALIER, else `somalier` on PATH, else
# SOMALIER_IMAGE through docker; bgzip and tabix from beside $SOMALIER, PATH
# or the same image. og comes from $OG, else bin/og. Without them the test
# is skipped with a note; with OG_REQUIRED set (the og-musl job of
# guard.yml), a skip is a failure.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "${REPO}/versions.env"
OG=${OG:-${REPO}/bin/og}
case "$OG" in /*) ;; */*) OG="${PWD}/${OG}" ;; esac
case "${SOMALIER:-}" in
  "" | /*) ;;
  */*) SOMALIER="${PWD}/${SOMALIER}" ;;
  *) SOMALIER=$(command -v "$SOMALIER" || echo "$SOMALIER") ;; # a name on PATH
esac
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }
skip() {
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: $*"; exit 1; fi
  echo "skip: $*"
  exit 0
}

"$OG" version > /dev/null 2>&1 || skip "og is not built for this machine (scripts/setup.sh --og)"
# The tools, as commands identity_somalier runs: on PATH (a folder of
# links to $SOMALIER and the htslib tools beside it), or in the image.
BIN="${WORK}/bin"
mkdir -p "$BIN"
DOCKER=""
if [ -n "${SOMALIER:-}" ]; then
  ln -s "$SOMALIER" "${BIN}/somalier"
  for t in bgzip tabix; do
    if [ -x "$(dirname "$SOMALIER")/${t}" ]; then ln -s "$(dirname "$SOMALIER")/${t}" "${BIN}/${t}"; fi
  done
elif ! command -v somalier > /dev/null 2>&1; then
  command -v docker > /dev/null 2>&1 ||
    skip "somalier is not installed and docker is missing; set SOMALIER to the somalier 0.3.7 binary"
  DOCKER=yes
fi
PATH="${BIN}:${PATH}"
tool() {
  if [ -n "$DOCKER" ]; then
    docker run --rm --user "$(id -u):$(id -g)" -v "${WORK}:${WORK}" -w "$PWD" "$SOMALIER_IMAGE" "$@"
  else
    "$@"
  fi
}
if [ -z "$DOCKER" ]; then
  for t in bgzip tabix; do
    command -v "$t" > /dev/null 2>&1 || skip "${t} is not on PATH nor beside \$SOMALIER"
  done
fi
version=$(tool somalier --version 2>&1 || true)
case "$version" in
  *"version: 0.3.7"*) pass "somalier 0.3.7" ;;
  *) fail "somalier is not 0.3.7: $(head -1 <<< "$version")" ;;
esac

# The reference: one contig of A, and 1,200 panel sites A>G 100 bases apart.
LEN=130000
{
  echo ">chr1"
  awk -v n="$LEN" 'BEGIN { line = ""; for (i = 0; i < 60; i++) line = line "A";
    for (i = 0; i < int(n / 60); i++) print line;
    r = n % 60; if (r) { s = ""; for (i = 0; i < r; i++) s = s "A"; print s } }'
} > "${WORK}/ref.fa"
printf 'chr1\t%s\t6\t60\t61\n' "$LEN" > "${WORK}/ref.fa.fai"
{
  printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=%s>\n' "$LEN"
  printf '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  for ((i = 1; i <= 1200; i++)); do printf 'chr1\t%s\t.\tA\tG\t.\t.\tAF=0.5\n' $((i * 100)); done
} > "${WORK}/sites.vcf"

HEAD_LINES="##fileformat=VCFv4.2
##contig=<ID=chr1,length=${LEN}>
##ALT=<ID=DEL,Description=\"Deletion\">
##ALT=<ID=NON_REF,Description=\"Any other allele\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum depth\">"
# The sample and the files' label: a token no line or log may print.
SENT=QZSENT7
COLS=$'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'"$SENT"

# snv I: the call at site I: het, every tenth hom-alt.
snv_gt() { if [ $(($1 % 10)) -eq 0 ]; then echo "1/1:0,30:30"; else echo "0/1:15,15:30"; fi; }

# vcf NAME MODE: the anchor VCF, with exact calls at sites 1-600. At sites
# 601-1200, by MODE: del, nothing, and a <DEL> spanning sites 301-1200;
# depth, ALT G,<DEL> with no GT and no AD, DP 30; filtered, a LowQual 0/0
# call, under a PASS <DEL> spanning sites 601-1200; multisym, a called 0/0
# with ALT G,<DEL>; exact, a 0/0 call; multi, a 0/0 call with ALT G,T.
vcf() {
  local name=$1 mode=$2 i pos
  {
    printf '%s\n%s\n' "$HEAD_LINES" "$COLS"
    for ((i = 1; i <= 1200; i++)); do
      pos=$((i * 100))
      if [ "$mode" = del ] && [ "$i" -eq 301 ]; then
        printf 'chr1\t30050\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=120050\tGT:DP\t0/1:30\n'
      fi
      if [ "$mode" = filtered ] && [ "$i" -eq 601 ]; then
        printf 'chr1\t60050\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=120050\tGT:DP\t0/1:30\n'
      fi
      if [ "$i" -le 600 ]; then
        printf 'chr1\t%s\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP\t%s\n' "$pos" "$(snv_gt "$i")"
        continue
      fi
      case "$mode" in
        depth) printf 'chr1\t%s\t.\tA\tG,<DEL>\t50\tPASS\t.\tDP\t30\n' "$pos" ;;
        filtered) printf 'chr1\t%s\t.\tA\tG\t50\tLowQual\t.\tGT:AD:DP\t0/0:30,0:30\n' "$pos" ;;
        multisym) printf 'chr1\t%s\t.\tA\tG,<DEL>\t50\tPASS\t.\tGT:AD:DP\t0/0:30,0,0:30\n' "$pos" ;;
        exact) printf 'chr1\t%s\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP\t0/0:30,0:30\n' "$pos" ;;
        multi) printf 'chr1\t%s\t.\tA\tG,T\t50\tPASS\t.\tGT:AD:DP\t0/0:30,0,0:30\n' "$pos" ;;
      esac
    done
  } > "${WORK}/${name}.vcf"
  (cd "$WORK" && tool bgzip -f "${name}.vcf" && tool tabix -f -p vcf "${name}.vcf.gz")
}

# The same person's gVCF: the calls at sites 1-600, reference blocks
# between and after them.
{
  printf '%s\n%s\n' "$HEAD_LINES" "$COLS"
  prev=0
  for ((i = 1; i <= 600; i++)); do
    pos=$((i * 100))
    printf 'chr1\t%s\t.\tA\t<NON_REF>\t.\t.\tEND=%s\tGT:DP:MIN_DP\t0/0:30:30\n' $((prev + 1)) $((pos - 1))
    printf 'chr1\t%s\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:AD:DP\t%s,0:30\n' "$pos" "$(snv_gt "$i" | sed 's/:30$//')"
    prev=$pos
  done
  printf 'chr1\t%s\t.\tA\t<NON_REF>\t.\t.\tEND=%s\tGT:DP:MIN_DP\t0/0:30:30\n' $((prev + 1)) "$LEN"
} > "${WORK}/s1.g.vcf"
(cd "$WORK" && tool bgzip -f s1.g.vcf && tool tabix -f -p vcf s1.g.vcf.gz)

for m in del depth filtered multisym exact multi; do vcf "$m" "$m"; done
# The depth case under a label that starts with the old mark.
gzip -dc "${WORK}/depth.vcf.gz" |
  awk -v s="$SENT" 'BEGIN { FS = OFS = "\t" } /^#CHROM/ { $NF = "exact-" s } { print }' > "${WORK}/markdepth.vcf"
(cd "$WORK" && tool bgzip -f markdepth.vcf && tool tabix -f -p vcf markdepth.vcf.gz)
echo "$SENT" > "${WORK}/roster.txt"

# row TAG ANCHOR: identity_row on ANCHOR's VCF then the gVCF, in a fresh
# genome folder (the gVCF first with GVCF_FIRST=1). With NO_EXACT=1, og
# identity exact-sketch is left out, as a step that skipped it would.
row() {
  local tag=$1 anchor=$2 c="${WORK}/${1}"
  local v=(vcf "${WORK}/${anchor}.vcf.gz" "${WORK}/${anchor}.vcf.gz.tbi")
  local gv=(gvcf "${WORK}/s1.g.vcf.gz" "${WORK}/s1.g.vcf.gz.tbi")
  local inputs=("${v[@]}" "${gv[@]}")
  if [ -n "${GVCF_FIRST:-}" ]; then inputs=("${gv[@]}" "${v[@]}"); fi
  mkdir -p "$c"
  (
    cd "$WORK"
    # shellcheck source=../scripts/lib/identity.sh
    . "${REPO}/scripts/lib/identity.sh"
    identity_og() {
      if [ -n "${NO_EXACT:-}" ] && [ "$1 $2" = "identity exact-sketch" ]; then
        printf 'zeroed\t0\n'
        return 0
      fi
      if [ "$1 $2" = "identity exact-sketch" ]; then
        # Only the masking step gets different inputs. Plan, extraction
        # and bind keep the original VCF and panel.
        case "${MASK_SWAP:-}" in
          input) set -- "$1" "$2" "$3" "${WORK}/exact.vcf.gz" "${@:5}" ;;
          sites) set -- "${@:1:5}" "${WORK}/wrong.vcf" "${@:7}" ;;
        esac
      elif [ "$1 $2" = "identity bind" ] && [ -n "${PAIRS_ONLY:-}" ] && [[ " $* " == *" --pairs "* ]]; then
        local -a args=()
        while [ "$#" -gt 0 ]; do
          if [ "$1" = --sketch ]; then shift 2; else args+=("$1"); shift; fi
        done
        set -- "${args[@]}"
      fi
      "$OG" "$@"
    }
    identity_somalier() { tool "$@"; }
    IDENTITY_SITES="${WORK}/sites.vcf" IDENTITY_REF="${WORK}/ref.fa" IDENTITY_RUN="run-${tag}"
    export IDENTITY_SITES IDENTITY_REF IDENTITY_RUN
    identity_row "$SENT" "${c}/genome" "${c}/work" "${WORK}/roster.txt" "${c}/none" "${c}/status.tsv" \
      "${inputs[@]}"
  ) > "${c}/out" 2> "${c}/err" || { cat "${c}/err"; return 1; }
}

# n_of TAG: the n of the pairs table the gVCF was compared by.
n_of() {
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "n") c = i; next } { print $c; exit }' \
    "${WORK}/${1}/work/pairs-1.pairs.tsv"
}
status_of() { awk -F'\t' '$1 == "identity" { print $2 }' "${WORK}/${1}/status.tsv"; }

# Each thin case: the record somalier reads at sites 601-1200 is no exact
# call, so the pairs table counts the 600 sites both inputs called, and the
# row is not checked with the WARNING that says so.
for c in del depth filtered multisym; do
  if row "$c" "$c"; then
    n=$(n_of "$c")
    st=$(status_of "$c")
    echo "${c}: n=${n}, status=${st}"
    if [ "$n" = 600 ] && [ "$st" = not_checked ] &&
        grep -q "they share 600 of the 1,000 a check needs" "${WORK}/${c}/err"; then
      pass "${c}: the sites the VCF never called add nothing: 600 of 1,000, not checked"
    else
      fail "${c}: n=${n}, status=${st}; want 600 and not_checked with the WARNING: $(cat "${WORK}/${c}/err")"
    fi
  else
    fail "identity_row refused the ${c} case"
  fi
done

# The controls: exact calls keep their counts, with the panel's ALT alone or
# first of two bases.
for c in exact multi; do
  if row "$c" "$c"; then
    n=$(n_of "$c")
    st=$(status_of "$c")
    echo "control ${c}: n=${n}, status=${st}"
    if [ "$n" = 1200 ] && [ "$st" = verified ]; then pass "control ${c}: exact calls at 1,200 sites keep their counts: verified"
    else fail "control ${c}: n=${n}, status=${st}; want 1200 and verified"; fi
  else
    fail "identity_row refused the control ${c}"
  fi
done

# The label that starts with the old mark. Made exact: 600 sites, not
# checked, as the depth case.
if row markdepth markdepth; then
  n=$(n_of markdepth)
  st=$(status_of markdepth)
  echo "exact- label, made exact: n=${n}, status=${st}"
  if [ "$n" = 600 ] && [ "$st" = not_checked ]; then
    pass "a VCF whose label starts with exact- counts its exact calls only: 600 of 1,000, not checked"
  else
    fail "exact- label, made exact: n=${n}, status=${st}; want 600 and not_checked"
  fi
else
  fail "identity_row refused the exact- label made exact"
fi
# exact-sketch left out: refused, the VCF bound first or second.
for order in vcf-first gvcf-first; do
  first=""
  [ "$order" = vcf-first ] || first=1
  tag="markraw-${order}"
  if GVCF_FIRST=$first NO_EXACT=1 row "$tag" markdepth > /dev/null; then
    fail "exact- label without exact-sketch (${order}): bound as $(status_of "$tag")"
  else
    st=$( [ -f "${WORK}/${tag}/status.tsv" ] && status_of "$tag" || true)
    echo "exact- label without exact-sketch (${order}): refused, status=${st:-none}"
    if [ "$st" != verified ] && grep -q "the sketch of the VCF was not made exact" "${WORK}/${tag}/err"; then
      pass "a raw sketch under a label that starts with exact- is refused (${order}), never verified"
    else
      fail "exact- label without exact-sketch (${order}): status ${st:-none}: $(cat "${WORK}/${tag}/err")"
    fi
  fi
done

# A different VCF with the same sample, or the same number of sites
# with different query contigs. The unbound mask used to verify depth
# at 1200 instead of leaving it not_checked at 600.
sed 's/^chr1/1/' "${WORK}/sites.vcf" > "${WORK}/wrong.vcf"
for swap in input sites; do
  for evidence in sketch pairs; do
    tag="swap-$swap-$evidence"
    only=""
    [ "$evidence" = sketch ] || only=1
    if GVCF_FIRST=1 MASK_SWAP=$swap PAIRS_ONLY=$only row "$tag" depth >/dev/null; then
      fail "mask $swap ($evidence) accepted: n=$(n_of "$tag") status=$(status_of "$tag")"
    elif [ -e "${WORK}/$tag/status.tsv" ] || ! grep -q 'ERROR: samplesheet row 1, column vcf' "${WORK}/$tag/err" ||
        [ ! -s "${WORK}/$tag/work/pairs-1.pairs.tsv" ]; then
      fail "mask $swap ($evidence) failed before the bind control"
    else
      pass "mask $swap ($evidence) refused at bind"
    fi
  done
done
# A file with a sentinel in its path: an index that is not there is refused
# before somalier runs, and one somalier cannot read is an actual failed
# extract.
cp "${WORK}/depth.vcf.gz" "${WORK}/${SENT}.vcf.gz"
if row missing "$SENT" >/dev/null || ! grep -q 'the index given for the file is missing' "${WORK}/missing/err"; then
  fail "a missing index was not refused"
else
  pass "a missing index is refused before the extract"
fi
echo 'not an index' > "${WORK}/${SENT}.vcf.gz.tbi"
if row broken "$SENT" >/dev/null || ! grep -q 'somalier extract failed' "${WORK}/broken/err"; then
  fail "broken-index extract did not fail"
else
  pass "broken-index extract failed privately"
fi
if find "$WORK" -type f \( -name out -o -name err -o -name '*.log' \) -exec grep -q "$SENT" {} \; -print | grep . > /dev/null; then
  fail "a line or a log names the sample"
else
  pass "no line and no somalier or og log names the sample or its label"
fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "all checks passed"
