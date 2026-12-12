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
# extract (scripts/lib/identity.sh calls it once per input)
# keeps a VCF's sketch to its exact calls. This test runs identity_row with
# the real somalier and og on made-up files:
#
#   - a VCF anchor with exact SNV calls at panel sites 1-600 and a PASS
#     <DEL> (no AD, DP 30) spanning sites 301-1200, so the deletion
#     overlaps 300 exact calls; then the same person's gVCF, whose
#     reference blocks cover sites 601-1200. Both inputs called sites
#     1-600 only: the pairs table must count 600 sites, under the 1,000 a
#     check needs, and the row must be not checked, with the WARNING that
#     says 600 of 1,000. Before masking, somalier counted 1,200 sites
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
#     so the raw sketch carried the mark, and with masking left out the
#     row was verified on 1,200 sites. Made exact, it counts 600 and is not
#     checked; with masking left out it is refused, in either order of
#     the inputs, and never verified.
#
# Synthetic BAM and CRAM controls use samtools from PATH or SAMTOOLS_IMAGE.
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
  for t in bgzip tabix samtools; do
    if [ -x "$(dirname "$SOMALIER")/${t}" ]; then ln -s "$(dirname "$SOMALIER")/${t}" "${BIN}/${t}"; fi
  done
elif ! command -v somalier > /dev/null 2>&1; then
  command -v docker > /dev/null 2>&1 ||
    skip "somalier is not installed and docker is missing; set SOMALIER to the somalier 0.3.7 binary"
  DOCKER=yes
  # The og subprocess also needs the pinned Somalier on PATH.
  export WORK SOMALIER_IMAGE
  cat > "${BIN}/somalier" <<'WRAPPER'
#!/usr/bin/env bash
exec docker run --rm --user "$(id -u):$(id -g)" -v "${WORK}:${WORK}" -w "$PWD" \
  -e SOMALIER_SAMPLE_NAME "$SOMALIER_IMAGE" somalier "$@"
WRAPPER
  chmod +x "${BIN}/somalier"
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
# Same label and exact sites, discordant counts.
gzip -dc "${WORK}/exact.vcf.gz" |
  awk 'BEGIN { FS = OFS = "\t" } !/^#/ { $NF = ($2 <= 60000 ? "1/1:0,30:30" : "0/1:15,15:30") } { print }' > "${WORK}/other.vcf"
(cd "$WORK" && tool bgzip -f other.vcf && tool tabix -f -p vcf other.vcf.gz)
# The depth case under a label that starts with the old mark.
gzip -dc "${WORK}/depth.vcf.gz" |
  awk -v s="$SENT" 'BEGIN { FS = OFS = "\t" } /^#CHROM/ { $NF = "exact-" s } { print }' > "${WORK}/markdepth.vcf"
(cd "$WORK" && tool bgzip -f markdepth.vcf && tool tabix -f -p vcf markdepth.vcf.gz)
echo "$SENT" > "${WORK}/roster.txt"

# Matching and discordant inputs for each unmasked format. Keep the
# label, contig, positions and depth fixed. Change only the allele counts.
alignment_tool() {
  if command -v samtools >/dev/null; then
    samtools "$@"
  else
    docker run --rm --user "$(id -u):$(id -g)" -v "${WORK}:${WORK}" -w "$PWD" \
      "$SAMTOOLS_IMAGE" samtools "$@"
  fi
}
if ! command -v samtools >/dev/null && ! command -v docker >/dev/null; then
  skip "synthetic alignment controls need samtools or docker"
fi
dense_fixtures() (
  cd "$WORK"
  gzip -dc other.vcf.gz | awk 'BEGIN {OFS="\t"} {print}
    /^#CHROM/ {print "chr1",1,".","A","<NON_REF>",".",".","END=99","GT:DP:MIN_DP","0/0:30:30"}' > other.g.vcf
  tool bgzip -f other.g.vcf
  tool tabix -f -p vcf other.g.vcf.gz
  # Different bytes with the very same index, label, calls and file size.
  cp s1.g.vcf.gz changed.g.vcf.gz
  printf '\001' | dd of=changed.g.vcf.gz bs=1 seek=4 conv=notrunc 2>/dev/null
  ! cmp -s changed.g.vcf.gz s1.g.vcf.gz || exit 1
  cp s1.g.vcf.gz.tbi changed.g.vcf.gz.tbi
  for mode in s1 other; do
    awk -v sm="$SENT" -v mode="$mode" 'BEGIN {
      OFS="\t"
      print "@HD","VN:1.6","SO:coordinate"
      print "@SQ","SN:chr1","LN:130000"
      print "@RG","ID:1","SM:" sm
      for (i=1; i<=1200; i++) {
        alt = (i<=600 ? (i%10 ? 15 : 30) : 0)
        if (mode=="other") alt = (i<=600 ? 30 : 15)
        for (j=1; j<=30; j++)
          print i "-" j,0,"chr1",100*i-5,60,"11M","*",0,0,"AAAAA" (j<=alt?"G":"A") "AAAAA","IIIIIIIIIII","RG:Z:1"
      }
    }' > reads.sam
    alignment_tool view --no-PG -b -o "$mode.bam" reads.sam
    alignment_tool index "$mode.bam"
    alignment_tool view --no-PG -C --output-fmt-option no_ref=1 -o "$mode.cram" "$mode.bam"
    alignment_tool index "$mode.cram"
  done
)
dense_fixtures 2>/dev/null

identity_env() {
  IDENTITY_SITES="${WORK}/sites.vcf" IDENTITY_REF="${WORK}/ref.fa" IDENTITY_RUN=$1
  export IDENTITY_SITES IDENTITY_REF IDENTITY_RUN
}

# row TAG ANCHOR: identity_row on ANCHOR's VCF then the gVCF, in a fresh
# genome folder (the gVCF first with GVCF_FIRST=1). With NO_EXACT=1,
# bypass the producer and pass a raw sketch directly to bind.
row() {
  local tag=$1 fixture=$2 c="${WORK}/${1}"
  local v=(vcf "${WORK}/${fixture}.vcf.gz" "${WORK}/${fixture}.vcf.gz.tbi")
  local gv=(gvcf "${WORK}/s1.g.vcf.gz" "${WORK}/s1.g.vcf.gz.tbi")
  if [ -n "${DENSE:-}" ]; then gv=("$DENSE" "${WORK}/${DENSE_FILE:?}" ""); fi
  local inputs=("${v[@]}" "${gv[@]}")
  if [ -n "${GVCF_FIRST:-}" ]; then inputs=("${gv[@]}" "${v[@]}"); fi
  mkdir -p "$c"
  (
    cd "$WORK"
    # shellcheck source=../scripts/lib/identity.sh
    . "${REPO}/scripts/lib/identity.sh"
    identity_og() {
      if [ "$1 $2" = "identity extract" ] && [ -n "${DENSE:-}" ] && [ "$4" = "${gv[1]}" ]; then
        case "${DENSE_TRIAL:?}" in
          swapped) set -- "${@:1:3}" "${WORK}/s1.$ext" "${@:5}" ;;
          query) set -- "${@:1:5}" "${WORK}/altered.vcf" "${@:7}" ;;
          bytes) set -- "${@:1:3}" "${WORK}/changed.g.vcf.gz" "${@:5}" ;;
          raw) NO_EXACT=1 ;;
        esac
      fi
      if [ "$1 $2" = "identity extract" ] && [ -n "${NO_EXACT:-}" ] &&
          { [ "$4" = "${WORK}/${fixture}.vcf.gz" ] || [ -n "${DENSE:-}" ]; }; then
        # Deliberately bypass the producer to exercise bind's raw guard.
        mkdir "$8" || return 1
        tool somalier extract -d "$8" --sample-prefix "${10}" --sites "$6" -f "${12}" "$4" >/dev/null 2>&1 || return 1
        mv "$8"/*.somalier "$8/result.somalier" || return 1
        printf 'zeroed\t0\n'
        return 0
      elif [ "$1 $2" = "identity extract" ] && [ "$4" = "${WORK}/${fixture}.vcf.gz" ]; then
        # Plan and bind keep the original VCF and panel. Changing the
        # producer's only input must change the evidence bind checks.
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
    identity_env "run-${tag}"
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

# Plant a saved VCF anchor from the split extractor. The record belongs
# to other.vcf, but the counts came from exact.vcf under the same label.
# A normal retry with just the gVCF used to verify at all 1,200 sites.
saved_anchor_retry() (
  cd "$WORK" || return 1
  # shellcheck source=../scripts/lib/identity.sh
  . "${REPO}/scripts/lib/identity.sh"
  identity_somalier() { tool "$@"; }
  identity_env seed
  local saved="$WORK/saved" prior="$WORK/saved/genome/.owngenome-identity" next="$WORK/retry"
  mkdir -p "$saved/counts" "$next" || return 1
  identity_row "$SENT" "$saved/genome" "$saved/work" "$WORK/roster.txt" "$saved/none" "$saved/status.tsv" \
    vcf "$WORK/other.vcf.gz" "$WORK/other.vcf.gz.tbi" >"$saved/out" 2>"$saved/err" || return 1
  tool somalier extract -d "$saved/counts" --sample-prefix og.exact-0123456789abcdef0123456789abcdef- \
    --sites "$IDENTITY_SITES" -f "$IDENTITY_REF" "$WORK/exact.vcf.gz" >/dev/null 2>&1 || return 1
  cp "$saved/counts/"*.somalier "$prior/"*/*.somalier || return 1
  identity_env retry
  if identity_row "$SENT" "$next/genome" "$next/work" "$WORK/roster.txt" "$prior" "$next/status.tsv" \
      gvcf "$WORK/s1.g.vcf.gz" "$WORK/s1.g.vcf.gz.tbi" >"$next/out" 2>"$next/err"; then
    echo "saved anchor retry: n=$(n_of retry) status=$(status_of retry)"
    return 1
  fi
  [ "$(n_of retry)" = 1200 ] && [ ! -e "$next/status.tsv" ] && grep -q 'lacks extraction evidence' "$next/err"
)
if saved_anchor_retry; then
  pass "saved split extractor anchor refused on retry at 1200, no status"
else
  fail "saved split extractor anchor was not safely refused"
fi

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
# masking left out: refused, the VCF bound first or second.
for order in vcf-first gvcf-first; do
  first=""
  [ "$order" = vcf-first ] || first=1
  tag="markraw-${order}"
  if GVCF_FIRST=$first NO_EXACT=1 row "$tag" markdepth > /dev/null; then
    fail "exact- label without masking (${order}): bound as $(status_of "$tag")"
  else
    st=$( [ -f "${WORK}/${tag}/status.tsv" ] && status_of "$tag" || true)
    echo "exact- label without masking (${order}): refused, status=${st:-none}"
    if [ "$st" != verified ] && grep -q "the sketch of the VCF was not made exact" "${WORK}/${tag}/err"; then
      pass "a raw sketch under a label that starts with exact- is refused (${order}), never verified"
    else
      fail "exact- label without masking (${order}): status ${st:-none}: $(cat "${WORK}/${tag}/err")"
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
    elif [ -e "${WORK}/$tag/status.tsv" ] || ! grep -q 'ERROR: samplesheet row 1, column vcf: the somalier .* was made for another check' "${WORK}/$tag/err" ||
        [ ! -s "${WORK}/$tag/work/pairs-1.pairs.tsv" ]; then
      fail "mask $swap ($evidence) failed before the bind control"
    else
      pass "mask $swap ($evidence) refused at bind"
    fi
  done
done
for evidence in sketch pairs; do
  only=""
  [ "$evidence" = sketch ] || only=1
  tag="positive-$evidence"
  if GVCF_FIRST=1 PAIRS_ONLY=$only row "$tag" exact >/dev/null &&
      [ "$(n_of "$tag")" = 1200 ] && [ "$(status_of "$tag")" = verified ]; then
    pass "matched ($evidence) verified at 1200"
  else
    fail "matched ($evidence) control"
  fi
  tag="other-$evidence"
  if GVCF_FIRST=1 PAIRS_ONLY=$only row "$tag" other >/dev/null ||
      [ -e "${WORK}/$tag/status.tsv" ] || [ "$(n_of "$tag")" != 1200 ] ||
      ! grep -q 'not the same person' "${WORK}/$tag/err"; then
    fail "discordant ($evidence) control"
  else
    pass "discordant ($evidence) refused at 1200"
  fi
  tag="extract-$evidence"
  if GVCF_FIRST=1 MASK_SWAP=input PAIRS_ONLY=$only row "$tag" other >/dev/null ||
      [ -e "${WORK}/$tag/status.tsv" ] || [ "$(n_of "$tag")" != 1200 ] ||
      ! grep -q 'ERROR: samplesheet row 1, column vcf: the somalier .* was made for another check' "${WORK}/$tag/err"; then
    fail "wrong VCF input ($evidence) did not reach bind and refuse"
  else
    pass "wrong VCF input ($evidence) refused at bind at 1200, no status"
  fi
done
# One changed query allele at a site called hom-ref in both inputs.
sed 's/^chr1[[:space:]]120000[[:space:]].[[:space:]]A[[:space:]]G/chr1	120000	.	A	T/' "${WORK}/sites.vcf" > "${WORK}/altered.vcf"
# Plan and bind the discordant file, extracting the matching file only.
# Require a real table, a typed refusal at bind and no published status.
# Raw bypass also checks that an old token alone cannot mark a sketch.
for kind in gvcf bam cram; do
  case "$kind" in
    gvcf) ext=g.vcf.gz ;;
    *) ext=$kind ;;
  esac
  for evidence in sketch pairs; do
    only=""
    [ "$evidence" = sketch ] || only=1
    for trial in matched discordant swapped raw query bytes; do
      if [ "$trial" = bytes ] && [ "$kind" != gvcf ]; then continue; fi
      tag="$kind-$evidence-$trial"
      file="s1.$ext"
      case "$trial" in discordant|swapped) file="other.$ext" ;; esac
      rc=0
      DENSE="$kind" DENSE_FILE="$file" DENSE_TRIAL="$trial" PAIRS_ONLY="$only" row "$tag" exact >/dev/null || rc=$?
      where="${WORK}/$tag"
      if [ ! -s "$where/work/pairs-1.pairs.tsv" ] || [ "$(n_of "$tag")" != 1200 ]; then
        fail "$tag did not compare 1200 sites"
      elif [ "$trial" = matched ]; then
        if [ "$rc" = 0 ] && [ "$(status_of "$tag")" = verified ]; then
          pass "$tag verified at 1200"
        else
          fail "$tag did not verify"
        fi
      elif [ "$rc" = 0 ]; then
        fail "$tag accepted at 1200 status=$(status_of "$tag")"
      else
        reason="the somalier .* was made for another check"
        [ "$trial" != discordant ] || reason=".*not the same person"
        if [ ! -e "$where/status.tsv" ] &&
            grep -q "^ERROR: samplesheet row 1, column $kind: $reason" "$where/err"; then
          pass "$tag refused at bind at 1200, no status"
        else
          fail "$tag missing expected refusal"
        fi
      fi
    done
  done
done

# An existing raw sketch cannot be supplied for marking or reused by
# pointing extraction at a populated directory.
prefix=og-0123456789abcdef0123456789abcdef-
mkdir "${WORK}/raw"
tool somalier extract -d "${WORK}/raw" --sample-prefix "$prefix" --sites "${WORK}/sites.vcf" \
  -f "${WORK}/ref.fa" "${WORK}/exact.vcf.gz" >/dev/null 2>&1
raw=("${WORK}/raw/"*.somalier)
args=(--input "${WORK}/other.vcf.gz" --sites "${WORK}/sites.vcf" --prefix "$prefix")
if "$OG" identity exact-sketch "${args[@]}" --sketch "${raw[0]}" >"${WORK}/out" 2>"${WORK}/err" ||
    ! grep -q 'unknown verb' "${WORK}/err"; then
  fail "split producer still available"
else
  pass "split producer refused a real swapped sketch"
fi
if "$OG" identity extract "${args[@]}" --reference "${WORK}/ref.fa" --out-dir "${WORK}/raw" >"${WORK}/out" 2>"${WORK}/err" ||
    ! grep -q 'fresh sketch folder' "${WORK}/err" || [ ! -s "${raw[0]}" ]; then
  fail "existing raw sketch directory was reused or modified"
else
  pass "pre-existing sketch directory refused"
fi
# An actual failed extract, with a sentinel in its path and no index.
cp "${WORK}/depth.vcf.gz" "${WORK}/${SENT}.vcf.gz"
if row missing "$SENT" >/dev/null || ! grep -q 'somalier extract failed' "${WORK}/missing/err"; then
  fail "missing-index extract did not fail"
else
  pass "missing-index extract failed privately"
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
