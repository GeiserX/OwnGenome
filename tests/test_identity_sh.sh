#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# scripts/lib/identity.sh ties each input of a
# row to its sample (docs/design/sample-identity.md), with og identity and
# a fake somalier on PATH. The fake reads the person from a `##test_person`
# header line: extract writes it into the sketch, after the header somalier
# 0.3.7 writes (a version byte, the name's length, then the name: the
# prefix and the sample), and relate names each pair by the two sketches'
# stored names, as somalier does. relate refuses a call
# without --sites or with --unknown, and writes a pairs table in somalier 0.3.7's layout
# (relatedness 0.98 over 6,412 sites for one person, 0.05 for two, and 412
# sites when either is THIN; equal genotypes at 6,318 of the sites for one
# person and 2,000 for two), and logs each call's flags to RELATE_LOG. As
# somalier does, extract finds no site of a VCF whose contigs are named
# otherwise than the sites' (1 against chr1): its sketch has no het.
#
#   - a row's first input sets the anchor; a second input of the same person
#     is bound (status verified) and another person's is refused;
#   - a BAM whose read groups name two samples is refused (the
#     deepvariant/main.nf:73 case: DeepVariant would call them as one);
#   - a VCF whose one sample is another row's declared name is refused;
#   - relate runs as it is for every pair, never with --unknown; the
#     IDENTITY_ASSAY claim changes nothing, as coverage comes from the bytes;
#   - an input whose bytes are another format than its role says (a BAM
#     given as a CRAM) is refused before anything reads it;
#   - without a sites file, a one-input row under another sample's label
#     is not_checked with a shared row; a lone source has none;
#   - two people with one vendor label are both accepted, and the same
#     person under another row's vendor label is refused; two chips share
#     a placeholder with no comparison;
#   - a VCF that lists only its variant calls, on too few sites both
#     inputs called, is not_checked with a WARNING, never verified; a gVCF
#     on too few sites is refused unless OG_IDENTITY_UNVERIFIED=accept,
#     which the status then names (inconclusive_override); without a sites file
#     nothing is compared: a single input and a pairing are not_checked,
#     the pairing with a WARNING, another person's file too (nothing ran),
#     and a roster collision is still refused;
#   - a same-label file put in the input's place after somalier read it is
#     refused (bind's token), and nothing is bound;
#   - each status file holds a note, the status in words, whose head never
#     reads as another status's;
#   - the record folder is the owner's only, and no output line names a
#     sketch or the record folder;
#   - another reference put in place between somalier and the binding is
#     refused, as the token covers the reference;
#   - each sites file gets its own copy without chr in a shared work folder,
#     and og refuses a copy made from another panel than the run's;
#   - earlier records that cannot be copied or looked up (a slash after a
#     dead link among them), and a status that cannot be written, each fail
#     the row;
#   - the index given is the one htslib opens: one that is missing, or
#     behind another index already beside the file, fails the row; one given
#     through a link's parent is the one linked, and a file given as `.vcf`
#     has no second index name;
#   - identity_row takes each input as three words, so an input or an index
#     whose name holds '=' is bound whole;
#
# Needs og built for this machine (scripts/setup.sh --og, or OG=path/to/og).
# Without og the test is skipped with a note; with OG_REQUIRED set, the skip
# is a failure (the og-musl job of guard.yml sets it).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
OG_BIN=${OG:-${REPO}/bin/og}
# Some calls run in another folder, so a relative path is made absolute.
case "$OG_BIN" in
  /*) ;;
  */*) OG_BIN="${PWD}/${OG_BIN}" ;;
  *) OG_BIN=$(command -v "$OG_BIN" || echo "$OG_BIN") ;; # before PATH changes
esac
if ! "$OG_BIN" --tree-hash >/dev/null 2>&1; then
  if [ -n "${OG_REQUIRED:-}" ]; then
    echo "FAIL: og is not built (scripts/setup.sh --og), and OG_REQUIRED is set"
    exit 1
  fi
  echo "SKIP: og is not built (scripts/setup.sh --og)"
  exit 0
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

mkdir -p "${WORK}/bin"
# Not a link: bin/og finds its binary beside the path it is called by.
printf '#!/usr/bin/env bash\nexec %q "$@"\n' "$OG_BIN" > "${WORK}/bin/og"
chmod +x "${WORK}/bin/og"
cat > "${WORK}/bin/somalier" <<'FAKE'
#!/usr/bin/env bash
set -euo pipefail
person() { gzip -dcf "$1" | awk -F= '/^##test_person=/ { print $2; exit }'; }
# FAKE_FAIL=extract or relate: that call fails, as a broken input would.
[ "${FAKE_FAIL:-}" != "$1" ] || { echo "fake somalier: ${1} failed" >&2; exit 1; }
case "$1" in
  extract)
    shift; dir="" input="" prefix="" sites="" ref=""
    while [ $# -gt 0 ]; do
      case "$1" in -d) dir=$2; shift 2 ;; --sample-prefix) prefix=$2; shift 2 ;; --sites) sites=$2; shift 2 ;; -f) ref=$2; shift 2 ;; *) input=$1; shift ;; esac
    done
    first() { gzip -dcf "$1" 2>/dev/null | awk -F'\t' '!/^#/ { print $1; exit }' || true; }
    in_chrom=$(first "$input") site_chrom=$(first "$sites")
    mkdir -p "$dir"
    # As somalier 0.3.7 does: SOMALIER_SAMPLE_NAME names a BAM's sketch; a
    # VCF's is named after its sample column, and the prefix goes only
    # inside the sketch.
    sm=$(gzip -dcf "$input" | awk -F'\t' '/^#CHROM/ { print $10; exit }')
    [ -n "$sm" ] || sm=${SOMALIER_SAMPLE_NAME:?}
    [ -n "$prefix" ] || { echo "fake somalier: extract without --sample-prefix" >&2; exit 2; }
    case "$in_chrom" in chr[0-9XY]* | [0-9XY] | [0-9][0-9]) ;; *) in_chrom="" ;; esac
    in_chr=no site_chr=no
    case "$in_chrom" in chr*) in_chr=yes ;; esac
    case "$site_chrom" in chr*) site_chr=yes ;; esac
    if [ -n "$in_chrom" ] && [ -n "$site_chrom" ] && [ "$in_chr" != "$site_chr" ]; then
      body=NOSITES
    else
      body=$(person "$input")
    fi
    stored="${prefix}${sm}"
    # somalier 0.3.7's layout, so og identity exact-sketch can read it: the
    # header, the sites file's autosome, X and Y counts (every test site is
    # on an autosome), and 12 bytes of counts per site. The first site's
    # counts carry the person, as text; exact-sketch zeroes them when the
    # VCF holds no exact call there.
    nsites=$(gzip -dcf "$sites" | grep -vc '^#' || true)
    {
      printf '\002'; printf "\\$(printf '%03o' "${#stored}")"; printf '%s' "$stored"
      printf "\\$(printf '%03o' "$nsites")\\000\\000\\000\\000\\000"
      if [ "$nsites" -gt 0 ]; then printf '%-12.12s' "$body"; fi
      for ((i = 1; i < nsites; i++)); do printf '%-12s' ''; done
    } > "${dir}/${sm}.somalier"
    # FAKE_SHORT=1: the sketch ends inside its header, as a broken write
    # would leave it; og identity exact-sketch cannot read it.
    if [ -n "${FAKE_SHORT:-}" ]; then head -c 5 "${dir}/${sm}.somalier" > "${dir}/x" && mv "${dir}/x" "${dir}/${sm}.somalier"; fi
    # Another file put in the input's place, or another reference in the
    # reference's, once it was read.
    [ -z "${SWAP_AFTER_EXTRACT:-}" ] || cp "$SWAP_AFTER_EXTRACT" "$input"
    [ -z "${SWAP_REF_AFTER_EXTRACT:-}" ] || cp "$SWAP_REF_AFTER_EXTRACT" "$ref" ;;
  relate)
    shift
    # og never asks for --unknown: an absent call is not hom-ref.
    [ "$1" != --unknown ] || { echo "fake somalier: relate --unknown: $*" >&2; exit 2; }
    # relate needs the sites file, which says which sites store REF as B.
    [ "$1" = --sites ] && [ -e "$2" ] || { echo "fake somalier: relate without --sites: $*" >&2; exit 2; }
    shift 2
    echo "relate plain" >> "${RELATE_LOG:?}"
    set -- relate "$@"
    [ "$2" = -o ] || { echo "fake somalier: unexpected relate call: $*" >&2; exit 2; }
    # The name a sketch stores, and what follows it.
    stored() { dd if="$1" bs=1 skip=2 count="$(od -An -tu1 -j1 -N1 "$1" | tr -d ' ')" 2>/dev/null; }
    body() { tail -c +"$(( $(od -An -tu1 -j1 -N1 "$1" | tr -d ' ') + 9 ))" "$1" | tr -d ' \000'; }
    a=$(body "$4") b=$(body "$5") na=$(stored "$4") nb=$(stored "$5") rel=0.05 n=6412 hets=2000 shared=1000 ibs2=2000
    [ "$a" != "$b" ] || { rel=0.98; shared=1990; ibs2=6318; }
    case "$a $b" in *THIN*) n=412 ibs2=405 ;; esac
    case "$a $b" in *NOSITES*) hets=0 shared=0 n=17766 ;; esac
    printf '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n' > "${3}pairs.tsv"
    printf '%s\t%s\t%s\t0\t%s\t0.9\t%s\t2000\t4000\t%s\t900\t900\t890\t%s\t0\t200\t-1\n' "$na" "$nb" "$rel" "$ibs2" "$hets" "$shared" "$n" >> "${3}pairs.tsv" ;;
  *) echo "fake somalier: unexpected call: $*" >&2; exit 2 ;;
esac
FAKE
chmod +x "${WORK}/bin/somalier"
export PATH="${WORK}/bin:${PATH}"
export RELATE_LOG="${WORK}/relate.log"
: > "$RELATE_LOG"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tG\t.\t.\t.\n' > "${WORK}/sites.vcf.gz"
: > "${WORK}/ref.fa"

# vcf FILE LABEL PERSON: a one-sample VCF named LABEL, of PERSON.
vcf() {
  printf '##fileformat=VCFv4.2\n##test_person=%s\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\nchr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' "$3" "$2" > "$1"
}
# gvcf FILE LABEL PERSON: the same with a reference block, which makes its
# bytes a gVCF (og reads the format from the bytes, not the role).
gvcf() {
  vcf "$@"
  printf 'chr1\t2\t.\tA\t<*>\t.\t.\tEND=9\tGT\t0/0\n' >> "$1"
}
# bam FILE SM...: a BAM (gzip, as og reads BGZF) whose read groups name SM.
bam() {
  local f=$1 text n
  shift
  text=$(printf '@HD\tVN:1.6\n'; for sm in "$@"; do printf '@RG\tID:%s\tSM:%s\n' "$sm" "$sm"; done)
  text="${text}"$'\n'
  n=${#text}
  { printf 'BAM\001'; printf '%b' "\\0$(printf '%03o' $((n % 256)))\\0$(printf '%03o' $((n / 256)))\\0000\\0000"; printf '%s' "$text"; } | gzip -c > "$f"
}

# row NAME SAMPLE [ROSTER_LINES] -- ROLE FILE INDEX...: identity_row in a fresh
# task folder over the genome folder G; sets OUT, RC and TASK.
G="${WORK}/genome"
mkdir -p "$G"
row() {
  local sample=$1 roster=$2
  shift 3
  TASK=$(mktemp -d "${WORK}/task.XXXXXX")
  printf '%s\n' "$roster" > "${TASK}/roster.txt"
  set +e
  OUT=$(cd "$TASK" && IDENTITY_SITES=${SITES-"${WORK}/sites.vcf.gz"} IDENTITY_REF="${WORK}/ref.fa" IDENTITY_RUN=test \
    bash -c '. "$1"; shift; identity_row "$@"' _ "${REPO}/scripts/lib/identity.sh" \
    "$sample" "$G" "${TASK}/work" "${TASK}/roster.txt" "${PRIOR:-${TASK}/no-prior}" "${STATUS:-${TASK}/status.tsv}" "$@" 2>&1)
  RC=$?
  set -e
}
status_of() { awk -F'\t' '$1 == "identity" { print $2 }' "${TASK}/status.tsv"; }
note_of() { awk -F'\t' '$1 == "note" { print $2 }' "${TASK}/status.tsv"; }
# words STATUS: the note og writes for STATUS (bind's note line).
words() {
  case "$1" in
    verified) echo "verified: somalier's genotypes show the sample's inputs are one person" ;;
    not_checked) echo "NOT CHECKED: the genotypes were not compared, or too few sites were to tell; only the labels were read. Without somalier's sites file, install it (setup.sh --sample-qc-data) and pass --somalier_sites (SOMALIER_SITES for the scripts); for a VCF that lists only its variant calls, give the gVCF, BAM or CRAM for a full check" ;;
    inconclusive_override) echo "INCONCLUSIVE, accepted under the override: the genotype check could not tie the inputs to one person, and the run was told to accept them (--allow_unverified_identity, OG_IDENTITY_UNVERIFIED=accept for the scripts)" ;;
  esac
}
ALL_OUT=""
note() { ALL_OUT="${ALL_OUT}${OUT}"$'\n'; }

# --- a BAM+VCF row of one person, then another person's VCF -------------------
bam "${WORK}/s1.bam" HG002
vcf "${WORK}/s1.vcf" HG002 P1
# The BAM's sketch: the fake reads the person from the gzip text.
{ gzip -dc "${WORK}/s1.bam"; printf '##test_person=P1\n'; } | gzip -c > "${WORK}/s1p.bam"
row S1 "S1" -- bam "${WORK}/s1p.bam" "" vcf "${WORK}/s1.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = verified ] && [ "$(note_of)" = "$(words verified)" ] &&
   grep -q "NOTICE: samplesheet row 1, column bam: the file's label is new; it is kept as an alias of the row's sample" <<<"$OUT"; then
  pass "a BAM+VCF row of one person is bound, its vendor label logged as an alias"
else
  fail "BAM+VCF of one person: rc=${RC}: ${OUT}"
fi
# owner_only DIR: DIR's mode is exactly 0700.
owner_only() { [ -n "$(find "$1" -maxdepth 0 -type d -perm 700)" ]; }
if owner_only "${G}/.owngenome-identity" && [ -f "${G}/.owngenome-identity/S1/binding.json" ] &&
   ls "${G}/.owngenome-identity/S1/"bam-*.somalier >/dev/null 2>&1; then
  pass "the record and the anchor's sketch sit in a folder only the owner can read"
else
  fail "the private folder: $(ls -la "${G}/.owngenome-identity/S1" 2>&1)"
fi
vcf "${WORK}/s1-other.vcf" HG002 P9
row S1 "S1" -- vcf "${WORK}/s1-other.vcf" ""; note
if [ "$RC" -ne 0 ] && grep -q "ERROR: samplesheet row 1, column vcf: the file is not the same person as the row's first input (relatedness 0.05 over 6,412 sites; 0.9 needed)" <<<"$OUT"; then
  pass "another person's VCF under the sample's own label is refused"
else
  fail "another person's VCF: rc=${RC}: ${OUT}"
fi

# --- the metric per pair type ---------------------------------------------------
if [ "$(cat "$RELATE_LOG")" = $'relate plain\nrelate plain' ]; then
  pass "a VCF is related to the BAM's anchor as it is, once, at the sites both called"
else
  fail "relate flags for BAM then VCF: $(cat "$RELATE_LOG")"
fi
: > "$RELATE_LOG"
gvcf "${WORK}/s1.g.vcf" HG002 P1
row S1 "S1" -- gvcf "${WORK}/s1.g.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(cat "$RELATE_LOG")" = 'relate plain' ]; then
  pass "a gVCF is related to the BAM's anchor as it is"
else
  fail "gVCF against the BAM: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi
: > "$RELATE_LOG"
vcf "${WORK}/s1.exome.vcf" HG002 P1
printf 'chr2\t1\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n' >> "${WORK}/s1.exome.vcf"  # a file not bound yet
IDENTITY_ASSAY=exome row S1 "S1" -- vcf "${WORK}/s1.exome.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(cat "$RELATE_LOG")" = 'relate plain' ] && [ "$(status_of)" = verified ]; then
  pass "a VCF said to be an exome is compared as its bytes say, the same as without the claim"
else
  fail "exome claim: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi

# --- the role a column claims is checked against the bytes first ---------------
: > "$RELATE_LOG"
cp "${WORK}/s1p.bam" "${WORK}/s1-as.cram"
row S1 "S1" -- cram "${WORK}/s1-as.cram" ""; note
if [ "$RC" -ne 0 ] && [ ! -s "$RELATE_LOG" ] && [ -z "$(find "${TASK}" -name 'og-identity-*.log')" ] &&
   grep -q "samplesheet row 1, column cram: the file was given as a CRAM, but its bytes are a BAM; nothing was bound" <<<"$OUT"; then
  pass "a BAM given as a CRAM is refused before anything reads it"
else
  fail "a BAM given as a CRAM: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi

# --- read groups of two samples (DeepVariant would call them as one) ----------
bam "${WORK}/two.bam" HG002 HG003
row S2 "S2" -- bam "${WORK}/two.bam" ""; note
if [ "$RC" -ne 0 ] && grep -q "samplesheet row 1, column bam: the file has read groups for 2 samples" <<<"$OUT" &&
   ! grep -q HG00 <<<"$OUT" &&
   [ ! -e "${G}/.owngenome-identity/S2" ]; then
  pass "a BAM whose read groups name two samples is refused, and nothing is recorded"
else
  fail "two-sample BAM: rc=${RC}: ${OUT}"
fi

# --- transposed rows -----------------------------------------------------------
vcf "${WORK}/b.vcf" A P2
row B "$(printf 'A\nB')" -- vcf "${WORK}/b.vcf" ""; note
if [ "$RC" -ne 0 ] && grep -q "ERROR: samplesheet row 2, column vcf: the file names the sample of samplesheet row 1, another row here" <<<"$OUT"; then
  pass "a VCF naming another row's declared sample is refused"
else
  fail "transposed VCF: rc=${RC}: ${OUT}"
fi

# --- one vendor placeholder on two people's kits -------------------------------
vcf "${WORK}/v1.vcf" sample1 PV1
row V1 "V1" -- vcf "${WORK}/v1.vcf" ""; note
vcf "${WORK}/v2.vcf" sample1 PV2
row V2 "V2" -- vcf "${WORK}/v2.vcf" ""; note
if [ "$RC" -eq 0 ] && grep -q "the file's label is also a label of a sample bound in an earlier run, which carries the same label; the genotypes show two people" <<<"$OUT"; then
  pass "two people with the same vendor label are both accepted"
else
  fail "shared vendor label, two people: rc=${RC}: ${OUT}"
fi
vcf "${WORK}/v3.vcf" sample1 PV1
row V3 "V3" -- vcf "${WORK}/v3.vcf" ""; note
if [ "$RC" -ne 0 ] && grep -q "the file is the same person as a sample bound in an earlier run" <<<"$OUT"; then
  pass "the same person under another sample's vendor label is refused"
else
  fail "shared vendor label, same person: rc=${RC}: ${OUT}"
fi

# chip VCF FILE LABEL PERSON: a chip-to-vcf output named LABEL.
chip() { vcf "$1" "$2" "$3"; sed -i.bak '1a\
##source=OwnGenome-chip-to-vcf
' "$1"; rm -f "$1.bak"; }
chip "${WORK}/c1.vcf" chip1 PC1
row C1 "C1" -- vcf "${WORK}/c1.vcf" ""; note
chip "${WORK}/c2.vcf" chip1 PC2
: > "$RELATE_LOG"
row C2 "C2" -- vcf "${WORK}/c2.vcf" ""; note
if [ "$RC" -eq 0 ] && [ ! -s "$RELATE_LOG" ] && grep -q "both are chips" <<<"$OUT"; then
  pass "two chips with one placeholder share it with no comparison"
else
  fail "two chips: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi

# --- too few sites, and the override --------------------------------------------
vcf "${WORK}/t1.vcf" T T
vcf "${WORK}/t2v.vcf" T THIN
printf '##x=1\n' >> "${WORK}/t2v.vcf"
row T "T" -- vcf "${WORK}/t1.vcf" "" vcf "${WORK}/t2v.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = not_checked ] && [ "$(note_of)" = "$(words not_checked)" ] &&
   grep -q "WARNING: samplesheet row 1, column vcf: the file was not checked against the row's first input: a VCF lists only its variant calls, so og compares it only at the sites both inputs called, and they share 412 of the 1,000 a check needs" <<<"$OUT" &&
   grep -q "Give the gVCF, BAM or CRAM for a full check." <<<"$OUT"; then
  pass "a VCF on too few sites both inputs called is not_checked with the WARNING, never verified"
else
  fail "thin VCF pair: rc=${RC}/$(status_of): ${OUT}"
fi
bam "${WORK}/tb.bam" TB
{ gzip -dc "${WORK}/tb.bam"; printf '##test_person=TB\n'; } | gzip -c > "${WORK}/tbp.bam"
gvcf "${WORK}/t2.vcf" TB THIN
row TB "TB" -- bam "${WORK}/tbp.bam" "" gvcf "${WORK}/t2.vcf" ""; note
if [ "$RC" -ne 0 ] && grep -q "too few shared sites (412 of 1,000 needed)" <<<"$OUT"; then
  pass "a gVCF on too few shared sites is refused"
else
  fail "thin gVCF pair: rc=${RC}: ${OUT}"
fi
OG_IDENTITY_UNVERIFIED=accept row TB "TB" -- gvcf "${WORK}/t2.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = inconclusive_override ] && [ "$(note_of)" = "$(words inconclusive_override)" ] &&
   grep -q 'identity override' <<<"$OUT"; then
  pass "the override accepts it, and the status names the override"
else
  fail "thin pair with the override: rc=${RC}: ${OUT}"
fi

# --- a VCF whose contigs are named 1, 2 ... rather than chr1, chr2 ... ------------
# The pipeline's input checks rename them later; the sketch must find them
# now, on a copy of the sites with chr dropped.
bam "${WORK}/k.bam" K
{ gzip -dc "${WORK}/k.bam"; printf '##test_person=PK\n'; } | gzip -c > "${WORK}/kp.bam"
vcf "${WORK}/k.vcf" K PK
sed -i.bak $'s/^chr1\t/1\t/' "${WORK}/k.vcf"; rm -f "${WORK}/k.vcf.bak"
row K "K" -- bam "${WORK}/kp.bam" "" vcf "${WORK}/k.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = verified ] && grep -qh $'^1\t1\t' "${TASK}"/work/sites-nochr-*.vcf; then
  pass "a VCF with contigs named 1 rather than chr1 is sketched on the sites without chr, and verified"
else
  fail "chr-less VCF: rc=${RC}, $(status_of): ${OUT}"
fi
# rv41: a second sites file in the same work folder gets its own copy; the
# first one's copy is never read for it. og refuses a copy of another panel.
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t2\t.\tC\tT\t.\t.\t.\n' > "${WORK}/sites2.vcf.gz"
W2=$(mktemp -d "${WORK}/w2.XXXXXX")
set +e
OUT=$(bash -c '. "$1"; shift; IDENTITY_SITES=$1 identity_sites_for vcf "$3" "$4" > /dev/null &&
  IDENTITY_SITES=$2 identity_sites_for vcf "$3" "$4"' _ "${REPO}/scripts/lib/identity.sh" \
  "${WORK}/sites.vcf.gz" "${WORK}/sites2.vcf.gz" "${WORK}/k.vcf" "$W2" 2>&1)
RC=$?
set -e
if [ "$RC" -eq 0 ] && grep -q $'^1\t2\t' "$OUT" && [ "$(find "$W2" -name 'sites-nochr-*.vcf' | wc -l | tr -d ' ')" -eq 2 ]; then
  pass "each sites file gets its own copy without chr in a shared work folder"
else
  fail "the normalized sites copy of a second panel: rc=${RC}: ${OUT}"
fi
set +e
OUT=$(og identity plan --genome-dir "$G" --sample K --role vcf --input "${WORK}/k.vcf" \
  --sites "${WORK}/sites2.vcf.gz" --extract-sites "$(grep -l $'^1\t1\t' "$W2"/sites-nochr-*.vcf)" 2>&1)
RC=$?
set -e
if [ "$RC" -ne 0 ] && grep -q "is not the run's sites file" <<<"$OUT"; then
  pass "og refuses a sites copy made from another panel than the run's"
else
  fail "a sites copy of another panel: rc=${RC}: ${OUT}"
fi

# --- no sites file: labels only, nothing refused that never ran ------------------
vcf "${WORK}/n1.vcf" N P5
SITES="" row N "N" -- vcf "${WORK}/n1.vcf" ""; note
first_rc=$RC first_status=$(status_of) first_note=$(note_of) first_file=$(cat "${TASK}/status.tsv")
gvcf "${WORK}/n2.vcf" N P5
SITES="" row N "N" -- gvcf "${WORK}/n2.vcf" ""; note
if [ "$first_rc" -eq 0 ] && [ "$first_status" = not_checked ] && [ "$first_note" = "$(words not_checked)" ] &&
   [ "$RC" -eq 0 ] && [ "$(status_of)" = not_checked ] && [ "$(note_of)" = "$(words not_checked)" ] &&
   grep -q "WARNING: samplesheet row 1, column gvcf: the file was not checked against the row's first input: the run has no somalier sites file" <<<"$OUT" &&
   grep -q -- "--sample-qc-data) and pass it with --somalier_sites (SOMALIER_SITES for the scripts)" <<<"$OUT"; then
  pass "without a sites file one input is not_checked, and a pairing is accepted as not_checked with the WARNING"
else
  fail "no sites file: first ${first_rc}/${first_status}, then rc=${RC}/$(status_of): ${OUT}"
fi
: > "$RELATE_LOG"
vcf "${WORK}/n3.vcf" N P6
SITES="" row N "N" -- vcf "${WORK}/n3.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = not_checked ] && [ ! -s "$RELATE_LOG" ]; then
  pass "without a sites file nothing runs, so even another person's file is not refused, only not checked"
else
  fail "no sites file, another person: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi
# One input under a label samples of earlier runs hold (V1 and V2, outside
# this roster): the pairing is not checked, and the status file says the row
# is paired, so the run warns for it; the lone source N above is not.
vcf "${WORK}/v5.vcf" sample1 PV3
SITES="" row V5 "V5" -- vcf "${WORK}/v5.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = not_checked ] && grep -qx $'inputs\t1' "${TASK}/status.tsv" &&
   grep -qx $'shared\tyes' "${TASK}/status.tsv" && ! grep -q '^shared' <<<"$first_file" &&
   grep -q "WARNING: samplesheet row 1, column vcf: the file was not checked against a sample bound in an earlier run, which carries the same label" <<<"$OUT"; then
  pass "without a sites file a one-input row under another sample's label is not_checked and marked shared"
else
  fail "no sites file, shared label: rc=${RC}: $(cat "${TASK}/status.tsv" 2>&1) ${OUT}"
fi
vcf "${WORK}/n4.vcf" M P5
SITES="" row N "$(printf 'N\nM')" -- vcf "${WORK}/n4.vcf" ""; note
if [ "$RC" -ne 0 ] && grep -q "ERROR: samplesheet row 1, column vcf: the file names the sample of samplesheet row 2, another row here" <<<"$OUT"; then
  pass "without a sites file the label rules still refuse a roster collision"
else
  fail "no sites file, roster collision: rc=${RC}: ${OUT}"
fi

# --- an anchor bound without the sites file, then a run with it ------------------
# No pairing is let through without a comparison. The anchor's input given
# again (here after the other input) is bound first and sketched, and the
# other input is compared with it; without it the pairing needs the override.
vcf "${WORK}/u1.vcf" U P10
SITES="" row U "U" -- vcf "${WORK}/u1.vcf" ""; note
gvcf "${WORK}/u2.vcf" U P10
row U "U" -- gvcf "${WORK}/u2.vcf" ""; note
if [ "$RC" -ne 0 ] && grep -qF "the first input of samplesheet row 1 was bound in a run without somalier's sites file, so it has no sketch. Give the first input of samplesheet row 1 again on its row" <<<"$OUT" &&
   ! grep -q 'u2.vcf' "${G}/.owngenome-identity/U/binding.json"; then
  pass "with the sites file, an input paired with an anchor that has no sketch is refused"
else
  fail "an anchor without a sketch, its input not given: rc=${RC}: ${OUT}"
fi
OG_IDENTITY_UNVERIFIED=accept row U "U" -- gvcf "${WORK}/u2.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = inconclusive_override ]; then
  pass "the override accepts that pairing as inconclusive, never as verified"
else
  fail "an anchor without a sketch, under the override: rc=${RC}/$(status_of): ${OUT}"
fi
row U "U" -- gvcf "${WORK}/u2.vcf" "" vcf "${WORK}/u1.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = verified ] && ls "${G}/.owngenome-identity/U/"vcf-*.somalier >/dev/null 2>&1; then
  pass "the anchor's input given again is bound first and sketched, and the other input is verified against it"
else
  fail "an anchor without a sketch, its input given again: rc=${RC}/$(status_of): ${OUT}"
fi

# --- evidence tied to the bytes plan read ----------------------------------------
# A same-label file put in the input's place after somalier read it: the pairs
# table says one person, the file bind would stamp is another person's.
vcf "${WORK}/sw.vcf" SW P5
row SW "SW" -- vcf "${WORK}/sw.vcf" ""; note
vcf "${WORK}/sw2.vcf" SW P5
printf '##x=1\n' >> "${WORK}/sw2.vcf"
vcf "${WORK}/sw-other.vcf" SW P6
printf '##x=1\n' >> "${WORK}/sw-other.vcf"
SWAP_AFTER_EXTRACT="${WORK}/sw-other.vcf" row SW "SW" -- vcf "${WORK}/sw2.vcf" ""; note
if [ "$RC" -ne 0 ] && grep -q "ERROR: samplesheet row 1, column vcf: the file, the somalier sites file or a record it is compared with changed while it was being checked; nothing was bound" <<<"$OUT" &&
   ! grep -q 'sw2.vcf' "${G}/.owngenome-identity/SW/binding.json"; then
  pass "a same-label file replaced between somalier and the binding is refused, and nothing is bound"
else
  fail "a file replaced after extract: rc=${RC}: ${OUT}"
fi
# The same file left alone is bound.
vcf "${WORK}/sw2.vcf" SW P5
printf '##x=1\n' >> "${WORK}/sw2.vcf"
row SW "SW" -- vcf "${WORK}/sw2.vcf" ""; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = verified ]; then
  pass "the same file, left alone, is bound"
else
  fail "the same file left alone: rc=${RC}: ${OUT}"
fi

# Another reference put in place between somalier and the binding: the
# sketch was read against the old one, so the token no longer holds.
vcf "${WORK}/rf.vcf" RF P7
row RF "RF" -- vcf "${WORK}/rf.vcf" ""; note
vcf "${WORK}/rf2.vcf" RF P7
printf '##x=1\n' >> "${WORK}/rf2.vcf"
printf '>chr1\nACGT\n' > "${WORK}/ref-other.fa"
cp "${WORK}/ref.fa" "${WORK}/ref-kept.fa"
SWAP_REF_AFTER_EXTRACT="${WORK}/ref-other.fa" row RF "RF" -- vcf "${WORK}/rf2.vcf" ""; note
cp "${WORK}/ref-kept.fa" "${WORK}/ref.fa"
if [ "$RC" -ne 0 ] && grep -q "ERROR: samplesheet row 1, column vcf: the file, the somalier sites file or a record it is compared with changed while it was being checked; nothing was bound" <<<"$OUT" &&
   ! grep -q 'rf2.vcf' "${G}/.owngenome-identity/RF/binding.json"; then
  pass "a reference replaced between somalier and the binding is refused, and nothing is bound"
else
  fail "a reference replaced after extract: rc=${RC}: ${OUT}"
fi

# --- file names that hold '=' ----------------------------------------------------
# Each input is three words, so a name with '=' is neither cut nor split.
vcf "${WORK}/eq=lab.vcf" EQ P8
: > "${WORK}/eq=lab.vcf.idx=1.tbi"
row EQ "EQ" -- vcf "${WORK}/eq=lab.vcf" "${WORK}/eq=lab.vcf.idx=1.tbi"; note
if [ "$RC" -eq 0 ] && [ "$(status_of)" = single_source ] && [ -L "${WORK}/eq=lab.vcf.tbi" ] &&
   grep -q 'eq=lab.vcf"' "${G}/.owngenome-identity/EQ/binding.json"; then
  pass "an input and an index whose names hold '=' are bound whole"
else
  fail "a name with '=': rc=${RC}: ${OUT}"
fi

# A help word in a value must not turn a swapped input into a successful
# usage request. The second row supplies a VCF labelled for the first.
vcf "${WORK}/transposed.vcf" OTHER P
for sample in -h --help; do
  SITES="" row "$sample" "$(printf 'OTHER\n%s' "$sample")" -- vcf "${WORK}/transposed.vcf" ""
  if [ "$RC" -ne 0 ] && [ ! -e "${TASK}/status.tsv" ] && grep -q 'sample of samplesheet row 1' <<<"$OUT"; then
    pass "a help-like value cannot bypass the transposed-row refusal"
  else
    fail "transposed input under a help-like value"
  fi
done

# Bad successful replies must never become a status or appear in a log.
for mode in plan bind; do
  for payload in 'usage: QZBAD' $'label\tQZBAD\nverdict\tdeclared\nkind\tvcf' $'status\tverified'; do
    task=$(mktemp -d "${WORK}/reply.XXXXXX")
    if (
      . "${REPO}/scripts/lib/identity.sh"
      identity_og() {
        if [ "$2" = "$mode" ]; then printf '%s\n' "$payload"; else og "$@"; fi
      }
      IDENTITY_SITES=""
      identity_row OTHER "$task" "$task/work" "" "$task/none" "$task/status" vcf "${WORK}/transposed.vcf" ""
    ) > "$task/out" 2>&1 || [ -e "$task/status" ] || grep -q QZBAD "$task/out" ||
        ! grep -q "invalid identity $mode reply" "$task/out"; then
      fail "invalid $mode reply was not refused privately"
    else
      pass "invalid $mode reply refused before status"
    fi
  done
done

# --- the sentinel: no line and no log names the sample or its label -------------
# Every refusal and notice of og identity and identity.sh that a row can
# reach, run with samples and labels that all carry one token. Nothing they
# print, and no log they write in the task folder, may hold it: a message
# names the samplesheet row and column. SENT_OUT gathers what each prints and
# the logs it leaves.
SENT=QZSENT7
SENT_OUT=""
sent() {
  local f
  SENT_OUT="${SENT_OUT}${OUT}"$'\n'
  for f in "${TASK}"/work/*.log; do
    if [ -e "$f" ]; then SENT_OUT="${SENT_OUT}$(cat "$f")"$'\n'; fi
  done
}
bam "${WORK}/q1.bam" "${SENT}K"
{ gzip -dc "${WORK}/q1.bam"; printf '##test_person=Q1\n'; } | gzip -c > "${WORK}/q1p.bam"
vcf "${WORK}/q1.vcf" "${SENT}K" Q1
row "${SENT}S" "${SENT}S" -- bam "${WORK}/q1p.bam" "" vcf "${WORK}/q1.vcf" ""; sent
vcf "${WORK}/q1-other.vcf" "${SENT}K" Q9
row "${SENT}S" "${SENT}S" -- vcf "${WORK}/q1-other.vcf" ""; sent
cp "${WORK}/q1p.bam" "${WORK}/q1-as.cram"
row "${SENT}S" "${SENT}S" -- cram "${WORK}/q1-as.cram" ""; sent
bam "${WORK}/q2.bam" "${SENT}A" "${SENT}B"
row "${SENT}2" "${SENT}2" -- bam "${WORK}/q2.bam" ""; sent
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%sA\t%sB\nchr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/1\n' \
  "$SENT" "$SENT" > "${WORK}/q-two.vcf"
row "${SENT}3" "${SENT}3" -- vcf "${WORK}/q-two.vcf" ""; sent
vcf "${WORK}/q-swap.vcf" "${SENT}A" Q2
row "${SENT}B" "$(printf '%sA\n%sB' "$SENT" "$SENT")" -- vcf "${WORK}/q-swap.vcf" ""; sent
vcf "${WORK}/qv1.vcf" "${SENT}L" QV1
row "${SENT}V1" "${SENT}V1" -- vcf "${WORK}/qv1.vcf" ""; sent
vcf "${WORK}/qv2.vcf" "${SENT}L" QV2
row "${SENT}V2" "${SENT}V2" -- vcf "${WORK}/qv2.vcf" ""; sent
vcf "${WORK}/qv3.vcf" "${SENT}L" QV1
row "${SENT}V3" "${SENT}V3" -- vcf "${WORK}/qv3.vcf" ""; sent
chip "${WORK}/qc1.vcf" "${SENT}C" QC1
row "${SENT}C1" "${SENT}C1" -- vcf "${WORK}/qc1.vcf" ""; sent
chip "${WORK}/qc2.vcf" "${SENT}C" QC2
row "${SENT}C2" "${SENT}C2" -- vcf "${WORK}/qc2.vcf" ""; sent
vcf "${WORK}/qt1.vcf" "${SENT}T" QT
vcf "${WORK}/qt2.vcf" "${SENT}T" THIN
printf '##x=1\n' >> "${WORK}/qt2.vcf"
row "${SENT}T" "${SENT}T" -- vcf "${WORK}/qt1.vcf" "" vcf "${WORK}/qt2.vcf" ""; sent
bam "${WORK}/qtb.bam" "${SENT}TB"
{ gzip -dc "${WORK}/qtb.bam"; printf '##test_person=QTB\n'; } | gzip -c > "${WORK}/qtbp.bam"
gvcf "${WORK}/qt3.vcf" "${SENT}TB" THIN
row "${SENT}TB" "${SENT}TB" -- bam "${WORK}/qtbp.bam" "" gvcf "${WORK}/qt3.vcf" ""; sent
OG_IDENTITY_UNVERIFIED=accept row "${SENT}TB" "${SENT}TB" -- gvcf "${WORK}/qt3.vcf" ""; sent
vcf "${WORK}/qn1.vcf" "${SENT}N" QN
SITES="" row "${SENT}N" "${SENT}N" -- vcf "${WORK}/qn1.vcf" ""; sent
gvcf "${WORK}/qn2.vcf" "${SENT}N" QN
SITES="" row "${SENT}N" "${SENT}N" -- gvcf "${WORK}/qn2.vcf" ""; sent
vcf "${WORK}/qv5.vcf" "${SENT}L" QV5
SITES="" row "${SENT}V5" "${SENT}V5" -- vcf "${WORK}/qv5.vcf" ""; sent
row "${SENT}N" "${SENT}N" -- gvcf "${WORK}/qn2.vcf" ""; sent
vcf "${WORK}/qw.vcf" "${SENT}W" QW
row "${SENT}W" "${SENT}W" -- vcf "${WORK}/qw.vcf" ""; sent
vcf "${WORK}/qw2.vcf" "${SENT}W" QW
printf '##x=1\n' >> "${WORK}/qw2.vcf"
vcf "${WORK}/qw-other.vcf" "${SENT}W" QX
printf '##x=1\n' >> "${WORK}/qw-other.vcf"
SWAP_AFTER_EXTRACT="${WORK}/qw-other.vcf" row "${SENT}W" "${SENT}W" -- vcf "${WORK}/qw2.vcf" ""; sent
vcf "${WORK}/qf.vcf" "${SENT}F" QF
FAKE_FAIL=extract row "${SENT}F" "${SENT}F" -- vcf "${WORK}/qf.vcf" ""; sent
row "${SENT}F" "${SENT}F" -- vcf "${WORK}/qf.vcf" ""; sent
vcf "${WORK}/qf2.vcf" "${SENT}F" QF
printf '##x=1\n' >> "${WORK}/qf2.vcf"
FAKE_FAIL=relate row "${SENT}F" "${SENT}F" -- vcf "${WORK}/qf2.vcf" ""; sent
row "${SENT}F" "${SENT}F" -- vcf "${WORK}/qf2.vcf"; sent
# A sketch exact-sketch cannot read: the failure names the row and column
# identity_check was given, never the file.
vcf "${WORK}/qe.vcf" "${SENT}E" QE
FAKE_SHORT=1 row "${SENT}E" "$(printf '%sA\n%sE' "$SENT" "$SENT")" -- vcf "${WORK}/qe.vcf" ""; sent
if [ "$RC" -ne 0 ] && grep -qF "samplesheet row 2, column vcf: the sketch of the VCF could not be kept to its exact calls (" <<<"$OUT"; then
  pass "a sketch exact-sketch cannot read is refused with the row and column"
else
  fail "a short sketch: rc=${RC}: ${OUT}"
fi
# A step of identity_row that fails stops the row, with set -e off (row runs
# it so) as in a caller's `if`. None needs file modes, so they hold for root.
vcf "${WORK}/qp.vcf" "${SENT}P" QP
mkdir -p "${WORK}/prior/${SENT}H"
echo '{}' > "${WORK}/prior/${SENT}H/binding.json"
SAVED_G=$G G="${WORK}/genome-prior"
mkdir -p "${G}/.owngenome-identity"
: > "${G}/.owngenome-identity/${SENT}H"   # no folder can be copied over a file
PRIOR="${WORK}/prior" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -ne 0 ] && [ ! -e "${G}/.owngenome-identity/${SENT}P" ] && [ ! -e "${TASK}/status.tsv" ] &&
   grep -qF "ERROR: samplesheet row 1: the identity records of the earlier runs could not be copied; nothing was bound" <<<"$OUT"; then
  pass "earlier records that cannot be copied stop the row, and nothing is bound"
else
  fail "a prior that cannot be copied: rc=${RC}: ${OUT}"
fi
G=$SAVED_G
: > "${WORK}/prior-file"
PRIOR="${WORK}/prior-file" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -ne 0 ] && grep -qF "the identity records of the earlier runs could not be copied" <<<"$OUT"; then
  pass "a PRIOR that is no folder stops the row"
else
  fail "a prior that is a file: rc=${RC}: ${OUT}"
fi
# prior_stops WHAT: the last row stopped on its earlier records, with nothing
# bound and no status.
prior_stops() {
  if [ "$RC" -ne 0 ] && [ ! -e "${G}/.owngenome-identity/${SENT}P" ] && [ ! -e "${TASK}/status.tsv" ] &&
     grep -qF "ERROR: samplesheet row 1: the identity records of the earlier runs could not be copied; nothing was bound" <<<"$OUT"; then
    pass "a PRIOR $1 stops the row, and is never taken as absent"
  else
    fail "a PRIOR $1: rc=${RC}: ${OUT}"
  fi
}
ln -s "${SENT}loop" "${WORK}/${SENT}loop"
PRIOR="${WORK}/${SENT}loop/records" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
prior_stops "under a loop of links"
ln -s "${WORK}/${SENT}none" "${WORK}/${SENT}gone"
PRIOR="${WORK}/${SENT}gone/records" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
prior_stops "under a link whose target is gone"
PRIOR="${WORK}/${SENT}gone" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
prior_stops "that is a link whose target is gone"
for s in / ///; do   # a slash at the end names the link's target, not the link
  PRIOR="${WORK}/${SENT}gone${s}" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
  prior_stops "that is a link whose target is gone, with ${s} after it,"
done
mkdir -p "${WORK}/${SENT}denied/sub/records/${SENT}P"
echo '{}' > "${WORK}/${SENT}denied/sub/records/${SENT}P/binding.json"
chmod 000 "${WORK}/${SENT}denied"
if [ -e "${WORK}/${SENT}denied/sub" ]; then
  echo "note: root searches every folder, so the denied parent is not tested"
else
  PRIOR="${WORK}/${SENT}denied/sub/records" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
  prior_stops "under a folder that cannot be searched"
fi
chmod 700 "${WORK}/${SENT}denied"
# The control: nothing at the path, nor at its parents.
SAVED_G=$G G="${WORK}/genome-absent"
mkdir -p "$G"
PRIOR="${WORK}/${SENT}none/a/records" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -eq 0 ] && [ "$(status_of)" = single_source ]; then
  pass "a PRIOR that is not there is a first run"
else
  fail "an absent prior: rc=${RC}: ${OUT}"
fi
G="${WORK}/genome-absent-slash"
mkdir -p "$G"
PRIOR="${WORK}/${SENT}none/" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -eq 0 ] && [ "$(status_of)" = single_source ]; then
  pass "a PRIOR that is not there, with a slash after it, is a first run"
else
  fail "an absent prior with a slash: rc=${RC}: ${OUT}"
fi

# --- the index given is the one htslib opens -------------------------------------
mkdir -p "${WORK}/${SENT}i1" "${WORK}/${SENT}i2"
echo one > "${WORK}/${SENT}i1/x.tbi"
echo two > "${WORK}/${SENT}i2/x.tbi"
vcf "${WORK}/qi.vcf" "${SENT}I" QI
ROSTER_I=$(printf '%sA\n%sI' "$SENT" "$SENT")
REC_I="${G}/.owngenome-identity/${SENT}I/binding.json"
# index_stops WHAT WHY: the last row stopped on its index with WHY, and the
# record and the sidecar are as they were before it.
index_stops() {
  if [ "$RC" -ne 0 ] && grep -qF "ERROR: samplesheet row 2, column vcf: $2" <<<"$OUT" && [ ! -e "${TASK}/status.tsv" ] &&
     [ "$(cat "$REC_I" 2>/dev/null || true)" = "$BEFORE" ]; then
    pass "$1 stops the row, naming the row and column, with nothing bound"
  else
    fail "$1: rc=${RC}: ${OUT}"
  fi
}
BEFORE=""
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}none/x.tbi"; sent
index_stops "an index in a missing folder" "the index given for the file is missing or cannot be read"
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}i1/none.tbi"; sent
index_stops "an index missing from its folder" "the index given for the file is missing or cannot be read"
if [ -L "${WORK}/qi.vcf.tbi" ]; then fail "a link to a missing index was left beside the file"; fi
rm -f "${WORK}/qi.vcf.tbi"
cp "${WORK}/${SENT}i1/x.tbi" "${WORK}/${SENT}i1/x.bai"
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}i1/x.bai"; sent
index_stops "an index of another format's kind" "the index given for the file is not of a kind htslib opens for its format"
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/${SENT}none/qi.vcf" "${WORK}/${SENT}i1/x.tbi"; sent
index_stops "an index that cannot be linked" "the file's index could not be put beside it"
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}i1/x.tbi"; sent
first_rc=$RC first_link=$(readlink "${WORK}/qi.vcf.tbi")
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}i1/x.tbi"; sent
if [ "$first_rc" -eq 0 ] && [ "$RC" -eq 0 ] && [ "$(readlink "${WORK}/qi.vcf.tbi")" = "$first_link" ]; then
  pass "an index is linked beside its file, and a link that is right already is kept"
else
  fail "a right link given again: rc=${first_rc}/${RC}: ${OUT}"
fi
BEFORE=$(cat "$REC_I")
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}i2/x.tbi"; sent
index_stops "a corrected index behind an earlier one" "an index already beside the file is not the one given for it"
if [ "$(readlink "${WORK}/qi.vcf.tbi")" != "$first_link" ]; then fail "the earlier index link was changed"; fi
echo three > "${WORK}/qi.csi"   # htslib opens the bare stem's .csi before the .tbi
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}i1/x.tbi"; sent
index_stops "a .csi htslib opens before the .tbi given" "an index already beside the file is not the one given for it"
rm -f "${WORK}/qi.csi" "${WORK}/qi.vcf.tbi"
cp "${WORK}/${SENT}i2/x.tbi" "${WORK}/qi.vcf.tbi"
row "${SENT}I" "$ROSTER_I" -- vcf "${WORK}/qi.vcf" "${WORK}/${SENT}i2/x.tbi"; sent
if [ "$RC" -eq 0 ]; then
  pass "a copy of the index given, already beside the file, is kept"
else
  fail "a copy of the index beside the file: rc=${RC}: ${OUT}"
fi
# `alias/..` is the folder above alias's target for the kernel, and the
# current one for a shell's own `cd`: the file named is i3/x.tbi, never the
# other x.tbi (or none at all) in WORK. Each case binds a sample of its own.
mkdir -p "${WORK}/${SENT}i3/sub"
echo given > "${WORK}/${SENT}i3/x.tbi"
ln -s "${SENT}i3/sub" "${WORK}/${SENT}alias"
for local in stale none; do
  rm -f "${WORK}/x.tbi"
  if [ "$local" = stale ]; then echo stale > "${WORK}/x.tbi"; fi
  vcf "${WORK}/qa-${local}.vcf" "${SENT}L${local}" QI
  row "${SENT}L${local}" "${SENT}L${local}" -- vcf "${WORK}/qa-${local}.vcf" "${WORK}/${SENT}alias/../x.tbi"; sent
  if [ "$RC" -eq 0 ] && [ "$(cat "${WORK}/qa-${local}.vcf.tbi" 2>/dev/null)" = given ]; then
    pass "an index given through a link's parent is the one linked (the shell's own folder has ${local})"
  else
    fail "an index through a link's parent, ${local}: rc=${RC}, beside the file: $(cat "${WORK}/qa-${local}.vcf.tbi" 2>&1): ${OUT}"
  fi
done
rm -f "${WORK}/x.tbi"
# A file given as `.vcf`: htslib takes no suffix off it, so a `.csi` beside
# it is not its index, and `.vcf.tbi` is. DIR is the folder row runs in.
dot_row() {
  local dir=$1 name=$2
  TASK=$(mktemp -d "${WORK}/task.XXXXXX")
  printf '%s\n' "$name" > "${TASK}/roster.txt"
  set +e
  OUT=$(cd "$dir" && IDENTITY_SITES="${WORK}/sites.vcf.gz" IDENTITY_REF="${WORK}/ref.fa" IDENTITY_RUN=test \
    bash -c '. "$1"; shift; identity_row "$@"' _ "${REPO}/scripts/lib/identity.sh" \
    "$name" "$G" "${TASK}/work" "${TASK}/roster.txt" "${TASK}/no-prior" "${TASK}/status.tsv" \
    vcf .vcf "${WORK}/${SENT}i1/x.tbi" 2>&1)
  RC=$?
  set -e
}
for other in none right wrong; do
  d="${WORK}/dot-${other}"
  mkdir -p "$d"
  vcf "${d}/.vcf" "${SENT}D${other}" QI
  cp "${WORK}/${SENT}i1/x.tbi" "${d}/.csi"   # the index given, where htslib never looks
  case "$other" in
    right) cp "${WORK}/${SENT}i1/x.tbi" "${d}/.vcf.tbi" ;;
    wrong) cp "${WORK}/${SENT}i2/x.tbi" "${d}/.vcf.tbi" ;;
  esac
  dot_row "$d" "${SENT}D${other}"; sent
  read_by_og=$(cd "$d" && "$OG_BIN" identity evidence --input .vcf --sites "${WORK}/sites.vcf.gz" | awk -F'\t' '$1 == "index" { print $3 }')
  if [ "$other" = wrong ]; then
    if [ "$RC" -ne 0 ] && [ ! -e "${G}/.owngenome-identity/${SENT}D${other}" ] && [ ! -e "${TASK}/status.tsv" ] &&
       grep -qF "column vcf: an index already beside the file is not the one given for it" <<<"$OUT"; then
      pass "another .vcf.tbi beside a file given as .vcf stops the row, whatever .csi holds"
    else
      fail "a file given as .vcf, ${other}: rc=${RC}: ${OUT}"
    fi
  elif [ "$RC" -eq 0 ] && [ -n "$read_by_og" ] && cmp -s "${d}/${read_by_og}" "${WORK}/${SENT}i1/x.tbi"; then
    pass "a file given as .vcf gets the index given, where og reads it (.vcf.tbi beside it: ${other})"
  else
    fail "a file given as .vcf, ${other}: rc=${RC}, og reads '${read_by_og}': ${OUT}"
  fi
done
G=$SAVED_G
STATUS="${WORK}/${SENT}none/status.tsv" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -ne 0 ] && grep -qF "ERROR: samplesheet row 1: the identity status of the row could not be written" <<<"$OUT"; then
  pass "a status file that cannot be written fails the row"
else
  fail "a status in a missing folder: rc=${RC}: ${OUT}"
fi
mkdir -p "${WORK}/${SENT}dir"
STATUS="${WORK}/${SENT}dir" row "${SENT}P" "${SENT}P" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -ne 0 ] && [ -z "$(ls -A "${WORK}/${SENT}dir")" ] && [ -z "$(find "$WORK" -maxdepth 1 -name "${SENT}dir.*")" ] &&
   grep -qF "the identity status of the row could not be written" <<<"$OUT"; then
  pass "a status path that is a folder fails the row, and no part of a status is left"
else
  fail "a status that is a folder: rc=${RC}: ${OUT}"
fi
# A name that is no single folder name is refused with its row.
row "" "" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -ne 0 ] && grep -qF "ERROR: a samplesheet row: the sample name is empty" <<<"$OUT" &&
   [ ! -e "${G}/.owngenome-identity/binding.json" ]; then
  pass "an empty sample name is refused, and no record is written beside the samples'"
else
  fail "an empty sample name: rc=${RC}: ${OUT}"
fi
row "${SENT}/P" "$(printf '%sA\n%s/P' "$SENT" "$SENT")" -- vcf "${WORK}/qp.vcf" ""; sent
if [ "$RC" -ne 0 ] && grep -qF "ERROR: samplesheet row 2: the sample name has a character other than" <<<"$OUT" &&
   [ ! -e "${G}/.owngenome-identity/${SENT}" ]; then
  pass "a sample name with a folder in it is refused with its row"
else
  fail "a sample name with a slash: rc=${RC}: ${OUT}"
fi
# Each path ran: the refusals and notices the rows above reach.
missing=""
for m in "the file's label is new" "is not the same person as the row's first input" \
    "was given as a CRAM, but its bytes are a BAM" "has read groups for 2 samples" "holds 2 samples" \
    "the file names the sample of samplesheet row 1" "the genotypes show two people" \
    "the file is the same person as a sample bound in an earlier run" "both are chips" \
    "they share 412 of the 1,000" "too few shared sites" "bound under the identity override" \
    "the run has no somalier sites file" "which carries the same label" \
    "was bound in a run without somalier's sites file" "changed while it was being checked" \
    "somalier extract failed" "somalier relate failed" "takes each input as three words" \
    "could not be kept to its exact calls" "could not be copied; nothing was bound" \
    "could not be put beside it" "the index given for the file is missing" "is not the one given for it" \
    "could not be written"; do
  grep -qF "$m" <<<"$SENT_OUT" || missing="${missing} [${m}]"
done
if [ -z "$missing" ]; then
  pass "the sentinel rows reach every refusal and notice they are meant to"
else
  fail "the sentinel rows never printed:${missing}"
fi
if grep -n "$SENT" <<<"$SENT_OUT"; then
  fail "a line or a log names a sample or a label (the token ${SENT} above)"
else
  pass "no refusal, notice or log names a sample or a label: each names its samplesheet row and column"
fi

# --- what the lines may print -----------------------------------------------------
if grep -nE '\.somalier|\.owngenome-identity|0/1' <<<"$ALL_OUT"; then
  fail "an output line names a sketch, the record folder or a genotype"
else
  pass "no output line names a sketch, the record folder or a genotype"
fi

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
