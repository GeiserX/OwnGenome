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
#   - a row is bound without the records this run's other rows published,
#     and identity_cohort then keeps a placeholder two people's rows share
#     and refuses one person under two rows; without a sites file it
#     compares nothing and keeps the shared label with a WARNING; a VCF
#     pair on too few sites is kept as not_checked, the override or not,
#     and a gVCF pair on too few sites is refused unless the override is on;
#   - another reference put in place between somalier and the binding is
#     refused, as the token covers the reference;
#   - each sites file gets its own copy without chr in a shared work folder,
#     and og refuses a copy made from another panel than the run's;
#   - identity_row takes each input as three words, so an input or an index
#     whose name holds '=' is bound whole;
#   - IDENTITY_BIND's and IDENTITY_COHORT's script: blocks, rendered as
#     Nextflow would, run the same and write the status, the record and the
#     cohort's verdict, IDENTITY_BIND's on inputs staged under fixed
#     names and checked against their intake receipts;
#   - INTAKE_FORMAT's script: block refuses a BAM in the CRAM column and a
#     VCF in the gVCF column, naming the row and column, before any other
#     task reads the file, and passes each file in its own column;
#   - only IDENTITY_COHORT publishes, so a refused run publishes nothing, and
#     it overwrites what an earlier attempt published;
#   - a gVCF row is bound on the files GVCF_PRECHECK emits;
#   - a retry with each row's file reheadered pairs the rows on no old
#     label, while the unchanged retry is paired again; a retry that omits
#     a role pairs the rows on the inputs it staged;
#   - one genome under two rows is refused even when the rows share no
#     label, and identical twins are kept under the override;
#   - a cohort retry on another panel relates nothing, and its refusal names
#     the rows whose first input to give again, on stderr, which Nextflow's
#     task error report shows (.command.err); two one-input rows
#     whose shared label was not checked both carry a cohort row, which the
#     run log warns on.
#
# Needs og built for this machine (scripts/setup.sh --og, or OG=path/to/og).
# Without og the test is skipped with a note; with OG_REQUIRED set, the skip
# is a failure (the og-musl job of guard.yml sets it).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
OG_BIN=${OG:-${REPO}/bin/og}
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
ln -s "$OG_BIN" "${WORK}/bin/og"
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
    # somalier 0.3.7's layout, so og identity extract can read it: the
    # header, the sites file's autosome, X and Y counts (every test site is
    # on an autosome), and 12 bytes of counts per site. The first site's
    # counts carry the person, as text; extract zeroes them when the
    # VCF holds no exact call there.
    nsites=$(gzip -dcf "$sites" | grep -vc '^#' || true)
    {
      printf '\002'; printf "\\$(printf '%03o' "${#stored}")"; printf '%s' "$stored"
      printf "\\$(printf '%03o' "$nsites")\\000\\000\\000\\000\\000"
      if [ "$nsites" -gt 0 ]; then printf '%-12.12s' "$body"; fi
      for ((i = 1; i < nsites; i++)); do printf '%-12s' ''; done
    } > "${dir}/${sm}.somalier"
    # FAKE_SHORT=1: the sketch ends inside its header, as a broken write
    # would leave it; og identity extract cannot read it.
    if [ -n "${FAKE_SHORT:-}" ]; then head -c 5 "${dir}/${sm}.somalier" > "${dir}/x" && mv "${dir}/x" "${dir}/${sm}.somalier"; fi
    # Another file put in the input's place, or another reference in the
    # reference's, once it was read.
    [ -z "${SWAP_AFTER_EXTRACT:-}" ] || cp "$SWAP_AFTER_EXTRACT" "$input"
    [ -z "${SWAP_REF_AFTER_EXTRACT:-}" ] || cp "$SWAP_REF_AFTER_EXTRACT" "$ref" ;;
  relate)
    shift
    # og never asks for --unknown: an absent call is not hom-ref.
    [ "$1" != --unknown ] || { echo "fake somalier: relate --unknown: $*" >&2; exit 2; }
    [ -z "${FAIL_RELATE:-}" ] || { echo "fake somalier: relate failed" >&2; exit 3; }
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
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tG\t.\t.\t.\nchr1\t2\t.\tC\tT\t.\t.\t.\n' > "${WORK}/sites.vcf.gz"
# One site moved: another panel. (The same sites reordered are the same
# panel: somalier sorts them.)
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tG\t.\t.\t.\nchr1\t3\t.\tC\tT\t.\t.\t.\n' > "${WORK}/sites-moved.vcf.gz"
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
    "$sample" "$G" "${TASK}/work" "${TASK}/roster.txt" "${TASK}/no-prior" "${TASK}/status.tsv" "$@" 2>&1)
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
# A CRAM row's BAM (CRAM_TO_BAM's) is bound as a BAM, as bam:cram: the
# message names the column the row filled, cram, never bam.
row S2 "S2" -- bam:cram "${WORK}/two.bam" ""; note
if [ "$RC" -ne 0 ] && grep -q "samplesheet row 1, column cram: the file has read groups for 2 samples" <<<"$OUT" &&
   ! grep -q "column bam" <<<"$OUT" && ! grep -q HG00 <<<"$OUT"; then
  pass "a CRAM row's BAM is refused under column cram"
else
  fail "a CRAM row's BAM: rc=${RC}: ${OUT}"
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

# --- rows of one run: their own records only, then the cohort -----------------------
# bind_alone NAME SAMPLE LABEL PERSON: SAMPLE's VCF bound in a genome folder
# of its own, as a Nextflow task binds a row; sets OUT and RC.
bind_alone() {
  local d="${WORK}/alone-$1"
  mkdir -p "$d"
  "${KIND:-vcf}" "${d}/in.vcf" "$3" "$4"
  set +e
  OUT=$(cd "$d" && IDENTITY_SITES=${SITES-"${WORK}/sites.vcf.gz"} IDENTITY_REF="${WORK}/ref.fa" \
    bash -c '. "$1"; shift; identity_row "$@"' _ "${REPO}/scripts/lib/identity.sh" \
    "$2" "${d}/genome" "${d}/work" "${ROSTER:-${WORK}/cohort-roster.txt}" "${PRIOR:-${d}/no-prior}" "${d}/status.tsv" \
    "${KIND:-vcf}" "${d}/in.vcf" "" 2>&1)
  RC=$?
  set -e
}
printf 'CA\nCB\n' > "${WORK}/cohort-roster.txt"
bind_alone a CA kit1 PCA
# CB's task sees a run folder that already holds CA's record of this run:
# it is left out, so CB's binding does not depend on which row finished first.
PRIOR="${WORK}/alone-a/genome/.owngenome-identity" bind_alone b CB kit1 PCB; note
if [ "$RC" -eq 0 ] && grep -q "NOTICE: samplesheet row 2, column vcf: the file's label is new; it is kept as an alias of the row's sample" <<<"$OUT" &&
   ! grep -q "also a label of" <<<"$OUT" && [ ! -e "${WORK}/alone-b/genome/.owngenome-identity/CA" ]; then
  pass "a row is bound without the records of the run's other rows"
else
  fail "row with the run's other records in the prior folder: rc=${RC}: ${OUT}"
fi
# The roster is read as og reads it: a header row, more columns and CRLF
# line ends still name CA, so CA's record of this run is left out.
printf 'sample\tvcf\r\nCA\ta.vcf\r\nCB\tb.vcf\r\n' > "${WORK}/cohort-roster-crlf.txt"
ROSTER="${WORK}/cohort-roster-crlf.txt" PRIOR="${WORK}/alone-a/genome/.owngenome-identity" bind_alone b2 CB kit1 PCB; note
if [ "$RC" -eq 0 ] && ! grep -q "also a label of 'CA'" <<<"$OUT" && [ ! -e "${WORK}/alone-b2/genome/.owngenome-identity/CA" ]; then
  pass "a roster with a header, more columns and CRLF line ends leaves the run's other rows out"
else
  fail "row with a CRLF, multi-column roster: rc=${RC}: ${OUT}"
fi
# cohort NAME: identity_cohort over the records of rows CA_ROW (a by
# default) and NAME; sets OUT, RC. With STATUS set, CA's and CB's status files
# go to that folder first and identity_cohort gets it.
cohort() {
  local c="${WORK}/cohort-$1" ca=${CA_ROW:-a}
  rm -rf "$c"
  mkdir -p "${c}/genome/.owngenome-identity"
  cp -R "${WORK}/alone-${ca}/genome/.owngenome-identity/CA" "${WORK}/alone-$1/genome/.owngenome-identity/CB" \
    "${c}/genome/.owngenome-identity/"
  if [ -n "${STATUS:-}" ]; then
    rm -rf "$STATUS"; mkdir -p "$STATUS"
    cp "${WORK}/alone-${ca}/status.tsv" "${STATUS}/CA.identity.tsv"
    cp "${WORK}/alone-$1/status.tsv" "${STATUS}/CB.identity.tsv"
  fi
  : > "$RELATE_LOG"
  set +e
  OUT=$(IDENTITY_SITES=${SITES-"${WORK}/sites.vcf.gz"} bash -c '. "$1"; shift; identity_cohort "$@"' _ \
    "${REPO}/scripts/lib/identity.sh" "${c}/genome" "${c}/work" "${WORK}/cohort-roster.txt" ${STATUS:+"$STATUS"} 2>&1)
  RC=$?
  set -e
}
cohort b; note
if [ "$RC" -eq 0 ] && grep -qx $'pairs\t1' <<<"$OUT" && [ "$(cat "$RELATE_LOG")" = 'relate plain' ] &&
   grep -q "NOTICE: samplesheet rows 1 and 2 share a label; the genotypes show two people" <<<"$OUT"; then
  pass "the cohort keeps a placeholder two people's rows share, relating their VCFs once, as they are"
else
  fail "cohort, two people: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi
# A relate call that fails stops the cohort, naming the two rows by their
# samplesheet position, never by their sample names.
FAIL_RELATE=1 cohort b; note
if [ "$RC" -ne 0 ] && grep -q "^ERROR: samplesheet rows 1 and 2: somalier relate failed" <<<"$OUT" &&
   ! grep -q "'C[AB]'" <<<"$OUT"; then
  pass "a failed relate in the cohort names the rows by position, not their samples"
else
  fail "cohort, failed relate: rc=${RC}: ${OUT}"
fi
# A retry with each row's file reheadered to its own name: the newer file
# replaces the row's anchor, so no current input carries kit1 and the rows
# share no label. Their anchors are still related, to find one person under
# two rows, and show two people: nothing to say. The unchanged retry is
# paired again.
PRIOR="${WORK}/alone-a/genome/.owngenome-identity" bind_alone ra CA CA PCA; note
ra_rc=$RC
PRIOR="${WORK}/alone-b/genome/.owngenome-identity" bind_alone rb CB CB PCB; note
CA_ROW=ra cohort rb; note
if [ "$ra_rc" -eq 0 ] && [ "$RC" -eq 0 ] && grep -qx $'pairs\t1' <<<"$OUT" &&
   [ "$(cat "$RELATE_LOG")" = 'relate plain' ] && ! grep -q "share a label" <<<"$OUT"; then
  pass "a retry with each row's file reheadered pairs the rows on no old label"
else
  fail "cohort after a reheadered retry: rc=${ra_rc}/${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi
PRIOR="${WORK}/alone-a/genome/.owngenome-identity" bind_alone ua CA kit1 PCA; note
PRIOR="${WORK}/alone-b/genome/.owngenome-identity" bind_alone ub CB kit1 PCB; note
CA_ROW=ua cohort ub; note
if [ "$RC" -eq 0 ] && grep -qx $'pairs\t1' <<<"$OUT" &&
   grep -q "NOTICE: samplesheet rows 1 and 2 share a label; the genotypes show two people" <<<"$OUT"; then
  pass "the unchanged retry is paired again on the label both rows still carry"
else
  fail "cohort after an unchanged retry: rc=${RC}: ${OUT}"
fi
bind_alone c CB kit1 PCA
cohort c; note
if [ "$RC" -ne 0 ] && grep -q "ERROR: samplesheet row 2: the file is the same person as samplesheet row 1" <<<"$OUT"; then
  pass "the cohort refuses one person under two rows that share a placeholder"
else
  fail "cohort, one person: rc=${RC}: ${OUT}"
fi
SITES="" cohort c; note
if [ "$RC" -eq 0 ] && [ ! -s "$RELATE_LOG" ] && grep -qx $'pairs\t1' <<<"$OUT" &&
   grep -q "WARNING: samplesheet rows 1 and 2 share a label, and were not checked against each other: the run has no somalier sites file" <<<"$OUT" &&
   grep -q 'setup.sh --sample-qc-data' <<<"$OUT"; then
  pass "without a sites file the cohort compares nothing and keeps the shared label as not checked"
else
  fail "cohort without sites: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi
# A variants-only pair on too few sites both called: kept as not checked,
# with both samples' status files marked, and the override changes nothing.
bind_alone d CB kit1 THIN
for allow in "" accept; do
  OG_IDENTITY_UNVERIFIED=$allow STATUS="${WORK}/cohort-status" cohort d; note
  marked=0
  for s in CA CB; do
    grep -qx $'identity\tnot_checked' "${WORK}/cohort-status/${s}.identity.tsv" &&
      grep -q $'^note\tNOT CHECKED: ' "${WORK}/cohort-status/${s}.identity.tsv" && marked=$((marked + 1))
  done
  if [ "$RC" -eq 0 ] && [ "$marked" -eq 2 ] && grep -qx $'status\t2\tnot_checked' <<<"$OUT" &&
     grep -q "WARNING: samplesheet rows 1 and 2 share a label, and were not checked against each other: a VCF lists only its variant calls, so og compares it only at the sites both inputs called, and they share 412 of the 1,000 a check needs" <<<"$OUT"; then
    pass "a thin variants-only pair is kept as not checked, and both status files say so (override '${allow}')"
  else
    fail "cohort, thin VCF pair (override '${allow}'): rc=${RC}, marked ${marked}: ${OUT}"
  fi
done
# A pair of gVCFs on too few sites: refused, or kept under the override with
# both samples' status files marked, as their own row's override is.
KIND=gvcf bind_alone ga CA kit1 PCA
KIND=gvcf bind_alone gd CB kit1 THIN
CA_ROW=ga STATUS="${WORK}/cohort-status" cohort gd; note
if [ "$RC" -ne 0 ] && grep -q "too few shared sites (412 of 1,000 needed)" <<<"$OUT" &&
   grep -qx $'identity\tsingle_source' "${WORK}/cohort-status/CA.identity.tsv"; then
  pass "the cohort refuses a shared label the genotypes cannot settle"
else
  fail "cohort, thin gVCF pair: rc=${RC}: ${OUT}"
fi
CA_ROW=ga OG_IDENTITY_UNVERIFIED=accept STATUS="${WORK}/cohort-status" cohort gd; note
marked=0
for s in CA CB; do
  grep -qx $'identity\tinconclusive_override' "${WORK}/cohort-status/${s}.identity.tsv" &&
    grep -q $'^note\tINCONCLUSIVE, accepted under the override: ' "${WORK}/cohort-status/${s}.identity.tsv" &&
    grep -qx $'sample\t'"$s" "${WORK}/cohort-status/${s}.identity.tsv" && marked=$((marked + 1))
done
if [ "$RC" -eq 0 ] && [ "$marked" -eq 2 ] && grep -qx $'status\t1\tinconclusive_override' <<<"$OUT" && grep -qx $'status\t2\tinconclusive_override' <<<"$OUT" &&
   grep -qx $'pairs\t1' <<<"$OUT"; then
  pass "a shared label kept under the override marks both samples' status files"
else
  fail "cohort override: rc=${RC}, marked ${marked}: ${OUT} $(cat "${WORK}/cohort-status/"*.tsv 2>&1)"
fi
# A second run gives the same rows' files, already bound, with one site of
# the panel moved: both anchors were sketched on the first panel, and relate
# would read their counts as the new one's sites. Nothing is related; the
# pair cannot be settled, and the refusal names both rows. The same panel
# again settles it.
SITES="${WORK}/sites-moved.vcf.gz" cohort b; note
if [ "$RC" -ne 0 ] && [ ! -s "$RELATE_LOG" ] && grep -q "another somalier sites file" <<<"$OUT" &&
   grep -qF "give the first inputs of samplesheet row 2 and samplesheet row 1 again on their rows" <<<"$OUT"; then
  pass "a cohort retry on another panel does not relate the anchors sketched on the first, and names both rows"
else
  fail "cohort, another panel: rc=${RC}, relate $(cat "$RELATE_LOG"): ${OUT}"
fi
cohort b; note
if [ "$RC" -eq 0 ] && grep -q "the genotypes show two people" <<<"$OUT"; then
  pass "the same panel again settles the pair"
else
  fail "cohort, same panel again: rc=${RC}: ${OUT}"
fi
# Two rows of one input each, sharing a placeholder, in a run without the
# sites file: each row alone is not checked, as a lone source bound without
# sites is; the cohort keeps their label unchecked, and both status files
# say so in a cohort row, which the run log warns on (main.nf).
SITES="" bind_alone na CA kit1 PCA
SITES="" bind_alone nb CB kit1 PCB
SITES="" CA_ROW=na STATUS="${WORK}/cohort-status-ns" cohort nb; note
lone=0
for s in CA CB; do
  f="${WORK}/cohort-status-ns/${s}.identity.tsv"
  grep -qx $'identity\tnot_checked' "$f" && grep -qx $'inputs\t1' "$f" && grep -qx $'cohort\tnot_checked' "$f" &&
    lone=$((lone + 1))
done
if [ "$RC" -eq 0 ] && [ "$lone" -eq 2 ] && grep -qx $'status\t1\tnot_checked' <<<"$OUT" &&
   grep -qx $'status\t2\tnot_checked' <<<"$OUT"; then
  pass "two one-input rows whose shared label was not checked both carry the cohort row"
else
  fail "one-input rows without sites: rc=${RC}, ${lone} marked: ${OUT} $(cat "${WORK}/cohort-status-ns/"*.tsv 2>&1)"
fi
# The run log's rule: a not_checked row is warned when it has more than one
# input, a cohort row or a shared row; a lone source is not. The warning
# names the row by its samplesheet position, never by its sample name.
warned=$(awk '/ch_identity_status.combine\(IDENTITY_ROSTER.out.roster\).subscribe/ { s = 1 } s { print } s && /log.warn/ { exit }' "${REPO}/main.nf")
warn_line=$(grep 'log.warn' <<<"$warned")
# shellcheck disable=SC2016  # the ${...} are Groovy's, matched as text
if grep -q "def paired = (kv.inputs ?: '0').toInteger() > 1 || kv.cohort || kv.shared\$" <<<"$warned" &&
   grep -q "kv.identity == 'not_checked' && paired" <<<"$warned" &&
   grep -q 'def where = row > 0 ? "Samplesheet row ${row}"' <<<"$warned" &&
   grep -q '"${where}: input identity ${kv.note}"' <<<"$warn_line" && ! grep -q '{id}' <<<"$warn_line"; then
  pass "the run log warns for a not_checked row paired by the cohort or by an earlier run's label, naming its row, not its sample"
else
  fail "main.nf's warning rule: ${warned}"
fi

# bind_inputs NAME SAMPLE ROSTER ROLE FILE INDEX...: identity_row in its own
# folder, as bind_alone, over any inputs; PRIOR as for bind_alone.
bind_inputs() {
  local d="${WORK}/alone-$1" sample=$2 roster=$3
  shift 3
  mkdir -p "$d"
  set +e
  OUT=$(cd "$d" && IDENTITY_SITES=${SITES-"${WORK}/sites.vcf.gz"} IDENTITY_REF="${WORK}/ref.fa" \
    bash -c '. "$1"; shift; identity_row "$@"' _ "${REPO}/scripts/lib/identity.sh" \
    "$sample" "${d}/genome" "${d}/work" "$roster" "${PRIOR:-${d}/no-prior}" "${d}/status.tsv" "$@" 2>&1)
  RC=$?
  set -e
}
# cohort_of ROSTER NAME_A A NAME_B B: identity_cohort over sample A's record
# from bind_inputs NAME_A and B's from NAME_B; sets OUT, RC.
cohort_of() {
  local c="${WORK}/cohort-$2-$4"
  rm -rf "$c"
  mkdir -p "${c}/genome/.owngenome-identity"
  cp -R "${WORK}/alone-$2/genome/.owngenome-identity/$3" "${WORK}/alone-$4/genome/.owngenome-identity/$5" \
    "${c}/genome/.owngenome-identity/"
  : > "$RELATE_LOG"
  set +e
  OUT=$(IDENTITY_SITES=${SITES-"${WORK}/sites.vcf.gz"} bash -c '. "$1"; shift; identity_cohort "$@"' _ \
    "${REPO}/scripts/lib/identity.sh" "${c}/genome" "${c}/work" "$1" 2>&1)
  RC=$?
  set -e
}
# person_bam FILE SM PERSON: a BAM whose read group names SM, of PERSON.
person_bam() {
  bam "${1}.plain" "$2"
  { gzip -dc "${1}.plain"; printf '##test_person=%s\n' "$3"; } | gzip -c > "$1"
}

# rv41: both rows once bound a VCF labelled OLDKIT beside their own BAM; a
# retry stages only the BAMs. The rows pair on the inputs the retry staged:
# no OLDKIT pair, and their anchors show two people.
printf 'OA\nOB\n' > "${WORK}/omit-roster.txt"
for s in OA OB; do
  person_bam "${WORK}/${s}.bam" "$s" "P${s}"
  vcf "${WORK}/${s}-old.vcf" OLDKIT "P${s}"
done
bind_inputs oa OA "${WORK}/omit-roster.txt" bam "${WORK}/OA.bam" "" vcf "${WORK}/OA-old.vcf" ""
bind_inputs ob OB "${WORK}/omit-roster.txt" bam "${WORK}/OB.bam" "" vcf "${WORK}/OB-old.vcf" ""
cohort_of "${WORK}/omit-roster.txt" oa OA ob OB; note
first=$OUT
PRIOR="${WORK}/alone-oa/genome/.owngenome-identity" bind_inputs ra OA "${WORK}/omit-roster.txt" bam "${WORK}/OA.bam" ""
ra_rc=$RC
PRIOR="${WORK}/alone-ob/genome/.owngenome-identity" bind_inputs rb OB "${WORK}/omit-roster.txt" bam "${WORK}/OB.bam" ""
cohort_of "${WORK}/omit-roster.txt" ra OA rb OB; note
if grep -q "samplesheet rows 1 and 2 share a label" <<<"$first" && [ "$ra_rc" -eq 0 ] && [ "$RC" -eq 0 ] &&
   ! grep -q "share a label" <<<"$OUT" && grep -qx $'pairs\t1' <<<"$OUT"; then
  pass "a cohort retry that omits a role pairs the rows on the inputs it staged"
else
  fail "cohort, omitted-role retry: rc=${ra_rc}/${RC}: first ${first}; retry ${OUT}"
fi

# rvg76 E4b: run 1 binds EA's file labelled EB (EA alone in the roster, so
# EB is an alias). Run 2 lists EA and EB: EA gives its own BAM, EB gives
# EA's person's VCF under EB's own name. One genome under two rows: refused,
# whatever labels the rows share.
printf 'EA\n' > "${WORK}/e4b-run1.txt"
printf 'EA\nEB\n' > "${WORK}/e4b-run2.txt"
vcf "${WORK}/ea-run1.vcf" EB PEA
bind_inputs e1 EA "${WORK}/e4b-run1.txt" vcf "${WORK}/ea-run1.vcf" ""
person_bam "${WORK}/EA.bam" EA PEA
vcf "${WORK}/eb.vcf" EB PEA
PRIOR="${WORK}/alone-e1/genome/.owngenome-identity" bind_inputs e2a EA "${WORK}/e4b-run2.txt" bam "${WORK}/EA.bam" ""
ea_rc=$RC
PRIOR="${WORK}/alone-e1/genome/.owngenome-identity" bind_inputs e2b EB "${WORK}/e4b-run2.txt" vcf "${WORK}/eb.vcf" ""
eb_rc=$RC
cohort_of "${WORK}/e4b-run2.txt" e2a EA e2b EB; note
if [ "$ea_rc" -eq 0 ] && [ "$eb_rc" -eq 0 ] && [ "$RC" -ne 0 ] &&
   grep -q "ERROR: samplesheet rows 1 and 2: their inputs are one person's genotypes" <<<"$OUT"; then
  pass "one genome under two rows is refused even when the rows share no current label"
else
  fail "cohort, one genome under two rows: rc=${ea_rc}/${eb_rc}/${RC}: ${OUT}"
fi
OG_IDENTITY_UNVERIFIED=accept cohort_of "${WORK}/e4b-run2.txt" e2a EA e2b EB; note
if [ "$RC" -eq 0 ] && grep -q "WARNING: samplesheet rows 1 and 2: their inputs are one person's genotypes" <<<"$OUT" &&
   grep -qx $'status\t1\tinconclusive_override' <<<"$OUT"; then
  pass "identical twins under two rows are kept under the override, and both show it"
else
  fail "cohort, twins under the override: rc=${RC}: ${OUT}"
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

# --- IDENTITY_BIND's script: block --------------------------------------------------
# Rendered with the values Nextflow would give it; the Groovy links and
# specs are what identity_links and identity_specs build for one VCF. The
# task stages the input, its index and its intake receipt under fixed names
# (in1/in, ix1/in.idx, rc1/in.receipt), checks the receipt, and links them
# as n1.vcf.gz and n1.vcf.gz.tbi: no file name reaches the script.
awk '
  /^process IDENTITY_BIND / { p = 1 }
  p && /^    script:/ { s = 1; next }
  s && /^    """/ { if (++q == 2) exit; next }
  s && q == 1 { print }' "${REPO}/modules/local/identity/main.nf" > "${WORK}/block.groovy"
sed -e "s|\${identity_lib}|identity.sh|g" -e "s|\${sites_path}|sites.vcf.gz|g" -e "s|\${reference}|ref.fa|g" \
    -e "s|\${workflow.runName}|test_run|g" -e "s|\${allow}||g" -e "s|\${assay}|wgs|g" -e "s|\${meta.id}|M|g" -e "s|\${roster}|roster.txt|g" \
    -e "s|\${links}|og-intake-receipt check 1 vcf in1/in ix1/in.idx rc1/in.receipt; ln -s in1/in n1.vcf.gz; ln -s ix1/in.idx n1.vcf.gz.tbi|g" \
    -e "s|\${specs}|vcf n1.vcf.gz n1.vcf.gz.tbi|g" -e "s|\${task.process}|IDENTITY_BIND|g" \
    -e "s|\${task.container.replaceFirst(/^\[^:@\]+\[:@\]/, '')}|test|g" \
    -e 's|\\\\|\\|g' -e 's|\\\$|$|g' "${WORK}/block.groovy" > "${WORK}/block.sh"
if grep -n "[$]{" "${WORK}/block.sh"; then
  fail "IDENTITY_BIND's block has a Groovy value this test does not render"
fi
# The command Nextflow prints when the task fails is this block: the sample
# reaches it as OG_SAMPLE, in the task's environment, never in the text.
if grep -n 'meta\.id\|meta\.sample' "${WORK}/block.groovy"; then
  fail "IDENTITY_BIND's command names the sample: it must read OG_SAMPLE"
else
  pass "IDENTITY_BIND's command does not hold the sample's name"
fi
T2=$(mktemp -d "${WORK}/nf.XXXXXX")
mkdir -p "${T2}/in1" "${T2}/ix1" "${T2}/rc1" "${T2}/prior"
vcf "${T2}/m.vcf" KITM PM
gzip -c "${T2}/m.vcf" > "${T2}/in1/in"
: > "${T2}/ix1/in.idx"
"${REPO}/bin/og-intake-receipt" write 1 vcf "${T2}/in1/in" "${T2}/ix1/in.idx" "${T2}/rc1/in.receipt"
cp "${REPO}/scripts/lib/identity.sh" "${T2}/identity.sh"
: > "${T2}/sites.vcf.gz"; : > "${T2}/ref.fa"; printf 'M\n' > "${T2}/roster.txt"
set +e
OUT=$(cd "$T2" && OG_SAMPLE=M PATH="${PATH}:${REPO}/bin" bash -euo pipefail "${WORK}/block.sh" 2>&1)
RC=$?
set -e
note
if [ "$RC" -eq 0 ] && grep -qx $'identity\tsingle_source' "${T2}/M.identity.tsv" &&
   grep -q $'^note\tone input: ' "${T2}/M.identity.tsv" &&
   [ -f "${T2}/rec/M/binding.json" ] && owner_only "${T2}/rec/M" &&
   [ -L "${T2}/n1.vcf.gz.tbi" ] && grep -q '"n1.vcf.gz"' "${T2}/rec/M/binding.json" &&
   grep -q 'somalier: test' "${T2}/versions.yml" &&
   ! grep -q 'KITM' "${T2}/M.identity.tsv"; then
  pass "IDENTITY_BIND's block binds the row, writes the status without a label, and keeps the record private"
else
  fail "IDENTITY_BIND's block: rc=${RC}: ${OUT} $(cat "${T2}/M.identity.tsv" 2>&1)"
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
for mode in plan extract bind; do
  for payload in 'usage: QZBAD' $'label\tQZBAD\nverdict\tdeclared\nkind\tvcf' $'status\tverified'; do
    task=$(mktemp -d "${WORK}/reply.XXXXXX")
    if (
      . "${REPO}/scripts/lib/identity.sh"
      identity_og() {
        if [ "$2" = "$mode" ]; then
          # Leave a valid sketch in place so only the reply can fail.
          if [ "$mode" = extract ]; then og "$@" >/dev/null || return 1; fi
          printf '%s\n' "$payload"
        else
          og "$@"
        fi
      }
      IDENTITY_SITES=""
      if [ "$mode" = extract ]; then
        IDENTITY_SITES="${WORK}/sites.vcf.gz"
        IDENTITY_REF="${WORK}/ref.fa"
      fi
      identity_row OTHER "$task" "$task/work" "" "$task/none" "$task/status" vcf "${WORK}/transposed.vcf" ""
    ) > "$task/out" 2>&1 || [ -e "$task/status" ] || grep -q QZBAD "$task/out" ||
        ! grep -q "invalid identity $mode reply" "$task/out"; then
      fail "invalid $mode reply was not refused privately"
    else
      pass "invalid $mode reply refused before status"
    fi
  done
done

# --- IDENTITY_COHORT's script: block ------------------------------------------------
# Rendered the same way, over the records of rows CA and CB (two people) as
# Nextflow stages them: one folder per sample under records/.
awk '
  /^process IDENTITY_COHORT / { p = 1 }
  p && /^    script:/ { s = 1; next }
  s && /^    """/ { if (++q == 2) exit; next }
  s && q == 1 { print }' "${REPO}/modules/local/identity/main.nf" > "${WORK}/cohort.groovy"
sed -e "s|\${identity_lib}|identity.sh|g" -e "s|\${sites_path}|sites.vcf.gz|g" -e "s|\${allow}||g" \
    -e "s|\${roster}|roster.txt|g" -e "s|\${task.process}|IDENTITY_COHORT|g" \
    -e "s|\${task.container.replaceFirst(/^\[^:@\]+\[:@\]/, '')}|test|g" \
    -e 's|\\\\|\\|g' -e 's|\\\$|$|g' "${WORK}/cohort.groovy" > "${WORK}/cohort.sh"
if grep -n "[$]{" "${WORK}/cohort.sh" | grep -v '[$]{\(r\|og_tree\)}'; then
  fail "IDENTITY_COHORT's block has a Groovy value this test does not render"
fi
# cohort_block B ALLOW [SITES]: run the rendered block over rows a (or
# CA_ROW) and B, with their status files staged under bound/ as links, as
# Nextflow stages them, and the block's stderr in .command.err, as Nextflow
# keeps it; sets T3, OUT (stdout, then stderr) and RC.
cohort_block() {
  T3=$(mktemp -d "${WORK}/nf.XXXXXX")
  mkdir -p "${T3}/records" "${T3}/bound" "${T3}/bound-src"
  cp -R "${WORK}/alone-${CA_ROW:-a}/genome/.owngenome-identity/CA" "${WORK}/alone-$1/genome/.owngenome-identity/CB" "${T3}/records/"
  cp "${WORK}/alone-${CA_ROW:-a}/status.tsv" "${T3}/bound-src/CA.identity.tsv"
  cp "${WORK}/alone-$1/status.tsv" "${T3}/bound-src/CB.identity.tsv"
  ln -s ../bound-src/CA.identity.tsv "${T3}/bound/CA.identity.tsv"
  ln -s ../bound-src/CB.identity.tsv "${T3}/bound/CB.identity.tsv"
  cp "${REPO}/scripts/lib/identity.sh" "${T3}/identity.sh"
  cp "${3:-${WORK}/sites.vcf.gz}" "${T3}/sites.vcf.gz"; printf 'CA\nCB\n' > "${T3}/roster.txt"
  sed -e "s|OG_IDENTITY_UNVERIFIED=''|OG_IDENTITY_UNVERIFIED='$2'|" "${WORK}/cohort.sh" > "${T3}/cohort.sh"
  set +e
  OUT=$(cd "$T3" && bash -euo pipefail ./cohort.sh 2> .command.err)
  RC=$?
  OUT="${OUT}$(cat "${T3}/.command.err")"
  set -e
}
cohort_block b ""; note
if [ "$RC" -eq 0 ] && grep -qx $'pairs\t1' "${T3}/cohort.tsv" && grep -q 'somalier: test' "${T3}/versions.yml" &&
   grep -q "the genotypes show two people" <<<"$OUT" &&
   cmp -s "${T3}/status/CA.identity.tsv" "${T3}/bound-src/CA.identity.tsv" &&
   cmp -s "${T3}/status/CB.identity.tsv" "${T3}/bound-src/CB.identity.tsv" && [ ! -L "${T3}/status/CA.identity.tsv" ] &&
   [ -d "${T3}/keep/CA" ] && [ ! -L "${T3}/keep/CA" ] && [ -d "${T3}/keep/CB" ] && [ ! -L "${T3}/keep/CB" ]; then
  pass "IDENTITY_COHORT's block settles the rows' shared label and passes their status files and records on"
else
  fail "IDENTITY_COHORT's block: rc=${RC}: ${OUT} $(cat "${T3}/cohort.tsv" 2>&1)"
fi
CA_ROW=ga cohort_block gd accept; note
if [ "$RC" -eq 0 ] && grep -qx $'status\t2\tinconclusive_override' "${T3}/cohort.tsv" &&
   grep -qx $'identity\tinconclusive_override' "${T3}/status/CA.identity.tsv" &&
   grep -qx $'identity\tinconclusive_override' "${T3}/status/CB.identity.tsv" &&
   grep -qx $'identity\tsingle_source' "${T3}/bound-src/CB.identity.tsv"; then
  pass "IDENTITY_COHORT's block marks a pair kept under the override in its copies, not IDENTITY_BIND's files"
else
  fail "IDENTITY_COHORT's block under the override: rc=${RC}: ${OUT} $(cat "${T3}/status/"*.tsv 2>&1)"
fi
# A refusal reaches Nextflow's task error report whole: Nextflow prints a
# failed task's stderr (.command.err) under "Command error". On another
# panel the block fails, and its stderr holds og's refusal naming both rows.
cohort_block b "" "${WORK}/sites-moved.vcf.gz"; note
if [ "$RC" -ne 0 ] && grep -q "^ERROR: samplesheet row 2: the file cannot be compared with samplesheet row 1, which carries the same label" "${T3}/.command.err" &&
   grep -qF "give the first inputs of samplesheet row 2 and samplesheet row 1 again on their rows so they are sketched with this one" "${T3}/.command.err" &&
   ! grep -qE "CA|CB|kit1" "${T3}/.command.err"; then
  pass "IDENTITY_COHORT's refusal, naming the rows to give again, is in the task's stderr"
else
  fail "IDENTITY_COHORT's block on another panel: rc=${RC}: $(cat "${T3}/.command.err" 2>&1)"
fi

# --- who publishes ---------------------------------------------------------------
# Nextflow copies a task's outputs to publishDir only when the task succeeds.
# So the records and status files must be published by IDENTITY_COHORT
# alone, which fails when it refuses the run's rows: a refused run then
# leaves no anchor in the output folder for a retry to reuse.
publishers=$(awk '/^process / { p = $2 } /^ *publishDir / { print p }' "${REPO}/modules/local/identity/main.nf" | sort -u | tr '\n' ' ')
if [ "$publishers" = "IDENTITY_COHORT " ]; then
  pass "only IDENTITY_COHORT publishes, so a refused run publishes no record or status"
else
  fail "the identity processes that publish are: ${publishers:-none}; only IDENTITY_COHORT may"
fi
# A resumed run republishes: each publishDir overwrites, or an earlier
# attempt's status or record would stay in the output folder.
dirs=$(grep -c '^ *publishDir ' "${REPO}/modules/local/identity/main.nf")
overwrite=$(grep -c '^ *publishDir .*overwrite: true' "${REPO}/modules/local/identity/main.nf")
if [ "$dirs" -ge 2 ] && [ "$overwrite" -eq "$dirs" ]; then
  pass "every identity publishDir overwrites what an earlier attempt published"
else
  fail "${overwrite} of ${dirs} identity publishDir lines set overwrite: true"
fi
# --- a gVCF row is bound on GVCF_PRECHECK's checked files ------------------------
# The analysis reads GVCF_PRECHECK's emitted gVCF and the VCF copies it
# checked; the binding must read the same files, never the samplesheet's
# paths again (main.nf). The stub run in nextflow.yml checks the staged links.
rows=$(awk '/ch_gvcf_rows = / { s = 1 } s { print } s && /^        }$/ { exit }' "${REPO}/main.nf")
if grep -q 'GVCF_PRECHECK.out.vcf' <<<"$rows" && grep -q 'GVCF_PRECHECK.out.gvcf' <<<"$rows" &&
   ! grep -qE 'row\.(g?vcf|g?vcf_index)' <<<"$rows"; then
  pass "a gVCF row is bound on the files GVCF_PRECHECK emits"
else
  fail "ch_gvcf_rows in main.nf: ${rows}"
fi

# --- INTAKE_FORMAT's script: block: the column's role against the bytes ----------
# The intake gate (main.nf): every BAM, CRAM, VCF and gVCF a row gives goes
# through INTAKE_FORMAT once, before any other task reads it. Rendered as
# Nextflow would: a file in the wrong column (a BAM as a CRAM, a VCF as a
# gVCF) stops the task, naming the row and column, and no role comes out
# for a later step to route on. The right column passes, with the role og
# read, and a receipt (bin/og-intake-receipt) of that role and the file's
# sha256, which every later intake task checks; a refusal writes none. The
# file is staged as in.data, so the script names no file. No validator is
# staged for the block: INTAKE_FORMAT calls none, so a misplaced VCF stops
# before any validator reads it.
awk '
  /^process INTAKE_FORMAT / { p = 1 }
  p && /^    script:/ { s = 1; next }
  s && /^    """/ { if (++q == 2) exit; next }
  s && q == 1 { print }' "${REPO}/modules/local/input_validation/main.nf" > "${WORK}/intake.groovy"
# intake COLUMN FILE: the rendered block on FILE given in COLUMN of row 1;
# sets OUT, RC and ROLE.
intake() {
  local column=$1 file=$2 t
  t=$(mktemp -d "${WORK}/if.XXXXXX")
  cp "$file" "${t}/in.data"
  : > "${t}/in.index"
  sed -e "s|\${column}|${column}|g" -e "s|\${row}|1|g" \
      -e "s|\${task.process}|INTAKE_FORMAT|g" -e "s|\${task.container.replaceFirst(/^\[^:@\]+\[:@\]/, '')}|test|g" \
      -e 's|\\\$|$|g' "${WORK}/intake.groovy" > "${t}/block.sh"
  if grep -n "[$]{" "${t}/block.sh" || grep -q 'validator' "${t}/block.sh"; then
    fail "INTAKE_FORMAT's block has a Groovy value this test does not render, or calls a validator"
  fi
  set +e
  OUT=$(cd "$t" && PATH="${PATH}:${REPO}/bin" bash -euo pipefail -c 'source ./block.sh; printf "ROLE=%s\n" "$ROLE"' 2>&1)
  RC=$?
  set -e
  ROLE=$(sed -n 's/^ROLE=//p' <<<"$OUT")
  RECEIPT="${t}/in.receipt"
}
intake cram "${WORK}/s1p.bam"; note
if [ "$RC" -ne 0 ] && [ -z "$ROLE" ] && [ ! -e "$RECEIPT" ] &&
   grep -q "^ERROR: samplesheet row 1, column cram: the file was given as a CRAM, but its bytes are a BAM" <<<"$OUT"; then
  pass "INTAKE_FORMAT refuses a BAM in the CRAM column, naming the row and column, before CRAM_TO_BAM reads it"
else
  fail "INTAKE_FORMAT, a BAM as a CRAM: rc=${RC}: ${OUT}"
fi
intake gvcf "${WORK}/s1.vcf"; note
if [ "$RC" -ne 0 ] && [ -z "$ROLE" ] && [ ! -e "$RECEIPT" ] &&
   grep -q "^ERROR: samplesheet row 1, column gvcf: the file was given as a gVCF, but its bytes are a VCF" <<<"$OUT"; then
  pass "INTAKE_FORMAT refuses a VCF in the companion gVCF column before GVCF_PRECHECK's validator reads it"
else
  fail "INTAKE_FORMAT, a VCF as a gVCF: rc=${RC}: ${OUT}"
fi
intake cram "${REPO}/tests/fixtures/identity-index/s.cram"; note
if [ "$RC" -eq 0 ] && [ "$ROLE" = cram ] && grep -q "^role[[:space:]]cram$" "$RECEIPT" &&
   (cd "$(dirname "$RECEIPT")" && "${REPO}/bin/og-intake-receipt" check 1 cram in.data in.index in.receipt); then
  pass "INTAKE_FORMAT passes an authentic CRAM in the CRAM column, as a CRAM"
else
  fail "INTAKE_FORMAT, an authentic CRAM: rc=${RC}: ${OUT}"
fi
intake bam "${WORK}/s1p.bam"; note
if [ "$RC" -eq 0 ] && [ "$ROLE" = bam ] && grep -q "^role[[:space:]]bam$" "$RECEIPT"; then
  pass "INTAKE_FORMAT passes a BAM in the BAM column, as a BAM"
else
  fail "INTAKE_FORMAT, a BAM: rc=${RC}: ${OUT}"
fi
intake vcf "${WORK}/s1.vcf"; note
if [ "$RC" -eq 0 ] && [ "$ROLE" = vcf ]; then
  pass "INTAKE_FORMAT passes a VCF in the VCF column, as a VCF"
else
  fail "INTAKE_FORMAT, a VCF: rc=${RC}: ${OUT}"
fi
# The prechecks after the gate read no column and make no format check of
# their own: the role is INTAKE_FORMAT's.
if ! grep -q 'og identity format' <(awk '/^process (ALIGNMENT|GVCF)_PRECHECK / { p = 1 } /^process INTAKE_FORMAT / { p = 0 } p' \
     "${REPO}/modules/local/input_validation/main.nf"); then
  pass "only INTAKE_FORMAT checks a file's format against its column"
else
  fail "a precheck after the gate runs og identity format itself"
fi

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
# A sketch extract cannot read: the failure names the row and column
# identity_check was given, never the file.
vcf "${WORK}/qe.vcf" "${SENT}E" QE
FAKE_SHORT=1 row "${SENT}E" "$(printf '%sA\n%sE' "$SENT" "$SENT")" -- vcf "${WORK}/qe.vcf" ""; sent
if [ "$RC" -ne 0 ] && grep -qF "samplesheet row 2, column vcf: the sketch of the VCF could not be kept to its exact calls (" <<<"$OUT"; then
  pass "a sketch extract cannot read is refused with the row and column"
else
  fail "a short sketch: rc=${RC}: ${OUT}"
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
    "could not be kept to its exact calls"; do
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
