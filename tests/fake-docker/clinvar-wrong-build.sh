#!/usr/bin/env bash
# Step 06 (scripts/06-clinvar-screen.sh) refuses a ClinVar file on another
# build than the run's GRCh38 reference, before it writes any hit:
#   - a ClinVar file whose ##reference= line says GRCh37;
#   - one with no build line whose REF differs from the reference in more
#     than 1 in 100 records (bcftools norm -c w's REF_MISMATCH warnings);
#   - a normalised copy an earlier run made, reused without a rebuild;
#   - the conflicting subset, checked the same way.
# A GRCh38 file with a few mismatches passes and writes its hits.
# The docker run hook runs each container command on the host, with /genome
# mapped to GENOME_DIR and a fake bcftools first on PATH: its norm writes
# FAKE_RECORDS records under a ##reference=FAKE_REFERENCE line (or
# FAKE_CONF_REFERENCE for the conflicting subset) and FAKE_MISMATCH
# REF_MISMATCH lines on standard error. og clinvar ref-check is the real og
# (bin/og); the other og verbs are fakes.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
C="${GENOME_DIR}/clinvar"
NORM="${C}/clinvar_pathogenic_chr.norm.vcf.gz"
HITS="${GENOME_DIR}/sample1/clinvar/sample1_clinvar_hits.vcf"
seed_reference "$GENOME_DIR"
# Step 06 reads the whole reference for its key; 3 GB each time would take minutes.
truncate -s 4096 "$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1

TOOLS="${CASE_WORK}/tools"
mkdir -p "$TOOLS"
export FAKE_TOOL_LOG="${CASE_WORK}/tools.log" REAL_OG="${REPO_ROOT}/bin/og"
"$REAL_OG" clinvar --help > /dev/null || fail "bin/og does not run; build it with scripts/setup.sh --og"

cat > "${TOOLS}/bcftools" <<'TOOL'
#!/usr/bin/env bash
set -uo pipefail
args="$*"
printf '%s\n' "bcftools ${args}" >> "$FAKE_TOOL_LOG"
sub=$1
shift
out="" last="" h=false n=false s=false
while [ $# -gt 0 ]; do
  case "$1" in
    -o) out=$2; shift 2; continue ;;
    -h) h=true ;;
    -n) n=true ;;
    -s) s=true ;;
  esac
  last=$1
  shift
done
case "$last" in -*|"") last=-; cat > /dev/null ;; esac
if [ "$last" != - ] && [ ! -e "$last" ]; then echo "fake bcftools: ${last}: No such file" >&2; exit 1; fi
case "$sub" in
  index)
    if $s; then printf 'chr1\t248956422\t3\n'
    elif $n; then echo 3
    else : > "${last}.tbi"
    fi
    exit 0 ;;
  view)
    if $h; then printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'; exit 0; fi
    case " ${args} " in *" -H "*) printf 'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'; exit 0 ;; esac ;;
  query)
    # The sample's contigs, from its records.
    if [ -z "$out" ]; then case "$args" in *%CHROM*) echo chr1 ;; esac; else : > "$out"; fi
    exit 0 ;;
esac
ref=""
if [ "$sub" = norm ]; then
  ref=${FAKE_REFERENCE:-}
  [[ "$out" != *conflicting_norm* ]] || ref=${FAKE_CONF_REFERENCE:-}
  for _ in $(seq "${FAKE_MISMATCH:-0}"); do printf 'REF_MISMATCH\tchr1\t1000\tA\tC\n' >&2; done
fi
{
  printf '##fileformat=VCFv4.2\n'
  [ -z "$ref" ] || printf '##reference=%s\n' "$ref"
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  if [ "$sub" = norm ]; then
    for i in $(seq "${FAKE_RECORDS:-200}"); do printf 'chr1\t%s\t.\tA\tG\t.\t.\t.\n' "$((1000 + i))"; done
  fi
} > "${out:-/dev/stdout}"
TOOL

cat > "${TOOLS}/og" <<'TOOL'
#!/usr/bin/env bash
set -uo pipefail
printf '%s\n' "og $*" >> "$FAKE_TOOL_LOG"
case "$1 $2" in
  "clinvar ref-check") exec "$REAL_OG" "$@" ;;
  "clinvar join-adjacent")
    if [ "$4" = tag ]; then cat "${@: -1}"; else cat; fi ;;
  "clinvar hits")
    printf 'chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\tzygosity\tcombined_allele\tdp\tgq\tlow_confidence\tconfirmation\tclndn\n' ;;
  "clinvar deep-intronic")
    cat > /dev/null
    printf 'chrom\tpos\tref\talt\tgenotype\n' ;;
  "clinvar conflicting-hits")
    case " $* " in *" --skip "*) printf "# not checked: %s\\n" "${*##*--skip }" ;; *) cat > /dev/null ;; esac
    printf 'chrom\tpos\tref\talt\tgenotype\n' ;;
  "cdna check"|"cdna scan")
    while [ $# -gt 0 ]; do
      if [ "$1" = --out ]; then printf 'header\n' > "$2"; fi
      shift
    done ;;
  *) echo "fake og: no answer for: $*" >&2; exit 1 ;;
esac
TOOL
chmod +x "${TOOLS}/bcftools" "${TOOLS}/og"

cat > "${CASE_WORK}/hook-run" <<'HOOK'
#!/usr/bin/env bash
set -uo pipefail
shift   # the image
validator=''
while IFS= read -r v; do
  case "$v" in
    *:/pgp-input-validation.sh:ro) validator=${v%:/pgp-input-validation.sh:ro} ;;
    *:/genome/clinvar*) ;;
    *:/genome/*) [ -d "${v%%:*}/clinvar" ] && cd "${v%%:*}/clinvar" ;;
  esac
done <<<"${FAKE_DOCKER_VOLUMES:-}"
cmd=()
for a in "$@"; do
  if [ "$a" = /pgp-input-validation.sh ]; then
    [ -f "$validator" ] || { echo 'fixture: no input validator mounted' >&2; exit 1; }
    a=$validator
  fi
  a=${a//\/pgp-bin\/og/og}
  cmd+=("${a//\/genome\//${GENOME_DIR}/}")
done
PATH="${FAKE_TOOLS}:${PATH}" exec "${cmd[@]}"
HOOK
chmod +x "${CASE_WORK}/hook-run"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-run" FAKE_TOOLS="$TOOLS"

# fresh: no normalised copy and no screen yet, so the next run builds both.
fresh() {
  rm -rf "${GENOME_DIR}/sample1/clinvar" "$NORM" "${NORM}.tbi" \
    "${C}/clinvar_conflicting_plp_chr.vcf.gz" "${C}/clinvar_conflicting_plp_chr.vcf.gz.tbi"
  : > "$FAKE_TOOL_LOG"
}
# refused NAME WHAT: the run stopped, said why, and wrote no hit.
refused() {
  [ "$RC" -ne 0 ] || fail "$1: step 06 exited 0 with a ClinVar file on another build (${2})"
  output_has "$1" 'is refused'
  [ ! -e "$HITS" ] || fail "$1: step 06 wrote ${HITS} with a ClinVar file on another build"
}

# --- A GRCh38 file with 2 mismatches in 200 records passes -------------------------
fresh
FAKE_REFERENCE=GRCh38 FAKE_MISMATCH=2 run_rc grch38 "${SCRIPTS}/06-clinvar-screen.sh" sample1
expect_rc grch38 0
[ -f "$HITS" ] || fail "grch38: a GRCh38 ClinVar wrote no hits file"
output_has grch38 'ClinVar build check of .*clinvar_pathogenic_chr\.vcf\.gz: 2 of 200 records have a REF the reference lacks; ##reference=GRCh38'
echo "a GRCh38 ClinVar passes the build check and writes its hits: PASS"

# --- A ClinVar file that says GRCh37 -----------------------------------------------
fresh
FAKE_REFERENCE=GRCh37 run_rc grch37-header "${SCRIPTS}/06-clinvar-screen.sh" sample1
refused grch37-header '##reference=GRCh37'
output_has grch37-header '##reference=GRCh37, another build'
echo "a ClinVar file whose header says GRCh37 is refused: PASS"

# --- No build line, but most REFs differ from the reference --------------------------
fresh
FAKE_MISMATCH=150 run_rc mismatches "${SCRIPTS}/06-clinvar-screen.sh" sample1
refused mismatches '150 of 200 REF mismatches'
output_has mismatches '150 of its 200 records have a REF the reference does not have'
echo "a ClinVar file whose REFs mostly differ from the reference is refused: PASS"

# --- A normalised copy on another build, made by an earlier run ------------------------
# The first run makes the GRCh37 copy and is refused. The second finds that copy
# current and must refuse it too.
fresh
FAKE_REFERENCE=GRCh37 run_rc old-copy-made "${SCRIPTS}/06-clinvar-screen.sh" sample1
refused old-copy-made 'a new GRCh37 copy'
: > "$FAKE_TOOL_LOG"
run_rc old-copy "${SCRIPTS}/06-clinvar-screen.sh" sample1
refused old-copy 'a reused GRCh37 copy'
! grep -q '^bcftools norm .*-o [^ ]*clinvar_pathogenic_chr\.norm' "$FAKE_TOOL_LOG" \
  || fail "old-copy: the fresh copy was rebuilt, so the reuse path was not tested"
echo "a reused normalised copy on another build is refused too: PASS"

# --- The conflicting subset on another build -----------------------------------------
fresh
printf 'placeholder\n' > "${C}/clinvar_conflicting_plp_chr.vcf.gz"
printf 'placeholder\n' > "${C}/clinvar_conflicting_plp_chr.vcf.gz.tbi"
FAKE_REFERENCE=GRCh38 FAKE_CONF_REFERENCE=GRCh37 run_rc conflicting "${SCRIPTS}/06-clinvar-screen.sh" sample1
[ "$RC" -ne 0 ] || fail "conflicting: step 06 exited 0 with a conflicting subset on GRCh37"
output_has conflicting 'clinvar_conflicting_plp_chr\.vcf\.gz is refused'
[ ! -e "${GENOME_DIR}/sample1/clinvar/sample1_clinvar_conflicting.tsv" ] \
  || fail "conflicting: step 06 wrote the conflicting table from a subset on GRCh37"
echo "a conflicting subset on another build is refused: PASS"
