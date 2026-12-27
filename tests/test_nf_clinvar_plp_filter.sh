#!/usr/bin/env bash
# The Nextflow ClinVar screen keeps only ClinVar's P/LP records.
#
# modules/local/clinvar_screen/main.nf reads every record left in its
# ClinVar copy (CLINVAR_NORM) as a Pathogenic/Likely_pathogenic hit: the
# summary counts them, the carrier list and the couple screen name them.
# --clinvar should be setup's P/LP subset, but nothing checked it, so a full
# ClinVar file (clinvar_chr.vcf.gz, which sits beside it) turned benign and
# uncertain alleles into P/LP hits. The module now applies setup's own rule
# (og-setup install/base/clinvar.rs) to the normalised copy it matches
# against, which CLINVAR_NORM makes from the run's ClinVar file.
#
# The module's step 1 runs here with a bcftools stand-in on plain-text VCFs:
#   1. a full ClinVar file with Benign, Likely_benign, Uncertain_significance,
#      Conflicting, Pathogenic, Likely_pathogenic and
#      Pathogenic/Likely_pathogenic records keeps only the last three, with
#      a notice naming the setup subset;
#   2. the step reads CLINVAR_NORM's copy, never one beside the source file;
#   3. setup's subset passes unchanged, with no notice;
#   4. the rule is setup's, letter for letter;
#   5. the isec and annotate that write the hits read that filtered copy,
#      CLINVAR_PLP, and CLINVAR_NORM is never set to it;
#   6. the build check (og clinvar ref-check, where the module has it)
#      reads the whole normalised copy, not the P/LP subset: records the
#      filter drops still count against the REF-mismatch limit.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
MOD="${ROOT}/modules/local/clinvar_screen/main.nf"
SETUP_RS="${ROOT}/rust/crates/og-setup/src/install/base/clinvar.rs"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# The module's step 1 (through the line before step 2), with the Groovy
# escapes undone. ${clinvar}, ${clinvar_norm} and ${reference} are Groovy's; the shell
# sets them.
awk '/^process CLINVAR_SCREEN \{/ { on = 1 } on && /# Step 1: / { p = 1 } on && /# Step 2: / { exit } p' "$MOD" \
  | sed -e 's/\\\$/$/g' -e 's/\\\\/\\/g' > "${WORK}/step1.sh"
[ -s "${WORK}/step1.sh" ] || fail "no step 1 found in ${MOD}"

# The P/LP rule setup builds clinvar_pathogenic_chr.vcf.gz with.
SETUP_RULE=$(grep -oE '"CLNSIG~\\"Pathogenic\\" \|\| CLNSIG~\\"Likely_pathogenic\\""' "$SETUP_RS" \
  | sed -e 's/^"//' -e 's/"$//' -e 's/\\"/"/g')
[ -n "$SETUP_RULE" ] || fail "setup's P/LP rule not found in ${SETUP_RS}"

# A bcftools stand-in for the calls step 1 makes, on plain-text VCFs.
cat > "${WORK}/fake.sh" <<'FAKE'
bcftools() {
  local sub=$1 incl='' out='' in='' a
  shift
  while [ $# -gt 0 ]; do
    a=$1; shift
    case "$a" in
      -i) incl=$1; shift ;;
      -o) out=$1; shift ;;
      -T|-f|-m|-c) shift ;;
      -t|-n|-Ou|-Oz|--no-version) [ "$a" = -n ] && in=COUNT ;;
      *) if [ "$in" = COUNT ]; then grep -vc '^#' "$a" || true; return 0; fi; in=$a ;;
    esac
  done
  case "$sub" in
    index) [ -n "$in" ] && : > "${in}.tbi" ;;
    norm) if [ -n "$in" ]; then cat "$in" > "$out"; else cat > "$out"; fi ;;
    view)
      if [ -n "$incl" ]; then
        [ "$incl" = "$SETUP_RULE" ] || { echo "bcftools view -i '${incl}', not setup's rule" >&2; return 1; }
        awk -F'\t' '/^#/ { print; next }
          { s = $8; sub(/.*CLNSIG=/, "", s); sub(/;.*/, "", s) }
          s ~ /Pathogenic/ || s ~ /Likely_pathogenic/' "$in" > "$out"
      elif [ -n "$out" ]; then cat "$in" > "$out"
      else cat "$in"; fi ;;
  esac
}
# og clinvar ref-check: records the file it was given, as the last argument.
og() {
  [ "$1 $2" = "clinvar ref-check" ] || { echo "og $*: not a call step 1 makes" >&2; return 1; }
  printf '%s\n' "${@: -1}" >> refcheck_read.txt
}
FAKE

HEADER=$(printf '##fileformat=VCFv4.1\n##INFO=<ID=CLNSIG,Number=.,Type=String,Description="sig">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
rec() { printf 'chr1\t%s\t%s\tA\tG\t.\t.\tALLELEID=%s;CLNSIG=%s;CLNREVSTAT=criteria_provided\n' "$1" "$2" "$2" "$3"; }
{
  echo "$HEADER"
  rec 100 1 Benign
  rec 200 2 Likely_benign
  rec 300 3 Uncertain_significance
  rec 400 4 Conflicting_classifications_of_pathogenicity
  rec 500 5 Pathogenic
  rec 600 6 Likely_pathogenic
  rec 700 7 Pathogenic/Likely_pathogenic
} > "${WORK}/full.txt"
{
  echo "$HEADER"
  rec 500 5 Pathogenic
  rec 600 6 Likely_pathogenic
  rec 700 7 Pathogenic/Likely_pathogenic
} > "${WORK}/subset.txt"

# run_step1 DIR CLINVAR: step 1 in DIR, with CLINVAR's copy from CLINVAR_NORM; prints CLINVAR_NORM's IDs, one line.
run_step1() {
  local dir=$1
  mkdir -p "$dir"
  cp "$2" "${dir}/clinvar_norm.vcf.gz"
  ( cd "$dir" && SETUP_RULE="$SETUP_RULE" clinvar=$2 clinvar_norm=clinvar_norm.vcf.gz reference=ref.fa bash -c '
      set -euo pipefail
      . "$1"; . "$2"
      bcftools view "$CLINVAR_PLP" | awk -F"\t" "!/^#/ { print \$3 }" | paste -sd, - > ids.txt
    ' _ "${WORK}/fake.sh" "${WORK}/step1.sh" > log.txt 2>&1 ) || { cat "${dir}/log.txt" >&2; fail "step 1 failed in ${dir}"; }
  cat "${dir}/ids.txt"
}

# 1. A full ClinVar file, normalised here.
cp "${WORK}/full.txt" "${WORK}/clinvar_chr.vcf.gz"
GOT=$(run_step1 "${WORK}/t1" "${WORK}/clinvar_chr.vcf.gz")
[ "$GOT" = "5,6,7" ] || fail "a full ClinVar file leaves records ${GOT} to match, want only the P/LP ones 5,6,7"
grep -q 'NOTICE: 4 records of .* are not Pathogenic or Likely_pathogenic .*clinvar_pathogenic_chr.vcf.gz' "${WORK}/t1/log.txt" \
  || fail "no notice that 4 non-P/LP records were left out: $(cat "${WORK}/t1/log.txt")"
echo "PASS 1: a full ClinVar file keeps only its P/LP records, with a notice"

# 2. A copy beside the source, newer than it and of another release, is not read.
mkdir -p "${WORK}/beside"
cp "${WORK}/full.txt" "${WORK}/beside/clinvar_chr.vcf.gz"
touch -t 202001010000 "${WORK}/beside/clinvar_chr.vcf.gz"
{ echo "$HEADER"; rec 800 8 Pathogenic; } > "${WORK}/beside/clinvar_chr.norm.vcf.gz"
: > "${WORK}/beside/clinvar_chr.norm.vcf.gz.tbi"
GOT=$(run_step1 "${WORK}/t2" "${WORK}/beside/clinvar_chr.vcf.gz")
[ "$GOT" = "5,6,7" ] || fail "with another release's copy beside the source the screen reads ${GOT}, want 5,6,7"
echo "PASS 2: a copy beside the source is not read"

# 3. Setup's subset passes unchanged, with no notice.
cp "${WORK}/subset.txt" "${WORK}/clinvar_pathogenic_chr.vcf.gz"
GOT=$(run_step1 "${WORK}/t3" "${WORK}/clinvar_pathogenic_chr.vcf.gz")
[ "$GOT" = "5,6,7" ] || fail "setup's P/LP subset leaves ${GOT}, want all of 5,6,7"
if grep -q 'not Pathogenic or Likely_pathogenic' "${WORK}/t3/log.txt"; then
  fail "a notice on setup's own subset: $(cat "${WORK}/t3/log.txt")"
fi
echo "PASS 3: setup's subset passes unchanged"

# 4 and 5. The rule is setup's (the stand-in refuses another), and the hits'
# isec and annotate read CLINVAR_NORM, which nothing after step 1 resets.
BODY=$(awk '/^process CLINVAR_SCREEN \{/ { on = 1 } on && /# Step 2: / { p = 1 } on && /^    stub:/ { exit } p' "$MOD")
# shellcheck disable=SC2016  # the module's text, Groovy escape included
grep -qF 'bcftools isec --no-version -n=2 -w1 -Oz -o shared.vcf.gz candidates.vcf.gz "\${CLINVAR_PLP}"' <<<"$BODY" \
  || fail "the hits' bcftools isec does not read CLINVAR_PLP"
# shellcheck disable=SC2016  # the module's text, Groovy escape included
grep -qF 'bcftools annotate --no-version -a "\${CLINVAR_PLP}"' <<<"$BODY" \
  || fail "the hits' bcftools annotate does not read CLINVAR_PLP"
if grep -qE 'CLINVAR_(NORM|PLP)=' <<<"$BODY"; then
  fail "CLINVAR_NORM or CLINVAR_PLP is set again after step 1"
fi
if grep -q 'CLINVAR_NORM=clinvar_plp' "${WORK}/step1.sh"; then
  fail "CLINVAR_NORM is replaced by the P/LP subset, so a check on CLINVAR_NORM sees only P/LP records"
fi
echo "PASS 4-5: setup's rule, and the hits read the filtered copy"

# 6. The build check reads the whole normalised copy, never the P/LP subset.
if grep -q 'og clinvar ref-check' "${WORK}/step1.sh"; then
  for t in t1 t2; do
    READ=$(cat "${WORK}/${t}/refcheck_read.txt" 2>/dev/null || true)
    case "$READ" in
      clinvar_norm.vcf.gz) ;;
      *) fail "${t}: og clinvar ref-check read '${READ}', want the whole normalised copy" ;;
    esac
  done
  echo "PASS 6: the build check reads the whole normalised copy"
else
  echo "skip 6: this module has no og clinvar ref-check"
fi
