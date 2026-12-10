#!/usr/bin/env bash
# The ClinVar contigs the sample VCF holds no record on are named, not left out.
#
# Step 06 and the CLINVAR_SCREEN module screen only the contigs both the
# sample VCF and the ClinVar P/LP file hold records on. A VCF with no chrX or
# chrM record (an autosome-only imputation merge, a vendor export) gave a
# finished screen with no hit there and nothing said those contigs were not
# screened. Both entry points now name each such contig with its P/LP record
# count, in the log and in the hits VCF header as
# ##PGP_CLINVAR_UNSCREENED_CONTIGS=chrM:1,chrX:3 (none when there is none).
#
# The real step 0 of each entry point runs here, with a bcftools stand-in for
# `index -s` on plain-text VCFs. The P/LP file has records on chr1, chrM, chrX,
# chrY and an NT_ contig the reference lacks:
#   1. a sample with chr1 records only: chrM, chrX and chrY are named with
#      their record counts, the NT_ contig is not, and the log says so;
#   2. a sample with records on every reference contig: none;
#   3. both entry points write the value into the hits VCF header.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${ROOT}/scripts/06-clinvar-screen.sh"
MOD="${ROOT}/modules/local/clinvar_screen/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# The bcftools stand-in: `index -s FILE` prints contig, length and record
# count for each contig with records, as bcftools does.
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
set -euo pipefail
[ "${1:-}" = index ] && [ "${2:-}" = -s ] || { echo "stand-in: no answer for: $*" >&2; exit 1; }
awk -F'\t' '!/^#/ { n[$1]++ } END { for (c in n) print c "\t.\t" n[c] }' "$3"
FAKE
chmod +x "${WORK}/bin/bcftools"
export PATH="${WORK}/bin:${PATH}"

HEAD=$(printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
recs() { echo "$HEAD"; for c in "$@"; do printf '%s\t100\t.\tA\tG\t.\t.\t.\n' "$c"; done; }
recs chr1 chr1 chrM chrX chrX chrX chrY NT_187361.1 > "${WORK}/plp.vcf"
recs chr1 chr1 > "${WORK}/autosomes.vcf"
recs chr1 chrM chrX chrY > "${WORK}/whole.vcf"
printf 'chr1\t1000\t6\t60\t61\nchrM\t1000\t1030\t60\t61\nchrX\t1000\t2060\t60\t61\nchrY\t1000\t3090\t60\t61\n' \
  > "${WORK}/ref.fa.fai"
WANT="chrM:1,chrX:3,chrY:1"

# --- scripts/06-clinvar-screen.sh -----------------------------------------------------
STEP0="${WORK}/step0.sh"
awk '/^# Step 0: /, /^SAMPLE_DROPPED=/' "$SCRIPT" > "$STEP0"
grep -q '^SAMPLE_TARGETS=' "$STEP0" || fail "step 06: step 0 not found"
# Print what step 0 leaves for the header line.
# shellcheck disable=SC2016 # expands in the extracted step, not here
echo 'printf "%s" "$UNSCREENED_CONTIGS" > unscreened.value' >> "$STEP0"

# bash_step0 VCF: step 0 of step 06 in its own folder; its log goes to log.
bash_step0() {
  local out
  out="${WORK}/bash-$(basename "$1" .vcf)"
  mkdir -p "$out"
  (
    cd "$out"
    VCF="${WORK}/$1" CLINVAR="${WORK}/plp.vcf" REF="${WORK}/ref.fa" OUTPUT_DIR="$out" SAMPLE=S \
      bash -c 'set -euo pipefail
        bcftools_run() { "$@"; }
        cpath() { printf "%s" "$1"; }
        . "$1"' _ "$STEP0" > log
  ) || fail "step 06: step 0 failed on $1"
  OUT=$out
}

bash_step0 autosomes.vcf
[ "$(cat "${OUT}/unscreened.value")" = "$WANT" ] \
  || fail "step 06: unscreened contigs are '$(cat "${OUT}/unscreened.value")', want '${WANT}'"
grep -q "NOTICE: not screened: .* 3 ClinVar contigs .*: ${WANT}\." "${OUT}/log" \
  || fail "step 06: the log does not name the contigs it did not screen: $(cat "${OUT}/log")"
bash_step0 whole.vcf
[ "$(cat "${OUT}/unscreened.value")" = none ] \
  || fail "step 06: a sample with records on every contig gives '$(cat "${OUT}/unscreened.value")', want 'none'"
grep -q 'not screened' "${OUT}/log" && fail "step 06: a full screen logs contigs as not screened"
grep -q 'print "##PGP_CLINVAR_UNSCREENED_CONTIGS=" unscreened' "$SCRIPT" \
  || fail "step 06: the hits VCF header does not carry the unscreened contigs"

# --- modules/local/clinvar_screen/main.nf ---------------------------------------------
# Step 0 of the process script, with Groovy's escapes undone and its inputs
# filled in.
NF0="${WORK}/nf-step0.tmpl"
awk '/^    # Step 0: /, /> sample_dropped\.txt$/' "$MOD" | sed 's/\\\(.\)/\1/g' > "$NF0"
grep -q 'sample_targets.tsv' "$NF0" || fail "CLINVAR_SCREEN: step 0 not found"

# nf_step0 VCF: step 0 of the module in its own task folder; its log goes to log.
nf_step0() {
  local out
  out="${WORK}/nf-$(basename "$1" .vcf)"
  mkdir -p "$out"
  sed -e "s|\${reference_fai}|${WORK}/ref.fa.fai|g" -e "s|\${vcf}|${WORK}/$1|g" \
    -e "s|\${clinvar}|${WORK}/plp.vcf|g" "$NF0" > "${out}/step0.sh"
  # shellcheck disable=SC2016 # a literal ${ in the filled-in script
  if grep -n '\${' "${out}/step0.sh" | grep -q .; then
    fail "CLINVAR_SCREEN: step 0 uses an input this test does not fill in: $(grep -n '\${' "${out}/step0.sh" | head -1)"
  fi
  (cd "$out" && bash -c 'set -euo pipefail; . ./step0.sh' > "${out}/log") \
    || fail "CLINVAR_SCREEN: step 0 failed on $1"
  OUT=$out
}

nf_step0 autosomes.vcf
[ "$(cat "${OUT}/unscreened_contigs.txt" 2>/dev/null)" = "$WANT" ] \
  || fail "CLINVAR_SCREEN: unscreened contigs are '$(cat "${OUT}/unscreened_contigs.txt" 2>/dev/null)', want '${WANT}'"
grep -q "NOTICE: not screened: .* 3 ClinVar contigs .*: ${WANT}\." "${OUT}/log" \
  || fail "CLINVAR_SCREEN: the log does not name the contigs it did not screen: $(cat "${OUT}/log")"
nf_step0 whole.vcf
[ "$(cat "${OUT}/unscreened_contigs.txt")" = none ] \
  || fail "CLINVAR_SCREEN: a sample with records on every contig gives '$(cat "${OUT}/unscreened_contigs.txt")', want 'none'"
grep -Fq 'print "##PGP_CLINVAR_UNSCREENED_CONTIGS=" u' "$MOD" \
  || fail "CLINVAR_SCREEN: the hits VCF header does not carry the unscreened contigs"
# shellcheck disable=SC2016 # the module's text, escapes and all
grep -Fq -- '-v u="\$(cat unscreened_contigs.txt)"' "$MOD" \
  || fail "CLINVAR_SCREEN: the header line does not read unscreened_contigs.txt"

echo "OK: both entry points name the ClinVar contigs the sample VCF holds no record on"
