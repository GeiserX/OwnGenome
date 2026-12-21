#!/usr/bin/env bash
# The conflicting-variant screen covers the conflicting file's own contigs.
#
# Step 06 and the CLINVAR_SCREEN module screen two ClinVar files: the P/LP
# file (the hits) and the conflicting subset (records labelled conflicting
# that at least one lab submitted as pathogenic). Both entry points used to
# take the contigs to screen from the P/LP file only, so a conflicting record
# on a contig the P/LP file held no record on was dropped from the subset and
# the sample, and the conflicting table could read as checked with nothing
# found. The contigs now come from both files (on the reference).
#
# The real step 0 of each entry point runs here, with a bcftools stand-in for
# `index -s` on plain-text VCFs. The P/LP file has chr1 only, the conflicting
# file chr1, chr2 and an NT_ contig the reference lacks, and the sample chr1,
# chr2 and chr3:
#   1. with the conflicting file, chr2 is in the targets both files are
#      normalised on and in the sample's targets; chr3 and the NT_ contig are not;
#   2. without it, the targets are the P/LP contigs only, as before;
#   3. a sample with no contig in common with the P/LP file still stops, even
#      when the conflicting file shares one;
#   4. step 3c normalises the conflicting file on those targets, and step 2
#      the sample on its targets.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${ROOT}/scripts/06-clinvar-screen.sh"
MOD="${ROOT}/modules/local/clinvar_screen/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# The bcftools stand-in: `index -s FILE` prints contig, length and record
# count for each contig with records, as bcftools does, and
# `query -f FORMAT FILE` prints each record's contig.
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
set -euo pipefail
case "${1:-} ${2:-}" in
  "index -s") awk -F'\t' '!/^#/ { n[$1]++ } END { for (c in n) print c "\t.\t" n[c] }' "$3" ;;
  "query -f") awk -F'\t' '!/^#/ { print $1 }' "$4" ;;
  *) echo "stand-in: no answer for: $*" >&2; exit 1 ;;
esac
FAKE
chmod +x "${WORK}/bin/bcftools"
export PATH="${WORK}/bin:${PATH}"

HEAD=$(printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
recs() { echo "$HEAD"; for c in "$@"; do printf '%s\t100\t.\tA\tG\t.\t.\t.\n' "$c"; done; }
recs chr1 > "${WORK}/plp.vcf"
recs chr1 chr2 NT_187361.1 > "${WORK}/conflicting.vcf"
recs chr1 chr2 chr3 > "${WORK}/sample.vcf"
recs chr2 > "${WORK}/sample_chr2.vcf"
printf 'chr1\t1000\t6\t60\t61\nchr2\t1000\t1030\t60\t61\nchr3\t1000\t2060\t60\t61\n' > "${WORK}/ref.fa.fai"

# contigs FILE: the contigs a targets file names, on one line.
contigs() { cut -f1 "$1" | paste -sd' ' -; }

# --- scripts/06-clinvar-screen.sh -----------------------------------------------------
STEP0="${WORK}/step0.sh"
awk '/^# Step 0: /, /^SAMPLE_DROPPED=/' "$SCRIPT" > "$STEP0"
grep -q '^SAMPLE_TARGETS=' "$STEP0" || fail "step 06: step 0 not found"

# bash_step0 VCF [CONFLICTING]: step 0 of step 06 in its own folder.
bash_step0() {
  local out
  out="${WORK}/bash-$(basename "$1" .vcf)-${2:+conf}"
  mkdir -p "$out"
  (
    cd "$out"
    VCF="${WORK}/$1" CLINVAR="${WORK}/plp.vcf" REF="${WORK}/ref.fa" \
      CONFLICTING="${2:+${WORK}/$2}" OUTPUT_DIR="$out" SAMPLE=S \
      bash -c 'set -euo pipefail
        bcftools_run() { "$@"; }
        cpath() { printf "%s" "$1"; }
        [ -z "$CONFLICTING" ] || : > "${CONFLICTING}.tbi"
        CONFLICTING=${CONFLICTING:-/nonexistent/conflicting.vcf.gz}
        . "$1"' _ "$STEP0"
  ) || return 1
  OUT=$out
}

bash_step0 sample.vcf conflicting.vcf
[ "$(contigs "${OUT}/S_clinvar_targets.tsv")" = "chr1 chr2" ] \
  || fail "step 06: ClinVar targets are '$(contigs "${OUT}/S_clinvar_targets.tsv")', want 'chr1 chr2'"
[ "$(contigs "${OUT}/S_sample_targets.tsv")" = "chr1 chr2" ] \
  || fail "step 06: sample targets are '$(contigs "${OUT}/S_sample_targets.tsv")', want 'chr1 chr2'"
[ "$(cut -f2,3 "${OUT}/S_clinvar_targets.tsv" | sort -u)" = "$(printf '1\t2147483647')" ] \
  || fail "step 06: targets do not span whole contigs"

bash_step0 sample.vcf
[ "$(contigs "${OUT}/S_clinvar_targets.tsv")" = "chr1" ] \
  || fail "step 06 without the conflicting file: ClinVar targets are '$(contigs "${OUT}/S_clinvar_targets.tsv")', want 'chr1'"
[ "$(contigs "${OUT}/S_sample_targets.tsv")" = "chr1" ] \
  || fail "step 06 without the conflicting file: sample targets are '$(contigs "${OUT}/S_sample_targets.tsv")', want 'chr1'"

if bash_step0 sample_chr2.vcf conflicting.vcf 2> "${WORK}/err"; then
  fail "step 06: a sample with no contig in common with the P/LP file did not stop"
fi
grep -q 'no contig name in common' "${WORK}/err" || fail "step 06: wrong error: $(cat "${WORK}/err")"

grep -Eq "bcftools view --no-version -T '\\\$\(cpath \"\\\$CLINVAR_TARGETS\"\)' -Ou '\\\$\(cpath \"\\\$CONFLICTING\"\)'" "$SCRIPT" \
  || fail "step 06: step 3c does not normalise the conflicting file on the ClinVar targets"
grep -Eq "bcftools view --no-version -f '\\\$\{FILTER\}' -T '\\\$\(cpath \"\\\$SAMPLE_TARGETS\"\)' -Ou '\\\$\(cpath \"\\\$VCF\"\)'" "$SCRIPT" \
  || fail "step 06: step 2 does not filter the sample on the sample targets"

# --- modules/local/clinvar_screen/main.nf ---------------------------------------------
# Step 0 of the process script, with Groovy's escapes undone and its inputs
# filled in. The conflicting file is staged as clinvar_conflicting_plp.vcf.gz.
NF0="${WORK}/nf-step0.tmpl"
awk '/^    # Step 0: /, /> sample_dropped\.txt$/' "$MOD" | sed 's/\\\(.\)/\1/g' > "$NF0"
grep -q 'sample_targets.tsv' "$NF0" || fail "CLINVAR_SCREEN: step 0 not found"

# nf_step0 VCF yes|no: step 0 of the module in its own task folder.
nf_step0() {
  local out
  out="${WORK}/nf-$(basename "$1" .vcf)-$2"
  mkdir -p "$out"
  cp "${WORK}/conflicting.vcf" "${out}/clinvar_conflicting_plp.vcf.gz"
  sed -e "s|\${reference_fai}|${WORK}/ref.fa.fai|g" -e "s|\${vcf}|${WORK}/$1|g" \
    -e "s|\${clinvar}|${WORK}/plp.vcf|g" -e "s|\${has_conflicting}|$2|g" "$NF0" > "${out}/step0.sh"
  # shellcheck disable=SC2016 # a literal ${ in the filled-in script
  if grep -n '\${' "${out}/step0.sh" | grep -v '\${FILTER}' | grep . > /dev/null; then
    fail "CLINVAR_SCREEN: step 0 uses an input this test does not fill in: $(grep -n '\${' "${out}/step0.sh" | head -1)"
  fi
  (cd "$out" && bash -c 'set -euo pipefail; . ./step0.sh') || return 1
  OUT=$out
}

nf_step0 sample.vcf yes
[ "$(contigs "${OUT}/clinvar_targets.tsv")" = "chr1 chr2" ] \
  || fail "CLINVAR_SCREEN: ClinVar targets are '$(contigs "${OUT}/clinvar_targets.tsv")', want 'chr1 chr2'"
[ "$(contigs "${OUT}/sample_targets.tsv")" = "chr1 chr2" ] \
  || fail "CLINVAR_SCREEN: sample targets are '$(contigs "${OUT}/sample_targets.tsv")', want 'chr1 chr2'"
[ "$(cat "${OUT}/sample_dropped.txt")" = "chr3" ] \
  || fail "CLINVAR_SCREEN: dropped contigs are '$(cat "${OUT}/sample_dropped.txt")', want 'chr3'"

nf_step0 sample.vcf no
[ "$(contigs "${OUT}/clinvar_targets.tsv")" = "chr1" ] \
  || fail "CLINVAR_SCREEN without the conflicting file: ClinVar targets are '$(contigs "${OUT}/clinvar_targets.tsv")', want 'chr1'"
[ "$(contigs "${OUT}/sample_targets.tsv")" = "chr1" ] \
  || fail "CLINVAR_SCREEN without the conflicting file: sample targets are '$(contigs "${OUT}/sample_targets.tsv")', want 'chr1'"

if nf_step0 sample_chr2.vcf yes 2> "${WORK}/err"; then
  fail "CLINVAR_SCREEN: a sample with no contig in common with the P/LP file did not stop"
fi
grep -q 'no contig name in common' "${WORK}/err" || fail "CLINVAR_SCREEN: wrong error: $(cat "${WORK}/err")"

grep -Eq 'bcftools view -T clinvar_targets\.tsv -Ou clinvar_conflicting_plp\.vcf\.gz' "$MOD" \
  || fail "CLINVAR_SCREEN: step 3c does not normalise the conflicting file on the ClinVar targets"
grep -Eq 'bcftools view -f "\\\$\{FILTER\}" -T sample_targets\.tsv' "$MOD" \
  || fail "CLINVAR_SCREEN: step 2 does not filter the sample on the sample targets"

echo "OK: the conflicting screen covers the conflicting file's own contigs in both entry points"
