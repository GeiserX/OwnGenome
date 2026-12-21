#!/usr/bin/env bash
# benchmark-variants.sh compares two callers on the same scope. A caller run
# with INTERVALS=chr22 holds records on chr22 only; compared with a
# whole-genome call over whole files, every record on another contig would
# count as a disagreement. Without --regions or INTERVALS the script compares
# such a pair on the contigs both hold, warns, and writes the scope of every
# pair in summary.txt and in comparison.tsv's Scope column.
# The hook below stands in for bcftools: norm copies the plain-text records,
# index -s counts them per contig and isec intersects them within -r.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook
S="${GENOME_DIR}/sample1"

rec() { printf '%s\t%s\t.\t%s\t%s\t50\tPASS\t.\tGT\t0/1\n' "$@"; }
chr20() { rec chr20 100 A G; rec chr20 200 C T; rec chr20 300 G A; }
chr22() { rec chr22 100 A G; rec chr22 200 C T; }
# DeepVariant and FreeBayes: the whole genome (chr20 and chr22).
# GATK: INTERVALS=chr22. Octopus: chr1 only, no contig in common with GATK.
{ chr20; chr22; } > "${S}/vcf/sample1.vcf.gz"
mkdir -p "${S}/vcf_gatk" "${S}/vcf_freebayes" "${S}/vcf_octopus"
chr22 > "${S}/vcf_gatk/sample1.vcf.gz"
{ chr20; chr22; } > "${S}/vcf_freebayes/sample1.vcf.gz"
rec chr1 100 A G > "${S}/vcf_octopus/sample1.vcf.gz"
for d in vcf_gatk vcf_freebayes vcf_octopus; do : > "${S}/${d}/sample1.vcf.gz.tbi"; done

cat > "${CASE_WORK}/hook-bcftools" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
if [ "$1" = bash ] && [[ "$*" == *"bcftools norm"* ]]; then
  # bash -euo pipefail -c BODY _ IN OUT REF FILTER
  in=$(host_path "$7") out=$(host_path "$8")
  mkdir -p "$(dirname "$out")"
  awk -F'\t' '$5 != "." && $10 ~ /[1-9]/' "$in" > "$out"
  : > "${out}.tbi"
  exit 0
fi
if [ "$1 $2 $3" = "bcftools view -H" ]; then
  awk -F'\t' '{ print $1 }' "$(host_path "$4")"
  exit 0
fi
if [ "$1 $2 $3" = "bcftools index -s" ]; then
  if [ "${FAKE_INDEX_NO_COUNT:-}" = 1 ] && [[ "$4" == *vcf_freebayes* ]]; then
    printf 'chr20\t.\nchr22\t.\n'
  else
    awk -F'\t' '{ n[$1]++ } END { for (c in n) print c "\t.\t" n[c] }' "$(host_path "$4")"
  fi
  exit 0
fi
if [ "$1 $2" = "bcftools isec" ]; then
  shift 2
  dir="" regions="" files=()
  while [ $# -gt 0 ]; do
    case "$1" in
      -p) dir=$(host_path "$2"); shift 2 ;;
      -f) shift 2 ;;
      -r) regions=$2; shift 2 ;;
      *) files+=("$(host_path "$1")"); shift ;;
    esac
  done
  mkdir -p "$dir"
  echo "isec regions=${regions:-none}" >> "${CASE_WORK}/isec-calls"
  keep() { awk -F'\t' -v r="$regions" 'BEGIN { n = split(r, a, ","); for (i = 1; i <= n; i++) k[a[i]] = 1 } r == "" || ($1 in k)' "$1"; }
  keep "${files[0]}" > "${dir}/a"
  keep "${files[1]}" > "${dir}/b"
  awk -F'\t' 'FILENAME == ARGV[1] { b[$1 FS $2 FS $4 FS $5] = 1; next } !(($1 FS $2 FS $4 FS $5) in b)' "${dir}/b" "${dir}/a" > "${dir}/0000.vcf"
  awk -F'\t' 'FILENAME == ARGV[1] { a[$1 FS $2 FS $4 FS $5] = 1; next } !(($1 FS $2 FS $4 FS $5) in a)' "${dir}/a" "${dir}/b" > "${dir}/0001.vcf"
  awk -F'\t' 'NR == FNR { b[$1 FS $2 FS $4 FS $5] = 1; next } (($1 FS $2 FS $4 FS $5) in b)' "${dir}/b" "${dir}/a" > "${dir}/0002.vcf"
  awk -F'\t' 'NR == FNR { a[$1 FS $2 FS $4 FS $5] = 1; next } (($1 FS $2 FS $4 FS $5) in a)' "${dir}/a" "${dir}/b" > "${dir}/0003.vcf"
  rm -f "${dir}/a" "${dir}/b"
  exit 0
fi
exec "${CASE_WORK}/hook-outputs" image "$@"
HOOK
chmod +x "${CASE_WORK}/hook-bcftools"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-bcftools"

# row A B: the comparison.tsv row of that pair, tab-separated.
row() { awk -F'\t' -v a="$1" -v b="$2" '$1 == a && $2 == b' "${S}/benchmark/comparison.tsv"; }
want_row() {
  local got
  got=$(row "$1" "$2")
  [ "$got" = "$3" ] || fail "comparison.tsv $1 vs $2: got '${got}', want '$3'"
}
T=$'\t'

# --- no --regions, no INTERVALS: each pair on its own scope ------------------------------
rm -f "${CASE_WORK}/isec-calls"
run_expect 0 scope "${SCRIPTS}/benchmark-variants.sh" sample1
# GATK holds chr22 only: compared on chr22, all its records are shared.
want_row DeepVariant GATK "DeepVariant${T}GATK${T}2${T}0${T}0${T}1.0000${T}2${T}1.0000${T}common contigs chr22"
want_row GATK FreeBayes "GATK${T}FreeBayes${T}2${T}0${T}0${T}1.0000${T}2${T}1.0000${T}common contigs chr22"
# Control: two whole-genome calls on the same contigs are compared whole.
want_row DeepVariant FreeBayes "DeepVariant${T}FreeBayes${T}5${T}0${T}0${T}1.0000${T}5${T}1.0000${T}whole files"
want_row GATK Octopus "GATK${T}Octopus${T}N/A${T}N/A${T}N/A${T}N/A${T}N/A${T}N/A${T}no common contig"
head -1 "${S}/benchmark/comparison.tsv" | grep "${T}Scope\$" > /dev/null || fail "comparison.tsv has no Scope column"
output_has scope 'WARNING: GATK has records on chr22$'
output_has scope 'WARNING: comparing DeepVariant and GATK on the contigs both hold: chr22\.'
output_has scope 'WARNING: GATK and Octopus share no contig; not compared'
grep -qx 'Scope of DeepVariant vs GATK: common contigs chr22' "${S}/benchmark/summary.txt" \
  || fail "summary.txt does not name the scope of DeepVariant vs GATK"
grep -qx 'Scope of DeepVariant vs FreeBayes: whole files' "${S}/benchmark/summary.txt" \
  || fail "summary.txt does not name the scope of DeepVariant vs FreeBayes"
n=$(grep -c 'regions=none' "${CASE_WORK}/isec-calls" || true)
[ "$n" -eq 1 ] || fail "benchmark-variants.sh compared ${n} pairs over whole files, want 1 (DeepVariant vs FreeBayes)"

# A readable index without count metadata makes index -s unusable. The scope
# collection falls back to the original VCF and keeps the whole-file comparison.
FAKE_INDEX_NO_COUNT=1 run_expect 0 scope-no-count "${SCRIPTS}/benchmark-variants.sh" sample1
want_row DeepVariant FreeBayes "DeepVariant${T}FreeBayes${T}5${T}0${T}0${T}1.0000${T}5${T}1.0000${T}whole files"

# --- INTERVALS given: every pair on that scope, no warning --------------------------------
rm -f "${CASE_WORK}/isec-calls"
INTERVALS=chr22 run_expect 0 scope-intervals "${SCRIPTS}/benchmark-variants.sh" sample1
want_row DeepVariant GATK "DeepVariant${T}GATK${T}2${T}0${T}0${T}1.0000${T}2${T}1.0000${T}INTERVALS chr22"
want_row DeepVariant FreeBayes "DeepVariant${T}FreeBayes${T}2${T}0${T}0${T}1.0000${T}2${T}1.0000${T}INTERVALS chr22"
want_row GATK Octopus "GATK${T}Octopus${T}0${T}2${T}0${T}0.0000${T}N/A${T}N/A${T}INTERVALS chr22"
output_lacks scope-intervals 'WARNING: comparing'
grep -qx 'Scope of every pair: INTERVALS chr22' "${S}/benchmark/summary.txt" \
  || fail "summary.txt does not name the INTERVALS scope"
n=$(grep -c 'regions=chr22$' "${CASE_WORK}/isec-calls" || true)
[ "$n" -eq 6 ] || fail "benchmark-variants.sh ran ${n} of 6 comparisons within INTERVALS"

# --- INTERVALS with two contigs, space-separated as the callers take it -------------------
rm -f "${CASE_WORK}/isec-calls"
INTERVALS="chr20 chr22" run_expect 0 scope-two-intervals "${SCRIPTS}/benchmark-variants.sh" sample1
want_row DeepVariant FreeBayes "DeepVariant${T}FreeBayes${T}5${T}0${T}0${T}1.0000${T}5${T}1.0000${T}INTERVALS chr20 chr22"
n=$(grep -c 'regions=chr20,chr22$' "${CASE_WORK}/isec-calls" || true)
[ "$n" -eq 6 ] || fail "benchmark-variants.sh passed INTERVALS to bcftools -r with ${n} of 6 comparisons comma-separated"

# --- uncalled 0/0 record on a contig must not drop that contig from scope -----------------
seed_sample "$GENOME_DIR" sample2
S2="${GENOME_DIR}/sample2"
mkdir -p "${S2}/vcf_gatk"
{
  printf 'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'
  printf 'chr2\t200\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n'
} > "${S2}/vcf/sample2.vcf.gz"
{
  printf 'chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'
  printf 'chr2\t200\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'
} > "${S2}/vcf_gatk/sample2.vcf.gz"
: > "${S2}/vcf_gatk/sample2.vcf.gz.tbi"
rm -f "${CASE_WORK}/isec-calls"
run_expect 0 scope-uncalled-contig "${SCRIPTS}/benchmark-variants.sh" sample2
got=$(awk -F'\t' '$1 == "DeepVariant" && $2 == "GATK"' "${S2}/benchmark/comparison.tsv")
want="DeepVariant${T}GATK${T}1${T}0${T}1${T}0.5000${T}1${T}1.0000${T}whole files"
[ "$got" = "$want" ] || fail "comparison.tsv sample2 DeepVariant vs GATK: got '${got}', want '${want}'"
