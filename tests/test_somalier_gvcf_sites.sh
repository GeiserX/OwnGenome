#!/usr/bin/env bash
# Unit test for scripts/lib/somalier-gvcf-sites.awk (step 38, FAMILY_SOMALIER_GVCF).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
AWK="${ROOT}/scripts/lib/somalier-gvcf-sites.awk"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# Panel sites: chr1:100 A>C, chr1:200 G>T, chr1:300 C>A, chr1:400 A>C.
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tC\t.\t.\t.\nchr1\t200\t.\tG\tT\t.\t.\t.\nchr1\t300\t.\tC\tA\t.\t.\t.\nchr1\t400\t.\tA\tC\t.\t.\t.\n' > "${tmp}/sites.vcf"
H=$'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS'
{
  echo "$H"
  # Another ALT at the A>C site: its 30 reads are G reads, not C reads.
  printf 'chr1\t100\t.\tA\tG,<*>\t40\tPASS\t.\tGT:AD:DP\t1/1:0,30,0:30\n'
  # A reference block over the G>T site.
  printf 'chr1\t150\t.\tA\t<*>\t0\t.\tEND=250\tGT:MIN_DP\t0/0:28\n'
  # The site's own alleles at the C>A site.
  printf 'chr1\t300\t.\tC\tA,<*>\t40\tPASS\t.\tGT:AD:DP\t0/1:14,15,0:29\n'
  # A deletion with <*> over a site position it does not start at.
  printf 'chr1\t299\t.\tTC\tT,<*>\t40\tPASS\t.\tGT:AD:DP\t0/1:12,13,0:25\n'
  # Another ALT at the A>C site at 400, then a reference block that starts
  # one base after it: somalier 0.3.7 looks at POS to POS+1 and would read
  # the block's MIN_DP as reference reads of the site.
  printf 'chr1\t400\t.\tA\tG,<*>\t40\tPASS\t.\tGT:AD:DP\t1/1:0,30,0:30\n'
  printf 'chr1\t401\t.\tC\t<*>\t0\t.\tEND=450\tGT:MIN_DP\t0/0:30\n'
  # A call away from every site.
  printf 'chr1\t500\t.\tG\tA,<*>\t40\tPASS\t.\tGT:AD:DP\t0/1:10,10,0:20\n'
} > "${tmp}/g.vcf"

awk -f "$AWK" "${tmp}/sites.vcf" "${tmp}/g.vcf" > "${tmp}/out.vcf"
body=$(grep -v '^#' "${tmp}/out.vcf" | cut -f 1,2,5)
want=$'chr1\t150\t<*>\nchr1\t300\tA,<*>'
[ "$body" = "$want" ] || fail "kept records differ: got
${body}
want
${want}"
[ "$(grep -c '^#' "${tmp}/out.vcf")" -eq 2 ] || fail "the header was not kept"
# From standard input too, as the steps pipe it.
[ "$(awk -f "$AWK" "${tmp}/sites.vcf" - < "${tmp}/g.vcf" | grep -vc '^#')" -eq 2 ] || fail "reading the gVCF from standard input differs"
# Both steps read the sites VCF plain or gzipped (--somalier_sites,
# SOMALIER_SITES): run each step's own decompression of the sites file on both.
gzip -c "${tmp}/sites.vcf" > "${tmp}/sites.vcf.gz"
gzip -c "${tmp}/g.vcf" > "${tmp}/g.vcf.gz"
# shellcheck disable=SC2016  # literal ${sites} and $1 in the step sources
nf_cmd=$(grep -o 'gzip -dc[a-z]* ${sites}' "${ROOT}/modules/local/somalier/main.nf" | cut -d' ' -f1,2)
# shellcheck disable=SC2016
sh_cmd=$(grep -o 'gzip -dc[a-z]* "$1"' "${ROOT}/scripts/38-family.sh" | cut -d' ' -f1,2)
[ -n "$nf_cmd" ] && [ -n "$sh_cmd" ] || fail "the sites decompression was not found in the steps"
for cmd in "$nf_cmd" "$sh_cmd"; do
  for s in sites.vcf sites.vcf.gz; do
    # shellcheck disable=SC2086  # the command and its flags
    n=$(awk -f "$AWK" <($cmd "${tmp}/${s}") <(gzip -dc "${tmp}/g.vcf.gz") | grep -vc '^#' || true)
    [ "$n" -eq 2 ] || fail "'${cmd}' on ${s} kept ${n} records, want 2"
  done
done
# Each step's own commands fail on a truncated gVCF or sites file. A process
# substitution loses gzip's exit status, so the old form passed on a prefix.
mkdir "${tmp}/bin"
cat > "${tmp}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
# bcftools view -Oz -o OUT (copies standard input) and bcftools index.
[ "$1" = view ] || exit 0
while [ "$#" -gt 0 ]; do [ "$1" = -o ] && out=$2; shift; done
gzip -c > "$out"
FAKE
chmod +x "${tmp}/bin/bcftools"
head -c "$(( $(wc -c < "${tmp}/g.vcf.gz") / 2 ))" "${tmp}/g.vcf.gz" > "${tmp}/short.g.vcf.gz"
head -c "$(( $(wc -c < "${tmp}/sites.vcf.gz") / 2 ))" "${tmp}/sites.vcf.gz" > "${tmp}/short.sites.vcf.gz"
# Control: both cut files fail gzip, and the old form still exits 0 on one.
! gzip -dc "${tmp}/short.g.vcf.gz" > /dev/null 2>&1 || fail "the cut gVCF reads as whole"
! gzip -dc "${tmp}/short.sites.vcf.gz" > /dev/null 2>&1 || fail "the cut sites file reads as whole"
(cd "$tmp" && PATH="${tmp}/bin:${PATH}" bash -euo pipefail -c \
  'awk -f "$1" <(gzip -dcf "$2") <(gzip -dc "$3") | bcftools view -Oz -o old.vcf.gz' \
  _ "$AWK" sites.vcf.gz short.g.vcf.gz 2> /dev/null) || fail "control: the old form failed on a cut gVCF"
# The Nextflow task: its script lines from gzip on, with the task's inputs
# in place of the Groovy names, under the shell of conf/base.config.
nf_script=$(awk '/^ *script:/ { on = 1 } on && /^ *stub:/ { on = 0 } on && /^ *gzip / { sub(/^ */, ""); print }' "${ROOT}/modules/local/somalier/main.nf")
[ "$(printf '%s\n' "$nf_script" | grep -c .)" -eq 2 ] || fail "the two gzip lines of the Nextflow task were not found: ${nf_script}"
grep -q '<(' <<< "$nf_script" && fail "the Nextflow task still reads through a process substitution"
# 38-family.sh: the command its bcftools container runs.
# shellcheck disable=SC2016  # literal "$1" in the step source
sh_script=$(grep -F 'gzip -dcf "$1"' "${ROOT}/scripts/38-family.sh" | sed -e "s/^ *'//" -e "s/' \\\\$//")
[ -n "$sh_script" ] || fail "the command of step 38 was not found"
grep -q '<(' <<< "$sh_script" && fail "step 38 still reads through a process substitution"
grep -q '/somalier-gvcf-sites.awk' <<< "$sh_script" || fail "step 38 does not run somalier-gvcf-sites.awk"
# Each run returns the step's own exit status and leaves its output in $out.
# shellcheck disable=SC2016  # the literal Groovy names of the task script
run_nf() { # SITES GVCF: the Nextflow task's lines in a fresh task folder
  local d
  d=$(mktemp -d "${tmp}/nf.XXXXXX")
  cp "${tmp}/$1" "${tmp}/$2" "$d/"
  local body=${nf_script//'${sites}'/$1}
  body=${body//'${gvcf}'/$2}
  body=${body//'${site_filter}'/$AWK}
  body=${body//'${meta.id}'/S}
  out="$d/somalier/S.g.vcf.gz"
  (cd "$d" && mkdir somalier && PATH="${tmp}/bin:${PATH}" bash -euo pipefail -c "$body" 2> /dev/null)
}
run_sh() { # SITES GVCF: step 38's command, as its container runs it
  local d
  d=$(mktemp -d "${tmp}/sh.XXXXXX")
  out="$d/S.g.vcf.gz"
  (cd "$d" && PATH="${tmp}/bin:${PATH}" bash -euo pipefail -c "${sh_script//\/somalier-gvcf-sites.awk/$AWK}" \
    _ "${tmp}/$1" "${tmp}/$2" "$out" 2> /dev/null)
}
for step in run_nf run_sh; do
  for s in sites.vcf sites.vcf.gz; do
    "$step" "$s" g.vcf.gz || fail "${step}: failed on the whole files (${s})"
    [ "$(gzip -dc "$out" | grep -vc '^#')" -eq 2 ] || fail "${step}: the whole files (${s}) did not give the 2 records"
  done
  if "$step" sites.vcf short.g.vcf.gz; then fail "${step}: exited 0 on a cut gVCF"; fi
  if "$step" short.sites.vcf.gz g.vcf.gz; then fail "${step}: exited 0 on a cut sites file"; fi
done
echo "PASS: somalier-gvcf-sites.awk keeps reference blocks and site-allele records only, from plain or gzipped sites; both steps fail on a cut input"
