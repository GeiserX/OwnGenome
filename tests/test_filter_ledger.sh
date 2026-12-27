#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# A screen says which records it never read (bin/filter-ledger).
#
# Steps 06, 23 and 31 read PASS records only once any record says PASS. A
# caller that filters its SNVs alone (GATK's VQSR on SNPs only) leaves every
# indel at FILTER '.', so the indels left the ClinVar screen with no word, and
# a VCF with no PASS record at all gave steps 23 and 31 empty tiers.
#
#   1. filter-ledger counts each record once, by type, and its columns add up;
#      a type with '.' records alone beside PASS ones is half_filtered;
#   2. --notes warns about it, and --need-pass stops a file with no PASS record;
#   3. with a real bcftools and og, step 06 writes that table for a VCF with
#      PASS SNVs and unfiltered indels, warns, and stops when a bcftools in a
#      pipe fails while it counts the records it leaves out;
#   4. steps 23 and 31 stop on a VCF whose FILTER is all '.', read it with
#      ALLOW_UNFILTERED=true or when an array made it, and stop on a VCF with
#      failed records only or none;
#   5. no `bcftools view -f PASS` is left in steps 23 and 31 beside CALL_FILTER.
# Parts 3 and 4 run the steps themselves: a stand-in engine runs each
# container command on this host. They need og and bcftools 1.x with its
# split-vep plugin, and are skipped with a note when one is missing.
# OG_REQUIRED=1 (the og-musl job of guard.yml) turns the skip into a failure.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
LEDGER="${ROOT}/bin/filter-ledger"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0
fail() { echo "FAIL: $*"; fails=$((fails + 1)); }

# --- 1. The table -----------------------------------------------------------------------
{
  printf 'chr1\t10\tA\tG\tPASS\n'            # SNV
  printf 'chr1\t20\tA\tG,T\tPASS\n'          # SNV, two alleles
  printf 'chr1\t25\tA\tG,*\tq10\n'           # SNV, failed
  printf 'chr1\t26\tC\tG\t.\n'               # SNV, unfiltered beside PASS
  printf 'chr9\t30\tC\tT\tPASS\n'            # SNV, contig not read
  printf 'chr1\t40\tC\tT\tPASS\n'            # SNV, REF not the reference's
  printf 'chr1\t50\tCA\tC\t.\n'              # indel
  printf 'chr1\t60\tC\tCA,G\t.\n'            # indel and SNV in one record: indel
  printf 'chr1\t70\tCA\tC\tq10;q20\n'        # indel, failed
  printf 'chr1\t80\tCA\tGT\tPASS\n'          # a longer substitution
  printf 'chr1\t90\tC\t<DEL>\tPASS\n'        # symbolic
  printf 'chr1\t95\tC\t.\tPASS\n'            # no variant
  printf 'chr1\t96\tC\t<NON_REF>\t.\n'       # no variant
} > "${WORK}/calls.tsv"
printf 'chr9\n' > "${WORK}/off.txt"
printf 'REF_MISMATCH\tchr1\t40\tC\tG\nLines   total/split:\t9/1\n' > "${WORK}/norm.log"
"$LEDGER" PASS "${WORK}/off.txt" "${WORK}/norm.log" < "${WORK}/calls.tsv" > "${WORK}/ledger.tsv" || fail "filter-ledger failed"
want='type	filter	records	pass	unfiltered	failed	selected	off_contig	ref_mismatch	screened	state
SNV	PASS	6	4	1	1	4	1	1	2	ok
indel	PASS	3	0	2	1	0	0	0	0	half_filtered
other	PASS	2	2	0	0	2	0	0	2	ok'
[ "$(cat "${WORK}/ledger.tsv")" = "$want" ] || { fail "the ledger is not the one expected:"; diff <(printf '%s\n' "$want") "${WORK}/ledger.tsv" || true; }
awk -F'\t' 'NR > 1 && ($3 != $4 + $5 + $6 || $7 != $8 + $9 + $10) { print "FAIL: the columns of " $1 " do not add up"; bad = 1 } END { exit bad }' "${WORK}/ledger.tsv" \
  || fails=$((fails + 1))
# With no PASS record a step reads '.' too, and nothing is half filtered.
awk -F'\t' -v OFS='\t' '$5 == "PASS" { $5 = "." } { print }' "${WORK}/calls.tsv" | "$LEDGER" .,PASS > "${WORK}/dots.tsv"
[ "$(cut -f1,4,5,7,11 "${WORK}/dots.tsv" | tail -3)" = 'SNV	0	5	5	ok
indel	0	2	2	ok
other	0	2	2	ok' ] || fail "an unfiltered VCF read with .,PASS: $(cat "${WORK}/dots.tsv")"
if "$LEDGER" PASS "${WORK}/no-such-file" < "${WORK}/calls.tsv" > /dev/null 2>&1; then fail "a missing contig list was read as empty"; fi

# --- 2. What a person is told -------------------------------------------------------------
notes=$("$LEDGER" --notes "${WORK}/ledger.tsv" me.vcf.gz)
grep -q '^WARNING: me.vcf.gz: none of its 3 indels has FILTER PASS, and 2 have FILTER' <<< "$notes" || fail "no warning on half-filtered indels: ${notes}"
grep -q '^NOTICE: me.vcf.gz: 1 of its 6 SNVs have FILTER' <<< "$notes" || fail "no notice on the unfiltered SNV: ${notes}"
[ -z "$("$LEDGER" --notes "${WORK}/dots.tsv")" ] || fail "an unfiltered VCF that is read gave a note"
# need NAME: the exit code of --need-pass on CALLS read from stdin
need() { local rc=0; "$LEDGER" PASS > "${WORK}/need.tsv"; "$LEDGER" --need-pass "${WORK}/need.tsv" 2> "${WORK}/need.err" || rc=$?; echo "$rc"; }
[ "$(need < "${WORK}/calls.tsv")" = 0 ] || fail "--need-pass stopped a VCF with PASS records"
[ "$(printf 'chr1\t1\tA\tG\t.\nchr1\t2\tA\tG\tq10\n' | need)" = 3 ] || fail "--need-pass did not say 3 for a VCF with '.' and failed records"
grep -q 'none of its 2 variants has FILTER PASS (1 have' "${WORK}/need.err" || fail "--need-pass did not count the records: $(cat "${WORK}/need.err")"
[ "$(printf 'chr1\t2\tA\tG\tq10\n' | need)" = 4 ] || fail "--need-pass did not say 4 for failed records only"
[ "$(printf '' | need)" = 4 ] || fail "--need-pass did not say 4 for a VCF with no record"
: > "${WORK}/empty.tsv"
if "$LEDGER" --need-pass "${WORK}/empty.tsv" 2> /dev/null; then fail "--need-pass took an empty ledger as a VCF with PASS records"; fi

# --- 5. One FILTER choice in each step ------------------------------------------------------
for f in 23-clinical-filter 31-slivar; do
  if grep -n 'bcftools view -f PASS\|noncommon -f PASS' "${ROOT}/scripts/${f}.sh"; then fail "${f}.sh still reads PASS whatever CALL_FILTER says"; fi
  # shellcheck disable=SC2016  # the dollar signs are the text to find
  grep -qxF 'select_call_filter "$INPUT" "${OUTDIR}/${SAMPLE}" || exit 1' "${ROOT}/scripts/${f}.sh" || fail "${f}.sh does not call select_call_filter"
done

# --- 3 and 4 need og and bcftools -----------------------------------------------------------
# shellcheck source=pinned-bcftools.sh
. "${ROOT}/tests/pinned-bcftools.sh"
pinned_bcftools "$WORK"
OG=${OG:-${ROOT}/bin/og}
missing=''
"$OG" version > /dev/null 2>&1 || missing="og (${OG})"
plugins=$(bcftools plugin -l 2> /dev/null || true)
grep -qx 'split-vep' <<< "$plugins" || missing="${missing:+${missing} and }bcftools with split-vep"
if [ -n "$missing" ]; then
  if [ -n "${OG_REQUIRED:-}" ]; then fail "OG_REQUIRED is set and there is no ${missing}"; else echo "SKIP: no ${missing}: the steps themselves were not run"; fi
  [ "$fails" -eq 0 ] || { echo "${fails} check(s) failed"; exit 1; }
  echo "PASS (without the steps)"
  exit 0
fi

# engine: `engine run OPTIONS IMAGE COMMAND` runs COMMAND here, with each
# container path of a -v mount replaced by its host path, longest first.
cat > "${WORK}/engine" <<'ENGINE'
#!/usr/bin/env bash
set -euo pipefail
case "${1:-}" in run) shift ;; info) echo 8589934592 4; exit 0 ;; *) exit 0 ;; esac
maps='' cwd=$PWD
while [ $# -gt 0 ]; do
  case "$1" in
    -v) maps+="$2"$'\n'; shift 2 ;;
    -w) cwd=$2; shift 2 ;;
    --cpus | --memory | --network | --hostname | --user | -e | --label | --entrypoint) shift 2 ;;
    -*) shift ;;
    *) shift; break ;;
  esac
done
mapfile -t maps < <(awk -F: 'NF >= 2 { print length($2) "\t" $2 "\t" $1 }' <<< "$maps" | sort -rn | cut -f2,3)
args=()
for a in "$cwd" "$@"; do
  # Two passes: a host path can hold a container path (.../genome).
  for i in "${!maps[@]}"; do a=${a//"${maps[i]%%$'\t'*}"/$'\x01'"$i"$'\x02'}; done
  for i in "${!maps[@]}"; do a=${a//$'\x01'"$i"$'\x02'/"${maps[i]#*$'\t'}"}; done
  args+=("$a")
done
cd "${args[0]}"
exec "${args[@]:1}"
ENGINE
chmod +x "${WORK}/engine"
# slivar comes after the tiers this test reads: a stand-in finds no pair.
mkdir -p "${WORK}/run-bin"
cat > "${WORK}/run-bin/slivar" <<'SLIVAR'
#!/usr/bin/env bash
while [ $# -gt 0 ]; do [ "$1" != --vcf ] || vcf=$2; shift; done
bcftools view -h "$vcf"
SLIVAR
chmod +x "${WORK}/run-bin/slivar"
export PATH="${WORK}/run-bin:${PATH}"
# The steps call /pgp-bin/og: this checkout's bin, with the og under test.
mkdir -p "${WORK}/root" && cp -R "${ROOT}/scripts" "${ROOT}/assets" "${ROOT}/versions.env" "${WORK}/root/"
mkdir -p "${WORK}/root/bin" && cp "$LEDGER" "${WORK}/root/bin/"
cat > "${WORK}/root/bin/og" <<OGSH
#!/usr/bin/env bash
exec "$(cd "$(dirname "$OG")" && pwd)/$(basename "$OG")" "\$@"
OGSH
chmod +x "${WORK}/root/bin/og"

G="${WORK}/genome"
S="${G}/S1"
mkdir -p "${G}/reference" "${G}/clinvar" "${S}/vcf" "${S}/vep"
awk 'BEGIN { for (c = 1; c <= 2; c++) { print ">chr" c; for (l = 0; l < 20; l++) print "ACGTTGCAAGCTTAGGCATCACGTTGCAAGCTTAGGCATCACGTTGCAAG" } }' > "${G}/reference/ref.fa"
awk '/^>/ { n = substr($1, 2); order[++k] = n; next } { len[n] += length($0) } END { off = 0; for (i = 1; i <= k; i++) { off += length(order[i]) + 2; printf "%s\t%d\t%d\t50\t51\n", order[i], len[order[i]], off; off += len[order[i]] / 50 * 51 } }' \
  "${G}/reference/ref.fa" > "${G}/reference/ref.fa.fai"
# The reference repeats "ACGTTGCAAGCTTAGGCATC": base N is its ((N-1) % 50)th of 50.
clinvar() {
  printf '##fileformat=VCFv4.1\n##fileDate=2026-09-28\n##contig=<ID=chr1,length=1000>\n'
  printf '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="s">\n##INFO=<ID=GENEINFO,Number=1,Type=String,Description="g">\n##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="r">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  printf 'chr1\t101\t1\tA\tG\t.\t.\tCLNSIG=Pathogenic;GENEINFO=AAA:1;CLNREVSTAT=criteria_provided\n'
  printf 'chr1\t151\t2\tACG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=BBB:2;CLNREVSTAT=criteria_provided\n'
}
clinvar | bcftools view -Oz -o "${G}/clinvar/clinvar_pathogenic_chr.vcf.gz" -
bcftools index -t "${G}/clinvar/clinvar_pathogenic_chr.vcf.gz"
# calls SNV_FILTER INDEL_FILTER [HEADER_LINE]: a sample VCF with the two
# ClinVar alleles, an SNV whose REF is not the reference's, and one on chr2,
# which ClinVar has no record on.
calls() {
  printf '##fileformat=VCFv4.2\n##FILTER=<ID=q10,Description="q">\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n'
  [ -z "${3:-}" ] || printf '%s\n' "$3"
  printf '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|MANE_SELECT|CANONICAL|MAX_AF|CLIN_SIG|Existing_variation|HGVSc|HGVSp|gnomADe_AF|gnomADg_AF">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
  [ "$1" != none ] || return 0
  local csq='stop_gained|HIGH|AAA|G1|Transcript|T1|NM_1.1|YES|0.0001|pathogenic|rs1|c.1A>G|p.1|0.0001|0.0001' call='GT:GQ:DP	0/1:50:40'
  printf 'chr1\t101\t.\tA\tG\t50\t%s\tCSQ=G|%s\t%s\n' "$1" "$csq" "$call"
  printf 'chr1\t120\t.\tG\tA\t50\t%s\tCSQ=A|%s\t%s\n' "$1" "$csq" "$call"
  printf 'chr1\t151\t.\tACG\tA\t50\t%s\tCSQ=-|%s\t%s\n' "$2" "$csq" "$call"
  printf 'chr2\t101\t.\tA\tG\t50\t%s\tCSQ=G|%s\t%s\n' "$1" "$csq" "$call"
}
# The results of the step before get an old time: bcftools index replaces no index
# that is as new as its file, to the second, and these runs take less than one.
put() {
  calls "$@" | bcftools view -Oz -o "$OUT" -
  bcftools index -f -t "$OUT"
  if [ -d "${S}/slivar" ]; then find "${S}/slivar" -type f -exec touch -t 202001010000 {} +; fi
}
# step NAME SCRIPT [VAR=VALUE...]: run a step on S1; its exit code goes to RC,
# its log to NAME.log.
step() {
  local name=$1 script=$2
  shift 2
  RC=0
  env "$@" GENOME_DIR="$G" REF_FASTA="${G}/reference/ref.fa" CONTAINER_ENGINE="${WORK}/engine" OG="${WORK}/root/bin/og" \
    bash "${WORK}/root/scripts/${script}" S1 > "${WORK}/${name}.log" 2>&1 || RC=$?
}
has() { grep -qE -- "$2" "${WORK}/$1.log" || { fail "$1: no line matches: $2"; tail -15 "${WORK}/$1.log" | sed 's/^/    /'; }; }

# --- 3. Step 06 ------------------------------------------------------------------------------
OUT="${S}/vcf/S1.vcf.gz"
put PASS .
step half 06-clinvar-screen.sh
[ "$RC" -eq 0 ] || { fail "step 06 exited ${RC}"; tail -20 "${WORK}/half.log"; }
has half '^WARNING: .*none of its 1 indels has FILTER PASS'
want='SNV	PASS	3	3	0	0	3	1	1	1	ok
indel	PASS	1	0	1	0	0	0	0	0	half_filtered
other	PASS	0	0	0	0	0	0	0	0	none'
got=$(tail -n +2 "${S}/clinvar/S1_clinvar_ledger.tsv" 2>/dev/null || true)
[ "$got" = "$want" ] || { fail "step 06's ledger:"; diff <(printf '%s\n' "$want") <(printf '%s\n' "$got") || true; }
[ "$(grep -vc '^#' "${S}/clinvar/S1_clinvar_hits.vcf")" = 1 ] || fail "step 06 did not find the one PASS hit"
[ "$(find "${S}/clinvar" -name '*.part' -o -name '*off_contigs*' -o -name '*_norm.log' | wc -l | tr -d ' ')" = 0 ] || fail "step 06 left scratch files"
# A bcftools that dies while the left-out records are counted, its output cut:
# the step stops, where the number of the part it read was printed before.
mkdir -p "${WORK}/cut-bin"
cat > "${WORK}/cut-bin/bcftools" <<CUT
#!/usr/bin/env bash
case " \$* " in *_dropped_contigs.tsv*) printf 'chr2\t101\n'; exit 1 ;; esac
exec "$(command -v bcftools)" "\$@"
CUT
chmod +x "${WORK}/cut-bin/bcftools"
step cut 06-clinvar-screen.sh PATH="${WORK}/cut-bin:${PATH}"
[ "$RC" -ne 0 ] || fail "step 06 went on after bcftools failed while it counted the records left out"
[ ! -e "${S}/clinvar/S1_clinvar_ledger.tsv" ] || fail "a failed step 06 left the earlier run's ledger"

# --- 4. Steps 23 and 31 ------------------------------------------------------------------------
OUT="${S}/vep/S1_vep.vcf.gz"
for f in 23-clinical-filter 31-slivar; do
  n=${f%%-*}
  if [ "$n" = 23 ]; then result="${S}/clinical/S1_clinical.vcf.gz"; else result="${S}/slivar/S1_prioritized.vcf.gz"; fi
  # records: how many calls the step kept
  records() { bcftools view -H "$result" 2>/dev/null | wc -l | tr -d ' '; }
  put PASS PASS; rm -f "${S}/clinvar/"*
  step "${n}-pass" "${f}.sh" OG_CLINICAL_INPUT=vep
  [ "$RC" -eq 0 ] && [ "$(records)" = 4 ] || { fail "${f} on PASS records: exit ${RC}, $(records) records"; tail -15 "${WORK}/${n}-pass.log"; }
  put PASS .
  step "${n}-half" "${f}.sh" OG_CLINICAL_INPUT=vep
  [ "$RC" -eq 0 ] && [ "$(records)" = 3 ] || fail "${f} on half-filtered records: exit ${RC}, $(records) records"
  has "${n}-half" '^WARNING: .*none of its 1 indels has FILTER PASS'
  put . .
  step "${n}-dot" "${f}.sh" OG_CLINICAL_INPUT=vep
  [ "$RC" -ne 0 ] || fail "${f} read a VCF with no PASS record and reported nothing found"
  has "${n}-dot" '^ERROR: .*none of its 4 variants has FILTER PASS'
  has "${n}-dot" 'ALLOW_UNFILTERED=true'
  step "${n}-allowed" "${f}.sh" OG_CLINICAL_INPUT=vep ALLOW_UNFILTERED=true
  [ "$RC" -eq 0 ] && [ "$(records)" = 4 ] || fail "${f} with ALLOW_UNFILTERED=true: exit ${RC}, $(records) records"
  has "${n}-allowed" "^NOTICE: .*FILTER '.' is read as PASS \(ALLOW_UNFILTERED=true\)"
  put . . '##source=OwnGenome-chip-to-vcf'
  step "${n}-array" "${f}.sh" OG_CLINICAL_INPUT=vep
  [ "$RC" -eq 0 ] && [ "$(records)" = 4 ] || fail "${f} on a genotyping array VCF: exit ${RC}, $(records) records"
  has "${n}-array" 'a genotyping array VCF'
  # One record that failed a filter: a filter ran and passed nothing, so the array rule does not hold, as in
  # VCF_PRECHECK. The step says one thing, not an ERROR and then a NOTICE that it goes on.
  put . q10 '##source=OwnGenome-chip-to-vcf'
  step "${n}-array-failed" "${f}.sh" OG_CLINICAL_INPUT=vep
  [ "$RC" -ne 0 ] || fail "${f} read a genotyping array VCF with a failed record and no PASS record"
  has "${n}-array-failed" '^ERROR: .*none of its 4 variants has FILTER PASS'
  if grep -q '^NOTICE: .*is read as PASS' "${WORK}/${n}-array-failed.log"; then fail "${f} refused the VCF and said that it reads it"; fi
  step "${n}-array-opted" "${f}.sh" OG_CLINICAL_INPUT=vep ALLOW_UNFILTERED=true
  [ "$RC" -eq 0 ] && [ "$(records)" = 3 ] || fail "${f} on that VCF with ALLOW_UNFILTERED=true: exit ${RC}, $(records) records"
  if grep -q '^ERROR' "${WORK}/${n}-array-opted.log"; then fail "${f} printed an ERROR and went on"; fi
  put q10 q10
  step "${n}-failed" "${f}.sh" OG_CLINICAL_INPUT=vep ALLOW_UNFILTERED=true
  [ "$RC" -ne 0 ] || fail "${f} went on with failed records only"
  put none none
  step "${n}-empty" "${f}.sh" OG_CLINICAL_INPUT=vep
  [ "$RC" -ne 0 ] || fail "${f} went on with a VCF that holds no record"
done

[ "$fails" -eq 0 ] || { echo "${fails} check(s) failed"; exit 1; }
echo "PASS"
