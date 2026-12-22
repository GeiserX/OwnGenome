#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# shellcheck disable=SC2016 # the patterns name the scripts' literal ${...}
# A user's VCF cannot bring names that belong to OwnGenome.
#
# Steps write INFO keys and header lines that start with PGP_, and later steps
# trust them. own_filter in scripts/lib/input-validation.sh takes that prefix
# out of a user's VCF where it enters. This test checks three things:
#   1. the filter: every PGP_ key goes, known or not, declared or not, and
#      nothing else changes; of the ##PGP_ lines only the array mark stays;
#   2. the entry points: each script that names a sample's VCF goes through the
#      filter or is in READERS below with a reason, and Nextflow hands the
#      samplesheet's VCF to the prechecks alone. Planted readers must fail;
#   3. with bcftools on PATH, the whole command: the file is copied only when it
#   3. with bcftools on PATH, the whole command: the file is copied only when it
#      carries such names, and a file of ours given back reads as the original;
#   4. with og, step 06 on its own hits VCF: the same hits as from the original
#      calls, with one hit count, the new ClinVar date and the default floor;
#   5. with og, step 41 on calls with and without such names, in position order
#      and out of it, with an index and without one: the same table each time.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
CHECK="${ROOT}/scripts/lib/input-validation.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

# script|why it may read the user's VCF without the filter
READERS='11-roh-analysis.sh|bcftools roh reads POS, ALT, GT and PL; no INFO
27-cpic-lookup.sh|compares the date of the file and never opens it
33-sample-qc.sh|og qc sex-loss reads POS, REF, ALT, FILTER and the genotype; no INFO
37-y-haplogroup.sh|og y private-snps reads POS, REF, ALT, FILTER and the genotype; no INFO
51-mocha.sh|its first command drops ID, QUAL, FILTER and INFO
benchmark-variants.sh|hap.py compares genotypes; its output feeds no step
chip-to-vcf.sh|writes the VCF
owngenome-view.sh|IGV displays the file; no step reads what it shows
run-all.sh|names the file for the samplesheet; VCF_PRECHECK reads it'

# The companion gVCF is exempt: it keeps its INFO. Every step reads its
# positions, alleles, FILTER, END and genotypes alone, and og lookup takes
# PGP_GENE and PGP_CSQ from the annotated VCF, never from it
# (a_gvcfs_own_pgp_keys_do_not_reach_the_lookup in og-lookup's tests/cli.rs).
# guard() fails when a script or module that reads the gVCF also uses such a key.
PGP_KEY='%INFO/PGP_|INFO/PGP_[A-Z_]+ *(=|!|~|.")'

# --- 1. the filter ----------------------------------------------------------------------
H=$'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS'
row() { printf 'chr1\t%s\t.\tA\tG\t50\tPASS\t%s\tGT\t0/1\n' "$1" "$2"; }
original() {
  printf '%s\n' '##fileformat=VCFv4.2' '##FILTER=<ID=PASS,Description="All filters passed">' '##contig=<ID=chr1,length=1000>' \
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth, not ,ID=PGP_X, here">' \
    '##INFO=<ID=XPGP_PART_OF,Number=1,Type=String,Description="Not our prefix">' \
    '##INFO=<ID=NOTE,Number=1,Type=String,Description="Free text">' \
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' "$H"
  row 100 'DP=30;XPGP_PART_OF=2;NOTE=PGP_A'
  row 200 .
  row 300 'DP=31'
}
# The same calls after our steps: what step 06 writes on its hits (the call
# floor, the hit count and the ClinVar date in the header, the joined alleles)
# and what og vcf csq-rank writes for steps 23 and 31, plus a key of a later
# version and one the header does not define.
ours() {
  original | awk -F '\t' -v OFS='\t' '
    /^##FORMAT/ {
      print "##INFO=<ID=PGP_JOINED_FROM,Number=1,Type=String,Description=\"Step 06\">"
      print "##INFO=<Number=1,Type=String,ID=PGP_IMPACT,Description=\"csq-rank\">"
      print "##INFO=<ID=PGP_SPLICEAI,Number=0,Type=Flag,Description=\"Step 31\">"
      print "##INFO=<ID=PGP_FUTURE,Number=1,Type=Integer,Description=\"A later version\">"
    }
    /^#CHROM/ {
      print "##PGP_CLINVAR_HIT_COUNT=3"; print "##PGP_CALL_FLOOR=GQ=20,DP=5"
      print "##PGP_CLINVAR_FILEDATE=2020-01-01"; print "##PGP_FUTURE=x"
    }
    /^#/ { print; next }
    $2 == 100 { $8 = "PGP_FUTURE=1;" $8 ";PGP_JOINED_FROM=chr1:1:A:T|chr1:5:C:G;PGP_SPLICEAI" }
    $2 == 200 { $8 = "PGP_IMPACT=HIGH;PGP_UNDECLARED=1" }
    $2 == 300 { $8 = $8 ";PGP_PART_OF=chr1:1:A:T" }
    { print }'
}
original > "${WORK}/original.vcf"
ours > "${WORK}/ours.vcf"
bash "$CHECK" own-filter < "${WORK}/original.vcf" > "${WORK}/filtered.vcf"
cmp "${WORK}/filtered.vcf" "${WORK}/original.vcf" || fail "the filter changed a file without PGP_ names"
bash "$CHECK" own-filter < "${WORK}/ours.vcf" > "${WORK}/filtered.vcf"
diff "${WORK}/original.vcf" "${WORK}/filtered.vcf" || fail "a file of ours given back does not read as the original"
for source in '##PGP_SOURCE=genotyping_array' '##source=OwnGenome-chip-to-vcf'; do
  got=$(sed "s/^##contig.*/${source}/" "${WORK}/ours.vcf" | bash "$CHECK" own-filter | grep -cxF "$source" || true)
  [ "$got" = 1 ] || fail "the array mark ${source} did not stay"
done
got=$(printf '%s\n' '##PGP_SOURCE=something_else' | bash "$CHECK" own-filter)
[ -z "$got" ] || fail "a ##PGP_SOURCE with an unknown value stayed"

# --- 2. the entry points ----------------------------------------------------------------
# guard ROOT: one line per reader that goes around the filter.
guard() {
  local root=$1 f name
  for f in "$root"/scripts/*.sh; do
    name=${f##*/}
    awk -v name="$name" -v listed="$(grep -c "^${name}|" <<<"$READERS" || true)" '
      { code = $0; sub(/^[ \t]*#.*/, "", code) }
      code ~ /\/(vcf|\$\{?VCF_DIR(:-vcf)?\}?)\/\$\{?[A-Za-z_]+\}?\.(g\.)?vcf/ { reads = 1; if (entered && code ~ /\/genome\//) late = NR }
      # After the filter, the step may not open the first file again.
      entered && !moved && code ~ /cpath "\$\{?VCF\}?"/ { late = NR }
      code ~ /^[ \t]*VCF=\$CHECKED_VCF/ { moved = 1 }
      code ~ /^[ \t]*(prepare_variant_inputs|prepare_region_vcf|own_names_copy) / { entered = 1 }
      END {
        if (reads && !entered && !listed) print name ": reads a sample VCF without own_filter and is not in READERS"
        if (late) print name ":" late ": opens the VCF again after own_filter"
        if (listed && !reads) print name ": is in READERS but reads no sample VCF"
        if (listed && entered) print name ": is in READERS but goes through own_filter"
      }' "$f"
  done
  { grep -lE '^[^#]*(CHECKED_GVCF|/vcf/.*\.g\.vcf)' "$root"/scripts/*.sh
    find "$root/modules" -name '*.nf' -exec grep -lE '^ *(tuple|path).*path\(gvcf' {} +
  } | while IFS= read -r f; do
    grep -nE "^[^#]*(${PGP_KEY})" "$f" | sed "s|^|${f#"$root"/}: reads the gVCF, which keeps its INFO, and a PGP_ key: |" || true
  done || true
  # Nextflow: the samplesheet files reach the two prechecks and nothing else.
  # Only the two channels made from the rows may open them.
  grep -rnE '(row|params)\.g?vcf\b' "$root/modules" "$root/workflows" --include='*.nf' || true
  awk '
    { code = $0; sub(/^[ \t]*\/\/.*/, "", code) }
    code ~ /^[ \t]*[A-Za-z_]+ = ch_rows/ { split(code, w, " "); channel = w[1] }
    code ~ /file\(row\.vcf,/ && channel !~ /^ch_g?vcf_given$/ { print "main.nf:" NR ": opens a samplesheet VCF in " channel }
    code ~ /ch_vcf_given/ && code !~ /ch_vcf_given = ch_rows/ && code !~ /ch_vcf_input = ch_vcf_given\.mix\(/ { print "main.nf:" NR ": reads ch_vcf_given before VCF_PRECHECK" }
    code ~ /ch_gvcf_given/ && code !~ /ch_gvcf_given = ch_rows/ && code !~ /GVCF_PRECHECK\(ch_gvcf_given,/ { print "main.nf:" NR ": reads ch_gvcf_given before GVCF_PRECHECK" }
    code ~ /GVCF_PRECHECK\.out\.vcf/ && code !~ /ch_vcf_input = / { print "main.nf:" NR ": reads GVCF_PRECHECK.out.vcf before VCF_PRECHECK" }
    code ~ /ch_vcf_input/ && code !~ /ch_vcf_input = / { if (code ~ /VCF_PRECHECK\(ch_vcf_input,/) checked = 1; else print "main.nf:" NR ": reads ch_vcf_input before VCF_PRECHECK" }
    END { if (!checked) print "main.nf: VCF_PRECHECK does not read ch_vcf_input" }' "$root/main.nf"
  grep -Eq '^ *bash "\$\{validator\}" normalize .* VCF ' "$root/modules/local/vcf_precheck/main.nf" ||
    echo "VCF_PRECHECK does not run normalize on the VCF"
}
got=$(guard "$ROOT")
[ -z "$got" ] || fail "a user's VCF is read around own_filter:
${got}"

# Controls: each planted reader must be named.
plant() {
  local want=$1 got
  got=$(guard "${WORK}/tree")
  grep -qF -- "$want" <<<"$got" || fail "control: the guard did not report '${want}', got '${got}'"
  echo "control: ${want}: caught"
}
fresh() {
  rm -rf "${WORK}/tree"
  mkdir -p "${WORK}/tree/scripts" "${WORK}/tree/modules/local/vcf_precheck" "${WORK}/tree/workflows"
  cp "$ROOT"/scripts/*.sh "${WORK}/tree/scripts/"
  cp "$ROOT/main.nf" "${WORK}/tree/"
  cp "$ROOT/modules/local/vcf_precheck/main.nf" "${WORK}/tree/modules/local/vcf_precheck/"
}
fresh
printf '%s\n' 'VCF="${GENOME_DIR}/${SAMPLE}/vcf/${SAMPLE}.vcf.gz"' 'bcftools view "$VCF"' > "${WORK}/tree/scripts/99-planted.sh"
plant '99-planted.sh: reads a sample VCF without own_filter'
fresh
sed -i.bak '/^own_names_copy /d' "${WORK}/tree/scripts/13-vep-annotation.sh"
plant '13-vep-annotation.sh: reads a sample VCF without own_filter'
fresh
printf '%s\n' 'run_in bcftools view "$(cpath "$VCF")"' >> "${WORK}/tree/scripts/17-cpsr.sh"
plant 'opens the VCF again after own_filter'
fresh
printf '%s\n' 'run_in bcftools view -i "INFO/PGP_FREQ=\"rare\"" "$(cpath "$GVCF")"' >> "${WORK}/tree/scripts/42-traits.sh"
plant '42-traits.sh: reads the gVCF, which keeps its INFO, and a PGP_ key'
fresh
printf '%s\n' '    PLANTED(ch_vcf_given)' >> "${WORK}/tree/main.nf"
plant 'reads ch_vcf_given before VCF_PRECHECK'
fresh
printf '%s\n' '    ch_planted = ch_rows' '        .map { meta, row -> file(row.vcf, checkIfExists: true) }' >> "${WORK}/tree/main.nf"
plant 'opens a samplesheet VCF in ch_planted'
fresh
printf '%s\n' 'x = file(row.vcf)' > "${WORK}/tree/workflows/planted.nf"
plant 'planted.nf:1:'

# --- 3. the command, with bcftools --------------------------------------------------------
OG=${OG:-${ROOT}/bin/og}
export OG
have_og=false
if "$OG" version > /dev/null 2>&1; then have_og=true; fi
$have_og || [ -z "${OG_REQUIRED:-}" ] || fail "OG_REQUIRED is set and ${OG} does not run"
if ! command -v bcftools > /dev/null && [ -n "${OG_REQUIRED:-}" ]; then
  # The og leg has Docker and no bcftools of its own.
  # shellcheck source=../versions.env
  . "${ROOT}/versions.env"
  export BCFTOOLS_IMAGE WORK
  mkdir "${WORK}/bin"
  printf '%s\n' '#!/usr/bin/env bash' \
    'exec docker run --rm -i -u "$(id -u):$(id -g)" -v "$WORK:$WORK" -w "$PWD" "$BCFTOOLS_IMAGE" bcftools "$@"' > "${WORK}/bin/bcftools"
  chmod +x "${WORK}/bin/bcftools"
  export PATH="${WORK}/bin:$PATH"
fi
# The container sees WORK alone, and the shared check keeps its lists in TMPDIR.
mkdir -p "${WORK}/tmp"
export TMPDIR="${WORK}/tmp"
if ! command -v bcftools > /dev/null; then
  echo "OK: a user's VCF loses the PGP_ names at every entry (no bcftools here for the whole command)"
  exit 0
fi
cd "$WORK"
printf 'chr1\t1000\t6\t60\t61\n' > ref.fai
# PGP_ elsewhere on a line (XPGP_PART_OF, NOTE=PGP_A) may cost a copy; it must
# be the same file. Without the letters there is no copy.
sed 's/PGP_/Q_/g' original.vcf > plain.vcf
for name in plain original ours; do
  bcftools view --no-version -Oz -o "${name}.vcf.gz" "${name}.vcf" 2> /dev/null
  bcftools index -t "${name}.vcf.gz"
  bash "$CHECK" own-names "${name}.vcf.gz" "own-${name}.vcf.gz" tbi 2> /dev/null
  bash "$CHECK" normalize "${name}.vcf.gz" ref.fai VCF "norm-${name}.vcf.gz" tbi 2> /dev/null
done
{ [ ! -e own-plain.vcf.gz ] && [ ! -e norm-plain.vcf.gz ]; } || fail "a file without PGP_ names was copied"
bcftools view --no-version original.vcf.gz > want.vcf
for copy in own-original norm-original own-ours norm-ours; do
  [ -s "${copy}.vcf.gz.tbi" ] || fail "${copy}: no index"
  bcftools view --no-version "${copy}.vcf.gz" | diff want.vcf - || fail "${copy}: does not read as the original"
done
# A file with no index may hold its records in any order: its reader goes
# through it whole. Its copy has the records in that order, and no index.
awk '/^#/ { print; next } { r[++n] = $0 } END { while (n) print r[n--] }' ours.vcf |
  bcftools view --no-version -Oz -o unsorted.vcf.gz - 2> /dev/null
bash "$CHECK" own-names unsorted.vcf.gz own-unsorted.vcf.gz tbi 2> unsorted.err || fail "a file without an index and out of order was refused: $(cat unsorted.err)"
grep -q 'has no index and is read whole' unsorted.err || fail "the copy without an index is not named: $(cat unsorted.err)"
{ [ ! -e own-unsorted.vcf.gz.tbi ] && [ ! -e own-unsorted.vcf.gz.csi ]; } || fail "a copy out of order has an index"
[ "$(bcftools query -f '%POS\n' own-unsorted.vcf.gz | paste -sd ' ' -)" = '300 200 100' ] || fail "the copy lost or moved a record"
diff <(sort want.vcf) <(bcftools view --no-version own-unsorted.vcf.gz | sort) || fail "the copy out of order does not hold the original's lines"
# Renaming a contig and leaving out the names happen in one copy.
sed 's/chr1/1/g' ours.vcf | bcftools view --no-version -Oz -o alias.vcf.gz - 2> /dev/null
bcftools index -t alias.vcf.gz
bash "$CHECK" normalize alias.vcf.gz ref.fai VCF norm-alias.vcf.gz tbi 2> /dev/null
got=$(bcftools view --no-version norm-alias.vcf.gz | grep -cE 'PGP_(JOINED|IMPACT|FUTURE|UNDECLARED|SPLICEAI|CALL|CLINVAR)' || true)
[ "$got" = 0 ] || fail "a renamed copy kept ${got} lines with PGP_ names"
[ "$(bcftools query -f '%CHROM\n' norm-alias.vcf.gz | sort -u)" = chr1 ] || fail "the renamed copy is not on chr1"
if ! $have_og; then
  echo "OK: a user's VCF loses the PGP_ names at every entry (no og here for step 06)"
  exit 0
fi

# --- 4. step 06 on its own hits -------------------------------------------------------------
export GENOME_DIR="${WORK}/data" REF_FASTA="${WORK}/data/ref.fa" COMPANION_GVCF=none CONTAINER_ENGINE="${WORK}/engine" TREE
mkdir -p "$GENOME_DIR/clinvar"
cat > "$CONTAINER_ENGINE" <<'ENGINE'
#!/usr/bin/env bash
set -euo pipefail
while [ "$#" -gt 0 ]; do
  case "$1" in
    run|--rm|-i) shift ;;
    -w) cd "${2//\/genome/$GENOME_DIR}"; shift 2 ;;
    --network|--hostname|--user|-e|-v|--cpus|--memory) shift 2 ;;
    *) shift; break ;;
  esac
done
args=()
for x in "$@"; do
  x=${x//\/genome/$GENOME_DIR}
  x=${x//\/pgp-bin\/og/$OG}
  x=${x//\/pgp-assets/$TREE\/assets}
  args+=("${x//\/pgp-input-validation.sh/$TREE\/scripts\/lib\/input-validation.sh}")
done
if [ "${args[1]:-}" = bloodtype ]; then args+=(--cn-loci "$TREE/bin/cn_loci.tsv"); fi
exec "${args[@]}"
ENGINE
chmod +x "$CONTAINER_ENGINE"
awk 'BEGIN { print ">chr1"; for (i = 1; i <= 10; i++) print "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA" }' > "$REF_FASTA"
printf 'chr1\t600\t6\t60\t61\n' > "${REF_FASTA}.fai"
# clinvar DATE: ClinVar's file of that date, with both calls below in it.
clinvar() {
  { printf '%s\n' '##fileformat=VCFv4.1' "##fileDate=$1" '##contig=<ID=chr1,length=600>'
    for tag in GENEINFO CLNSIG CLNREVSTAT; do echo "##INFO=<ID=${tag},Number=.,Type=String,Description=\"ClinVar\">"; done
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    for pos in 100 300; do printf 'chr1\t%s\t%s\tA\tG\t.\t.\tGENEINFO=GENE1:1;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\n' "$pos" "$pos"; done
  } | bcftools view --no-version -Oz -o "$GENOME_DIR/clinvar/clinvar_pathogenic_chr.vcf.gz" -
  bcftools index -f -t "$GENOME_DIR/clinvar/clinvar_pathogenic_chr.vcf.gz"
  rm -f "$GENOME_DIR"/clinvar/*.norm.vcf.gz*
}
# step06 TREE SAMPLE FILE: run step 06 of TREE on the VCF text FILE.
step06() {
  local sample=$2
  TREE=$1
  mkdir -p "$GENOME_DIR/$sample/vcf"
  bcftools view --no-version -Oz -o "$GENOME_DIR/$sample/vcf/$sample.vcf.gz" "$3" 2> /dev/null
  bcftools index -f -t "$GENOME_DIR/$sample/vcf/$sample.vcf.gz"
  bash "$TREE/scripts/06-clinvar-screen.sh" "$sample" > "${sample}.log" 2>&1 || { cat "${sample}.log" >&2; fail "step 06 stopped on ${sample}"; }
}
ours_of() { grep '^##PGP_' "$GENOME_DIR/$1/clinvar/$1_clinvar_hits.vcf" || true; }
calls_of() { grep -v '^##' "$GENOME_DIR/$1/clinvar/$1_clinvar_hits.vcf"; }
{ printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=600>' '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' \
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">' '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">' "$H"
  for pos in 100 300; do printf 'chr1\t%s\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:40\n' "$pos"; done
} > calls.vcf
# An earlier run, on an older ClinVar and with a floor of its own.
clinvar 2020-01-01
CLINVAR_MIN_GQ=20 CLINVAR_MIN_DP=5 step06 "$ROOT" earlier calls.vcf
want=$'##PGP_CLINVAR_HIT_COUNT=2\n##PGP_CALL_FLOOR=GQ=20,DP=5\n##PGP_CLINVAR_FILEDATE=2020-01-01'
[ "$(ours_of earlier)" = "$want" ] || fail "the earlier run's header lines are '$(ours_of earlier)'"
cp "$GENOME_DIR/earlier/clinvar/earlier_clinvar_hits.vcf" back.vcf
clinvar 2026-12-01
step06 "$ROOT" first calls.vcf
step06 "$ROOT" again back.vcf
want=$'##PGP_CLINVAR_HIT_COUNT=2\n##PGP_CLINVAR_FILEDATE=2026-12-01'
for sample in first again; do
  [ "$(ours_of "$sample")" = "$want" ] || fail "step 06, ${sample}: header lines '$(ours_of "$sample")', expected '${want}'"
done
diff <(calls_of first) <(calls_of again) || fail "step 06 on its own hits gives other hits than the original calls"
cmp "$GENOME_DIR/first/clinvar/first_clinvar_hits.tsv" "$GENOME_DIR/again/clinvar/again_clinvar_hits.tsv" || fail "step 06 on its own hits gives another table"
# Control: without the filter the earlier run's lines come through.
mkdir open
cp -R "$ROOT/scripts" open/
for x in bin assets versions.env; do ln -s "$ROOT/$x" "open/$x"; done
sed -i.bak 's/^  \[ "\$found" != 0 \]$/  false/' open/scripts/lib/input-validation.sh
step06 "${WORK}/open" control back.vcf
want=$'##PGP_CALL_FLOOR=GQ=20,DP=5\n##PGP_CLINVAR_FILEDATE=2020-01-01\n##PGP_CLINVAR_FILEDATE=2026-12-01\n##PGP_CLINVAR_HIT_COUNT=2\n##PGP_CLINVAR_HIT_COUNT=2'
[ "$(ours_of control | LC_ALL=C sort)" = "$want" ] || fail "control: without the filter the earlier lines should come through, got '$(ours_of control)'"
echo "control: step 06 without the filter keeps the old date, floor and count: caught"

# --- 5. step 41, with and without an index --------------------------------------------------
# The ABO calls of an A2/A2 person. chr9 is not in the small reference, so
# bcftools norm leaves these records as they are.
TREE=$ROOT
blood_calls() {
  printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=600>' '##contig=<ID=chr9,length=138394717>' \
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">' \
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">' "$H"
  printf 'chr9\t%s\t.\t%s\t%s\t50\tPASS\t.\tGT:GQ:DP\t%s:60:40\n' 133255669 CG C 1/1 133255926 A AC 0/0 \
    133255928 C G 0/0 133255929 C T 0/0 133255935 G T 0/0 133257521 T TC 1/1
}
backwards() { awk '/^#/ { print; next } { r[++n] = $0 } END { while (n) print r[n--] }'; }
with_names() { awk -F '\t' -v OFS='\t' '/^#CHROM/ { print "##INFO=<ID=PGP_FUTURE,Number=1,Type=Integer,Description=\"A later version\">" } !/^#/ { $8 = "PGP_FUTURE=1" } { print }'; }
blood_calls > sorted-plain.vcf
with_names < sorted-plain.vcf > sorted-names.vcf
backwards < sorted-plain.vcf > unsorted-plain.vcf
backwards < sorted-names.vcf > unsorted-names.vcf
# step41 CASE FILE INDEX READ: step 41 on the VCF text FILE, with an index beside it when INDEX is yes; READ is what the step says of its reading.
step41() {
  local d="$GENOME_DIR/blood"
  rm -rf "$d"; mkdir -p "$d/vcf"
  bcftools view --no-version -Oz -o "$d/vcf/blood.vcf.gz" "$2" 2> /dev/null
  [ "$3" = no ] || bcftools index -t "$d/vcf/blood.vcf.gz"
  bash "$ROOT/scripts/41-bloodtype.sh" blood > "blood-$1.log" 2>&1 || { tail -15 "blood-$1.log" >&2; fail "step 41 stopped on ${1}"; }
  grep -qF "$4" "blood-$1.log" || { cat "blood-$1.log" >&2; fail "step 41, ${1}: does not say '${4}'"; }
  cp "$d/bloodtype/blood_bloodtype.tsv" "blood-$1.tsv"
  cp "$d/bloodtype/blood_bloodtype_evidence.tsv" "blood-$1.evidence.tsv"
}
INDEX='The VCF is read through its index' WHOLE='The VCF is read once from the start (no index)'
step41 sorted-plain sorted-plain.vcf no "$WHOLE"
grep -q $'^ABO\tA2\tA2/A2\t' blood-sorted-plain.tsv || { cat blood-sorted-plain.tsv >&2; fail "step 41 does not read the ABO calls"; }
step41 indexed-names sorted-names.vcf yes "$INDEX"
step41 sorted-names sorted-names.vcf no "$INDEX"
step41 unsorted-plain unsorted-plain.vcf no "$WHOLE"
step41 unsorted-names unsorted-names.vcf no "$WHOLE"
for x in indexed-names sorted-names unsorted-plain unsorted-names; do
  for f in tsv evidence.tsv; do diff "blood-sorted-plain.$f" "blood-$x.$f" || fail "step 41, ${x}: another ${f} than from the calls in order and without the names"; done
done
echo "OK: a user's VCF loses the PGP_ names at every entry, and step 06 on its own hits reads as on the original calls, and step 41 gives one table with or without them"
