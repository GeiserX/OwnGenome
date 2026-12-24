#!/usr/bin/env bash
# Step 13 (VEP) asks for the same annotation as the Nextflow module and leaves
# no stale file for the steps after it:
#   - vep gets --fasta (without it VEP turns HGVS off), --compress_output
#     bgzip, --cache_version of versions.env and --fork THREADS;
#   - the output is <sample>_vep.vcf.gz with its .tbi;
#   - a finished run removes vcfanno's <sample>_annotated.vcf.gz (built from
#     the previous annotation, and preferred by steps 30, 23 and 31) and the
#     uncompressed <sample>_vep.vcf of earlier versions;
#   - a failed VEP run keeps the previous result and the derived files;
#   - an input VCF without its index is refused before VEP starts;
#   - vep reads the PASS and '.' records only: a copy bcftools view -f PASS,.
#     writes, removed afterwards. The Nextflow VEP module's awk filter keeps
#     the same records of a VCF with PASS, '.', RefCall and LowQual ones;
#   - a record whose REF is not the reference's is left out before VEP
#     (bcftools norm -c wx), and step 13 and the VEP_NORM module both print
#     how many, with the first positions.
#   - both normalisers split with bcftools norm --multi-overlaps ., so the
#     other ALT of a 1/2 call reads as missing (1/. and ./1), never as a
#     REF copy (1/0 and 0/1, bcftools' default 0).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "${GENOME_DIR}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38"
echo "species homo_sapiens" > "${GENOME_DIR}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt"
V="${GENOME_DIR}/sample1/vep"
mkdir -p "$V"
for f in sample1_annotated.vcf.gz sample1_annotated.vcf.gz.tbi sample1_vep.vcf; do
  printf 'from the previous VEP run\n' > "${V}/${f}"
done
use_output_hook
# FAKE_VEP_FAIL=1 makes vep exit 1; everything else goes to the generic hook.
cat > "${CASE_WORK}/vep-hook" <<'HOOK'
#!/usr/bin/env bash
if [ "${FAKE_VEP_FAIL:-}" = 1 ] && [ "${2:-}" = vep ]; then echo "fake vep: failed" >&2; exit 1; fi
# Record what vep reads, and the bcftools view -f calls (FILTER, output, input).
args=("$@")
for i in "${!args[@]}"; do
  [ "${args[$i]}" = --input_file ] && [ "${2:-}" = vep ] && printf '%s\n' "${args[$((i + 1))]}" > "${CASE_WORK}/vep-input"
done
# ${CASE_WORK}/mismatch: bcftools norm warns REF_MISMATCH for two records.
if [ "${2:-} ${3:-}" = "bcftools norm" ] && [ -e "${CASE_WORK}/mismatch" ]; then
  printf 'REF_MISMATCH\tchr1\t40\tA\tT\nREF_MISMATCH\tchr1\t150\tG\tC\n' >&2
fi
if [ "${2:-} ${3:-} ${4:-}" = "bcftools view -f" ]; then
  printf '%s %s %s\n' "$5" "${8:-}" "${9:-}" > "${CASE_WORK}/pass-filter"
fi
exec "${CASE_WORK:?}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/vep-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/vep-hook"

THREADS=3 run_expect 0 vep "${SCRIPTS}/13-vep-annotation.sh" sample1
docker_log_has '^run image=.* bcftools norm -m -any .*-c wx ' \
  "step 13 does not leave out a record whose REF is not the reference's (bcftools norm -c wx)"
output_lacks vep '^NOTICE: .* REF that is not the reference'
docker_log_has '^run image=[^ ]*ensembl-vep.* vep .*--fasta /genome/reference/GRCh38_no_alt_analysis_set\.fasta ' \
  "step 13 did not pass the reference FASTA to vep"
docker_log_has '^run image=[^ ]*ensembl-vep.* --compress_output bgzip ' "step 13 did not ask vep for bgzip output"
docker_log_has "^run image=[^ ]*ensembl-vep.* --cache_version ${VEP_CACHE_RELEASE} " "step 13 did not pass --cache_version ${VEP_CACHE_RELEASE}"
docker_log_has '^run image=[^ ]*ensembl-vep.* --cpus 3 .* --fork 3( |$)' "step 13 did not use THREADS=3 for --cpus and --fork"
[ -s "${V}/sample1_vep.vcf.gz" ] || fail "step 13 wrote no sample1_vep.vcf.gz"
[ -f "${V}/sample1_vep.vcf.gz.tbi" ] || fail "step 13 did not index sample1_vep.vcf.gz"
for f in sample1_annotated.vcf.gz sample1_annotated.vcf.gz.tbi sample1_vep.vcf; do
  [ ! -e "${V}/${f}" ] || fail "step 13 left ${f} from the previous annotation in place"
done
# VEP reads the PASS and '.' records, through a temporary copy.
[ "$(cat "${CASE_WORK}/pass-filter" 2>/dev/null)" = "PASS,. /genome/sample1/vep/sample1.pass.tmp.vcf.gz /genome/sample1/vcf/sample1.vcf.gz" ] \
  || fail "step 13 did not write the PASS,. records of the sample VCF to vep/sample1.pass.tmp.vcf.gz: $(cat "${CASE_WORK}/pass-filter" 2>/dev/null || echo 'no bcftools view -f call')"
[ "$(cat "${CASE_WORK}/vep-input" 2>/dev/null)" = /genome/sample1/vep/sample1.pass.tmp.vcf.gz ] \
  || fail "vep did not read the PASS records only: --input_file $(cat "${CASE_WORK}/vep-input" 2>/dev/null)"
[ ! -e "${V}/sample1.pass.tmp.vcf.gz" ] || fail "step 13 left its temporary PASS copy behind"
# A split 1/2 call writes its other ALT as missing, not as REF.
docker_log_has '^run image=[^ ]*bcftools.* bcftools norm -m -any --multi-overlaps \. ' \
  "step 13 splits multiallelic records without --multi-overlaps . (a 1/2 call would read 1/0 and 0/1)"
MOD_NORM=$(awk '/^process VEP_NORM \{/ { on = 1 } on && /bcftools norm -m -any / { print; exit }' "${REPO_ROOT}/modules/local/vep/main.nf")
[ -n "$MOD_NORM" ] || fail "the VEP_NORM module runs no bcftools norm -m -any"
grep -qF -- 'bcftools norm -m -any --multi-overlaps . ' <<<"$MOD_NORM" \
  || fail "the VEP_NORM module splits multiallelic records without --multi-overlaps . (a 1/2 call would read 1/0 and 0/1): ${MOD_NORM}"

# Two records whose REF is not the reference's: counted, named, left out.
touch "${CASE_WORK}/mismatch"
THREADS=3 run_expect 0 vep-mismatch "${SCRIPTS}/13-vep-annotation.sh" sample1
output_has vep-mismatch '^NOTICE: 2 records have a REF that is not the reference'"'"'s .*left out of the annotation\. The first: chr1:40, chr1:150\. '
rm -f "${CASE_WORK}/mismatch"

# A failed rerun keeps the previous result and the files built from it.
printf 'built from the result above\n' > "${V}/sample1_annotated.vcf.gz"
BEFORE=$(cksum < "${V}/sample1_vep.vcf.gz")
FAKE_VEP_FAIL=1 run_rc vep-fails "${SCRIPTS}/13-vep-annotation.sh" sample1
[ "$RC" -ne 0 ] || fail "step 13 exited 0 although vep failed"
[ "$(cksum < "${V}/sample1_vep.vcf.gz")" = "$BEFORE" ] || fail "a failed VEP run changed the previous sample1_vep.vcf.gz"
[ -e "${V}/sample1_annotated.vcf.gz" ] || fail "a failed VEP run removed the files built from the previous result"

# No index, no annotation: the VCF may be half written.
rm "${GENOME_DIR}/sample1/vcf/sample1.vcf.gz.tbi"
: > "$FAKE_DOCKER_LOG"
run_rc vep-no-index "${SCRIPTS}/13-vep-annotation.sh" sample1
[ "$RC" -ne 0 ] || fail "step 13 annotated a VCF without its index"
output_has vep-no-index 'sample1\.vcf\.gz\.tbi'
if awk '/^run / && /ensembl-vep/ { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG"; then
  fail "step 13 started VEP on a VCF without its index"
fi

# --- ClinVar for --custom: split and left-aligned, as the sample is ----------------------
# --custom type=exact matches an allele only as both files write it, so VEP
# reads ClinVar normalised, from the step's own links: step 06's copy when it is newer than the file,
# else a copy step 13 makes with step 06's commands and removes after.
# The index the case above removed.
: > "${GENOME_DIR}/sample1/vcf/sample1.vcf.gz.tbi"
C="${GENOME_DIR}/clinvar"
mkdir -p "$C"
printf 'clinvar\n' > "${C}/clinvar_pathogenic_chr.vcf.gz"
printf 'index\n' > "${C}/clinvar_pathogenic_chr.vcf.gz.tbi"
# The log escapes the comma after the file name (printf %q).
custom_file() { sed -n 's/^run image=[^ ]*ensembl-vep.* --custom file=\([^,\\]*\)\\*,.*/\1/p' "$FAKE_DOCKER_LOG"; }
built_copy() { awk '/^run image=[^ ]*bcftools/ && index($0, "/genome/sample1/vep/sample1.clinvar.tmp/clinvar_pathogenic_chr.vcf.gz") && /norm/ && /-any/ { n++ } END { print n + 0 }' "$FAKE_DOCKER_LOG"; }
: > "$FAKE_DOCKER_LOG"
run_expect 0 vep-clinvar-own-copy "${SCRIPTS}/13-vep-annotation.sh" sample1
[ "$(custom_file)" = /genome/sample1/vep/sample1.clinvar_pathogenic_chr.norm.tmp.vcf.gz ] \
  || fail "without step 06's copy, vep read ClinVar as written, not normalised: --custom file=$(custom_file)"
[ "$(built_copy)" -eq 1 ] || fail "step 13 did not split and left-align ClinVar for --custom"
[ ! -e "${V}/sample1.clinvar_pathogenic_chr.norm.tmp.vcf.gz" ] || fail "step 13 left its normalised ClinVar copy behind"
printf 'normalised\n' > "${C}/clinvar_pathogenic_chr.norm.vcf.gz"
printf 'index\n' > "${C}/clinvar_pathogenic_chr.norm.vcf.gz.tbi"
touch -t 203001010000 "${C}/clinvar_pathogenic_chr.norm.vcf.gz" "${C}/clinvar_pathogenic_chr.norm.vcf.gz.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 vep-clinvar-step06-copy "${SCRIPTS}/13-vep-annotation.sh" sample1
[ "$(custom_file)" = /genome/sample1/vep/sample1.clinvar.tmp/clinvar_pathogenic_chr.norm.vcf.gz ] \
  || fail "with a current step 06 copy, vep did not read it: --custom file=$(custom_file)"
[ "$(built_copy)" -eq 0 ] || fail "step 13 normalised ClinVar again beside a current step 06 copy"
touch -t 202001010000 "${C}/clinvar_pathogenic_chr.norm.vcf.gz"
: > "$FAKE_DOCKER_LOG"
run_expect 0 vep-clinvar-stale-copy "${SCRIPTS}/13-vep-annotation.sh" sample1
[ "$(custom_file)" = /genome/sample1/vep/sample1.clinvar_pathogenic_chr.norm.tmp.vcf.gz ] \
  || fail "a step 06 copy older than ClinVar was read: --custom file=$(custom_file)"
# A copy newer than ClinVar but older than the reference's .fai: step 06 built
# it on the reference's contigs, so a changed reference needs a new copy.
FAI="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
[ -f "$FAI" ] || fail "the seeded reference has no .fai at ${FAI}"
touch -t 203001010000 "${C}/clinvar_pathogenic_chr.norm.vcf.gz"
touch -t 203101010000 "$FAI"
: > "$FAKE_DOCKER_LOG"
run_expect 0 vep-clinvar-older-than-reference "${SCRIPTS}/13-vep-annotation.sh" sample1
[ "$(custom_file)" = /genome/sample1/vep/sample1.clinvar_pathogenic_chr.norm.tmp.vcf.gz ] \
  || fail "a step 06 copy older than the reference's .fai was read: --custom file=$(custom_file)"
touch "$FAI"
# step 13's own copy is sorted before it is indexed.
# shellcheck disable=SC2016  # the dollar signs are awk's
awk '/^run image=[^ ]*bcftools/ && index($0, "bcftools norm -m -any -c w ") && index($0, "-Ou -") && index($0, "| bcftools sort -Oz -o ") && index($0, "sample1.clinvar_pathogenic_chr.norm.tmp.vcf.gz") { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG" \
  || fail "step 13 does not sort its ClinVar copy after bcftools norm"
rm -rf "$C"

# --- the Nextflow VEP module: the same records, selected with awk -------------------------
# The module's filter line, with the Groovy escapes undone and its own files
# replaced: bgzip -dc <vcf> | awk ... | bgzip -c > <out>
MOD="${REPO_ROOT}/modules/local/vep/main.nf"
LINE=$(awk '/^process VEP \{/ { on = 1 } on && /bgzip -dc .* \| awk / { print; exit }' "$MOD")
[ -n "$LINE" ] || fail "the VEP module selects no records before vep (no 'bgzip -dc ... | awk' line)"
FILTER=${LINE#*| }
FILTER=${FILTER% | bgzip -c*}
FILTER=$(sed -e 's/\\\$/$/g' -e 's/\\\\/\\/g' <<<"$FILTER")
echo "VEP module filter: ${FILTER}"
T="${CASE_WORK}/vep-module"
mkdir -p "$T"
printf '##fileformat=VCFv4.2\n##FILTER=<ID=RefCall,Description="x">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n' > "${T}/in.vcf"
printf 'chr1\t%s\t.\tA\tG\t50\t%s\t.\tGT\t0/1\n' 1 PASS 2 RefCall 3 . 4 LowQual 5 'PASS;x' >> "${T}/in.vcf"
gzip -c "${T}/in.vcf" > "${T}/in.vcf.gz"
gzip -dc "${T}/in.vcf.gz" | bash -c "$FILTER" > "${T}/out.vcf"
cat "${T}/out.vcf"
[ "$(grep -c '^#' "${T}/out.vcf")" -eq 3 ] || fail "the VEP module's filter dropped header lines"
# bcftools view -f PASS,. keeps a record whose FILTER list holds PASS (5).
[ "$(grep -v '^#' "${T}/out.vcf" | cut -f2 | tr '\n' ' ')" = "1 3 5 " ] \
  || fail "the VEP module's filter did not keep exactly the PASS and '.' records (kept positions: $(grep -v '^#' "${T}/out.vcf" | cut -f2 | tr '\n' ' '))"

# --- the VEP_NORM module: -c wx, and the same count ----------------------------------------
# Its norm block, Groovy escapes undone, run with a bcftools that warns twice.
BLOCK=$(awk '/^process VEP_NORM \{/ { on = 1 } on && /if ! bcftools norm / { b = 1 } b { print } b && /rm -f norm.log/ { exit }' "$MOD" \
  | sed -e 's/\\\$/$/g' -e 's/\\\\/\\/g')
[ -n "$BLOCK" ] || fail "the VEP_NORM module has no bcftools norm block ending in rm -f norm.log"
grep -qF -- ' -c wx ' <<<"$BLOCK" || fail "the VEP_NORM module does not leave out a record whose REF is not the reference's (-c wx)"
# shellcheck disable=SC2016  # the block's text runs in the inner shell
GOT=$(cd "$T" && bash -c 'set -euo pipefail; bcftools() { printf "REF_MISMATCH\tchr1\t40\tA\tT\nREF_MISMATCH\tchr1\t150\tG\tC\n" >&2; }; KEEP_SUM=; reference=ref.fa; T=t; N=n; P=p; eval "$1"' _ "$BLOCK" 2>/dev/null)
echo "VEP_NORM module: ${GOT}"
grep -qE "^NOTICE: 2 records have a REF that is not the reference's .*The first: chr1:40, chr1:150\. " <<<"$GOT" \
  || fail "the VEP_NORM module does not count and name the records it leaves out: ${GOT:-nothing}"

# --- the Nextflow VEP module: ClinVar normalised for --custom, as step 13 does ----------
# With --clinvar, VEP reads VEP_CLINVAR_NORM's copy, not the file as given.
WF="${REPO_ROOT}/workflows/annotation.nf"
CALL=$(awk '/^ *VEP\($/ { on = 1 } on { print } on && /^ *\)$/ { exit }' "$WF")
grep -q 'ch_vep_clinvar,' <<<"$CALL" || fail "the VEP call does not read ch_vep_clinvar: ${CALL}"
grep -q 'ch_vep_clinvar *= *VEP_CLINVAR_NORM\.out\.vcf' "$WF" || fail "ch_vep_clinvar is not VEP_CLINVAR_NORM's output"
grep -q 'ch_vep_clinvar_index *= *VEP_CLINVAR_NORM\.out\.index' "$WF" || fail "ch_vep_clinvar_index is not VEP_CLINVAR_NORM's index"
# The process body, with the Groovy escapes undone, run with a bcftools that
# records its calls: step 06's commands on the reference's contigs.
# shellcheck disable=SC2016  # the dollar signs are the module's text
awk '/^process VEP_CLINVAR_NORM \{/ { on = 1 } on && /^    script:/ { p = 1; next } p && /^    """$/ { n++; if (n == 2) exit; next } p && n == 1' "$MOD" \
  | sed -e 's/\\\$/$/g' -e 's/\\\\/\\/g' -e 's/\${clinvar}/clinvar.vcf.gz/g' -e 's/\${reference_fai}/ref.fa.fai/g' \
    -e 's/\${reference}/ref.fa/g' -e '/cat <<-END_VERSIONS/,$d' > "${T}/clinvar-norm.sh"
grep -q 'bcftools norm' "${T}/clinvar-norm.sh" || fail "VEP_CLINVAR_NORM has no bcftools norm"
(
  cd "$T"
  printf 'chr1\t100\t6\t100\t101\n' > ref.fa.fai
  # shellcheck disable=SC2329  # the sourced body calls it
  bcftools() {
    printf 'bcftools %s\n' "$*" >> calls.log
    local out='' a
    for a in "$@"; do [ "$out" = next ] && out=$a; [ "$a" = -o ] && out=next; done
    case "$1" in
      index) : > "${*: -1}.tbi" ;;
      norm | sort) cat > /dev/null; [ -z "$out" ] || : > "$out" ;;
    esac
    return 0
  }
  set -euo pipefail
  # shellcheck disable=SC1091
  . ./clinvar-norm.sh
) || fail "VEP_CLINVAR_NORM's commands failed"
cat "${T}/calls.log"
grep -qx 'bcftools view -T clinvar_vep_contigs.tmp.tsv -Ou clinvar.vcf.gz' "${T}/calls.log" \
  || fail "VEP_CLINVAR_NORM does not read ClinVar on the reference's contigs"
grep -qx 'bcftools norm -m -any -c w -f ref.fa -Ou -' "${T}/calls.log" \
  || fail "VEP_CLINVAR_NORM does not split and left-align ClinVar against the reference"
grep -qx 'bcftools sort -Oz -o clinvar_vep.norm.vcf.gz -' "${T}/calls.log" \
  || fail "VEP_CLINVAR_NORM does not sort its copy before indexing it"
[ -e "${T}/clinvar_vep.norm.vcf.gz.tbi" ] || fail "VEP_CLINVAR_NORM does not index its copy"

# A P/LP-subset input preserves clinvar_pathogenic in the normalized output name
# so og lookup still recognizes the P/LP subset, while full ClinVar stays distinct.
rm -f "${T}/calls.log" "${T}/clinvar_pathogenic_vep.norm.vcf.gz" "${T}/clinvar_pathogenic_vep.norm.vcf.gz.tbi"
sed -e 's/clinvar\.vcf\.gz/clinvar_in\/clinvar_pathogenic_chr.vcf.gz/g' "${T}/clinvar-norm.sh" > "${T}/clinvar-norm-plp.sh"
(
  cd "$T"
  # shellcheck disable=SC2329
  bcftools() {
    printf 'bcftools %s\n' "$*" >> calls.log
    local out='' a
    for a in "$@"; do [ "$out" = next ] && out=$a; [ "$a" = -o ] && out=next; done
    case "$1" in
      index) : > "${*: -1}.tbi" ;;
      norm | sort) cat > /dev/null; [ -z "$out" ] || : > "$out" ;;
    esac
    return 0
  }
  set -euo pipefail
  # shellcheck disable=SC1091
  . ./clinvar-norm-plp.sh
) || fail "VEP_CLINVAR_NORM failed on P/LP subset input"
grep -qx 'bcftools sort -Oz -o clinvar_pathogenic_vep.norm.vcf.gz -' "${T}/calls.log" \
  || fail "VEP_CLINVAR_NORM dropped clinvar_pathogenic from the P/LP subset output name"
[ -e "${T}/clinvar_pathogenic_vep.norm.vcf.gz.tbi" ] || fail "VEP_CLINVAR_NORM did not index the P/LP subset copy"

# Step 13 shell fallback temp name preserves clinvar_pathogenic when CLINVAR is the P/LP subset.
STEP13_TMP=$(CLINVAR="/genome/clinvar/clinvar_pathogenic_chr.vcf.gz" OUTPUT_DIR="/tmp" SAMPLE="S1" bash -c '
  eval "$(grep -E "^CLINVAR_TMP=" "$1" | head -n 1)"
  printf "%s\n" "$CLINVAR_TMP"
' _ "${REPO_ROOT}/scripts/13-vep-annotation.sh")
case "$STEP13_TMP" in
  *clinvar_pathogenic*) ;;
  *) fail "step 13 CLINVAR_TMP dropped clinvar_pathogenic provenance: ${STEP13_TMP}" ;;
esac
