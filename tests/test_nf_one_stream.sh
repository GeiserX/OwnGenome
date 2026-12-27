#!/usr/bin/env bash
# Nextflow's wrapper copies a task's stdout and stderr into one log with two
# tee processes. On Ubuntu 26.04 one can write over the other's lines, so a
# task that prints on stdout just before it stops with a reason on stderr can
# lose the start of that reason. These five tasks write to stderr only.
#
# The script of each module, rendered as Nextflow renders it, runs with
# stand-in tools to a real refusal: stdout stays empty, and stderr holds the
# lines before the stop and the reason, whole.
# (VCF_PRECHECK and CLINVAR_SCREEN: tests/test_vcf_precheck_samples.sh.)
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
M="${REPO}/modules/local"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# render FILE NAME=VALUE...: the first script: block of FILE as bash.
RENDER=$(sed -n '/^render() {$/,/^}$/p' "${REPO}/tests/test_vcf_precheck_samples.sh")
[ -n "$RENDER" ] || { echo "FAIL: no render() in tests/test_vcf_precheck_samples.sh"; exit 1; }
eval "$RENDER"

mkdir "${WORK}/bin"
cat > "${WORK}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
case "$*" in
  "query -l "*) echo S1 ;;
  "view -f PASS,. -T "*)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' ;;
  "index -s "*) printf 'chr1\t.\t5\nchrOther\t.\t1\n' ;;
  "norm "*) echo "[E::faidx_fetch_seq2] The sequence could not be read" >&2; exit 1 ;;
esac
FAKE
printf '#!/bin/sh\necho "FATAL ERROR - cannot read the BAM"\nexit 1\n' > "${WORK}/bin/verifybamid2"
printf '#!/bin/sh\nexit 0\n' > "${WORK}/bin/stranger"
# shellcheck disable=SC2016  # the fake's own $2, its log file
printf '#!/bin/sh\necho "ERROR ~ the scores cannot be read"\n: > "$2"\nexit 1\n' > "${WORK}/bin/nextflow"
chmod +x "${WORK}"/bin/*

# refusal TASK LINE...: TASK.sh runs in the folder TASK, stops with exit 1,
# writes nothing on stdout and each LINE, whole, on stderr.
refusal() {
  local task=$1 rc=0 line lost="" d="${WORK}/$1"
  shift
  mkdir -p "$d"
  (cd "$d" && PATH="${WORK}/bin:${PATH}" bash -euo pipefail "${d}.sh" > .command.out 2> .command.err) || rc=$?
  for line; do grep -qxF -- "$line" "${d}/.command.err" || lost=$line; done
  if [ "$rc" -eq 1 ] && [ ! -s "${d}/.command.out" ] && [ -z "$lost" ]; then
    echo "ok:   ${task}: its reason and the lines before it are on stderr"
  else
    echo "FAIL: ${task}: exit ${rc} (want 1); stdout has '$(tr '\n' '|' < "${d}/.command.out")'; stderr lacks '${lost}'"
    sed 's/^/    | /' "${d}/.command.err" | tail -n 8
    FAILS=$((FAILS + 1))
  fi
}

# One site is genotyped, and it is no reference call: a VCF without them.
render "${M}/ancestry_fine/main.nf" id=S1 vcf=in.vcf.gz panel=panel kind=vcf panel_extract=: \
  "extract=bcftools view -f PASS,. -T panel/panel/positions.tsv in.vcf.gz" \
  task.process=ANCESTRY_FINE_GENOTYPE > "${WORK}/ANCESTRY_FINE_GENOTYPE.sh"
mkdir -p "${WORK}/ANCESTRY_FINE_GENOTYPE/panel/panel"
printf 'chr1\t100\tA\tG\n' > "${WORK}/ANCESTRY_FINE_GENOTYPE/panel/panel/sites.tsv"
refusal ANCESTRY_FINE_GENOTYPE "1 panel SNVs genotyped, 0 of them as reference (0/0)" \
  "ERROR: in.vcf.gz has reference calls (0/0) at only 0 of the 1 panel SNVs it genotypes; ancestry_fine needs the gVCF (samplesheet columns gvcf,gvcf_index) or a VCF with reference calls."

# An image whose Stranger package holds no GRCh38 catalog.
render "${M}/stranger/main.nf" cat= vcf=in.vcf prefix=S1 task.process=STRANGER > "${WORK}/STRANGER.sh"
mkdir "${WORK}/lib"
refusal STRANGER "Repeat catalog: " "ERROR: no GRCh38 catalog in the Stranger image (not found)"

render "${M}/verifybamid2/main.nf" exome=false panel=panel reference=ref.fa bam=in.bam meta.id=S1 task.cpus=1 \
  task.process=VERIFYBAMID2 > "${WORK}/VERIFYBAMID2.sh"
mkdir -p "${WORK}/VERIFYBAMID2/panel"
: > "${WORK}/VERIFYBAMID2/panel/p.UD"
refusal VERIFYBAMID2 "VerifyBamID2 panel: panel/p" "FATAL ERROR - cannot read the BAM"

# render() wants a line between script: and the block, and VEP_NORM has none.
awk '{ print } /^    script:$/ { print "    //" }' "${M}/vep/main.nf" > "${WORK}/vep_norm.nf"
render "${WORK}/vep_norm.nf" meta.id=S1 vcf=in.vcf.gz reference=ref.fa reference_fai=ref.fa.fai \
  task.process=VEP_NORM > "${WORK}/VEP_NORM.sh"
mkdir "${WORK}/VEP_NORM"
printf 'chr1\t248956422\n' > "${WORK}/VEP_NORM/ref.fa.fai"
refusal VEP_NORM "NOTICE: 1 contig(s) of in.vcf.gz are not in ref.fa; their records are not annotated." \
  "[E::faidx_fetch_seq2] The sequence could not be read"

# PRS is not the first process of its file. A pgsc_calc that fails.
sed -n '/^process PRS {$/,$p' "${M}/prs/main.nf" > "${WORK}/prs.nf"
render "${WORK}/prs.nf" amb_refused=false meta.id=S1 genotype_field=GT sex_code= offline=: moduleDir="${M}/prs" \
  "pipeline=${WORK}/calc/main.nf" 'task.memory.toGiga()=4' labels= outer_docker= docker_options_check=true engine=docker \
  ancestry= keep_amb= task.cpus=1 release=v2 task.process=PRS > "${WORK}/PRS.sh"
mkdir -p "${WORK}/PRS/target" "${WORK}/calc"
: > "${WORK}/calc/main.nf"
printf 'chr1\t100\t.\tA\tG\n' | gzip -c > "${WORK}/PRS/target/in.vcf.gz"
refusal PRS "ERROR ~ the scores cannot be read" "ERROR: pgsc_calc failed (exit 1); see pgsc_calc/pgsc_calc.log"

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "PASS: five Nextflow tasks write their stop reason and the lines before it to one stream"
