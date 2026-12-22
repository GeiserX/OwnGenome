#!/usr/bin/env bash
# Step 11 by hand on a VCF whose chromosomes are named 1 to 22: the summary has
# the run of homozygosity, as for the same VCF with chr1 to chr22. og roh summary
# runs for real. The stand-in for bcftools roh reports one run of 25 Mb on
# whatever chromosome name the file it is given has, as bcftools does.
# Nothing in vcf/ is left behind, and the VCF itself stays as it is.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
use_output_hook
cat > "${CASE_WORK}/roh-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${*:2}" in
  "bcftools view -h "*) gzip -dc "$(host_path "$5")" | grep '^#'; exit 0 ;;
  "bcftools view --no-version -Oz -o "*) # the private copy: -o OUT --write-index=tbi IN
    cp "$(host_path "$9")" "$(host_path "$7")"; : > "$(host_path "$7").tbi"; exit 0 ;;
  "bash /pgp-input-validation.sh normalize "*) # IN FAI KIND OUT INDEX: names without chr get it
    grep -q '^chr1' "$(host_path "$6")" || { echo 'no chr1 in the reference names' >&2; exit 1; }
    if gzip -dc "$(host_path "$5")" | grep -q '^[0-9]'; then
      gzip -dc "$(host_path "$5")" | sed 's/^\([0-9]\)/chr\1/' | gzip -c > "$(host_path "$8")"; : > "$(host_path "$8").tbi"
    fi
    exit 0 ;;
  *"| bcftools roh "*)
    in=$(sed -n 's/.* -Ou \([^ ]*\) |.*/\1/p' <<< "${!#}") out=$(sed -n 's/.* -o \([^ ]*\) -$/\1/p' <<< "${!#}")
    chrom=$(gzip -dc "$(host_path "$in")" | awk '!/^#/ {print $1; exit}')
    printf '# bcftools roh\nRG\tS\t%s\t20000001\t45000000\t25000000\t15000\t99.0\n' "$chrom" > "$(host_path "$out")"; exit 0 ;;
  "/pgp-bin/og roh summary "*) shift; exec "$(host_path "$1")" roh summary --sample "$5" --roh "$(host_path "$7")" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/roh-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/roh-hook"

want=$'chr1\t20000001\t45000000\t25000000\t25.0'
step11() { # step11 SAMPLE NAME WHAT
  local V="${GENOME_DIR}/$1/vcf" before
  mkdir -p "$V"
  printf '##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdonor\n%s\t20000001\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n' "$2" \
    | gzip -c > "${V}/$1.vcf.gz"
  : > "${V}/$1.vcf.gz.tbi"
  before=$(cksum < "${V}/$1.vcf.gz")
  run_expect 0 "$1" "${SCRIPTS}/11-roh-analysis.sh" "$1"
  [ "$(tail -n +4 "${V}/$1_roh_summary.txt")" = "$want" ] || fail "$3: the summary lacks the run on chr1: $(cat "${V}/$1_roh_summary.txt")"
  output_has "$1" 'chr1:20000001-45000000  25\.0MB'
  [ "$(cksum < "${V}/$1.vcf.gz")" = "$before" ] || fail "$3: the VCF changed"
  [ -z "$(find "$V" -name '.input-check*')" ] || fail "$3: the private copy was left in vcf/"
}
step11 named chr1 "a VCF with the name chr1"
step11 bare 1 "a VCF with the name 1"
# This step needs no reference: without one, the shipped GRCh38 names are used.
rm -r "${GENOME_DIR}/reference"
step11 noref 1 "a VCF with the name 1 and no reference installed"
echo "step 11 finds the same run with the names 1 and chr1"
