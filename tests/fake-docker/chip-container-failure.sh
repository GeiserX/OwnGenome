#!/usr/bin/env bash
# chip-to-vcf.sh runs short scripts in the bcftools container. When any command
# of one fails, the conversion stops and the calls and the site list of the
# last good run stay: a site list cut short is never published as complete.
# The hook runs those container scripts for real, with a stand-in bcftools that
# fails on the call FAIL_ON matches. A good run writes the same record of the
# conversion and its raw file in both VCFs.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

G="${CASE_WORK}/genome"
export GENOME_DIR="$G"
seed_reference "$G"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
mkdir -p "${G}/reference_hg19" "${G}/liftover" "${G}/S1/raw" "${CASE_WORK}/stub"
printf 'placeholder\n' > "${G}/reference_hg19/human_g1k_v37.fasta"
printf '1\t1000\t0\t50\t51\n' > "${G}/reference_hg19/human_g1k_v37.fasta.fai"
printf 'chain\n' | gzip -c > "${G}/liftover/hg19ToHg38.over.chain.gz"
printf '# human assembly build 37\nrs1\t1\t100\tAG\n' > "${G}/S1/raw/S1_raw.txt"

cat > "${CASE_WORK}/stub/bcftools" <<'STUB'
#!/usr/bin/env bash
# shellcheck disable=SC2254 # FAIL_ON is a pattern.
case "$*" in *${FAIL_ON:-no such call}*) echo "stand-in bcftools: fails on $*" >&2; exit 5 ;; esac
[ "$1" != convert ] || printf 'Het RA:\t0\nHet AA:\t0\n' >&2
case "$1" in
  query) printf 'chr1\t100\n' ;;
  stats) printf 'SN\t0\tnumber of records:\t1\n' ;;
  index) echo "index ${RUN_TAG:-1}" > "${!#}.tbi" ;;
esac
while [ "$#" -gt 1 ]; do [ "$1" != -o ] || echo "VCF ${RUN_TAG:-1}" > "$2"; shift; done
STUB
# The first awk of the site list reads the probed positions in the container.
cat > "${CASE_WORK}/stub/awk" <<STUB
#!/usr/bin/env bash
case "\$*" in *"\${FAIL_ON:-no such call}"*) exit 5 ;; esac
exec "$(command -v awk)" "\$@"
STUB
use_output_hook
cat > "${CASE_WORK}/hook-chip" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
case "$1" in
  bash|bcftools) ;;
  *) # Picard writes the index beside the lifted file (O=) itself.
    for a in "$@"; do
      case "$a" in O=*) a=$(host_path "${a#O=}"); echo lifted > "$a"; echo index > "${a}.tbi" ;; esac
    done
    exit 0 ;;
esac
cmd=()
for a in "$@"; do
  # A host path can hold /tmp/ itself, so only the other arguments change it.
  case "$a" in /genome/*) a=$(host_path "$a") ;; *) a=${a//\/tmp\//${CASE_WORK}/} ;; esac
  cmd+=("$a")
done
PATH="${CASE_WORK}/stub:${PATH}" exec "${cmd[@]}"
HOOK
chmod +x "${CASE_WORK}/hook-chip" "${CASE_WORK}/stub/bcftools" "${CASE_WORK}/stub/awk"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-chip"

# recorded RAW_FILE: the last run wrote one record, naming RAW_FILE, in both VCFs.
# The log writes the space of an argument as "\ ".
recorded() {
  local got
  got=$(grep -oE '##OwnGenome_chip_conversion=[A-Za-z0-9]{6}[\\]? raw/[^ ]+' "$FAKE_DOCKER_LOG" || true)
  [ "$(grep -c . <<< "$got")" = 2 ] && [ "$(sort -u <<< "$got" | cut -d' ' -f2)" = "$1" ] \
    || fail "want one record of $1 in the calls and in the site list, got: ${got}"
}
state() { (cd "${G}/S1/vcf" && for f in *; do printf '%s %s\n' "$f" "$(cksum < "$f")"; done); }

run_expect 0 good "${SCRIPTS}/chip-to-vcf.sh" S1
for f in S1.vcf.gz S1.vcf.gz.tbi S1_chip_sites.vcf.gz S1_chip_sites.vcf.gz.tbi; do
  [ -s "${G}/S1/vcf/${f}" ] || fail "good: no vcf/${f}"
done

bad=0
while IFS='|' read -r name call; do
  before=$(state)
  run_rc "$name" env RUN_TAG=2 FAIL_ON="$call" "${SCRIPTS}/chip-to-vcf.sh" S1
  if [ "$RC" != 0 ] && [ "$(state)" = "$before" ]; then echo "ok: ${name}"
  else echo "WRONG: ${name}: exit ${RC}, vcf/ holds: $(state)"; bad=$((bad + 1)); fi
done <<'CALLS'
merge-index|index -f -t *S1_lifted.vcf.gz
sites-table|$2 != "MT"
sites-lifted-query|query -f %CHROM
sites-rejected-query|query -i FILTER
sites-convert|S1_sites_grch38.tsv -f
CALLS
[ "$bad" -eq 0 ] || fail "${bad} failed container command(s) did not stop the conversion"

# Picard's index of the lifted site list: a link of that name moves away first.
echo MASTER > "${CASE_WORK}/master"
ln -sf "${CASE_WORK}/master" "${G}/S1/raw/S1_sites_lifted.vcf.gz.tbi"
run_expect 0 index-link "${SCRIPTS}/chip-to-vcf.sh" S1
[ "$(cat "${CASE_WORK}/master")" = MASTER ] || fail "index-link: the file behind the link in raw/ was written"

# With both vendor files there, the record names the one that was converted.
printf '# human reference build 37\nRSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","100","AG"\n' > "${G}/S1/raw/MyHeritage_raw_dna_data.csv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 myheritage "${SCRIPTS}/chip-to-vcf.sh" S1
recorded raw/MyHeritage_raw_dna_data.csv
: > "$FAKE_DOCKER_LOG"
run_expect 0 23andme "${SCRIPTS}/chip-to-vcf.sh" S1 23andme
recorded raw/S1_raw.txt
echo "chip-container-failure: all checks passed"
