#!/usr/bin/env bash
# A relative GENOME_DIR gives the same run as an absolute one. chip-to-vcf.sh
# runs with each way to write the folder, with REF_FASTA unset and set:
#   - every folder a container gets is mounted by its absolute path (docker
#     reads a bare name as a volume, and refuses ./name in older versions);
#   - the docker calls are those of the run with the absolute path;
#   - ".." from a working directory behind a link is the folder on disk;
#   - a folder that does not exist keeps its message and is not made.
# The hook lets every tool pass and stops at Picard LiftoverVcf with exit 7.
# Steps 07 and 27 then run with a relative folder on results from before the BAM
# was replaced: they stop as with an absolute one (pgx-old-inputs.sh), and go
# through when the results are newer than the BAM.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

# The folder as docker resolves it, links and all.
W=$(cd -P "$CASE_WORK" && pwd)
G="${W}/genome"
seed_reference "$G"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
mkdir -p "${G}/reference_hg19" "${G}/liftover" "${G}/chip1/raw" "${W}/far/deep" "${W}/sub"
printf 'placeholder\n' > "${G}/reference_hg19/human_g1k_v37.fasta"
printf '1\t1000\t0\t50\t51\n' > "${G}/reference_hg19/human_g1k_v37.fasta.fai"
printf 'chain\n' | gzip -c > "${G}/liftover/hg19ToHg38.over.chain.gz"
printf '# reference human assembly build 37\nrs1\t1\t100\tAG\n' > "${G}/chip1/raw/chip1_raw.txt"
ln -s "${W}/far/deep" "${W}/link"
ln -s "$G" "${W}/genome-link"

use_output_hook
cat > "${CASE_WORK}/hook-chip" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$FAKE_DOCKER_VOLUMES" >> "${CASE_WORK}/volumes"
case "$*" in
  *"bcftools convert --tsv2vcf"*)
    printf 'Rows total: \t1\nHom RR: \t300\nHet RA: \t48\nHom AA: \t100\nHet AA: \t2\n' >&2
    exit 0 ;;
  *LiftoverVcf*) exit 7 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-chip"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-chip"

# calls: the docker calls of the last run, with every way to write the
# folder's absolute path as GENOME.
calls() {
  sed -e "s|${W}/\./genome|GENOME|g" -e "s|${W}/genome-link|GENOME|g" -e "s|${G}|GENOME|g" \
    -e 's|/\.liftover\.[A-Za-z0-9]*|/.liftover|g' "$FAKE_DOCKER_LOG"
}

n=0
bad=()
# same_run CWD GENOME_DIR [REF_FASTA]: the run from CWD is the absolute run.
# Every form runs, so a failure names all of them.
same_run() {
  local name
  n=$((n + 1)); name="run${n}"
  : > "$FAKE_DOCKER_LOG"; : > "${CASE_WORK}/volumes"
  cd "$1"
  run_rc "$name" env GENOME_DIR="$2" ${3:+REF_FASTA="$3"} "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
  calls > "${CASE_WORK}/${name}.calls"
  if [ "$RC" -ne 7 ]; then
    bad+=("GENOME_DIR=$2 REF_FASTA=${3:-} exits ${RC}")
  elif ! grep -q '^/' "${CASE_WORK}/volumes" || grep '^[^/]' "${CASE_WORK}/volumes"; then
    bad+=("GENOME_DIR=$2 REF_FASTA=${3:-} mounts a name that is no absolute path")
  elif ! diff "${CASE_WORK}/run1.calls" "${CASE_WORK}/${name}.calls"; then
    bad+=("GENOME_DIR=$2 REF_FASTA=${3:-} makes other docker calls")
  fi
}

same_run "$W" "$G"
[ "${#bad[@]}" -eq 0 ] || fail "the control run with the absolute path: ${bad[0]}"
for ref in "" reference/GRCh38_no_alt_analysis_set.fasta; do
  same_run "$W" genome "$ref"
  same_run "$W" ./genome "$ref"
  same_run "$W" genome/ "$ref"
  same_run "$W" genome-link "$ref"
  same_run "${W}/sub" ../genome "$ref"
  same_run "${W}/link" ../../genome "$ref"
done
[ "${#bad[@]}" -eq 0 ] || fail "$(printf '%s; ' "${bad[@]}")"

# A folder that is not there
cd "$W"
for d in nothing ./nothing ../nothing; do
  : > "$FAKE_DOCKER_LOG"
  run_rc missing env GENOME_DIR="$d" "${SCRIPTS}/chip-to-vcf.sh" chip1 23andme
  expect_rc missing 1
  output_has missing 'ERROR: Required file not found: /.*/nothing/reference_hg19/human_g1k_v37\.fasta'
  [ ! -e "$d" ] || fail "GENOME_DIR=${d} was made"
done

# Results from before the BAM was replaced
S="${G}/sample1"
seed_sample "$G" sample1
BAM="${S}/aligned/sample1_sorted.bam"
CALLS="${S}/pgx_consensus/sample1_outside_calls.tsv" CONSENSUS="${S}/pgx_consensus/sample1_pgx_consensus.tsv"
PYP="${S}/pypgx/sample1_pypgx_summary.tsv"
cat > "${CASE_WORK}/hook-pgx" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$FAKE_DOCKER_VOLUMES" >> "${CASE_WORK}/volumes"
case "$*" in *"/pgp-bin/og pgx origin "*) echo same; exit 0 ;; esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-pgx"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-pgx"
# pgx_run NAME RC STEP [OLD]: STEP on results newer than the BAM, but for OLD
pgx_run() {
  mkdir -p "${S}/pgx_consensus" "${S}/pypgx"
  rm -rf "${S}/cpic"
  printf 'CYP2D6\t*1/*4\n' > "$CALLS"
  printf 'x\n' | tee "$CONSENSUS" "$PYP" > /dev/null
  printf '{}\n' > "${S}/vcf/sample1.report.json"
  touch -t 202001100000 "$BAM" "${BAM}.bai" "${S}/vcf/sample1.vcf.gz" "${S}/vcf/sample1.vcf.gz.tbi"
  touch -t 202001120000 "$CALLS" "$CONSENSUS" "$PYP"
  touch -t 202001130000 "${S}/vcf/sample1.report.json"
  [ -z "${4:-}" ] || touch -t 202001090000 "$4"
  : > "$FAKE_DOCKER_LOG"; : > "${CASE_WORK}/volumes"
  run_expect "$2" "$1" env GENOME_DIR=genome SKIP_VALIDATION=true "${SCRIPTS}/$3" sample1
  if [ -n "${4:-}" ]; then
    output_has "$1" "^ERROR: .* ${4} is older than its input ${BAM}\.$"
    if grep -qE 'pharmcat\.jar|og pgx cpic-report' "$FAKE_DOCKER_LOG"; then fail "$1: the step read the old result"; fi
  else
    output_lacks "$1" 'is older than its input'
    grep -q '^/' "${CASE_WORK}/volumes" || fail "$1: no folder was mounted, so this proves nothing"
    if grep '^[^/]' "${CASE_WORK}/volumes"; then fail "$1: a mount is no absolute path"; fi
  fi
}
cd "$W"
pgx_run step07 0 07-pharmacogenomics.sh
pgx_run step27 0 27-cpic-lookup.sh
pgx_run step07-old-calls 1 07-pharmacogenomics.sh "$CALLS"
pgx_run step27-old-summary 1 27-cpic-lookup.sh "$PYP"
pgx_run step27-old-consensus 1 27-cpic-lookup.sh "$CONSENSUS"
echo "A relative GENOME_DIR gives the run of the absolute path, and steps 07 and 27 still stop on results older than the BAM."
