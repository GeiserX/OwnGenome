#!/usr/bin/env bash
# Step 49 (CHIP) asks FilterMutectCalls for reads with the change on both
# strands (--min-reads-per-strand 1, filter strict_strand), as the CHIP
# curation of Vlasschaert et al. 2023 does: a change seen on one strand only
# is a common sequencing artifact. The bash step and the Nextflow
# CHIP_MUTECT2 pass the same argument.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
GFF="${G}/reference/ensembl/Homo_sapiens.GRCh38.${ENSEMBL_GFF_RELEASE}.chr.gff3.gz"
mkdir -p "$(dirname "$GFF")"
printf 'placeholder\n' > "$GFF"

use_output_hook
cat > "${CASE_WORK}/hook-chip" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" $* "
arg() { sed -E "s/.* $1 ([^ ]+) .*/\\1/" <<<"$args"; }
case "$args" in
  *"/og chip prepare "*) printf 'chr2\t25234268\t25234430\tDNMT3A\n' > "$(host_path "$(arg --out-bed)")" ;;
  *"/og chip report "*) : > "$(host_path "$(arg --out)")" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/hook-chip"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook-chip"

: > "$FAKE_DOCKER_LOG"
run_expect 0 chip-strand-support "${SCRIPTS}/49-chip.sh" sample1
docker_log_has '^run image=[^ ]*gatk.* FilterMutectCalls .*--min-reads-per-strand 1 ' \
  "step 49's FilterMutectCalls does not ask for reads on both strands"

MOD="${REPO_ROOT}/modules/local/chip/main.nf"
BLOCK=$(awk '/^process CHIP_MUTECT2/ { p = 1 } p && /^}/ { exit } p' "$MOD")
grep -qE 'gatk FilterMutectCalls .*--min-reads-per-strand 1 ' <<<"$BLOCK" \
  || fail "CHIP_MUTECT2's FilterMutectCalls does not ask for reads on both strands, as step 49's does"
echo "Step 49 and CHIP_MUTECT2 ask FilterMutectCalls for reads on both strands."
