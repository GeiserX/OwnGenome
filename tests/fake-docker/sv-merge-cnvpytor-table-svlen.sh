#!/usr/bin/env bash
# Step 22 turns CNVpytor's table into a VCF when step 18 left none. The
# table's region is 1-based and closed, and its size (column 3) is
# end - start + 1, so a one-bin call chr1:1001-2000 is 1000 bp. The VCF
# record keeps END at the region's end and gives SVLEN the table's size,
# negative for a deletion: SVLEN=-1000 for that call, 3000 for a duplication
# chr1:5001-8000. Red before the fix: SVLEN was end - start, one base short
# (-999 and 2999).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
S="${GENOME_DIR}/sample1"
mkdir -p "${S}/cnvpytor"
# type, region, size, level, e-val1..4, q0, pN, dG
printf 'deletion\tchr1:1001-2000\t1000\t0.5\t1e-08\t0\t0\t0\t0.01\t0\t1000\n' > "${S}/cnvpytor/sample1_cnvs.txt"
printf 'duplication\tchr1:5001-8000\t3000\t1.5\t1e-08\t0\t0\t0\t0.01\t0\t1000\n' >> "${S}/cnvpytor/sample1_cnvs.txt"

use_output_hook
cat > "${CASE_WORK}/sort-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
case " $* " in
  *"bcftools sort"*)
    # bash -euo pipefail -c BODY _ IN OUT: keep the VCF the step made.
    while [ "$#" -gt 0 ] && [ "$1" != _ ]; do shift; done
    cp "$(host_path "$2")" "${CASE_WORK}/cnvpytor_txt.vcf"
    : > "$(host_path "$3")" ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/sort-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/sort-hook"

# Only CNVpytor's input is there, so the step stops after the conversion.
run_rc survivor-table "${SCRIPTS}/22-survivor-merge.sh" sample1
output_has survivor-table 'CNVpytor: converting'
V="${CASE_WORK}/cnvpytor_txt.vcf"
[ -f "$V" ] || fail "step 22 made no VCF from CNVpytor's table"
got=$(grep -v '^#' "$V" | awk -F'\t' '{ split($8, i, ";"); printf "%s %s %s %s\n", $2, $5, i[2], i[3] }')
want=$'1001 <DEL> END=2000 SVLEN=-1000\n5001 <DUP> END=8000 SVLEN=3000'
[ "$got" = "$want" ] || fail "CNVpytor table records: got [${got}], want [${want}]"
echo "[OK] SVLEN is the table's size"
