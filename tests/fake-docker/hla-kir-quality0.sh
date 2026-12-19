#!/usr/bin/env bash
# Step 08 with KIR=true: the reason it gives when T1K's KIR table types no
# gene. T1K writes ". 0 -1" for a missing allele and a quality of 0 or below
# for an allele it named but could not resolve. A table whose named alleles
# all have quality 0 or below had reads to type, so the genotype file must say
# T1K could not resolve them, not that the BAM has too few reads. A table of
# placeholders only, or no table, still says too few reads; a table with an
# allele above quality 0 is kept as it is.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook
# t1k-build.pl writes an index with coordinates; the KIR pass of run-t1k
# writes ${CASE_WORK}/kir-table as T1K's genotype table when that file exists.
cat > "${CASE_WORK}/t1k-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args=" ${*:2} "
case "$args" in
  *" t1k-build.pl "*)
    o=$(host_path "$(sed -n 's/.* -o \([^ ]*\) .*/\1/p' <<<"$args")")
    p=$(sed -n 's/.* --prefix \([^ ]*\) .*/\1/p' <<<"$args")
    p=${p:-hla}
    mkdir -p "$o"
    printf '>%s*01:01\nACGT\n' "$p" > "${o}/${p}_dna_seq.fa"
    : > "${o}/${p}_dna_coord.fa"
    for g in HLA-A HLA-B HLA-C HLA-DRB1 HLA-DQB1 HLA-DPB1; do
      printf '>%s*01:01 chr6 29942532 29945870 +\nACGT\n' "$g" >> "${o}/${p}_dna_coord.fa"
    done
    exit 0 ;;
  *" run-t1k "*"--preset kir-wgs "*)
    if [ -e "${CASE_WORK}/kir-table" ]; then
      od=$(host_path "$(sed -n 's/.* --od \([^ ]*\) .*/\1/p' <<<"$args")")
      o=$(sed -n 's/.* -o \([^ ]*\) .*/\1/p' <<<"$args")
      mkdir -p "$od"
      cp "${CASE_WORK}/kir-table" "${od%/}/${o}_genotype.tsv"
    fi
    exit 0 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/t1k-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/t1k-hook"

# What setup.sh installs: the HLA database, the GENCODE genes and IPD-KIR.
# shellcheck source=../../scripts/lib/common.sh
HLA_DAT=$(. "${REPO_ROOT}/scripts/lib/common.sh"; data_file hla_dat || true)
# shellcheck source=../../scripts/lib/common.sh
GENES=$(. "${REPO_ROOT}/scripts/lib/common.sh"; data_file gencode_genes || true)
mkdir -p "$(dirname "$HLA_DAT")" "$(dirname "$GENES")"
printf 'ID   HLA00001; SV 4; standard; DNA; HUM; 3503 BP.\nCC   IPD-IMGT/HLA Release Version 3.0.0\n' > "$HLA_DAT"
printf 'chr6\tHAVANA\tgene\t29941260\t29949572\t.\t+\t.\tgene_name "HLA-A";\n' > "$GENES"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
mkdir -p "${G}/kir/IPD-KIR_${KIR_DB_RELEASE}"
printf 'CC   IPD-KIR Release Version %s\n' "$KIR_DB_RELEASE" > "${G}/kir/IPD-KIR_${KIR_DB_RELEASE}/kir.dat"

OUT="${G}/sample1/kir_t1k/sample1_kir_genotype.tsv"
UNRESOLVED='# KIR not typed: T1K could not resolve any KIR allele (every allele has quality 0 or below)'
FEW='# KIR not typed: T1K found too few reads at the KIR genes'

# Every named allele at quality 0 or below: reads were there, ties unresolved.
printf 'KIR2DL1\t2\tKIR2DL1*0010101\t12.5\t0\tKIR2DL1*0020101\t11.9\t0\nKIR3DL1\t1\tKIR3DL1*0010101\t20.1\t-1\t.\t0\t-1\n' \
  > "${CASE_WORK}/kir-table"
KIR=true run_expect 0 kir-quality0 "${SCRIPTS}/08-hla-typing.sh" sample1
[ "$(head -n 1 "$OUT")" = "$UNRESOLVED" ] \
  || fail "a T1K table whose alleles all have quality 0 or below gave: $(head -n 1 "$OUT")"
output_has kir-quality0 'T1K named KIR alleles but resolved none'

# Placeholders only (". 0 -1"): no allele named, so too few reads.
printf 'KIR2DL1\t0\t.\t0\t-1\t.\t0\t-1\nKIR3DL1\t0\t.\t0\t-1\t.\t0\t-1\n' > "${CASE_WORK}/kir-table"
KIR=true run_expect 0 kir-placeholders "${SCRIPTS}/08-hla-typing.sh" sample1
grep -qF "$FEW" "$OUT" || fail "a T1K table of placeholders only did not say too few reads: $(head -n 1 "$OUT")"

# No table at all: too few reads.
rm -f "${CASE_WORK}/kir-table"
KIR=true run_expect 0 kir-no-table "${SCRIPTS}/08-hla-typing.sh" sample1
grep -qF "$FEW" "$OUT" || fail "a KIR run with no T1K table did not say too few reads: $(head -n 1 "$OUT")"

# An allele above quality 0: T1K's table is kept as it is (the control).
printf 'KIR2DL1\t1\tKIR2DL1*0010101\t30.2\t42\t.\t0\t-1\nKIR3DL1\t1\tKIR3DL1*0010101\t20.1\t0\t.\t0\t-1\n' \
  > "${CASE_WORK}/kir-table"
KIR=true run_expect 0 kir-typed "${SCRIPTS}/08-hla-typing.sh" sample1
cmp -s "${CASE_WORK}/kir-table" "$OUT" || fail "a T1K table with an allele above quality 0 was not kept as it is"
echo "Step 08 tells a KIR table of unresolved alleles (quality 0 or below) from one with too few reads."
