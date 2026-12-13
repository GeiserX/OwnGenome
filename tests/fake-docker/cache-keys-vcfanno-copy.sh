#!/usr/bin/env bash
# Step 30 with no annotation tracks copies the VEP output as it is, and seals
# the copy with the run it declared before copying. A second run reuses it;
# a VEP output replaced at the same path, size and time copies again, with
# an index made from it though the old index is newer. A plain
# _vep.vcf beside the compressed one is the input whatever its time: step 13
# removes it when it writes the compressed one, so one on disk came after.
# Replaced beside an older or a same-time compressed copy, it is compressed
# and copied again. The first run after the upgrade over an earlier version's
# files (a plain output, its compressed copy and the annotated output, newer
# in that order, no receipts) adopts both and runs nothing, and an older
# compressed copy of other bytes, newer than the plain output, is adopted as
# the earlier check took it: the skip says it kept the copy from before the
# upgrade, unverified, never that it was made from the plain output. An index from
# before the upgrade that is newer than its VCF but was made from other bytes
# is adopted as legacy, as today's check takes it, and the copy made through
# it is legacy too: no skip calls it verified. A track whose
# index appears right after the key is not used, and the step stops with
# exit 2: the tracks are the ones the token saw.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
VEP="${GENOME_DIR}/sample1/vep/sample1_vep.vcf.gz"
OUT="${GENOME_DIR}/sample1/vep/sample1_annotated.vcf.gz"
mkdir -p "$(dirname "$VEP")"
printf 'vep A\n' > "$VEP"
printf 'index\n' > "${VEP}.tbi"
touch -d '2020-01-01 00:00:00' "$VEP" 2>/dev/null || touch -t 202001010000 "$VEP"
# The compression of a plain _vep.vcf is a copy (bcftools view -Oz -o GZ
# PLAIN), and an index (bcftools index -f -t -o TBI VCF) names the bytes it
# indexes.
use_output_hook
cat > "${CASE_WORK}/vep-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# out: the value of -o.
out() { local prev="" a; for a in "$@"; do [ "$prev" != -o ] || { printf '%s' "$a"; return; }; prev=$a; done; }
case " ${*:2} " in
  *" bcftools view -Oz -o "*"_vep.vcf.gz "*"_vep.vcf ")
    cp "$(host_path "${*: -1}")" "$(host_path "$(out "$@")")"
    exit 0 ;;
  *" bcftools index -f -t -o "*)
    printf 'index of %s\n' "$(cat "$(host_path "${*: -1}")")" > "$(host_path "$(out "$@")")"
    exit 0 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/vep-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/vep-hook"

run_expect 0 copy-first "${SCRIPTS}/30-vcfanno.sh" sample1
output_has copy-first 'Copying VEP output as-is'
[ -s "${OUT}.ogkey" ] || fail "step 30 left no receipt beside ${OUT}"
run_expect 0 copy-same "${SCRIPTS}/30-vcfanno.sh" sample1
output_has copy-same 'Output already exists'

# Another VEP output, same path, size and modification time.
touch -r "$VEP" "${CASE_WORK}/vep-time"
printf 'vep B\n' > "$VEP"
touch -r "${CASE_WORK}/vep-time" "$VEP"
run_expect 0 copy-replaced "${SCRIPTS}/30-vcfanno.sh" sample1
output_has copy-replaced 'Copying VEP output as-is'
cmp -s "$VEP" "$OUT" || fail "step 30 kept the copy of the VEP output that was replaced"
# Its index is older than the old one's, and is made again all the same.
[ "$(cat "${OUT}.tbi")" = 'index of vep B' ] || fail "step 30 copied the index of the VEP output that was replaced: $(cat "${OUT}.tbi")"

# A plain VEP output beside the compressed one, at the same time, then at an
# older time than it: each is the input.
PLAIN="${GENOME_DIR}/sample1/vep/sample1_vep.vcf"
printf 'vep C\n' > "$PLAIN"
touch -r "$VEP" "$PLAIN"
run_expect 0 plain-same-time "${SCRIPTS}/30-vcfanno.sh" sample1
output_lacks plain-same-time 'Output already exists'
output_lacks plain-same-time '^(===|Input VCF|Compressed copy|Output already exists).*sample1'
output_has plain-same-time '^Input VCF: uncompressed VEP output$'
cmp -s "$PLAIN" "$OUT" || fail "step 30 kept the compressed VEP output over a plain one written at the same time"
run_expect 0 plain-again "${SCRIPTS}/30-vcfanno.sh" sample1
output_has plain-again 'Output already exists'
output_lacks plain-again '^(===|Input VCF|Compressed copy|Output already exists).*sample1'
printf 'vep D\n' > "$PLAIN"
touch -t 201001010000 "$PLAIN"
run_expect 0 plain-older "${SCRIPTS}/30-vcfanno.sh" sample1
output_lacks plain-older 'Output already exists'
cmp -s "$PLAIN" "$OUT" || fail "step 30 kept the compressed VEP output over a plain one replaced at an older time"

# The first run after the upgrade over an earlier version's files.
export GENOME_DIR="${CASE_WORK}/genome-upgrade"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
U="${GENOME_DIR}/sample1/vep"
mkdir -p "$U"
printf 'vep old\n' > "${U}/sample1_vep.vcf"
cp "${U}/sample1_vep.vcf" "${U}/sample1_vep.vcf.gz"
printf 'index of vep old\n' > "${U}/sample1_vep.vcf.gz.tbi"
cp "${U}/sample1_vep.vcf" "${U}/sample1_annotated.vcf.gz"
printf 'index\n' > "${U}/sample1_annotated.vcf.gz.tbi"
touch -t 202001010000 "${U}/sample1_vep.vcf"
touch -t 202001010100 "${U}/sample1_vep.vcf.gz" "${U}/sample1_vep.vcf.gz.tbi"
touch -t 202001010200 "${U}/sample1_annotated.vcf.gz" "${U}/sample1_annotated.vcf.gz.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 upgrade "${SCRIPTS}/30-vcfanno.sh" sample1
output_has upgrade 'Compressed copy kept'
output_lacks upgrade 'made from it'
output_has upgrade 'Output already exists'
output_has upgrade 'Kept from before the upgrade, not verified'
if grep -q -e 'bcftools view -Oz' -e 'bcftools index' "$FAKE_DOCKER_LOG"; then
  fail "the first run after the upgrade compressed or indexed the VEP output again"
fi

# The first run after the upgrade over an annotated output made with the
# masked SpliceAI set (no raw one), whose masked file is then deleted: both
# sets are in the key, so the removal shows against the upgrade stamps and
# the old output is not adopted.
export GENOME_DIR="${CASE_WORK}/genome-masked"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
M="${GENOME_DIR}/sample1/vep"
A="${GENOME_DIR}/annotations"
mkdir -p "$M" "$A"
printf 'vep masked\n' > "${M}/sample1_vep.vcf.gz"
printf 'index of vep masked\n' > "${M}/sample1_vep.vcf.gz.tbi"
printf 'annotated with masked\n' > "${M}/sample1_annotated.vcf.gz"
printf 'index\n' > "${M}/sample1_annotated.vcf.gz.tbi"
printf 'masked scores\n' > "${A}/spliceai_scores.masked.snv.hg38.vcf.gz"
printf 'index\n' > "${A}/spliceai_scores.masked.snv.hg38.vcf.gz.tbi"
touch -t 202001010000 "${M}/sample1_vep.vcf.gz" "${M}/sample1_vep.vcf.gz.tbi" "${A}/"*
touch -t 202001010200 "${M}/sample1_annotated.vcf.gz" "${M}/sample1_annotated.vcf.gz.tbi"
# The first og cache call on this folder takes the upgrade stamps.
"${REPO_ROOT}/bin/og" cache token --step 30 --recipe 1 --out "probe=${M}/probe" --in-opt "vep=${M}/sample1_vep.vcf.gz" > /dev/null \
  || fail "og cache token did not take the upgrade stamps"
rm -f "${A}/spliceai_scores.masked.snv.hg38.vcf.gz" "${A}/spliceai_scores.masked.snv.hg38.vcf.gz.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 masked-gone "${SCRIPTS}/30-vcfanno.sh" sample1
output_lacks masked-gone 'Output already exists'
output_has masked-gone 'Copying VEP output as-is'
cmp -s "${M}/sample1_vep.vcf.gz" "${M}/sample1_annotated.vcf.gz" \
  || fail "step 30 kept the output annotated with a SpliceAI set that is gone"
echo "an output annotated with a removed masked SpliceAI set is made again: PASS"

# The first run after the upgrade over a compressed copy of other bytes,
# newer than the plain output: the check from before receipts takes it.
export GENOME_DIR="${CASE_WORK}/genome-other-copy"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
O="${GENOME_DIR}/sample1/vep"
mkdir -p "$O"
printf 'vep plain\n' > "${O}/sample1_vep.vcf"
printf 'unrelated\n' > "${O}/sample1_vep.vcf.gz"
touch -t 202001010000 "${O}/sample1_vep.vcf"
touch -t 202001010100 "${O}/sample1_vep.vcf.gz"
run_expect 0 other-copy "${SCRIPTS}/30-vcfanno.sh" sample1
output_has other-copy 'Compressed copy kept'
output_has other-copy 'Kept from before the upgrade, not verified'
output_lacks other-copy 'made from it'

# The first run after the upgrade over a stale index from before it: newer
# than the VCF, made from other bytes. Today's check takes it, so it is
# adopted, and everything made through it is legacy.
export GENOME_DIR="${CASE_WORK}/genome-stale-index"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
S="${GENOME_DIR}/sample1/vep"
mkdir -p "$S"
printf 'vep new\n' > "${S}/sample1_vep.vcf.gz"
printf 'index of vep old\n' > "${S}/sample1_vep.vcf.gz.tbi"
touch -t 202001010000 "${S}/sample1_vep.vcf.gz"
touch -t 202001010100 "${S}/sample1_vep.vcf.gz.tbi"
run_expect 0 stale-index "${SCRIPTS}/30-vcfanno.sh" sample1
output_has stale-index 'Copying VEP output as-is'
[ "$(cat "${S}/sample1_annotated.vcf.gz.tbi")" = 'index of vep old' ] \
  || fail "the adopted index was not the one copied: $(cat "${S}/sample1_annotated.vcf.gz.tbi")"
run_expect 0 stale-index-next "${SCRIPTS}/30-vcfanno.sh" sample1
output_has stale-index-next 'Output already exists'
output_has stale-index-next 'Kept from before the upgrade, not verified'
output_lacks stale-index-next 'Verified: made from these inputs'

# A track whose index appears right after the key is not used: the tracks are
# the ones the token saw, and the step stops with exit 2 at its next check,
# as the track is not as the token saw it: no receipt names tracks the
# output does not hold.
export GENOME_DIR="${CASE_WORK}/genome-tracks"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
T="${GENOME_DIR}/sample1/vep"
mkdir -p "$T" "${GENOME_DIR}/annotations"
printf 'vep T\n' > "${T}/sample1_vep.vcf.gz"
printf 'index of vep T\n' > "${T}/sample1_vep.vcf.gz.tbi"
printf 'revel\n' > "${GENOME_DIR}/annotations/revel_grch38.tsv.gz"
cat > "${CASE_WORK}/og-tbi" <<'WRAP'
#!/usr/bin/env bash
rc=0
"${REPO_ROOT:?}/bin/og" "$@" || rc=$?
# Right after the annotation run takes its key (og cache token).
if [ "${1:-} ${2:-}" = "cache token" ] && [[ " $* " == *"_annotated.vcf.gz "* ]] && [ -f "${TBI_AFTER_KEY:?}" ]; then
  printf 'index\n' > "${GENOME_DIR:?}/annotations/revel_grch38.tsv.gz.tbi"
  rm -f "$TBI_AFTER_KEY"
fi
exit "$rc"
WRAP
chmod +x "${CASE_WORK}/og-tbi"
: > "${CASE_WORK}/tbi-after-key"
OG="${CASE_WORK}/og-tbi" TBI_AFTER_KEY="${CASE_WORK}/tbi-after-key" \
  run_expect 2 track-after-key "${SCRIPTS}/30-vcfanno.sh" sample1
[ ! -e "${CASE_WORK}/tbi-after-key" ] || fail "the planted REVEL index never appeared"
output_lacks track-after-key 'Found: REVEL'
output_has track-after-key 'changed while (it|the step) ran'
[ ! -e "${T}/sample1_annotated.vcf.gz.ogkey" ] || fail "a receipt was sealed for tracks the token did not see"
echo "a track index that appears after the key is not used, and stops the seal: PASS"
