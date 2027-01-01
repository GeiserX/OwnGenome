#!/usr/bin/env bash
# Step 30 copies an unannotated VEP result when no score tables exist.
# Neither a newer timestamp nor an old index proves the copy is current.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
V="${GENOME_DIR}/sample1/vep"
mkdir -p "$V"
PLAIN="${V}/sample1_vep.vcf"
PACKED="${PLAIN}.gz"
OUT="${V}/sample1_annotated.vcf.gz"
STEP="${SCRIPTS}/30-vcfanno.sh"
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
v="${GENOME_DIR}/sample1/vep/sample1_vep.vcf"
case " $* " in
  *"/sample1_vep.vcf.gz.tmp"*) gzip -c "$v" > "$v.gz.tmp" ;;
  *" index -f -t "*)
    # Rebuilding the same index must reproduce its bytes, including the gzip header.
    index="index of $(cksum < "$v.gz")"
    case " $* " in *" cat "*) gzip -nc <<< "$index" ;; *) gzip -nc <<< "$index" > "$v.gz.tbi" ;; esac ;;
esac
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

vep() {
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t%s\t.\tA\tG\t50\tPASS\t.\n' "$1"
}
vep 10 > "$PLAIN"
run_expect 0 plain "$STEP" sample1
output_has plain 'Copying VEP output as-is'
cmp "$PACKED" "$OUT" || fail "the result is not the compressed VEP file"
cp "$OUT" "${CASE_WORK}/before"
cp "${PACKED}.tbi" "${CASE_WORK}/index"
run_expect 0 same "$STEP" sample1
output_has same 'Output already exists'

for time in same older; do
  vep 11 > "$PLAIN"
  touch -r "$PACKED" "$PLAIN"
  if [ "$time" = older ]; then touch -t 202001010000 "$PLAIN"; fi
  run_expect 1 "conflict-$time" "$STEP" sample1
  output_has "conflict-$time" 'do not hold the same records'
  cmp "${CASE_WORK}/before" "$OUT" || fail "a conflicting copy replaced the result"
done
rm "$PLAIN"
printf 'stale\n' | gzip -c > "${PACKED}.tbi"
touch -t 203001010000 "${PACKED}.tbi"
run_expect 0 repair "$STEP" sample1
output_has repair 'Indexing VEP VCF'
cmp <(gzip -cd "${CASE_WORK}/index") <(gzip -cd "${PACKED}.tbi") || fail "the newer stale index survived"
vep 12 | gzip -c > "$PACKED"
touch -r "${CASE_WORK}/before" "$PACKED"
run_expect 0 replaced "$STEP" sample1
output_has replaced 'Copying VEP output as-is'
cmp "$PACKED" "$OUT" || fail "the result still holds the earlier calls"
