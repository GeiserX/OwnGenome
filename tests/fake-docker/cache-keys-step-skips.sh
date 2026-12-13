#!/usr/bin/env bash
# A step skips its own finished output only while its receipt matches what the
# inputs hold now (scripts/lib/cache.sh):
# - a reference changed under the same path, size and time calls 03a again,
#   and so does a repaired .fai or .dict beside it (the reference unchanged);
# - a skip says whether it kept a verified output or one adopted from
#   before the upgrade, also on the hits after the adoption;
# - a GENOME_DIR moved to another path keeps 03a's VCF;
# - the first run after the upgrade adopts a VCF its old run record vouches
#   for, and calls nothing again;
# - another capture BED runs mosdepth (16b) again;
# - an exon table changed right after 16b chose its outputs from it stops
#   the step with exit 2 and no exon table: the key comes before that read;
# - a gene pass whose input changed (the coverage kept) and that writes no
#   table withdraws the gene and exon tables of the pass before, with their
#   receipts, and the next run measures again;
# - unchanged tables stamped in OG_DOWNLOADS allow 16b to adopt both passes.
#   A changed gene table or an unstamped custom one reruns just the gene
#   pass, whose fresh output can then be reused;
# - a new Stranger catalog at the same path, size and time grades again (09b);
# - with a catalog that names no motifs and RFC1 flagged, 09b counts RFC1's
#   motif, and keeps the count on the next run;
# - 09b grades with the catalog its token saw: one planted or removed right
#   after the token is not used or looked for again, and the seal refuses.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"
use_output_hook
# bcftools index writes the index beside the VCF, mosdepth its four files
# under the prefix it is given before the BAM, Stranger prints the VCF, and a
# VCF written with -O or -o is a finished BGZF file.
cat > "${CASE_WORK}/index-hook" <<'HOOK'
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
bgzf() {
  mkdir -p "$(dirname "$1")"
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
}
case " ${*:2} " in
  *" bcftools index "*)
    printf 'TBI\001' > "$(host_path "${*: -1}").tbi"
    exit 0 ;;
  *" mosdepth "*)
    read -r -a args <<<"${*:2}"
    p=$(host_path "${args[${#args[@]}-2]}")
    # A gene pass that ends without a table (FAKE_MOSDEPTH_NO_TABLE).
    if [ -n "${FAKE_MOSDEPTH_NO_TABLE:-}" ] && [[ "$p" == */callability.part/c ]]; then exit 0; fi
    mkdir -p "$(dirname "$p")"
    printf 'chrom\tlength\tbases\tmean\tmin\tmax\ntotal\t1\t30\t30\t0\t60\n' > "${p}.mosdepth.summary.txt"
    printf 'total\t0\t1.00\n' > "${p}.mosdepth.global.dist.txt"
    printf 'chr1\t0\t500\t30\n' | gzip -c > "${p}.regions.bed.gz"
    printf 'chr1\t0\t500\t.\t500\n' | gzip -c > "${p}.thresholds.bed.gz"
    exit 0 ;;
  *" stranger --repeats-file "*)
    cat "$(host_path "${*: -1}")"
    exit 0 ;;
  *" /pgp-bin/og str motif "*)
    # --out is relative to the container's -w, which only this call's log
    # line (the last one) shows.
    wd=$(tail -n 1 "$FAKE_DOCKER_LOG" | sed -n 's/.* -w \([^ ]*\) .*/\1/p')
    prev=""
    for a in "${@:2}"; do
      [ "$prev" != --out ] || out=$(host_path "${wd}/${a}")
      [ "$prev" != --skip ] || printf '%s\n' "$a" > "${CASE_WORK}/skip-reason"
      prev=$a
    done
    printf 'locus\tverdict\nRFC1\tbenign\n' > "$out"
    exit 0 ;;
esac
"${CASE_WORK}/hook-outputs" "$@"
# Each VCF a tool writes with -O or -o is a finished BGZF file, so the checks
# from before receipts take it for one.
read -r -a args <<<"${*:2}"
for ((i = 0; i + 1 < ${#args[@]}; i++)); do
  case "${args[i]}:${args[i+1]}" in
    -O:*.vcf.gz|-o:*.vcf.gz) bgzf "$(host_path "${args[i+1]}")" ;;
  esac
done
HOOK
chmod +x "${CASE_WORK}/index-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/index-hook"

# same_time FILE COMMAND...: run COMMAND, then give FILE back the time it had.
same_time() {
  local f=$1
  shift
  touch -r "$f" "${CASE_WORK}/time"
  "$@"
  touch -r "${CASE_WORK}/time" "$f"
}
count() { grep -c -e "$1" "$FAKE_DOCKER_LOG" || true; }

# --- 03a: the reference -------------------------------------------------------------------
REF="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
: > "$FAKE_DOCKER_LOG"
run_expect 0 gatk "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
[ "$(count ' HaplotypeCaller ')" -gt 0 ] || fail "03a did not call"
: > "$FAKE_DOCKER_LOG"
run_expect 0 gatk-again "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
output_has gatk-again 'Output already exists'
# shellcheck disable=SC2016  # The inner sh expands "$1" to the fixture path.
same_time "$REF" sh -c 'printf X | dd of="$1" bs=1 seek=1000 conv=notrunc 2>/dev/null' _ "$REF"
: > "$FAKE_DOCKER_LOG"
run_expect 0 gatk-new-reference "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
output_lacks gatk-new-reference 'Output already exists'
[ "$(count ' HaplotypeCaller ')" -gt 0 ] || fail "03a reused a VCF called on a reference changed under the same size and time"

# An index or dictionary repaired beside the reference, the FASTA unchanged.
for side in "${REF}.fai" "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"; do
  run_expect 0 gatk-before-repair "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
  output_has gatk-before-repair 'Output already exists'
  output_has gatk-before-repair 'Verified: made from these inputs and settings, by content'
  printf 'chr2\t1\n' >> "$side"
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 gatk-repaired "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
  output_lacks gatk-repaired 'Output already exists'
  [ "$(count ' HaplotypeCaller ')" -gt 0 ] || fail "03a reused a VCF called before ${side##*/} was repaired"
done

# --- 03a: a moved GENOME_DIR ---------------------------------------------------------------
mv "$GENOME_DIR" "${CASE_WORK}/moved"
export GENOME_DIR="${CASE_WORK}/moved"
: > "$FAKE_DOCKER_LOG"
run_expect 0 gatk-moved "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
output_has gatk-moved 'Output already exists'
[ "$(count ' HaplotypeCaller ')" -eq 0 ] || fail "03a called again after GENOME_DIR moved"

# --- 03a: the first run after the upgrade ---------------------------------------------------
# A GENOME_DIR no upgraded step has seen yet: its first og cache call takes
# the upgrade stamps, so the files changed above (the reference, its .fai and
# .dict) would rightly block an adoption here.
MOVED=$GENOME_DIR
export GENOME_DIR="${CASE_WORK}/genome-upgrade"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"
mkdir -p "${GENOME_DIR}/sample1/vcf_gatk"
# A VCF from before receipts, with the run record 03a wrote then.
eval "$(awk '/^(_digest|input_stamp)\(\)/,/^}/' "${SCRIPTS}/lib/common.sh")"
G="${GENOME_DIR}/sample1/vcf_gatk"
BAM="${GENOME_DIR}/sample1/aligned/sample1_sorted.bam"
rm -f "${G}/sample1.vcf.gz.ogkey" "${G}/sample1.vcf.gz.tbi.ogkey"
# A finished VCF, ending with the BGZF end-of-file block, as 03a wrote then.
{ printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
  printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "${G}/sample1.vcf.gz"
printf 'TBI\001' > "${G}/sample1.vcf.gz.tbi"
printf 'INTERVALS= scatter=true bam=%s reference=%s image=%s\n%s\n' \
  "$BAM" "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta" "$GATK_IMAGE" "$(input_stamp "$BAM")" > "${G}/sample1.run"
: > "$FAKE_DOCKER_LOG"
run_expect 0 gatk-upgrade "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
output_has gatk-upgrade 'Output already exists'
output_has gatk-upgrade 'Kept from before the upgrade, not verified'
output_lacks gatk-upgrade 'Verified: made from these inputs'
# The skip claims nothing about the BAM and settings beyond the legacy line.
output_lacks gatk-upgrade 'from this BAM'
output_lacks gatk-upgrade 'with these settings'
[ "$(count ' HaplotypeCaller ')" -eq 0 ] || fail "the first run after the upgrade called again a VCF its run record vouched for"
[ -s "${G}/sample1.vcf.gz.ogkey" ] || fail "03a did not write the receipt of the VCF it adopted"
: > "$FAKE_DOCKER_LOG"
run_expect 0 gatk-upgrade-again "${SCRIPTS}/03a-gatk-haplotypecaller.sh" sample1
output_has gatk-upgrade-again 'Output already exists'
output_has gatk-upgrade-again 'Kept from before the upgrade, not verified'
output_lacks gatk-upgrade-again 'Verified: made from these inputs'

export GENOME_DIR=$MOVED

# --- 16b: the capture BED -------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
# Neither the missing input nor the index hint should reveal the alignment path.
ALIGN_DIR=private-alignment run_expect 1 no-bam "${SCRIPTS}/16b-mosdepth.sh" sample1
output_lacks no-bam 'sample1|private-alignment'
output_has no-bam '^ERROR: BAM not found[.]$'
mkdir -p "${GENOME_DIR}/sample1/private-alignment"
touch "${GENOME_DIR}/sample1/private-alignment/sample1_sorted.bam"
ALIGN_DIR=private-alignment run_expect 1 no-index "${SCRIPTS}/16b-mosdepth.sh" sample1
output_lacks no-index 'sample1|private-alignment'
output_has no-index '^ERROR: BAM index not found[.]$'
run_expect 0 mosdepth "${SCRIPTS}/16b-mosdepth.sh" sample1
output_lacks mosdepth '^(===|BAM:|Summary:|Distribution:|Region coverage:|Thresholds:|Gene callability|Exon callability).*sample1'
[ "$(count ' mosdepth --by 500 ')" -eq 1 ] || fail "16b did not run mosdepth in 500 bp windows"
BED="${GENOME_DIR}/capture.bed"
printf 'chr1\t100\t200\n' > "$BED"
: > "$FAKE_DOCKER_LOG"
CAPTURE_BED=$BED run_expect 0 mosdepth-capture "${SCRIPTS}/16b-mosdepth.sh" sample1
output_lacks mosdepth-capture 'mosdepth output already exists'
[ "$(count ' mosdepth --by /genome/capture\.bed ')" -eq 1 ] || fail "16b kept the whole-genome coverage when a capture BED was given"
: > "$FAKE_DOCKER_LOG"
CAPTURE_BED=$BED run_expect 0 mosdepth-capture-again "${SCRIPTS}/16b-mosdepth.sh" sample1
output_has mosdepth-capture-again 'mosdepth output already exists'
# shellcheck disable=SC2016  # The inner sh expands "$1" to the fixture path.
same_time "$BED" sh -c 'printf "chr1\t300\t400\n" > "$1"' _ "$BED"
: > "$FAKE_DOCKER_LOG"
CAPTURE_BED=$BED run_expect 0 mosdepth-new-capture "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth --by /genome/capture\.bed ')" -eq 1 ] || fail "16b reused coverage of another capture BED"

# An exon table that names none of the genes, then one that names a gene, swapped in
# right after the read that chooses the outputs (an awk that reads it).
GENES="${CASE_WORK}/genes.tsv" EXONS="${CASE_WORK}/exons.tsv"
printf 'gene\thgnc_id\tchrom\tstart\tend\treasons\towner\nGENEA\tHGNC:1\tchr1\t100\t900\tsegdup\t.\n' > "$GENES"
printf 'exon\tgene\ttranscript\tchrom\tstart\tend\nGENEB:exon1\tGENEB\tT1\tchr1\t200\t300\n' > "$EXONS"
printf 'exon\tgene\ttranscript\tchrom\tstart\tend\nGENEA:exon1\tGENEA\tT1\tchr1\t200\t300\n' > "${CASE_WORK}/exons.new"
mkdir -p "${CASE_WORK}/awk-swap"
cat > "${CASE_WORK}/awk-swap/awk" <<'SHIM'
#!/usr/bin/env bash
rc=0
"${REAL_AWK:?}" "$@" || rc=$?
case " $* " in
  *" ${EXONS_SWAP_TABLE:?} "*)
    if [ -f "${EXONS_SWAP_TO:?}" ]; then cp "$EXONS_SWAP_TO" "$EXONS_SWAP_TABLE"; rm -f "$EXONS_SWAP_TO"; fi ;;
esac
exit "$rc"
SHIM
chmod +x "${CASE_WORK}/awk-swap/awk"
rm -f "${GENOME_DIR}/sample1/mosdepth/sample1_callability"*
REAL_AWK=$(command -v awk) PATH="${CASE_WORK}/awk-swap:${PATH}" EXONS_SWAP_TABLE=$EXONS EXONS_SWAP_TO="${CASE_WORK}/exons.new" \
  CALLABILITY_GENES=$GENES CALLABILITY_EXONS=$EXONS CAPTURE_BED=$BED \
  run_expect 2 mosdepth-exons-swap "${SCRIPTS}/16b-mosdepth.sh" sample1
[ ! -e "${CASE_WORK}/exons.new" ] || fail "16b never read the exon table, so the planted swap never ran"
output_has mosdepth-exons-swap 'changed while (it|the step) ran'
[ ! -e "${GENOME_DIR}/sample1/mosdepth/sample1_callability_exons.bed.gz" ] || fail "16b wrote an exon table it chose not to write from the table it read"
echo "an exon table changed after 16b chose its outputs stops the step: PASS"

# A gene pass that writes no table, its input changed and the coverage kept:
# the tables of the pass before go, with their receipts, and the next run
# measures again.
GENES2="${CASE_WORK}/genes2.tsv" EXONS2="${CASE_WORK}/exons2.tsv"
printf 'gene\thgnc_id\tchrom\tstart\tend\treasons\towner\nGENEA\tHGNC:1\tchr1\t100\t900\tsegdup\t.\n' > "$GENES2"
printf 'exon\tgene\ttranscript\tchrom\tstart\tend\nGENEA:exon1\tGENEA\tT1\tchr1\t200\t300\n' > "$EXONS2"
CALL="${GENOME_DIR}/sample1/mosdepth/sample1_callability.bed.gz"
CALL_EX="${GENOME_DIR}/sample1/mosdepth/sample1_callability_exons.bed.gz"
CALLABILITY_GENES=$GENES2 CALLABILITY_EXONS=$EXONS2 CAPTURE_BED=$BED \
  run_expect 0 callability-tables "${SCRIPTS}/16b-mosdepth.sh" sample1
for t in "$CALL" "$CALL_EX"; do
  [ -s "$t" ] && [ -s "${t}.ogkey" ] || fail "16b did not write and seal ${t##*/}"
done
printf 'gene\thgnc_id\tchrom\tstart\tend\treasons\towner\nGENEA\tHGNC:1\tchr1\t100\t950\tsegdup\t.\n' > "$GENES2"
: > "$FAKE_DOCKER_LOG"
FAKE_MOSDEPTH_NO_TABLE=1 CALLABILITY_GENES=$GENES2 CALLABILITY_EXONS=$EXONS2 CAPTURE_BED=$BED \
  run_expect 0 callability-no-table "${SCRIPTS}/16b-mosdepth.sh" sample1
output_has callability-no-table 'mosdepth output already exists'
output_has callability-no-table 'wrote no gene table'
[ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] || fail "16b did not run the gene pass after its gene table changed"
for t in "$CALL" "$CALL_EX"; do
  [ ! -e "$t" ] || fail "16b kept ${t##*/} of the pass before when this pass wrote none"
  [ ! -e "${t}.ogkey" ] || fail "16b kept the receipt of ${t##*/} when this pass wrote none"
done
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GENES2 CALLABILITY_EXONS=$EXONS2 CAPTURE_BED=$BED \
  run_expect 0 callability-after-no-table "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] || fail "16b skipped the gene pass after a pass that wrote no table"
for t in "$CALL" "$CALL_EX"; do
  [ -s "$t" ] && [ -s "${t}.ogkey" ] || fail "16b did not write and seal ${t##*/} again"
done
echo "a gene pass that writes no table withdraws the tables before it: PASS"

# --- 16b: folders from before the upgrade, tables outside GENOME_DIR ---------------------------
# cold_folder DIR: a GENOME_DIR as an earlier version left it: the coverage
# and a gene table of 16b, no receipts.
cold_folder() {
  seed_reference "$1"
  seed_sample "$1" sample1
  local m="$1/sample1/mosdepth"
  mkdir -p "$m"
  printf 'chrom\tlength\tbases\tmean\tmin\tmax\ntotal\t1\t30\t30\t0\t60\n' > "${m}/sample1.mosdepth.summary.txt"
  printf 'total\t0\t1.00\n' > "${m}/sample1.mosdepth.global.dist.txt"
  printf 'chr1\t0\t500\t30\n' | gzip -c > "${m}/sample1.regions.bed.gz"
  printf 'chr1\t0\t500\t.\t500\n' | gzip -c > "${m}/sample1.thresholds.bed.gz"
  printf 'chr1\t100\t900\tGENEA\t800\n' | gzip -c > "${m}/sample1_callability.bed.gz"
}
SAVED=$GENOME_DIR
# Both tables are outside GENOME_DIR but covered by the upgrade stamps.
export OG_DOWNLOADS="${CASE_WORK}/cold-downloads"
mkdir -p "$OG_DOWNLOADS"
GC="${OG_DOWNLOADS}/cold-genes.tsv" EC="${OG_DOWNLOADS}/cold-exons.tsv"
printf 'gene\thgnc_id\tchrom\tstart\tend\treasons\towner\nGENEA\tHGNC:1\tchr1\t100\t900\tsegdup\t.\n' > "$GC"
# Exons of another gene only: the pass writes no exon table.
printf 'exon\tgene\ttranscript\tchrom\tstart\tend\nGENEB:exon1\tGENEB\tT1\tchr1\t200\t300\n' > "$EC"
export GENOME_DIR="${CASE_WORK}/genome-cold"
cold_folder "$GENOME_DIR"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$EC run_expect 0 cold-adopt "${SCRIPTS}/16b-mosdepth.sh" sample1
output_has cold-adopt 'mosdepth output already exists'
[ "$(grep -c 'Kept from before the upgrade, not verified' "${CASE_WORK}/cold-adopt.out")" -eq 2 ] \
  || fail "16b did not adopt both its coverage and its gene table from before the upgrade"
[ "$(count ' mosdepth ')" -eq 0 ] || fail "16b called mosdepth over a folder from before the upgrade whose inputs are unchanged"
[ -s "${GENOME_DIR}/sample1/mosdepth/sample1_callability.bed.gz.ogkey" ] || fail "16b wrote no receipt for the gene table it adopted"

# A stop after sealing fresh coverage can leave both the adopted gene
# table and its matching legacy receipt. Recreate that state on restart.
prefix="${GENOME_DIR}/sample1/mosdepth/sample1"
adopted="${prefix}_callability.bed.gz"
mkdir "${CASE_WORK}/adopted"
cp -p "$adopted" "$adopted.ogkey" "${CASE_WORK}/adopted/"
rm "${prefix}.mosdepth.summary.txt"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$EC run_expect 0 cold-rebuild "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth --by 500 ')" -eq 1 ] || fail "16b did not rebuild coverage after adoption"
[ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] || fail "16b did not rebuild the adopted gene table"

cp -p "${CASE_WORK}/adopted/"* "${GENOME_DIR}/sample1/mosdepth/"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$EC run_expect 0 cold-restart "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth --by 500 ')" -eq 0 ] || fail "16b measured verified coverage again on restart"
[ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] || fail "16b kept an adopted gene table on restart after sealing coverage"
output_lacks cold-restart 'Kept from before the upgrade'
gzip -dc "$adopted" | grep -q '^chr1[[:space:]]0[[:space:]]500' || fail "16b left the adopted gene table in place"

: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$EC run_expect 0 cold-reuse "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth ')" -eq 0 ] || fail "16b reran a verified pass after restart"
[ "$(grep -c 'Verified: made from these inputs' "${CASE_WORK}/cold-reuse.out")" -eq 2 ] || fail "16b did not verify both passes"
printf 'realigned\n' > "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$EC run_expect 0 cold-realigned "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth --by 500 ')" -eq 1 ] || fail "16b kept old coverage after realignment"
[ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] || fail "16b kept old gene tables after realignment"
output_lacks cold-realigned 'Kept from before the upgrade'

# A partial legacy run has old tables for both genes and exons. If coverage
# has to run again, neither table is evidence about the current alignment.
export GENOME_DIR="${CASE_WORK}/genome-cold-incomplete"
cold_folder "$GENOME_DIR"
old="${GENOME_DIR}/sample1/mosdepth/sample1"
rm "${old}.mosdepth.summary.txt"
ec_current="${OG_DOWNLOADS}/cold-exons-current.tsv"
printf 'exon\tgene\ttranscript\tchrom\tstart\tend\nGENEA:exon1\tGENEA\tT1\tchr1\t200\t300\n' > "$ec_current"
printf 'chr1\t200\t300\tGENEA:exon1\t100\n' | gzip -c > "${old}_callability_exons.bed.gz"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$ec_current run_expect 0 cold-incomplete "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth --by 500 ')" -eq 1 ] || fail "16b did not rebuild missing coverage"
[ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] || fail "16b adopted stale callability after rebuilding coverage"
for table in "${old}_callability.bed.gz" "${old}_callability_exons.bed.gz"; do
  [ -s "${table}.ogkey" ] || fail "16b did not seal a rebuilt table"
  gzip -dc "$table" | grep -q '^chr1[[:space:]]0[[:space:]]500' || fail "16b retained an earlier table"
done
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$ec_current run_expect 0 cold-repeat "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth ')" -eq 0 ] || fail "16b failed to reuse freshly measured tables"
# Simulate interruption after coverage publication but before the new gene pass.
rm "${old}_callability.bed.gz.ogkey" "${old}_callability_exons.bed.gz.ogkey"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC CALLABILITY_EXONS=$ec_current run_expect 0 cold-resume "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$(count ' mosdepth ')" -eq 1 ] || fail "16b adopted unproven tables on resume"
# A gene table that changed after og first saw it (a token that declares it,
# before the step's own run) is not the one the old table was made from.
export GENOME_DIR="${CASE_WORK}/genome-cold-changed"
cold_folder "$GENOME_DIR"
GC2="${OG_DOWNLOADS}/cold-genes-2.tsv"
cp "$GC" "$GC2"
"${REPO_ROOT}/bin/og" cache token --step 16b --recipe 1 --res "genes=${GC2}" > /dev/null || fail "og cache token did not see the gene table"
# shellcheck disable=SC2016  # The inner sh expands "$1" to the fixture path.
same_time "$GC2" sh -c 'printf "gene\thgnc_id\tchrom\tstart\tend\treasons\towner\nGENEA\tHGNC:1\tchr1\t100\t950\tsegdup\t.\n" > "$1"' _ "$GC2"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$GC2 CALLABILITY_EXONS=$EC run_expect 0 cold-changed "${SCRIPTS}/16b-mosdepth.sh" sample1
output_has cold-changed 'mosdepth output already exists'
[ "$(count ' mosdepth ')" -eq 1 ] || fail "16b must rerun only the gene pass after a gene table change"
output_has cold-changed '^og cache: not adopted: a resource changed since the first upgraded run saw it[.] Run the step again[.]$'
[ -s "${GENOME_DIR}/sample1/mosdepth/sample1_callability.bed.gz.ogkey" ] || fail "16b did not seal the rebuilt gene table"
[ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] || fail "16b adopted a gene table made from a table that changed since og first saw it"
# Same bytes as in cold-adopt, but the gene table alone is outside both
# stamped roots. Old coverage is still good. Only a fresh gene pass can
# establish a receipt for these inputs.
export GENOME_DIR="${CASE_WORK}/genome-cold-custom"
cold_folder "$GENOME_DIR"
CUSTOM="${CASE_WORK}/cold-genes.tsv"
cp "$GC" "$CUSTOM"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$CUSTOM CALLABILITY_EXONS=$EC run_expect 0 cold-custom "${SCRIPTS}/16b-mosdepth.sh" sample1
output_has cold-custom 'mosdepth output already exists'
output_has cold-custom '^og cache: not adopted: a custom resource outside the genome and downloads folders has no upgrade record[.] Run the step again[.]$'
output_lacks cold-custom 'cold-genes[.]tsv|cold-exons[.]tsv'
[ "$(count ' mosdepth ')" -eq 1 ] && [ "$(count ' mosdepth --by /genome/sample1/mosdepth/.*regions\.bed ')" -eq 1 ] \
  || fail "16b must rerun only the gene pass for an unstamped custom table"
[ -s "${GENOME_DIR}/sample1/mosdepth/sample1_callability.bed.gz.ogkey" ] || fail "16b did not seal the fresh custom gene pass"
: > "$FAKE_DOCKER_LOG"
CALLABILITY_GENES=$CUSTOM CALLABILITY_EXONS=$EC run_expect 0 cold-custom-again "${SCRIPTS}/16b-mosdepth.sh" sample1
output_has cold-custom-again 'Verified: made from these inputs and settings, by content'
[ "$(count ' mosdepth ')" -eq 0 ] || fail "16b reran the freshly sealed custom gene pass"
unset OG_DOWNLOADS
export GENOME_DIR=$SAVED
echo "16b over folders from before the upgrade: PASS"

# --- 09b: the Stranger catalog --------------------------------------------------------------
EH_DIR="${GENOME_DIR}/sample1/expansion_hunter"
mkdir -p "$EH_DIR"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' > "${EH_DIR}/sample1_eh.vcf"
CAT="${GENOME_DIR}/reference/custom_catalog.json"
printf '[{"LocusId": "A"}]\n' > "$CAT"
: > "$FAKE_DOCKER_LOG"
STRANGER_REPEATS=$CAT run_expect 0 stranger "${SCRIPTS}/09b-stranger.sh" sample1
[ "$(count ' stranger --repeats-file /genome/reference/custom_catalog\.json ')" -eq 1 ] || fail "9b did not grade with the custom catalog"
: > "$FAKE_DOCKER_LOG"
STRANGER_REPEATS=$CAT run_expect 0 stranger-again "${SCRIPTS}/09b-stranger.sh" sample1
output_has stranger-again 'Stranger output already exists'
# shellcheck disable=SC2016  # The inner sh expands "$1" to the fixture path.
same_time "$CAT" sh -c 'printf "[{\"LocusId\": \"B\"}]\n" > "$1"' _ "$CAT"
: > "$FAKE_DOCKER_LOG"
STRANGER_REPEATS=$CAT run_expect 0 stranger-new-catalog "${SCRIPTS}/09b-stranger.sh" sample1
output_lacks stranger-new-catalog 'Stranger output already exists'
[ "$(count ' stranger --repeats-file ')" -eq 1 ] || fail "9b reused a grading made with a catalog replaced under the same size and time"

# A catalog that names no motifs (no PathogenicMotifs) and RFC1 flagged: the
# motif count is keyed on the catalog Stranger graded with.
printf '[{"LocusId": "RFC1", "NormalMax": 11}]\n' > "$CAT"
printf 'chr4\t39348425\tRFC1\tA\t<STR400>\t.\tPASS\tEND=39348479;VARID=RFC1;REPID=RFC1;STR_STATUS=full_mutation\tGT\t1/1\n' >> "${EH_DIR}/sample1_eh.vcf"
: > "$FAKE_DOCKER_LOG"
STRANGER_REPEATS=$CAT run_expect 0 stranger-rfc1 "${SCRIPTS}/09b-stranger.sh" sample1
output_has stranger-rfc1 'RFC1 motif: '
[ "$(count ' /pgp-bin/og str motif ')" -eq 1 ] || fail "9b did not count RFC1's motif"
[ -s "${EH_DIR}/sample1_rfc1_motif.tsv" ] || fail "9b wrote no RFC1 motif table"
: > "$FAKE_DOCKER_LOG"
STRANGER_REPEATS=$CAT run_expect 0 stranger-rfc1-again "${SCRIPTS}/09b-stranger.sh" sample1
output_has stranger-rfc1-again 'RFC1 motif count already exists'
[ "$(count ' /pgp-bin/og str motif ')" -eq 0 ] || fail "9b counted RFC1's motif again with the same inputs"
# og includes --skip verbatim in its stdout and the note column.
: > "$FAKE_DOCKER_LOG"
ALIGN_DIR=private-alignment STRANGER_REPEATS=$CAT run_expect 0 motif-no-index "${SCRIPTS}/09b-stranger.sh" sample1
grep -Fxq 'BAM or index unavailable' "${CASE_WORK}/skip-reason" || fail "missing a path-free motif skip reason"
output_has motif-no-index '^RFC1 motif count skipped: BAM or index unavailable[.]$'
output_lacks motif-no-index '^(===|Stranger|RFC1|Annotated VCF|Delete).*(sample1|private-alignment)'
echo "a catalog without motifs and RFC1 flagged: PASS"

# 09b grades with the catalog its token saw, never the disk after it: og
# itself plants or removes step 09's catalog right after it hands 9b its
# token (the token hook), before any line of the step reads the disk again.
# Planted then, it is not used (the bundled catalog grades) and the seal
# refuses; there at the token and gone then, the step stops as soon as it
# reads it (exit 2) and never grades without it. Neither writes a receipt. A
# 9b that tests the disk again after its token grades with the planted
# catalog, or without the removed one.
EH_CAT="${EH_DIR}/sample1_eh_catalog.json"
OUT="${EH_DIR}/sample1_eh_stranger.vcf"
use_token_hook
# late NAME ACTION: step 9b with ACTION right after its Stranger run's token.
late() {
  rm -f "$OUT" "${OUT}.ogkey"
  : > "$FAKE_DOCKER_LOG"
  echo 1 > "${CASE_WORK}/token-hook-at"
  OG="${CASE_WORK}/og-token-hook" TOKEN_HOOK_STEP=09b TOKEN_HOOK_MATCH='--in eh_vcf=' \
    TOKEN_HOOK_AT="${CASE_WORK}/token-hook-at" TOKEN_HOOK_DO="$2" TOKEN_HOOK_UNDO="${3:-}" LATE_CAT=$EH_CAT \
    run_expect 2 "$1" "${SCRIPTS}/09b-stranger.sh" sample1
  [ ! -e "${CASE_WORK}/token-hook-at" ] || fail "$1: the token hook never ran"
  output_has "$1" 'changed while (it|the step) ran'
  [ ! -e "${OUT}.ogkey" ] || fail "$1: 9b sealed a grading whose catalog changed after its token"
}
rm -f "$EH_CAT"
# shellcheck disable=SC2016  # The token hook expands these paths.
late stranger-catalog-new-after-token 'printf "[{\"LocusId\": \"RFC1\", \"NormalMax\": 11}]\n" > "$LATE_CAT"' 'rm -f "$LATE_CAT"'
[ -s "$EH_CAT" ] || fail "the token hook did not plant step 09's catalog"
output_has stranger-catalog-new-after-token 'Repeat catalog: bundled GRCh38'
[ "$(count ' stranger ')" -eq 1 ] || fail "9b did not grade once with the catalog its token saw (none)"
[ "$(count ' stranger --repeats-file /genome/sample1/expansion_hunter/sample1_eh_catalog\.json ')" -eq 0 ] \
  || fail "9b graded with a catalog its token did not see"
# shellcheck disable=SC2016  # The token hook expands these paths.
late stranger-catalog-gone-after-token 'rm -f "$LATE_CAT"'
[ ! -e "$EH_CAT" ] || fail "the token hook did not remove step 09's catalog"
[ "$(count ' stranger ')" -eq 0 ] || fail "9b graded without the catalog its token saw"
echo "9b uses the catalog its token saw: PASS"
