#!/usr/bin/env bash
# Steps 02, 02a and 02b: the minimap2 index uses the sr preset and is named
# after the reference; reads go through fixmate and markdup; THREADS reaches
# the aligner, fixmate and samtools; markdup writes the .bai with the BAM, so
# steps 02 and 02a run no separate samtools index, and the .bai ends up no
# older than the BAM; a markdup that writes no index fails the step; the BAM,
# the minimap2 index and the BWA-MEM2 index reach their final names only when
# complete. An aligner that dies (exit 137), a BAM that fails quickcheck and
# an index build that dies each leave no file under the final name, and step
# 02a says how much memory the BWA-MEM2 index needs when the build is killed.
# Step 02b sorts on THREADS threads into a temporary BAM with its spill files
# in a directory of their own, and a killed sort or a BAM that fails
# quickcheck leaves no <sample>_sorted.bam behind.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/sample1/fastq"
# One FASTQ record per file: steps 02 and 02a count the records that go in
# and compare them with the fake `samtools view -c` below (2, R1 plus R2).
for r in R1 R2; do printf '@r1\nACGT\n+\nIIII\n' | gzip -c > "${GENOME_DIR}/sample1/fastq/sample1_${r}.fastq.gz"; done
printf 'placeholder\n' | gzip -c > "${GENOME_DIR}/sample1/fastq/sample1.fastq.gz"   # long reads, step 02b

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
args=" $* "
last=${!#}
word_after() {
  local -a w
  read -r -a w <<<"$args"
  local i
  for ((i = 0; i < ${#w[@]} - 1; i++)); do
    if [ "${w[i]}" = "$1" ]; then printf '%s' "${w[i + 1]}"; return 0; fi
  done
  return 1
}
case "$args" in
  *" minimap2 "*" -d "*)
    [ "${FAKE_INDEX:-ok}" = ok ] || exit 137
    : > "$(host_path "$(word_after -d)")" ;;
  *" bwa-mem2 index "*)
    [ "${FAKE_INDEX:-ok}" = ok ] || exit 137
    p=$(host_path "$(word_after -p)")
    for e in 0123 amb ann pac bwt.2bit.64; do : > "${p}.${e}"; done ;;
  *" minimap2 "*|*" bwa-mem2 mem "*)
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    [ "${FAKE_ALIGN:-ok}" = ok ] || exit 137 ;;
  *markdup*)
    cat > /dev/null
    out=$(host_path "$last")
    # --write-index: markdup finishes the index just before the BAM's last
    # block, so the real .bai can be a little older than the BAM.
    # FAKE_NOINDEX=1: markdup exits 0 but writes no index.
    if [[ "$args" == *--write-index* ]] && [ -z "${FAKE_NOINDEX:-}" ]; then
      printf 'BAI\001\n' > "${out}.bai"
      touch -d "@$(( $(date +%s) - 60 ))" "${out}.bai"
    fi
    printf 'BAM\001 run %s\n' "${FAKE_TAG:-1}" > "$out" ;;
  *" samtools sort "*)
    # Step 02b: a sort killed half way leaves a partial file at its -o name.
    cat > /dev/null
    printf 'BAM\001 run %s\n' "${FAKE_TAG:-1}" > "$(host_path "$(word_after -o)")"
    [ "${FAKE_SORT:-ok}" = ok ] || exit 137 ;;
  *" samtools index "*)
    : > "$(host_path "$last").bai" ;;
  *" samtools quickcheck "*)
    [ "${FAKE_QC:-ok}" = ok ] || exit 1 ;;
  *" samtools flagstat "*)
    printf '2 + 0 in total (QC-passed reads + QC-failed reads)\n2 + 0 primary\n2 + 0 paired in sequencing\n' ;;
  *" samtools view -c -F 0x901 "*)
    echo 0 ;;
  *" samtools view -c "*)
    echo 2 ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

A="${GENOME_DIR}/sample1/aligned"
REFD="${GENOME_DIR}/reference"
BAM="${A}/sample1_sorted.bam"
MMI="${REFD}/GRCh38_no_alt_analysis_set.sr.mmi"
leftovers() { find "$A" "$REFD" -mindepth 1 \( -name '*tmp*' -o -name '*.part*' \) 2>/dev/null; }

# --- step 02: index, align, mark duplicates ------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 align env THREADS=2 "${SCRIPTS}/02-alignment.sh" sample1
docker_log_has 'minimap2 -x sr -t 2 -d /genome/reference/GRCh38_no_alt_analysis_set\.sr\.mmi\.tmp\.[0-9]+ ' \
  "step 02 did not build the index with -x sr under a temporary name next to the reference"
docker_log_has 'minimap2 -t 2 -a -x sr .*/genome/reference/GRCh38_no_alt_analysis_set\.sr\.mmi ' \
  "step 02 did not map with -t 2 against the .sr.mmi index"
docker_log_has 'minimap2 -t 2 -a -x sr -Y ' \
  "step 02 does not pass -Y: supplementary records would be hard-clipped"
docker_log_has 'samtools.*--cpus 2 .*fixmate.*-m.*sort.*markdup.* _ 2 /genome/sample1/aligned/sample1\.sort_tmp /genome/sample1/aligned/sample1_sorted\.tmp\.bam' \
  "step 02 did not run fixmate -m, sort and markdup on 2 threads into a temporary BAM"
# The pipe is one `bash -c` argument, logged shell-quoted (`|` as `\|`), so
# `[^|]*` stays inside one command of the pipe.
docker_log_has 'fixmate[^|]*-@[^|]*threads[^|]*-u[^|]*-m' \
  "step 02 did not give fixmate -@ THREADS"
docker_log_has 'markdup[^|]*-@[^|]*threads[^|]*--write-index[^|]*out[^|]*#idx[^|]*out[^|]*[.]bai' \
  "step 02 did not have markdup write the .bai (--write-index, ##idx##<BAM>.bai)"
docker_log_has 'markdup[^|]* -S ' \
  "step 02 runs markdup without -S: supplementary records of a duplicate keep no duplicate flag"
grep -q 'samtools markdup [^|]* -S ' "${REPO_ROOT}/modules/local/align_minimap2/main.nf" ||
  fail "ALIGN_MINIMAP2 runs markdup without -S: supplementary records of a duplicate keep no duplicate flag"
if awk '/ samtools index / { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "step 02 still reads the BAM again with a separate samtools index"
fi
[ -s "$MMI" ] || [ -f "$MMI" ] || fail "no ${MMI} after a successful build"
[ -f "$BAM" ] && [ -f "${BAM}.bai" ] || fail "no BAM and index after a successful run"
[ ! "${BAM}.bai" -ot "$BAM" ] || fail "step 02 left a .bai older than its BAM"
[ -z "$(leftovers)" ] || fail "temporary files left after a successful run: $(leftovers)"

# --- markdup exits 0 but writes no index: no BAM, no empty .bai --------------
rm -f "$BAM" "${BAM}.bai"
run_rc align-no-index env FAKE_NOINDEX=1 "${SCRIPTS}/02-alignment.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02 exited 0 when markdup wrote no index"
[ ! -e "$BAM" ] || fail "markdup wrote no index and ${BAM} exists"
[ ! -e "${BAM}.bai" ] || fail "markdup wrote no index and ${BAM}.bai exists"
[ -z "$(leftovers)" ] || fail "temporary files left after markdup wrote no index: $(leftovers)"

# --- the aligner dies: no BAM -------------------------------------------------
rm -f "$BAM" "${BAM}.bai"
run_rc align-dies env FAKE_ALIGN=fail "${SCRIPTS}/02-alignment.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02 exited 0 after the aligner died"
[ ! -e "$BAM" ] || fail "the aligner died and ${BAM} exists"
[ ! -e "${BAM}.bai" ] || fail "the aligner died and ${BAM}.bai exists"
[ -z "$(leftovers)" ] || fail "temporary files left after the aligner died: $(leftovers)"

# --- quickcheck fails: the earlier BAM stays as it was --------------------------
run_expect 0 align-again env FAKE_TAG=first "${SCRIPTS}/02-alignment.sh" sample1
before=$(cat "$BAM")
run_rc align-bad-bam env FAKE_TAG=second FAKE_QC=fail "${SCRIPTS}/02-alignment.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02 exited 0 on a BAM that fails quickcheck"
[ "$(cat "$BAM")" = "$before" ] || fail "a BAM that failed quickcheck replaced the earlier one"
[ -z "$(leftovers)" ] || fail "temporary files left after quickcheck failed: $(leftovers)"

# --- the index build dies: no .sr.mmi -----------------------------------------
rm -f "$MMI"
run_rc index-dies env FAKE_INDEX=fail "${SCRIPTS}/02-alignment.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02 exited 0 after the index build died"
[ ! -e "$MMI" ] || fail "the index build died and ${MMI} exists"
[ -z "$(leftovers)" ] || fail "temporary files left after the index build died: $(leftovers)"

# --- step 02a: BWA-MEM2 ---------------------------------------------------------
A="${GENOME_DIR}/sample1/aligned_bwamem2"
BAM="${A}/sample1_sorted.bam"
IDX="${REFD}/GRCh38_no_alt_analysis_set.fasta"
: > "$FAKE_DOCKER_LOG"
run_expect 0 bwamem2 env THREADS=2 "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
docker_log_has 'bwa-mem2 index -p /genome/reference/GRCh38_no_alt_analysis_set\.fasta\.tmp\.[0-9]+ ' \
  "step 02a did not build the index under a temporary prefix"
if awk '/bwa-mem2 index/ && /--memory/ { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "step 02a still caps the memory of the index build"
fi
docker_log_has 'bwa-mem2 mem -t 2 -K 100000000 ' "step 02a did not align with -t 2 and a fixed batch size (-K 100000000)"
docker_log_has 'bwa-mem2 mem -t 2 -K 100000000 -Y ' "step 02a does not pass -Y: supplementary records would be hard-clipped"
docker_log_has 'samtools.*--cpus 2 .*fixmate.*markdup.* _ 2 /genome/sample1/aligned_bwamem2/sample1\.sort_tmp /genome/sample1/aligned_bwamem2/sample1_sorted\.tmp\.bam' \
  "step 02a did not pipe into fixmate, sort and markdup on 2 threads"
docker_log_has 'fixmate[^|]*-@[^|]*threads[^|]*-u[^|]*-m' \
  "step 02a did not give fixmate -@ THREADS"
docker_log_has 'markdup[^|]*-@[^|]*threads[^|]*--write-index[^|]*out[^|]*#idx[^|]*out[^|]*[.]bai' \
  "step 02a did not have markdup write the .bai (--write-index, ##idx##<BAM>.bai)"
docker_log_has 'markdup[^|]* -S ' \
  "step 02a runs markdup without -S: supplementary records of a duplicate keep no duplicate flag"
if awk '/ samtools index / { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "step 02a still reads the BAM again with a separate samtools index"
fi
if awk '/bwa-mem2 mem/ && /\.sam( |$)/ { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "step 02a still writes a SAM file"
fi
for e in 0123 amb ann pac bwt.2bit.64; do [ -f "${IDX}.${e}" ] || fail "no ${IDX}.${e} after the index build"; done
[ -f "$BAM" ] && [ -f "${BAM}.bai" ] || fail "no BAM and index from step 02a"
[ ! "${BAM}.bai" -ot "$BAM" ] || fail "step 02a left a .bai older than its BAM"
[ -z "$(leftovers)" ] || fail "temporary files left after step 02a: $(leftovers)"

rm -f "$BAM" "${BAM}.bai"
run_rc bwamem2-no-index env FAKE_NOINDEX=1 "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02a exited 0 when markdup wrote no index"
[ ! -e "$BAM" ] || fail "markdup wrote no index and ${BAM} exists (step 02a)"
[ ! -e "${BAM}.bai" ] || fail "markdup wrote no index and ${BAM}.bai exists (step 02a)"
[ -z "$(leftovers)" ] || fail "temporary files left after markdup wrote no index in step 02a: $(leftovers)"

for e in 0123 amb ann pac bwt.2bit.64; do rm -f "${IDX}.${e}"; done
run_rc bwamem2-oom env FAKE_INDEX=fail "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02a exited 0 after the index build was killed"
output_has bwamem2-oom 'killed \(exit 137\)'
output_has bwamem2-oom 'about 90 GB'
[ ! -e "${IDX}.bwt.2bit.64" ] || fail "the index build was killed and ${IDX}.bwt.2bit.64 exists"
[ -z "$(leftovers)" ] || fail "temporary files left after the killed index build: $(leftovers)"

# The index is bound to the FASTA it was built from: bwa-mem2 mem reads the
# bases from the index, and its @SQ lines carry names and lengths only. A
# build writes the FASTA's md5 beside it; other bases under the same name
# (same length, as the stock and masked GRCh38) stop the step before it
# aligns. An index with no md5 is checked by its .ann contigs and lengths.
DIGEST="${IDX}.bwa-mem2.md5"
run_expect 0 bwamem2-digest env THREADS=2 "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
[ -s "$DIGEST" ] || fail "step 02a wrote no ${DIGEST##*/} with the index it built"
printf 'N' | dd of="$IDX" bs=1 seek=100 conv=notrunc status=none
: > "$FAKE_DOCKER_LOG"
run_rc bwamem2-other-fasta env THREADS=2 "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02a used an index built from other bases of the FASTA"
output_has bwamem2-other-fasta 'was built from a different FASTA'
if grep -q 'bwa-mem2 mem' "$FAKE_DOCKER_LOG"; then fail "step 02a aligned with an index built from another FASTA"; fi
rm -f "$DIGEST"
printf '248956422 1 11\n0 chr2 (null)\n0 248956422 0\n' > "${IDX}.ann"
: > "$FAKE_DOCKER_LOG"
run_rc bwamem2-other-ann env THREADS=2 "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02a used an index whose .ann names other contigs than the FASTA"
output_has bwamem2-other-ann 'names other contigs or lengths than the FASTA'
if grep -q 'bwa-mem2 mem' "$FAKE_DOCKER_LOG"; then fail "step 02a aligned with an index of other contigs"; fi
printf '248956422 1 11\n0 chr1 (null)\n0 248956422 0\n' > "${IDX}.ann"
run_expect 0 bwamem2-old-index env THREADS=2 "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
output_has bwamem2-old-index 'WARNING: no GRCh38_no_alt_analysis_set\.fasta\.bwa-mem2\.md5'
[ -s "$DIGEST" ] || fail "step 02a did not record the md5 of an index whose contigs match"
[ -z "$(find "$(dirname "$DIGEST")" -maxdepth 1 -name "$(basename "$DIGEST").tmp.*" 2>/dev/null)" ] \
  || fail "step 02a left temporary digest files beside ${DIGEST}"

# If an existing digest is present and a rebuild is killed, the old digest stays
# intact and no empty or temporary digest file is left behind.
printf 'keep-this-old-digest\n' > "$DIGEST"
for e in 0123 amb ann pac bwt.2bit.64; do rm -f "${IDX}.${e}"; done
run_rc bwamem2-oom-keeps-digest env FAKE_INDEX=fail "${SCRIPTS}/02a-alignment-bwamem2.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02a exited 0 after the index build was killed"
[ "$(cat "$DIGEST")" = "keep-this-old-digest" ] || fail "step 02a clobbered existing ${DIGEST##*/} on failed rebuild"
[ -z "$(find "$(dirname "$DIGEST")" -maxdepth 1 -name "$(basename "$DIGEST").tmp.*" 2>/dev/null)" ] \
  || fail "step 02a left temporary digest files after failed rebuild"
# Static guard: 02a never redirects directly into $BWA_DIGEST (must write to a temp file and mv).
# shellcheck disable=SC2016  # literal $BWA_DIGEST in the script
if grep -Eq '>[[:space:]]*"\$BWA_DIGEST"' "${SCRIPTS}/02a-alignment-bwamem2.sh"; then
  fail "step 02a redirects directly into BWA_DIGEST instead of atomic temp+mv"
fi

# --- step 02b: long reads -------------------------------------------------------
A="${GENOME_DIR}/sample1/aligned_longread"
BAM="${A}/sample1_sorted.bam"

# The sort is killed half way: no BAM under the final name, no spill files.
run_rc longread-sort-dies env PLATFORM=ont FAKE_SORT=fail "${SCRIPTS}/02b-alignment-longread.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02b exited 0 after the sort was killed"
[ ! -e "$BAM" ] || fail "the sort was killed and ${BAM} exists"
[ ! -e "${BAM}.bai" ] || fail "the sort was killed and ${BAM}.bai exists"
[ -z "$(leftovers)" ] || fail "temporary files left after the sort was killed: $(leftovers)"

: > "$FAKE_DOCKER_LOG"
run_expect 0 longread env THREADS=2 PLATFORM=ont "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'samtools sort -@ 2 -m 1G -T /genome/sample1/aligned_longread/sample1\.sort_tmp/sort -o /genome/sample1/aligned_longread/sample1_sorted\.tmp\.bam' \
  "step 02b did not sort on 2 threads into a temporary BAM with its own spill directory"
docker_log_has 'samtools quickcheck -v /genome/sample1/aligned_longread/sample1_sorted\.tmp\.bam' \
  "step 02b did not check the BAM with samtools quickcheck before renaming it"
[ -f "$BAM" ] && [ -f "${BAM}.bai" ] || fail "no BAM and index from step 02b"
[ -z "$(leftovers)" ] || fail "temporary files left after step 02b: $(leftovers)"

# A BAM that fails quickcheck does not replace the earlier one.
run_expect 0 longread-again env PLATFORM=ont FAKE_TAG=first "${SCRIPTS}/02b-alignment-longread.sh" sample1
before=$(cat "$BAM")
run_rc longread-bad-bam env PLATFORM=ont FAKE_TAG=second FAKE_QC=fail "${SCRIPTS}/02b-alignment-longread.sh" sample1
[ "$RC" -ne 0 ] || fail "step 02b exited 0 on a BAM that fails quickcheck"
[ "$(cat "$BAM")" = "$before" ] || fail "a long-read BAM that failed quickcheck replaced the earlier one"
[ -f "${BAM}.bai" ] || fail "a long-read BAM that failed quickcheck removed the earlier index"
[ -z "$(leftovers)" ] || fail "temporary files left after quickcheck failed in step 02b: $(leftovers)"

# An unaligned BAM goes through samtools fastq with its base-modification
# tags in the read comment, which minimap2 -y copies back: MM and ML, and MN,
# the read length they were written for, so a reader can tell stale offsets
# (SAMtags 1.7) and modkit can use the supplementary records.
printf 'placeholder\n' > "${GENOME_DIR}/sample1/fastq/ubam.bam"
: > "$FAKE_DOCKER_LOG"
run_expect 0 longread-ubam env PLATFORM=ont BASECALL_MODEL=dna_r10.4.1_e8.2_400bps_sup@v5.0.0 \
  INPUT="${GENOME_DIR}/sample1/fastq/ubam.bam" "${SCRIPTS}/02b-alignment-longread.sh" sample1
docker_log_has 'samtools fastq -T MM.?,ML.?,MN /genome/sample1/fastq/ubam\.bam' \
  "step 02b did not carry MM, ML and MN from the unaligned BAM"
rm -f "${GENOME_DIR}/sample1/fastq/ubam.bam"
