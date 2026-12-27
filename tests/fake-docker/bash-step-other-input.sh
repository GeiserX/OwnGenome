#!/usr/bin/env bash
# Steps 04 (Manta), 09b (Stranger), 16b (mosdepth) and 28 (MultiQC's samtools
# flagstat) with another input under the same name: each must make its result
# again, not keep the first input's.
# The swap keeps an old file time (mv and cp -p do), the first input's result
# has no record (as v1.0.1 left it) or a record of another file, and one case
# is a result the pipeline wrote over the script's. An unchanged input is not
# worked on twice. Each fake tool writes its input's text into its result.
# Step 09b's two motif tables come from the BAM, so a new BAM alone makes them
# again, with Stranger's own result kept; a BAM that is gone takes no count away.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
S="${GENOME_DIR}/sample1"
BAM="${S}/aligned/sample1_sorted.bam"
EH="${S}/expansion_hunter/sample1_eh.vcf"
mkdir -p "${S}/expansion_hunter"

cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
shift   # the image
S="${GENOME_DIR:?}/sample1"
who() { grep -ao 'input_[AB]' "$1" | head -n 1; }
case " $* " in
  # The container is root: no mode of the folder stops it.
  *" rm -rf /genome/sample1/manta "*) chmod -R u+rwX "${S}/manta"; rm -rf "${S}/manta" ;;
  *" mv /genome/sample1/manta /genome/sample1/previous/"*)
    [ "${FAKE_MODE:-ok}" = ok ] || exit 1
    to=${!#}; chmod u+w "${S}/manta"; mv "${S}/manta" "${GENOME_DIR}${to#/genome}" ;;
  *" configManta.py "*)
    mkdir -p "${S}/manta"
    who "${S}/aligned/sample1_sorted.bam" > "${S}/manta/runWorkflow.py" ;;
  *"/manta/runWorkflow.py "*)
    echo x >> "${CASE_WORK:?}/manta.runs"
    [ "${FAKE_MODE:-ok}" = ok ] || exit 1
    mkdir -p "${S}/manta/results/variants"
    printf '##fileformat=VCFv4.1\n##calls=%s\n' "$(cat "${S}/manta/runWorkflow.py")" | gzip -c > "${S}/manta/results/variants/diploidSV.vcf.gz"
    : > "${S}/manta/results/variants/diploidSV.vcf.gz.tbi" ;;
  *" stranger "*)
    echo x >> "${CASE_WORK:?}/stranger.runs"
    printf '##fileformat=VCFv4.2\n##calls=%s\n#CHROM\tPOS\n' "$(who "${S}/expansion_hunter/sample1_eh.vcf")"
    printf 'chr4\t39348424\t.\tA\t<STR400>\t.\tPASS\tREPID=RFC1;STR_STATUS=full_mutation\n' ;;
  *" og str motif "*|*"/og str motif "*)
    echo x >> "${CASE_WORK:?}/motif.runs"
    out="" bam="not_checked"
    while [ $# -gt 0 ]; do case "$1" in --out) out=$2 ;; --bam) bam=$(who "${GENOME_DIR}${2#/genome}") ;; esac; shift; done
    printf 'locus\tverdict\treads\nRFC1\t%s\t1\n' "$bam" > "${S}/expansion_hunter/${out}" ;;
  *" samtools flagstat "*)
    echo x >> "${CASE_WORK:?}/flagstat.runs"
    [ "${FAKE_MODE:-ok}" = ok ] || exit 1
    printf '100 + 0 in total, %s\n' "$(who "${S}/aligned/sample1_sorted.bam")" ;;
  *"/callability.part/c "*) printf '#chrom\tstart\tend\tregion\t10X\n' | gzip -c > "${S}/mosdepth/callability.part/c.thresholds.bed.gz" ;;
  *" mosdepth "*)
    echo x >> "${CASE_WORK:?}/mosdepth.runs"
    [ "${FAKE_MODE:-ok}" = ok ] || exit 1
    # the other files of the pinned mosdepth with --by and --thresholds
    for f in mosdepth.global.dist.txt mosdepth.region.dist.txt regions.bed.gz regions.bed.gz.csi thresholds.bed.gz thresholds.bed.gz.csi; do
      who "${S}/aligned/sample1_sorted.bam" > "${S}/mosdepth/sample1.${f}"
    done
    printf 'chrom\tmean\ntotal\t%s\n' "$(who "${S}/aligned/sample1_sorted.bam")" > "${S}/mosdepth/sample1.mosdepth.summary.txt" ;;
esac
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

# input A|B: this input's BAM and ExpansionHunter VCF, the same size and the same old time.
input() {
  printf 'BAM of input_%s\n' "$1" > "$BAM"
  printf '##fileformat=VCFv4.2\n##source=input_%s\n#CHROM\tPOS\n' "$1" > "$EH"
  touch -t 202001010000 "$BAM" "$EH"
}
runs() { if [ -f "${CASE_WORK}/$1.runs" ]; then grep -c . "${CASE_WORK}/$1.runs"; else echo 0; fi; }
FAILED=0
bad() { echo "WRONG: $*"; FAILED=1; }

# case_of TOOL SCRIPT RESULT RECORDS...
case_of() {
  local tool=$1 script=$2 out=$3 n
  shift 3
  read_out() { case "$out" in *.gz) gzip -cd "$out" ;; *) cat "$out" ;; esac 2>/dev/null; }
  is() { read_out | grep "input_$1" >/dev/null || bad "${tool}, $2: the result is not of input ${1}: $(read_out | grep -o 'input_.' || echo none)"; }
  input A; run_expect 0 "${tool}-A" "${SCRIPTS}/${script}" sample1; is A "first run"
  n=$(runs "$tool")
  run_expect 0 "${tool}-A-again" "${SCRIPTS}/${script}" sample1
  [ "$(runs "$tool")" -eq "$n" ] || bad "${tool}: an unchanged input was worked on twice"
  input B; run_expect 0 "${tool}-B" "${SCRIPTS}/${script}" sample1; is B "the input is now of input B"
  input A; run_expect 0 "${tool}-A-back" "${SCRIPTS}/${script}" sample1; is A "the input is of input A again"
  rm -f "$@"   # what v1.0.1 left: a finished result and no record
  input B; run_expect 0 "${tool}-B-norecord" "${SCRIPTS}/${script}" sample1; is B "no record"
  # The pipeline wrote input A's result over it; the input is B's.
  if [ "${out%.gz}" = "$out" ]; then sed 's/input_B/input_A/' "$out" > "${out}.x"
  else gzip -cd "$out" | sed 's/input_B/input_A/' | gzip -c > "${out}.x"; fi
  mv -f "${out}.x" "$out"
  run_expect 0 "${tool}-B-overwritten" "${SCRIPTS}/${script}" sample1; is B "the pipeline wrote the result of another input"
}
V="${S}/manta/results/variants/diploidSV.vcf.gz"
case_of manta 04-manta.sh "$V" "${S}/manta/sample1.run" "${S}/manta/sample1.done"
# A finished folder of v1.0.1 (results, no record) with a file of the user's: all of it is in previous/ afterwards, unchanged.
rm -f "${S}/manta/sample1.run" "${S}/manta/sample1.done"; echo 'my notes' > "${S}/manta/notes.txt"
sums() { (cd "$1" && find . -type f -exec cksum {} + | LC_ALL=C sort -k3); }
before=$(sums "${S}/manta"); older=$(sums "${S}/previous")
run_expect 0 manta-v101 "${SCRIPTS}/04-manta.sh" sample1
to=$(sed -n 's/^NOTE: .* It was moved to \(.*\)\/; delete it .*/\1/p' "${CASE_WORK}/manta-v101.out")
[ -n "$to" ] && [ "$(sums "$to")" = "$before" ] || bad "manta: the folder of v1.0.1 is not whole in previous/: ${to:-not moved}"
[ "$(sums "${S}/previous" | grep -vF " .${to#"${S}/previous"}/" || true)" = "$older" ] || bad "manta: an older copy in previous/ was changed"
if [ -e "${S}/manta/notes.txt" ] || ! gzip -cd "$V" | grep input_ >/dev/null; then bad "manta: no new calls after the move"; fi
# Only an empty folder is removed. One with nothing but a file of the user is moved, and no container removes anything.
copies() { find "${S}/previous" -mindepth 1 -maxdepth 1 | wc -l; }
rm -rf "${S}/manta"; mkdir "${S}/manta"; n=$(copies)
run_expect 0 manta-empty "${SCRIPTS}/04-manta.sh" sample1
[ "$(copies)" -eq "$n" ] || bad "manta: an empty folder was kept in previous/"
rm -rf "${S}/manta"; mkdir "${S}/manta"; echo lab > "${S}/manta/lab.txt"; before=$(sums "${S}/manta")
run_expect 0 manta-lab-file "${SCRIPTS}/04-manta.sh" sample1
to=$(sed -n "s/^NOTE: .* It was moved to \(.*\)\/; delete it .*/\1/p" "${CASE_WORK}/manta-lab-file.out")
[ -n "$to" ] && [ "$(sums "$to")" = "$before" ] || bad "manta: a folder with only a file of the user is not in previous/: ${to:-not moved}"
! grep -E " rm -rf .*/manta" "$FAKE_DOCKER_LOG" || bad "manta: a container removed the folder"
# A folder that cannot be read, and one the user cannot rename: moved whole, never removed. Root can do both, so as root these prove nothing.
if [ "$(id -u)" -eq 0 ]; then echo "SKIPPED: the two cases on a folder without permission need a user that is not root"
else
  moved_to() { sed -n 's/^NOTE: .* It was moved to \(.*\)\/; delete it .*/\1/p' "${CASE_WORK}/$1.out"; }
  finished_v101() { rm -rf "${S}/manta"; mkdir -p "${V%/*}"; echo "calls $1" | gzip -c > "$V"; echo "notes $1" > "${S}/manta/notes.txt"; before=$(sums "${S}/manta"); }
  finished_v101 unreadable; chmod 000 "${S}/manta/results"
  run_expect 0 manta-unreadable "${SCRIPTS}/04-manta.sh" sample1
  to=$(moved_to manta-unreadable); [ -z "$to" ] || chmod 755 "${to}/results"
  [ -n "$to" ] && [ "$(sums "$to")" = "$before" ] || bad "manta: a folder that cannot be read is not whole in previous/: ${to:-not moved}"
  finished_v101 fixed; chmod 555 "${S}/manta"
  FAKE_MODE=fail run_rc manta-no-move "${SCRIPTS}/04-manta.sh" sample1
  if [ "$RC" -eq 0 ] || [ "$(sums "${S}/manta")" != "$before" ]; then bad "manta: a folder that could not be moved was changed (exit ${RC})"; fi
  output_has manta-no-move 'ERROR: could not move .*/manta/ to .*/previous/'
  run_expect 0 manta-root-move "${SCRIPTS}/04-manta.sh" sample1
  to=$(moved_to manta-root-move)
  [ -n "$to" ] && [ "$(sums "$to")" = "$before" ] || bad "manta: a folder of root is not whole in previous/: ${to:-not moved}"
  docker_log_has "^run image=[^ ]*manta.* --user 0:0 .* mv /genome/sample1/manta /genome/sample1/previous/${to#"${S}/previous/"} *\$" "the container did not get the two paths, or was not root"
  gzip -cd "$V" | grep input_ >/dev/null || bad "manta: no new calls after the container moved the old folder"
fi
case_of stranger 09b-stranger.sh "${S}/expansion_hunter/sample1_eh_stranger.vcf" "${S}/expansion_hunter/sample1_eh_stranger.run"
# The motif tables: the ExpansionHunter VCF stays, the BAM alone is another one.
printf '[{"LocusId": "RFC1", "NormalMax": 11, "PathogenicMotifs": ["AAGGG"]}]\n' > "${S}/expansion_hunter/sample1_eh_catalog.json"
input A
MOTIFS=("${S}/expansion_hunter/sample1_rfc1_motif.tsv" "${S}/expansion_hunter/sample1_str_motifs.tsv")
motifs_of() {  # motifs_of A|B WHEN
  local m
  for m in "${MOTIFS[@]}"; do grep -q "input_$1" "$m" 2>/dev/null || bad "motif, $2: ${m##*/} is not of input ${1}: $(grep -o 'input_.\|not_checked' "$m" 2>/dev/null || echo none)"; done
}
run_expect 0 motif-A "${SCRIPTS}/09b-stranger.sh" sample1; motifs_of A "first run"
m=$(runs motif) n=$(runs stranger)
run_expect 0 motif-A-again "${SCRIPTS}/09b-stranger.sh" sample1
[ "$(runs motif)" -eq "$m" ] || bad "motif: an unchanged BAM was read twice"
printf 'BAM of input_B\n' > "$BAM"; touch -t 202001010000 "$BAM"
run_expect 0 motif-B "${SCRIPTS}/09b-stranger.sh" sample1; motifs_of B "the BAM is now of input B"
[ "$(runs stranger)" -eq "$n" ] || bad "stranger: a new BAM alone made Stranger run again"
rm -f "${MOTIFS[@]/%.tsv/.run}"
printf 'BAM of input_A\n' > "$BAM"; touch -t 202001010000 "$BAM"
run_expect 0 motif-norecord "${SCRIPTS}/09b-stranger.sh" sample1; motifs_of A "no record"
mv "$BAM" "${BAM}.away"
run_expect 0 motif-no-bam "${SCRIPTS}/09b-stranger.sh" sample1; motifs_of A "the BAM is gone"
mv "${BAM}.away" "$BAM"
# Another BAM without its index: og cannot count its reads yet, and the counts of the one before are not its own.
# So also without a record, as v1.0.1 left the tables.
for with in record norecord; do
  printf 'BAM of input_A\n' > "$BAM"; touch -t 202001010000 "$BAM"
  rm -f "${MOTIFS[@]}"
  run_expect 0 "motif-indexed-$with" "${SCRIPTS}/09b-stranger.sh" sample1; motifs_of A "before the index goes"
  [ "$with" = record ] || rm -f "${MOTIFS[@]/%.tsv/.run}"
  printf 'BAM of input_B\n' > "$BAM"; touch -t 202001010000 "$BAM"; mv "${BAM}.bai" "${BAM}.bai.away"
  run_expect 0 "motif-unindexed-$with" "${SCRIPTS}/09b-stranger.sh" sample1
  for m in "${MOTIFS[@]}"; do
    if grep -q input_A "$m"; then bad "motif, another BAM without its index (${with}): ${m##*/} still has the counts of input A"; fi
  done
  mv "${BAM}.bai.away" "${BAM}.bai"
  run_expect 0 "motif-reindexed-$with" "${SCRIPTS}/09b-stranger.sh" sample1; motifs_of B "the index is there now"
done
rm -f "${S}/expansion_hunter/sample1_eh_catalog.json"
F="${S}/aligned/sample1_flagstat.txt"
case_of flagstat 28-multiqc.sh "$F" "${S}/aligned/sample1_flagstat.run"
# A flagstat that fails is no reason to show the counts of the BAM before.
input A; FAKE_MODE=fail run_expect 0 flagstat-fails "${SCRIPTS}/28-multiqc.sh" sample1
[ ! -e "$F" ] || bad "flagstat: the counts of input B stay after a failed flagstat of input A"
output_has flagstat-fails 'WARNING: samtools flagstat failed'
# Nor is a BAM that cannot be read: the report is still made, without them.
input B; run_expect 0 flagstat-before "${SCRIPTS}/28-multiqc.sh" sample1
[ -s "$F" ] || bad "flagstat: no counts of input B"
mkdir "${CASE_WORK}/nosum"
printf '#!/bin/sh\nexit 1\n' | tee "${CASE_WORK}/nosum/sha256sum" > "${CASE_WORK}/nosum/shasum"
chmod +x "${CASE_WORK}/nosum"/*
PATH="${CASE_WORK}/nosum:${PATH}" run_expect 0 flagstat-unread "${SCRIPTS}/28-multiqc.sh" sample1
[ ! -e "$F" ] || bad "flagstat: older counts stay when the BAM cannot be read"
output_has flagstat-unread 'WARNING: .* cannot be read; the report has no flagstat section'
output_has flagstat-unread '=== MultiQC complete ==='
M="${S}/mosdepth/sample1.mosdepth.summary.txt"
case_of mosdepth 16b-mosdepth.sh "$M" "${S}/mosdepth/sample1.mosdepth.run"

# A run that fails on input A's BAM leaves nothing of input B's.
input A
FAKE_MODE=fail run_rc manta-fail "${SCRIPTS}/04-manta.sh" sample1
[ ! -e "$V" ] || bad "manta: input B's calls stay after a failed run on input A"
[ "$(grep -l input_B "${S}/mosdepth/sample1."* | wc -l)" -eq 7 ] || bad "mosdepth: input B's seven files are not there before the failed run"
FAKE_MODE=fail run_rc mosdepth-fail "${SCRIPTS}/16b-mosdepth.sh" sample1
[ "$RC" -ne 0 ] || bad "mosdepth: the failed run did not fail"
left=$(find "${S}/mosdepth" -type f | sed 's|.*/||' | sort | paste -sd' ' -)
[ -z "$left" ] || bad "mosdepth: files of input B stay after a failed run on input A: ${left}"
# The unfinished Manta run is input A's: input B does not go on from it, input A does.
input B; run_expect 0 manta-B-unfinished "${SCRIPTS}/04-manta.sh" sample1
gzip -cd "$V" | grep input_B >/dev/null || bad "manta: input B's step went on from input A's unfinished run"
input A; FAKE_MODE=fail run_rc manta-fail-2 "${SCRIPTS}/04-manta.sh" sample1
run_expect 0 manta-A-resume "${SCRIPTS}/04-manta.sh" sample1
# Stopped during the inversion conversion: only that is left. The record is written as
# tests/e2e/nextflow-hardening-1-manta.sh writes it, so the two stay the same.
rm -f "${S}/manta/sample1.done" "${V%.vcf.gz}.raw.vcf.gz" "${V%.vcf.gz}.raw.vcf.gz.tbi"
REPO="$REPO_ROOT" SAMPLE=sample1 bash -c '
  . "${REPO}/versions.env"
  eval "$(sed -n "/^{ echo \"bam=/,/^} > /p" "${REPO}/tests/e2e/nextflow-hardening-1-manta.sh" | sed "s/{INV}/{SAMPLE}/g")"' || bad "manta: could not write the record as the e2e case does"
n=$(runs manta)
run_expect 0 manta-convert "${SCRIPTS}/04-manta.sh" sample1
[ "$(runs manta)" -eq "$n" ] || bad "manta: a run stopped during the conversion was called again"
[ "$FAILED" -eq 0 ] || fail "a step kept a result of another input (lines above)"
output_has manta-A-resume 'unfinished Manta run'
output_has manta-convert 'converting the inversions only'
