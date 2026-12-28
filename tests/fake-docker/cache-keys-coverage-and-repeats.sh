#!/usr/bin/env bash
# mosdepth (16b) and Stranger with the motif counts (09b) reuse a finished result
# only while its receipt matches what the inputs hold now (scripts/lib/cache.sh).
# On both kinds of disk:
# - a second run starts no container, and says what the result rests on;
# - an input changed in the middle, with its size and time put back, makes again
#   what reads it and nothing else: the BAM both passes of 16b and the motif counts,
#   the capture BED both passes, the gene table the gene pass, the ExpansionHunter
#   VCF and the catalog the grades and the counts. Where og keeps no digest the BAM is
#   known by its size, time and ends, and the step says so;
# - a result without a receipt whose record fits stays. Each run says that its inputs
#   are unknown and gives the command that makes it again, which does so;
# - once the BAM is deleted the results stay, with their receipts.
# And 16b: a deleted output is made again; a gene pass that wrote no table leaves none,
# with no receipt, and the next run tries again; an exon table goes when the genes have
# no exons any more; gene tables without a receipt are measured again. And 09b: a
# motif count that fails stops the step.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" TMPDIR="${CASE_WORK}/tmp"
mkdir "$TMPDIR"
unset OG_CACHE_MEMO
G=$GENOME_DIR S="${GENOME_DIR}/sample1"
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook   # writes host-path.sh, which the hook below reads
BAM="${S}/aligned/sample1_sorted.bam"
OUT="${S}/mosdepth" EH="${S}/expansion_hunter"
mkdir -p "$EH" "${G}/captures"
# Every input is longer than the first and the last MiB together, which the check
# from before receipts reads.
pad() { yes '# padding padding padding padding' | head -c 3000000 || true; }
truncate -s 3000000 "$BAM"
# In GENOME_DIR, where og can tell what a file was before the upgrade.
GENES="${G}/captures/genes.tsv" BED="${G}/captures/kit.bed"
{ pad; echo; cat "${REPO_ROOT}/assets/callability_genes.tsv"; } > "$GENES"
{ pad; printf '\nchr1\t100\t200\n'; } > "$BED"
{ printf '##fileformat=VCFv4.2\n'; pad | sed 's/^/#/'; printf '\n#CHROM\tPOS\n'; } > "${EH}/sample1_eh.vcf"
{ printf '[{"LocusId": "RFC1", "NormalMax": 11, "PathogenicMotifs": ["AAGGG"], "Note": "'; pad | tr '\n' ' '; printf '"}]\n'; } > "${EH}/sample1_eh_catalog.json"

cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
prefix() { local n=$(($# - 1)); host_path "${!n}"; }
case " $* " in
  *" mosdepth "*" --mapq 20 "*)
    [ -z "${FAKE_NO_TABLE:-}" ] || exit 0
    by=
    while [ $# -gt 2 ]; do [ "$1" != --by ] || by=$(host_path "$2"); shift; done
    { printf '#chrom\tstart\tend\tregion\t10X\n'; awk -F'\t' -v OFS='\t' '{ print $1, $2, $3, $4, 1 }' "$by"; } | gzip -c > "$(host_path "$1").thresholds.bed.gz" ;;
  *" mosdepth "*)
    for f in mosdepth.global.dist.txt mosdepth.region.dist.txt regions.bed.gz regions.bed.gz.csi thresholds.bed.gz thresholds.bed.gz.csi mosdepth.summary.txt; do
      echo "total 30" > "$(prefix "$@").${f}"
    done ;;
  *" /pgp-bin/og str motif "*)
    case " $* " in *"${FAKE_FAIL:-none}"*) exit 1 ;; esac
    while [ "$1" != --out ]; do shift; done
    printf 'locus\tverdict\treads\nRFC1\tuncertain\t9\n' > "${GENOME_DIR}/sample1/expansion_hunter/$2" ;;
  *" stranger "*) printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr4\t1\t.\tN\t.\t.\tPASS\tREPID=RFC1;STR_STATUS=full_mutation\n' ;;
esac
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

# runs: how often each tool ran in the last step: the coverage and the gene pass of
# 16b, or Stranger and the counts at RFC1 and at the other loci of 09b.
count() { grep -cE -- "$1" "$FAKE_DOCKER_LOG" || true; }
runs() {
  if [ "$STEP" = 16b-mosdepth ]; then echo "$(count ' mosdepth .*--fast-mode') $(count ' mosdepth .*--mapq 20')"
  else echo "$(count ' stranger .*--repeats-file') $(count 'og str motif .*_rfc1_motif\.tsv') $(count 'og str motif .*_str_motifs\.tsv')"; fi
}
# step NAME RUNS WHY: the step of this round, as the disk of this round, starts these.
step() {
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "$1" env ${NO_MEMO:+OG_CACHE_MEMO=off} "${SCRIPTS}/${STEP}.sh" sample1
  [ "$(runs)" = "$2" ] || fail "$1: ran '$(runs)', want '$2': $3"
}
VERIFIED='^Verified: made from these inputs and settings, by content\.$'
NOT_READ='^BAM not read again: '
UNKNOWN='^NOTE: kept, inputs unknown: step [0-9a-d]+ did not run\. .* To make this step and what reads it again \(it takes a few minutes\): '
# in_place FILE OFFSET TEXT: write TEXT there and put the time back.
in_place() {
  touch -r "$1" "${CASE_WORK}/time"
  printf '%s' "$3" | dd of="$1" bs=1 seek="$2" conv=notrunc 2> /dev/null
  touch -r "${CASE_WORK}/time" "$1"
}
# by_command NAME FROM RUNS: the command of FROM's note starts these.
by_command() {
  local c
  c=$(sed -n 's/^NOTE: kept, inputs unknown.*(it takes a few minutes): //p' "${CASE_WORK}/$2.out" | head -n 1)
  [ -n "$c" ] || fail "$2: the note has no command"
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "$1" env -u GENOME_DIR ${NO_MEMO:+OG_CACHE_MEMO=off} bash -c "$c"
  [ "$(runs)" = "$3" ] || fail "$1: the printed command ran '$(runs)', want '$3': ${c}"
}
# as_before: the results as a release without receipts left them.
as_before() {
  rm -rf "${G}/.owngenome-upgrade" "${S}/.owngenome-upgrade"
  find "$OUT" "$EH" -name '*.ogkey' -delete
}
settle() { /bin/sleep 2.2; }   # og keeps a digest or a mark only of a file nothing touched for 2 s

# The next run of any step would remove them, so this comes right after each one.
no_notes() {
  local left
  left=$(find "$TMPDIR" -mindepth 1 -maxdepth 1 -name 'owngenome-notes.*')
  [ -z "$left" ] || fail "${STEP} left its notes behind: ${left}"
}

DISKS=(off)
if "${OG:-${REPO_ROOT}/bin/og}" cache memo "$BAM"; then DISKS+=(on); fi
echo "Digests kept from run to run: ${DISKS[*]}"
N=0
for disk in "${DISKS[@]}"; do
  NO_MEMO='' SKIP=$VERIFIED
  if [ "$disk" = off ]; then NO_MEMO=yes SKIP=$NOT_READ; fi
  N=$((N + 1))

  # --- 16b --------------------------------------------------------------------------
  STEP=16b-mosdepth t="16b-${disk}" TABLE="${OUT}/sample1_callability.bed.gz" SUMMARY="${OUT}/sample1.mosdepth.summary.txt"
  export CALLABILITY_GENES=$GENES CAPTURE_BED=$BED
  rm -rf "$OUT"
  touch -t 202001010000 "$BAM" "${BAM}.bai"
  settle
  step "${t}-first" "1 1" "there is no result"
  for f in "$SUMMARY" "$TABLE" "${OUT}/sample1_callability_exons.bed.gz"; do [ -s "${f}.ogkey" ] || fail "${t}: no receipt of ${f##*/}"; done
  step "${t}-again" "0 0" "nothing changed"
  output_has "${t}-again" 'already exists .*skipping'
  output_has "${t}-again" "$SKIP"

  in_place "$BAM" 1500000 "edit${N}"
  if [ -n "$NO_MEMO" ]; then step "${t}-bam" "0 0" "size, time and ends are the same"; output_has "${t}-bam" "$NOT_READ"
  else step "${t}-bam" "1 1" "bytes in the middle of the BAM changed"; fi
  in_place "$BED" 1500000 "edit${N}"
  step "${t}-bed" "1 1" "the capture BED changed in the middle"
  in_place "$GENES" 1500000 "edit${N}"
  step "${t}-genes" "0 1" "only the gene table changed"
  step "${t}-settled" "0 0" "nothing changed"
  rm "${OUT}/sample1.regions.bed.gz"
  step "${t}-gone" "1 1" "an output is gone"

  # Tables without a receipt do not count: nothing says which genes they hold.
  rm -f "${TABLE}.ogkey" "${OUT}/sample1_callability_exons.bed.gz.ogkey"
  step "${t}-table-without-receipt" "0 1" "the tables have no receipt"

  # The genes without exons: the exon table goes, with its receipt.
  CALLABILITY_EXONS="${CASE_WORK}/none.tsv" step "${t}-no-exons" "0 1" "the exon table is another one"
  [ -s "$TABLE" ] && [ -z "$(find "$OUT" -name '*_exons*')" ] || fail "${t}: an exon table of the pass before is there"
  CALLABILITY_EXONS="${CASE_WORK}/none.tsv" step "${t}-no-exons-again" "0 0" "nothing changed"
  # A gene pass without a table: none stays, and the next run tries again.
  FAKE_NO_TABLE=yes step "${t}-no-table" "0 1" "the exon table is another one"
  output_has "${t}-no-table" 'WARNING: mosdepth wrote no gene table'
  [ -z "$(find "$OUT" -name '*_callability*')" ] || fail "${t}: a pass without a table left $(find "$OUT" -name '*_callability*')"
  step "${t}-table-again" "0 1" "there is no gene table"

  # The BAM is deleted to save disk space.
  mkdir -p "${CASE_WORK}/away"
  mv "$BAM" "${BAM}.bai" "${CASE_WORK}/away/"
  step "${t}-no-bam" "0 0" "there is no BAM"
  [ -s "${SUMMARY}.ogkey" ] && [ -s "${TABLE}.ogkey" ] || fail "${t}: a result or its receipt went with the BAM"
  mv "${CASE_WORK}/away/"* "${BAM%/*}/"
  settle
  step "${t}-bam-back" "0 0" "it is the same BAM"

  as_before
  for n in 1 2; do
    # The gene tables had no record, so they are measured once more.
    step "${t}-old-${n}" "0 $((n == 1))" "the record of the coverage fits"
    output_has "${t}-old-${n}" "$UNKNOWN"
    output_lacks "${t}-old-${n}" "$VERIFIED"
    [ ! -s "${SUMMARY}.ogkey" ] || [ -z "$NO_MEMO" ] || fail "${t}: a coverage nobody can check got a receipt"
  done
  by_command "${t}-old-command" "${t}-old-2" "1 1"
  step "${t}-after-command" "0 0" "nothing changed"
  output_has "${t}-after-command" "$SKIP"
  unset CALLABILITY_GENES CAPTURE_BED
  no_notes

  # --- 09b --------------------------------------------------------------------------
  STEP=09b-stranger t="09b-${disk}" GRADES="${EH}/sample1_eh_stranger.vcf"
  MOTIFS=("${EH}/sample1_rfc1_motif.tsv" "${EH}/sample1_str_motifs.tsv")
  rm -f "$GRADES"* "${MOTIFS[@]}"
  step "${t}-first" "1 1 1" "there is no result"
  [ -s "${GRADES}.ogkey" ] || fail "${t}: no receipt of the grades"
  for f in "${MOTIFS[@]}"; do
    if [ -n "$NO_MEMO" ]; then [ ! -e "${f}.ogkey" ] || fail "${t}: ${f##*/} got a receipt, so the whole BAM was read"
    else [ -s "${f}.ogkey" ] || fail "${t}: no receipt of ${f##*/}"; fi
  done
  step "${t}-again" "0 0 0" "nothing changed"
  output_has "${t}-again" "$VERIFIED"
  if [ -n "$NO_MEMO" ]; then output_has "${t}-again" "$NOT_READ"; else output_lacks "${t}-again" "$NOT_READ"; fi

  in_place "$BAM" 1500000 "EDIT${N}"
  if [ -n "$NO_MEMO" ]; then step "${t}-bam" "0 0 0" "size, time and ends are the same"
  else step "${t}-bam" "0 1 1" "bytes in the middle of the BAM changed"; fi
  in_place "${EH}/sample1_eh.vcf" 1500000 "edit${N}"
  step "${t}-calls" "1 1 1" "the ExpansionHunter VCF changed in the middle"
  in_place "${EH}/sample1_eh_catalog.json" 1500000 "edit${N}"
  step "${t}-catalog" "1 1 1" "the catalog changed in the middle"
  touch "$BAM"
  settle
  if [ -n "$NO_MEMO" ]; then step "${t}-touched" "0 1 1" "the BAM has another time"
  else step "${t}-touched" "0 0 0" "the BAM has the same bytes"; fi

  mv "$BAM" "${BAM}.bai" "${CASE_WORK}/away/"
  step "${t}-no-bam" "0 0 0" "the counts stay when the BAM is gone"
  mv "${CASE_WORK}/away/"* "${BAM%/*}/"
  step "${t}-bam-back" "0 0 0" "it is the same BAM"

  # The records name the time of the BAM there is now.
  rm -f "${MOTIFS[@]}"
  step "${t}-new-records" "0 1 1" "the counts were deleted"
  as_before
  for n in 1 2; do
    step "${t}-old-${n}" "0 0 0" "its record fits"
    output_has "${t}-old-${n}" "$UNKNOWN"
    output_lacks "${t}-old-${n}" "$VERIFIED"
  done
  by_command "${t}-old-command" "${t}-old-2" "1 1 1"
  step "${t}-after-command" "0 0 0" "nothing changed"

  for f in "${MOTIFS[@]}"; do
    rm -f "$f"
    FAKE_FAIL=${f##*/} run_rc "${t}-count-fails" env ${NO_MEMO:+OG_CACHE_MEMO=off} "${SCRIPTS}/${STEP}.sh" sample1
    [ "$RC" -ne 0 ] || fail "${t}: a failed count at ${f##*/} did not stop the step"
    output_lacks "${t}-count-fails" 'Stranger complete'
    [ ! -e "$f" ] || fail "${t}: a failed count left ${f##*/}"
  done
  step "${t}-count-again" "0 0 1" "one count failed before"
done
no_notes
echo "16b and 09b skip on a receipt, keep an old result with a note, and make again what read a changed input."
