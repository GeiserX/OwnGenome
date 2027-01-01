#!/usr/bin/env bash
# vcfanno (30) reuses a finished result only while it was made from this VEP output
# and these score tables. Where og keeps the digest of every table from run to run a
# receipt says so (scripts/lib/cache.sh), else a record of each table and its index:
# size, time, first and last MiB. On both kinds of disk:
# - a second run annotates nothing, and says what the result rests on;
# - a table that is installed, removed or replaced, and an index that is replaced,
#   annotate again. A table changed only in the middle, with its size and time put
#   back, is seen by the receipt and not by the record;
# - other calls annotate again, and a VEP file with only another time does not;
# - of a plain and a compressed VEP file no time says which one counts: with the
#   same calls the compressed one is read, with other calls the step stops and
#   changes nothing;
# - an index that is not of the VEP file is made again, whatever its time;
# - a result without a receipt and without a record stays. Each run says that nobody
#   knows its tables and gives the command that makes it again, with the steps that
#   read it;
# - without any table the result is the VEP output, and the first table annotates.
# When og keeps the digest of only some tables, the record decides for all of them.
# So it does when nothing can be written in og's cache folder (OG_CACHE_DIR).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" TMPDIR="${CASE_WORK}/tmp"
mkdir "$TMPDIR"
unset OG_CACHE_MEMO
G=$GENOME_DIR S="${GENOME_DIR}/sample1" T="${GENOME_DIR}/annotations"
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook   # writes host-path.sh, which the hook below reads
mkdir -p "${S}/vep" "$T"
VEP="${S}/vep/sample1_vep.vcf.gz" OUT="${S}/vep/sample1_annotated.vcf.gz" RUN="${S}/vep/sample1_annotated.run"
CADD="${T}/whole_genome_SNVs.tsv.gz" AM="${T}/AlphaMissense_hg38.tsv.gz"
MASKED="${T}/spliceai_scores.masked.snv.hg38.vcf.gz" RAW="${T}/spliceai_scores.raw.snv.hg38.vcf.gz"

# vep POS: the VEP output of step 13, with one call at POS.
vep() { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchr20\t%s\t.\tA\tG\t50\tPASS\tCSQ=G|HIGH\tGT\t0/1\n' "$1"; }
# install TABLE TEXT: a score table that is longer than its first and last MiB together.
install() { { printf '%s' "$2"; yes 'score score score score' | head -c 3000000 || true; } > "$1"; echo "index $2" > "${1}.tbi"; }

# vcfanno adds the tables of its configuration to INFO.
cat > "${CASE_WORK}/hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
v="${GENOME_DIR}/sample1/vep" w="${GENOME_DIR}/sample1/vep/vcfanno_tmp"
case " $* " in
  *" vcfanno -p "*)
    [ -z "${FAKE_FAIL:-}" ] || exit 1
    used=$(sed -n 's/^file=".*\/\([^/]*\)"$/\1/p' "$(host_path "$4")" | tr '\n' ',')
    in=$(host_path "$5")
    case "$in" in *.gz) gzip -cd "$in" ;; *) cat "$in" ;; esac | awk -F'\t' -v OFS='\t' -v u="$used" '!/^#/ { $8 = $8 ";" u } { print }' ;;
  # bcftools writes a number in its shortest form.
  *"/sample1_vep.vcf.gz.tmp"*)
    [ -z "${FAKE_FAIL_PACK:-}" ] || exit 1
    case " $* " in *" mv "*) to=vcf.gz ;; *) to=vcf.gz.tmp ;; esac
    sed 's/0\.50/0.5/' "${v}/sample1_vep.vcf" | gzip -c > "${v}/sample1_vep.${to}" ;;
  *" index -f -t "*)
    [ -z "${FAKE_FAIL_INDEX:-}" ] || exit 1
    # Rebuilding the same index must reproduce its bytes, including the gzip header.
    index="index of $(cksum < "${v}/sample1_vep.vcf.gz")"
    case " $* " in *" cat "*) gzip -nc <<< "$index" ;; *) gzip -nc <<< "$index" > "${v}/sample1_vep.vcf.gz.tbi" ;; esac ;;
  *"/strip_chr.txt"*) cp "${v}/sample1_vep.vcf.gz" "${w}/nochr_input.vcf.gz" ;;
  *"/add_chr.txt"*) gzip -c "${w}/nochr_annotated.vcf" > "${w}/pass1_output.vcf.gz" ;;
  *"/final.vcf.gz"*) gzip -c "${w}/pass2_output.vcf" > "${w}/final.vcf.gz"; echo index > "${w}/final.vcf.gz.tbi" ;;
  *" bcftools view /genome"*) gzip -cd "$(host_path "$3")" ;;
esac
HOOK
chmod +x "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

runs() { grep -c ' vcfanno -p ' "$FAKE_DOCKER_LOG" || true; }
# step NAME PASSES WHY: the step, as the disk of this round, starts vcfanno PASSES times.
step() {
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "$1" env ${NO_MEMO:+OG_CACHE_MEMO=off} "${SCRIPTS}/30-vcfanno.sh" sample1
  [ "$(runs)" = "$2" ] || fail "$1: vcfanno ran $(runs) times, want $2: $3"
  [ "$2" = 0 ] || output_lacks "$1" 'Skipping\. Delete the file'
  [ -e "$RUN" ] || [ -n "${NO_RECORD:-}" ] || fail "$1: no record of the tables"
}
# holds NAME TABLE...: the result has the scores of these tables and of no other.
holds() {
  local name=$1 got want
  shift
  got=$(gzip -cd "$OUT" | grep -v '^#' | grep -oE '[A-Za-z_0-9.]+\.gz' | sort | tr '\n' ' ') || true
  want=$(for f in "$@"; do echo "${f##*/}"; done | sort | tr '\n' ' ')
  [ "$got" = "$want" ] || fail "${name}: the result has the scores of '${got}', want '${want}'"
}
VERIFIED='^Verified: made from these inputs and settings, by content\.$'
NOT_READ='^Score tables not read again: each has the same size, time, first and last MiB '
READS='^The score tables are checked by content\. og reads each one whole the first time \([0-9.,]+ ?[KMG] together\)'
UNKNOWN='^NOTE: kept, inputs unknown: step 30 did not run\. .* nothing says which score tables it was made with\. To make this step and what reads it again \(it can take an hour\): '
# in_place FILE OFFSET TEXT: write TEXT there and put the time back.
in_place() {
  touch -r "$1" "${CASE_WORK}/time"
  printf '%s' "$3" | dd of="$1" bs=1 seek="$2" conv=notrunc 2> /dev/null
  touch -r "${CASE_WORK}/time" "$1"
}
# indexed NAME: the index beside the VEP file is of that file.
indexed() { [ "$(gzip -cd "${VEP}.tbi")" = "index of $(cksum < "$VEP")" ] || fail "$1: the index is not of ${VEP##*/}"; }
# differ NAME [REGEX]: the step stops on two VEP files that do not hold the same and leaves every file as it is.
differ() {
  local was
  was=$(cksum "${S}"/vep/*)
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$1" env ${NO_MEMO:+OG_CACHE_MEMO=off} "${SCRIPTS}/30-vcfanno.sh" sample1
  output_has "$1" "ERROR: ${2:-.*_vep\.vcf and .*_vep\.vcf\.gz do not hold the same }"
  [ "$(runs)" = 0 ] || fail "$1: annotated one of two different VEP files"
  [ "$(cksum "${S}"/vep/*)" = "$was" ] || fail "$1: a file in vep/ changed"
}
settle() { /bin/sleep 2.2; }   # og keeps a digest only of a file nothing touched for 2 s
no_notes() {
  local left
  left=$(find "$TMPDIR" -mindepth 1 -maxdepth 1 -name 'owngenome-notes.*')
  [ -z "$left" ] || fail "step 30 left its notes behind: ${left}"
}

install "$CADD" one
memo_disks "$CADD"
for disk in "${DISKS[@]}"; do
  NO_MEMO='' SKIP=$VERIFIED OTHER=$NOT_READ
  if [ "$disk" = off ]; then NO_MEMO=yes SKIP=$NOT_READ OTHER=$VERIFIED; fi
  t="30-${disk}"
  rm -rf "${S}/vep" "$T"
  mkdir -p "${S}/vep" "$T"
  install "$CADD" one
  install "$AM" one
  vep 100 > "${VEP%.gz}"
  settle

  step "${t}-first" 2 "there is no result"
  holds "${t}-first" "$CADD" "$AM"
  if [ -n "$NO_MEMO" ]; then
    output_lacks "${t}-first" "$READS"
    [ ! -e "${OUT}.ogkey" ] || fail "${t}: a receipt, so every table was read whole"
  else
    output_has "${t}-first" "$READS"
    [ -s "${OUT}.ogkey" ] && [ -s "${OUT}.tbi.ogkey" ] || fail "${t}: no receipt of the result"
  fi
  step "${t}-again" 0 "nothing changed"
  output_has "${t}-again" "$SKIP"
  output_lacks "${t}-again" "$OTHER"
  output_lacks "${t}-again" "$READS"

  install "$MASKED" one
  step "${t}-installed" 2 "a table was installed"
  holds "${t}-installed" "$CADD" "$AM" "$MASKED"
  step "${t}-installed-again" 0 "nothing changed"
  install "$RAW" raw
  step "${t}-raw" 2 "the raw scores are used when both are there"
  holds "${t}-raw" "$CADD" "$AM" "$RAW"
  rm "$RAW" "${RAW}.tbi" "$MASKED" "${MASKED}.tbi"
  step "${t}-removed" 2 "a table was removed"
  holds "${t}-removed" "$CADD" "$AM"
  install "$AM" two
  step "${t}-replaced" 2 "a table was replaced"
  in_place "$AM" 0 TWO
  step "${t}-start" 2 "the first bytes of a table changed"
  echo 'another index' > "${AM}.tbi"
  step "${t}-index" 2 "an index was replaced"
  in_place "$CADD" 1500000 edit
  if [ -n "$NO_MEMO" ]; then step "${t}-middle" 0 "size, time and ends are the same"; output_has "${t}-middle" "$NOT_READ"
  else step "${t}-middle" 2 "bytes in the middle of a table changed"; fi

  touch "$VEP"
  step "${t}-vep-time" 0 "the VEP output has another time"
  touch -t 203001010000 "${VEP%.gz}"
  step "${t}-plain-time" 0 "the plain VEP output has another time"
  ! grep -q 'vep\.vcf\.gz\.tmp' "$FAKE_DOCKER_LOG" || fail "${t}: the same VEP output was compressed again"
  vep 200 > "${VEP%.gz}"
  for time in 200001010000 203001010000; do
    touch -t "$time" "${VEP%.gz}"
    differ "${t}-differ-${time}"
  done
  rm "$VEP" "${VEP}.tbi"
  step "${t}-calls" 2 "the VEP output has other calls"
  indexed "${t}-calls"
  grep -q $'^chr20\t200\t' <<< "$(gzip -cd "$OUT")" || fail "${t}: the result does not hold the new calls"
  rm "${VEP%.gz}"
  step "${t}-calls-again" 0 "nothing changed"
  # A pipeline run publishes a VEP file and leaves the index of the one before, with a later time.
  vep 250 | gzip -c > "$VEP"
  touch -t 203001010000 "${VEP}.tbi"
  step "${t}-other-index" 2 "the VEP output has other calls"
  indexed "${t}-other-index"
  # The right index stays the same file, also when it is older than the VEP file.
  touch -t 200001010000 "${VEP}.tbi"
  step "${t}-index-time" 0 "the index has another time"
  [ -n "$(find "${VEP}.tbi" ! -newermt 2001-01-01)" ] || fail "${t}: the right index was written again"
  # Its content with a cut end, or not compressed, is not an index that a tool can open.
  for how in cut plain; do
    cp "${VEP}.tbi" "${CASE_WORK}/tbi"
    if [ "$how" = cut ]; then head -c -4 "${CASE_WORK}/tbi" > "${VEP}.tbi"; else gzip -cd "${CASE_WORK}/tbi" > "${VEP}.tbi"; fi
    step "${t}-index-${how}" 0 "the index is made again"
    gzip -t "${VEP}.tbi" || fail "${t}: a damaged index stays (${how})"
    indexed "${t}-index-${how}"
  done
  # Copies of one plain file have the same calls, also when bcftools writes a number in another way.
  rm "$VEP" "${VEP}.tbi"
  vep 260 | sed 's/GT[[:space:]]0\/1/GT:AF	0\/1:0.50/' > "${VEP%.gz}"
  grep -q '0\.50$' "${VEP%.gz}" || fail "the plain VEP file has no 0.50"
  step "${t}-number" 2 "the VEP output has other calls"
  step "${t}-number-again" 0 "the compressed file is the copy of the plain one"
  [ ! -e "${VEP}.tmp" ] || fail "${t}: the copy to compare with stays"
  # The same records in a compressed file with a damaged end, with the fields of CSQ in
  # another order, or with another ID, QUAL or INFO value: not the same file.
  cp "$VEP" "${CASE_WORK}/vep.gz"
  cp "${VEP%.gz}" "${CASE_WORK}/vep"
  head -c -4 "${CASE_WORK}/vep.gz" > "$VEP"
  differ "${t}-damaged" '.*_vep\.vcf\.gz is damaged'
  csq() { awk -v f="$1" '/^#CHROM/ { print "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: " f "\">" } { print }' "${CASE_WORK}/vep"; }
  csq 'Allele|IMPACT' > "${VEP%.gz}"
  csq 'IMPACT|Allele' | gzip -c > "$VEP"
  differ "${t}-csq-order"
  cp "${CASE_WORK}/vep" "${VEP%.gz}"
  for edit in 's/\t\.\tA\t/\trs1\tA\t/' 's/\t50\t/\t60\t/' 's/CSQ=/AF=1;CSQ=/'; do
    sed "$edit" "${CASE_WORK}/vep" | gzip -c > "$VEP"
    ! cmp -s <(gzip -cd "$VEP") "${CASE_WORK}/vep" || fail "the edit ${edit} changed nothing"
    differ "${t}-other-field"
  done
  cp "${CASE_WORK}/vep.gz" "$VEP"
  rm "${VEP%.gz}"
  rm "${VEP}.tbi"
  FAKE_FAIL_INDEX=yes run_rc "${t}-index-fails" env ${NO_MEMO:+OG_CACHE_MEMO=off} "${SCRIPTS}/30-vcfanno.sh" sample1
  [ "$RC" -ne 0 ] && [ ! -e "${VEP}.tbi" ] || fail "${t}: a failed index did not stop the step, or left an index"
  step "${t}-index-made" 0 "the index is there again"
  rm "${OUT}.tbi"
  step "${t}-no-index" 2 "the index of the result is gone"

  # A vcfanno that fails leaves no result, receipt or record.
  install "$AM" three
  FAKE_FAIL=yes run_rc "${t}-fails" env ${NO_MEMO:+OG_CACHE_MEMO=off} "${SCRIPTS}/30-vcfanno.sh" sample1
  [ "$RC" -ne 0 ] || fail "${t}: a failed vcfanno did not stop the step"
  [ -z "$(find "${S}/vep" -name '*_annotated*')" ] || fail "${t}: a failed vcfanno left $(find "${S}/vep" -name '*_annotated*')"
  no_notes
  step "${t}-after-failure" 2 "there is no result"

  # As the pipeline or an earlier release left it: no receipt and no record.
  rm -rf "${G}/.owngenome-upgrade" "${S}/.owngenome-upgrade" "$RUN" "${OUT}.ogkey" "${OUT}.tbi.ogkey"
  mkdir -p "${S}/clinical"
  for n in 1 2; do
    NO_RECORD=yes step "${t}-old-${n}" 0 "its calls are those of the VEP output"
    output_has "${t}-old-${n}" "$UNKNOWN"
    output_has "${t}-old-${n}" '30-vcfanno\.sh sample1 && .*23-clinical-filter\.sh sample1$'
    output_lacks "${t}-old-${n}" "$VERIFIED|$NOT_READ"
    [ ! -e "$RUN" ] || fail "${t}: a result with unknown tables got a record"
  done
  rmdir "${S}/clinical"
  NO_RECORD=yes step "${t}-old-3" 0 "its calls are those of the VEP output"
  c=$(sed -n 's/^NOTE: kept, inputs unknown.*(it can take an hour): //p' "${CASE_WORK}/${t}-old-3.out")
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "${t}-old-command" env -u GENOME_DIR ${NO_MEMO:+OG_CACHE_MEMO=off} bash -c "$c"
  [ "$(runs)" = 2 ] || fail "${t}: the printed command did not annotate again: ${c}"
  step "${t}-after-command" 0 "nothing changed"
  output_has "${t}-after-command" "$SKIP"
  rm -f "$RUN" "${OUT}.ogkey" "${OUT}.tbi.ogkey"
  vep 300 | gzip -c > "$VEP"
  step "${t}-old-other-calls" 2 "an old result of other calls does not stay"

  # No table at all.
  rm "$CADD" "${CADD}.tbi" "$AM" "${AM}.tbi"
  step "${t}-no-table" 0 "there is no table"
  output_has "${t}-no-table" 'Copying VEP output as-is'
  cmp "$VEP" "$OUT" || fail "${t}: the result is not the VEP output"
  step "${t}-no-table-again" 0 "nothing changed"
  output_has "${t}-no-table-again" "$VERIFIED"
  install "$CADD" one
  step "${t}-first-table" 1 "the first table was installed"
  holds "${t}-first-table" "$CADD"
  no_notes
done

if [ "${#DISKS[@]}" -gt 1 ]; then
  # Nobody can make a folder below a file, not even root.
  : > "${CASE_WORK}/file"
  export OG_CACHE_DIR="${CASE_WORK}/file/cache"
  install "$CADD" blocked
  step 30-blocked-replaced 1 "a table was replaced"
  [ ! -e "${OUT}.ogkey" ] || fail "a receipt where og cannot keep a digest"
  step 30-blocked-again 0 "nothing changed"
  output_has 30-blocked-again "$NOT_READ"
  unset OG_CACHE_DIR

  # og keeps the digest of CADD and not of AlphaMissense.
  cat > "${CASE_WORK}/og-some" <<OG
#!/usr/bin/env bash
case "\${1:-} \${2:-} \${3:-}" in "cache memo "*AlphaMissense*) exit 1 ;; esac
exec "${OG:-${REPO_ROOT}/bin/og}" "\$@"
OG
  chmod +x "${CASE_WORK}/og-some"
  export OG="${CASE_WORK}/og-some"
  install "$AM" one
  step 30-some-installed 2 "a table was installed"
  [ ! -e "${OUT}.ogkey" ] || fail "a receipt where og keeps no digest of one table"
  step 30-some-again 0 "nothing changed"
  output_has 30-some-again "$NOT_READ"
fi
echo "Step 30 skips only a result of these calls and score tables, and keeps an old one with a note."
