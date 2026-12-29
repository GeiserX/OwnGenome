#!/usr/bin/env bash
# Strelka2 (03c), Manta (04) and GRIDSS (04b) work in a run folder that they can
# go on from. For 03c and 04:
# - an interrupted run is resumed, and not configured again;
# - it is not resumed after the BAM changed, nor when the same bytes are now read at
#   another path in the container: the workspace names the paths. GENOME_DIR may move;
# - a finished workflow is never resumed: it writes nothing again, so a result that
#   was changed or lost would stay lost;
# - a reference replaced between the configuration and the run stops the step with
#   exit 2 before the workflow runs, and the next run configures again;
# - a run of 04 that was stopped before the conversion only converts. A file under
#   the converted name goes to previous/ when another program wrote it, when it or
#   its index was changed, or when its receipt is damaged. The file that the step
#   wrote itself, with an older og, is only replaced.
# For 04b:
# - GRIDSS gets the reference's dictionary under the name it reads. No other step
#   calls again because of that copy, and a wrong dictionary stops the step;
#   Two dictionaries with the same names and lengths and another M5 stop it too, and
#   one that changes while GRIDSS runs gives exit 2 and no result;
# - the index that GRIDSS writes beside its VCF is part of its result;
# - a run that was stopped goes on from its work files, unless the BAM changed;
# - a blacklist that appears calls again.
REPO_ROOT=${REPO_ROOT:?}
export GRIDSS_MIN_MEM_GB=8
seed_classic_index() { local e; for e in amb ann bwt pac sa; do : > "$1/reference/GRCh38_no_alt_analysis_set.fasta.${e}"; done; }
# The dictionary of the loop's reference lists its four contigs.
seed_run_folders() {
  seed_classic_index "$G"
  { printf '@HD\tVN:1.6\n'; awk -F'\t' '{ print "@SQ\tSN:" $1 "\tLN:" $2 }' "${REF}.fasta.fai"; } > "${REF}.dict"
  printf 'chr1\t0\t10\n' > "${G}/reference/ENCFF356LFX.bed"
}
# The fake tools, the reference and the functions of that file, without its loop.
SPECS=()
# shellcheck source=cache-keys-step-skips.sh
. "${REPO_ROOT}/tests/fake-docker/cache-keys-step-skips.sh"

# Where og keeps no digest a skip rests on the BAM's mark, which it records only
# when nothing touched the BAM for 2 s. Both answers are right here.
SKIPPED="$VERIFIED|$NOT_READ" OLD_RECORD=none
NO_MEMO=yes
/bin/sleep 2.2
for spec in \
  '03c-strelka2-germline|/vcf_strelka2/runWorkflow.py |vcf_strelka2/results/variants/variants' \
  '04-manta|/manta/runWorkflow.py |manta/results/variants/diploidSV.raw'; do
  IFS='|' read -r STEP CALL OUT <<< "$spec"
  s=${STEP%%-*} VCF="${G}/sample1/${OUT}.vcf.gz" D="${G}/sample1/${OUT%%/*}" SEX=
  configured() { ran ' --runDir '; }
  stopped() { : > "$FAKE_DOCKER_LOG"; FAKE_STOP=1 run_rc "$1" env OG_CACHE_MEMO=off "${SCRIPTS}/${STEP}.sh" sample1; [ "$RC" -ne 0 ] || fail "$1: a stopped workflow passed"; }

  rm -rf "$D"
  stopped "${s}-stopped"
  called "${s}-resumed"
  output_has "${s}-resumed" 'Found an unfinished .* run in .*; resuming it'
  ! configured || fail "${s}: an interrupted run was configured again"
  kept "${s}-resumed-again" "$SKIPPED"

  rm -rf "$D"
  stopped "${s}-stopped-2"
  in_place "$BAM" 1500000 "x${s}"
  called "${s}-other-bam"
  configured || fail "${s}: a run configured on another BAM was resumed"

  rm -rf "$D"
  stopped "${s}-stopped-3"
  mv "$G" "${CASE_WORK}/moved"
  GENOME_DIR="${CASE_WORK}/moved" called "${s}-moved"
  mv "${CASE_WORK}/moved" "$G"
  ! configured || fail "${s}: an interrupted run was configured again after GENOME_DIR moved"
  cp -Rp "${G}/sample1/aligned" "${G}/sample1/aligned2"
  cp -Rp "${G}/reference" "${G}/reference2"
  printf 'regions' | tee "${G}/regions.bed.gz" > "${G}/regions2.bed.gz"
  printf 'TBI\001' | tee "${G}/regions.bed.gz.tbi" > "${G}/regions2.bed.gz.tbi"
  export MANTA_CALL_REGIONS="${G}/regions.bed.gz"   # Strelka2 takes none
  for move in "ALIGN_DIR=aligned2" "REF_FASTA=${G}/reference2/${REF##*/}.fasta" "MANTA_CALL_REGIONS=${G}/regions2.bed.gz"; do
    [ "$s" = 04 ] || [ "${move%%=*}" != MANTA_CALL_REGIONS ] || continue
    t="${s}-${move%%=*}"
    rm -rf "$D"
    stopped "${t}-stopped"
    (export "${move?}"; called "${t}-other-path") || exit 1
    configured || fail "${t}: a run that reads the files at the path of before was resumed"
    ran ' --(bam|referenceFasta|callRegions) /genome/(sample1/aligned2/|reference2/|regions2\.bed\.gz )' || fail "${t}: not configured with ${move}"
    kept "${t}-finished" "$SKIPPED"
  done
  unset MANTA_CALL_REGIONS
  rm -rf "${G}/sample1/aligned2" "${G}/reference2"
  step "${s}-without-regions"

  for how in changed lost; do
    if [ "$how" = changed ]; then printf 'x' >> "$VCF"; else rm -f "$VCF"; fi
    called "${s}-${how}"
    configured || fail "${s}: a finished workflow was resumed after its result was ${how}"
    gzip -t "$VCF" 2> /dev/null || fail "${s}: no new result after the old one was ${how}"
    kept "${s}-${how}-again" "$SKIPPED"
  done

  # The first seal of a run is that of the configured folder.
  cat > "${CASE_WORK}/og-swap" <<OG
#!/usr/bin/env bash
"${OG_REAL}" "\$@" || exit
[ "\$1 \$2" != "cache seal" ] || [ ! -e "${CASE_WORK}/swap" ] || { rm -f "${CASE_WORK}/swap"; printf %s "$s" | dd of="${REF}.fasta" bs=1 seek=2000 conv=notrunc 2> /dev/null; }
OG
  chmod +x "${CASE_WORK}/og-swap"
  rm -rf "$D"
  : > "${CASE_WORK}/swap"
  : > "$FAKE_DOCKER_LOG"
  run_expect 2 "${s}-swap" env OG="${CASE_WORK}/og-swap" OG_CACHE_MEMO=off "${SCRIPTS}/${STEP}.sh" sample1
  [ ! -e "${CASE_WORK}/swap" ] || fail "${s}: the reference was not replaced"
  ! ran "$CALL" || fail "${s}: a workflow configured on another reference ran"
  called "${s}-after-swap"
  configured || fail "${s}: the workflow of the reference before was resumed"
done

# Step 04 with its calls sealed and the conversion not done, and with a file of
# another program under the converted name.
DIPLOID="${D}/results/variants/diploidSV.vcf.gz"
rm -f "$DIPLOID" "${DIPLOID}.tbi" "${DIPLOID}.ogkey"
kept manta-convert 'converting the inversions only'
[ -s "$DIPLOID" ] && [ -s "${DIPLOID}.ogkey" ] || fail "step 04 did not finish the conversion"
echo 'of the pipeline' | gzip -c > "$DIPLOID"
kept manta-other-file 'It was moved to .*/previous/'
[ "$(gzip -cd "${G}"/sample1/previous/*/diploidSV.vcf.gz)" = 'of the pipeline' ] || fail "step 04 wrote over a file that it did not make"
cmp "$DIPLOID" "${D}/results/variants/diploidSV.raw.vcf.gz" || fail "step 04 did not convert its calls again"

# older_og: the converted file as a run with another og left it.
cat > "${CASE_WORK}/og-older" <<OG
#!/usr/bin/env bash
args=()
for a; do if [ "\$a" = --og ]; then args+=(--param og=older); else args+=("\$a"); fi; done
exec "${OG_REAL}" "\${args[@]}"
OG
chmod +x "${CASE_WORK}/og-older"
aside() { find "${G}/sample1/previous" -name 'diploidSV.vcf.gz' | wc -l | tr -d ' '; }
older_og() {
  rm -f "$DIPLOID" "${DIPLOID}.tbi" "${DIPLOID}.ogkey" "${DIPLOID}.tbi.ogkey"
  OG="${CASE_WORK}/og-older" kept "manta-older-og-$1" 'converting the inversions only'
  [ -s "${DIPLOID}.ogkey" ] && [ -s "${DIPLOID}.tbi.ogkey" ] || fail "$1: the older og left no receipts"
}
older_og ours
n=$(aside)
kept manta-ours 'converting the inversions only'
output_lacks manta-ours 'previous/'
[ "$(aside)" -eq "$n" ] || fail "step 04 kept its own older file in previous/"
for what in file index receipt; do
  older_og "$what"
  case "$what" in
    file) printf 'x' >> "$DIPLOID" ;;
    index) printf 'x' >> "${DIPLOID}.tbi" ;;
    # One field: the digests in it are still those of the file.
    receipt) sed 's/"step": "04"/"step": "40"/' "${DIPLOID}.ogkey" > "${CASE_WORK}/ogkey"; ! cmp -s "${CASE_WORK}/ogkey" "${DIPLOID}.ogkey" || fail "the receipt was not changed"
      cp "${CASE_WORK}/ogkey" "${DIPLOID}.ogkey" ;;
  esac
  sum=$(cat "$DIPLOID" "${DIPLOID}.tbi" | cksum) n=$(aside)
  kept "manta-changed-${what}" 'It was moved to .*/previous/'
  [ "$(aside)" -eq "$((n + 1))" ] || fail "step 04 replaced a file whose ${what} was changed"
  to=$(sed -n 's/^NOTE: .* It was moved to \(.*\)\/; delete it .*/\1/p' "${CASE_WORK}/manta-changed-${what}.out")
  [ "$(cat "${to}/diploidSV.vcf.gz" "${to}/diploidSV.vcf.gz.tbi" | cksum)" = "$sum" ] || fail "the file with a changed ${what} is not whole in previous/"
  kept "manta-changed-${what}-again" "$SKIPPED"
done

# --- GRIDSS ---
CALL=' gridss -r ' D="${G}/sample1/sv_gridss"
VCF="${D}/sample1_gridss.vcf.gz" RUN="${D}/sample1.run"
rm -rf "$D" "${REF}.fasta.dict"
STEP=03c-strelka2-germline
step dict-other-step
STEP=04b-gridss
called gridss-dict
cmp "${REF}.dict" "${REF}.fasta.dict" || fail "GRIDSS did not get the reference's dictionary under the name it reads"
STEP=03c-strelka2-germline kept dict-other-step-again "$SKIPPED"
STEP=04b-gridss kept gridss-dict-again "$SKIPPED"
[ -s "${VCF}.tbi" ] || fail "step 04b lost the index that GRIDSS wrote"
rm -f "${VCF}.tbi"
called gridss-index-gone "the index is gone"
# stops NAME: a wrong dictionary stops the step before GRIDSS starts.
stops() {
  rm -rf "$D"; : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$1" env OG_CACHE_MEMO=off "${SCRIPTS}/${STEP}.sh" sample1
  output_has "$1" "$2"
  ! ran "$CALL" || fail "$1: GRIDSS ran"
}
printf '@SQ\tSN:chr1\tLN:5\n' > "${REF}.fasta.dict"
stops gridss-wrong-dict 'ERROR: .*\.fasta\.dict does not list the sequences of '
rm -f "${REF}.fasta.dict"
mv "${REF}.dict" "${CASE_WORK}/dict"
stops gridss-no-dict 'ERROR: Reference dictionary not found: '
mv "${CASE_WORK}/dict" "${REF}.dict"
# m5 DIGEST: the dictionary of the reference with this M5 on each sequence.
m5() { awk -v d="$1" '/^@SQ/ { $0 = $0 "\tM5:" d } { print }' "${CASE_WORK}/dict"; }
cp -p "${REF}.dict" "${CASE_WORK}/dict"
m5 0123456789abcdef0123456789abcdef > "${REF}.dict"
m5 0123456789abcdef0123456789abcde0 > "${REF}.fasta.dict"
stops gridss-other-m5 'ERROR: .*\.dict and .*\.fasta\.dict are of two references: chr1 has another M5'
m5 0123456789ABCDEF0123456789ABCDEF > "${REF}.fasta.dict"
called gridss-same-m5
cp "${CASE_WORK}/dict" "${REF}.fasta.dict"
called gridss-one-m5
mv "${CASE_WORK}/dict" "${REF}.dict"
rm -f "${REF}.fasta.dict"

# GRIDSS stops half way: it wrote work files and no VCF.
cat > "${CASE_WORK}/gridss-hook" <<'HOOK'
#!/usr/bin/env bash
case " ${*:2} " in
  *" gridss -r "*)
    w="${GENOME_DIR}/sample1/sv_gridss/work"
    [ ! -e "${w}/part" ] || : > "${CASE_WORK}/went-on"
    mkdir -p "$w"; : > "${w}/part"
    [ -z "${FAKE_DICT:-}" ] || printf '@CO\tother\n' >> "$FAKE_DICT"
    [ -z "${FAKE_STOP:-}" ] || exit 137 ;;
esac
exec "${CASE_WORK}/caller-hook" "$@"
HOOK
chmod +x "${CASE_WORK}/gridss-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/gridss-hook"
stopped gridss-stopped
[ -s "${RUN}.part" ] || fail "a stopped GRIDSS left no mark of an unfinished run"
rm -f "${CASE_WORK}/went-on"
called gridss-goes-on
[ -e "${CASE_WORK}/went-on" ] || fail "GRIDSS did not go on from the work files of the same run"
if [ -e "${D}/work" ] || [ -e "${RUN}.part" ]; then fail "step 04b left the work files of a finished run"; fi
rm -rf "$D"
stopped gridss-stopped-2
in_place "$BAM" 1500000 other
rm -f "${CASE_WORK}/went-on"
called gridss-other-bam
[ ! -e "${CASE_WORK}/went-on" ] || fail "GRIDSS went on from the work files of another BAM"

rm -rf "$D"
FAKE_DICT="${REF}.fasta.dict" run_expect 2 gridss-dict-changes env OG_CACHE_MEMO=off "${SCRIPTS}/${STEP}.sh" sample1
[ -z "$(find "$D" -name 'sample1_gridss*')" ] || fail "calls made while a dictionary changed were kept: $(find "$D" -name 'sample1_gridss*')"
rm -f "${REF}.fasta.dict"
called gridss-after-dict

printf 'chr1\t0\t20\n' > "${G}/reference/ENCFF356LFX.bed"
called gridss-blacklist "the blacklist changed"
ran ' -b /genome/reference/ENCFF356LFX\.bed ' || fail "GRIDSS did not get the blacklist"

echo "03c, 04 and 04b skip on a receipt, go on only from an unfinished run of the same files, and never from a finished one."
