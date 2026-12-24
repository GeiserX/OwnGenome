#!/usr/bin/env bash
# Step 38: before somalier extract, each member's gVCF goes through
# scripts/lib/somalier-gvcf-sites.awk (reference blocks and records with a
# site's own two alleles only), and somalier extracts from that copy, not
# from the gVCF: somalier reads the first two AD values of any record with
# <*> at a site, and DeepVariant writes <*> on its calls of another ALT too.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS GLNEXUS_MEM=8
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/reference/somalier" "${GENOME_DIR}/family"
printf 'sites\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
printf 'sample\tsex\nparent1\tfemale\nparent2\tmale\nchild\tfemale\n' > "${GENOME_DIR}/family/pedigree.tsv"
for member in parent1 parent2 child; do
  seed_sample "$GENOME_DIR" "$member"
  seed_fixture_pair "$GENOME_DIR" "$member"
done
use_output_hook
cat > "${CASE_WORK}/family-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
if [ "${2:-}" = bash ] && [ "${3:-}" = /pgp-input-validation.sh ]; then
  shift 3
  fake_input_check "$@"
  exit
fi
case "$*" in
  *" glnexus_cli "*) printf 'BCF\n'; exit 0 ;;
  *"bcftools view -Oz -o /genome/family/family.new.vcf.gz "*)
    # A finished family VCF: a header and the BGZF end-of-file block.
    { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tparent1\tparent2\n' | gzip -c
      printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
    } > "$(host_path /genome/family/family.new.vcf.gz)"
    exit 0 ;;
  *"/somalier-gvcf-sites.awk"*)
    # The filtered gVCF ($3 after the _) and its index.
    while [ "$1" != _ ]; do shift; done
    printf '##fileformat=VCFv4.2\n' | gzip -c > "$(host_path "$4")"
    : > "$(host_path "$4").tbi"
    exit 0 ;;
  # Stop after the extracts: only their inputs matter here.
  *" somalier relate "*) exit 33 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/family-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/family-hook"

: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=33252012032 run_expect 33 family-somalier "${SCRIPTS}/38-family.sh" family
for member in parent1 parent2 child; do
  docker_log_has "/somalier-gvcf-sites\\.awk:ro .* _ /genome/reference/somalier/sites\\.hg38\\.vcf\\.gz /genome/[^ ]*/${member}\\.g\\.vcf\\.gz /genome/family/somalier/gvcf/${member}\\.g\\.vcf\\.gz" \
    "step 38 did not keep only reference blocks and site-allele records of ${member}'s gVCF for somalier"
  docker_log_has "somalier extract .* /genome/family/somalier/gvcf/${member}\\.g\\.vcf\\.gz *\$" \
    "step 38 ran somalier extract on ${member}'s gVCF instead of the filtered copy"
done
if awk '/somalier extract / && !/ \/genome\/family\/somalier\/gvcf\/[a-z0-9]+\.g\.vcf\.gz *$/ { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "step 38 ran somalier extract on a member's gVCF as it came"
fi

# --- FAMILY_IBD_ONLY and the relationship check ------------------------------------------
# A run whose check stops it (here the parents' samples swapped: every pair
# keeps its relatedness, the reads show the other sex) has already written
# its joint call. The shared segments alone must not publish results from it.
# og family runs for real; somalier relate's tables are written here.
F="${GENOME_DIR}/family"
PANEL="${GENOME_DIR}/reference/ancestry_fine/test"
mkdir -p "${PANEL}/panel" "${PANEL}/maps"
echo installed > "${PANEL}/panel/DONE"
export ANCESTRY_FINE_DIR="$PANEL"
printf 'sample\tsex\tfather\tmother\nparent1\tfemale\t.\t.\nparent2\tmale\t.\t.\nchild\tfemale\tparent2\tparent1\n' > "${F}/pedigree.tsv"
export SOMALIER_TABLES="${CASE_WORK}/somalier-tables"
mkdir -p "$SOMALIER_TABLES"
printf '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\nparent1\tchild\t0.5\t0\t4000\t5000\nparent2\tchild\t0.5\t0\t4000\t5000\nparent1\tparent2\t0.0\t600\t2000\t5000\n' > "${SOMALIER_TABLES}/family.pairs.tsv"
# samples P1_X_HET P1_Y P2_X_HET P2_Y: somalier's samples table for the parents' chrX and chrY
samples() {
  printf '#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n'
  printf 'family\tparent1\t30\t0.01\t350\t%s\t200\t40\t%s\nfamily\tparent2\t30\t0.01\t350\t%s\t200\t40\t%s\n' "$@"
  printf 'family\tchild\t30\t0.01\t350\t150\t200\t40\t0.1\n'
}
AS_DECLARED=(150 0.1 0 15) SWAPPED=(0 15 150 0.1)
cat > "${CASE_WORK}/check-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# kill_at POINT: with KILL_AT=POINT, the step dies here (kill -9), as when the machine goes down
kill_at() {
  [ "${KILL_AT:-}" = "$1" ] || return 0
  kill -9 "$(cat "${CASE_WORK}/step.pid")"
  exit 1
}
COMMAND="${*:2}"
# Who reads or writes the family folder holds its lock, and Exomiser, which works for minutes, does not.
LOCK="$(host_path /genome)/.og-family-lock.family"
case "$COMMAND" in
  "/pgp-bin/og exomiser "*|"analyse "*) [ ! -e "$LOCK" ] || echo "held: ${COMMAND}" >> "${CASE_WORK}/lock-wrong" ;;
  *) [ -d "$LOCK" ] || echo "not held: ${COMMAND}" >> "${CASE_WORK}/lock-wrong" ;;
esac
case "$COMMAND" in
  glnexus_cli*) [ -z "${FAIL_GLNEXUS:-}" ] || exit 42; kill_at glnexus ;;
  "bcftools view -Oz -o /genome/family/family.new.vcf.gz "*)
    [ "${KILL_AT:-}" != view ] || printf 'half' > "$(host_path /genome/family/family.new.vcf.gz)"
    kill_at view ;;
  "bcftools index "*" /genome/family/family.new.vcf.gz") kill_at index ;;
  "somalier extract "*) kill_at extract ;;
  "somalier relate "*)
    if [ "${KILL_AT:-}" = relate ]; then
      cp "${SOMALIER_TABLES}/family.pairs.tsv" "$(host_path /genome/family/somalier)/"
      head -n 1 "${SOMALIER_TABLES}/family.samples.tsv" > "$(host_path /genome/family/somalier)/family.samples.tsv"
    fi
    kill_at relate ;;
  "/pgp-bin/og family check "*) kill_at check; [ -z "${STOP_CHECK:-}" ] || exit "$STOP_CHECK" ;;
esac
case "${*:2}" in
  "/pgp-bin/og family check "*|"/pgp-bin/og family ibd "*|"/pgp-bin/og family prepare "*)
    shift
    mapped=()
    for a in "$@"; do
      k=""
      case "$a" in [A-Za-z0-9]*=/*) k="${a%%=*}=" a=${a#*=} ;; esac
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("${k}${h}"); else mapped+=("${k}${a}"); fi
    done
    rc=0
    "${mapped[@]}" || rc=$?
    case "$COMMAND" in
      "/pgp-bin/og family prepare "*) kill_at prepare ;;
      "/pgp-bin/og family check "*)   # what a run of step 38 does to the folder while step 48 checks it
        d=$(host_path /genome/family)
        case "${DURING_CHECK:-}" in
          tables) mv "${d}/somalier" "${d}/somalier.earlier" ;;
          call) cp "${d}/family.vcf.gz" "${d}/n" && echo more >> "${d}/n" && mv "${d}/n" "${d}/family.vcf.gz" ;;
          index) echo new > "${d}/n" && mv "${d}/n" "${d}/family.vcf.gz.tbi" ;;
          members|pedigree) echo >> "${d}/${DURING_CHECK}.tsv" ;;
        esac ;;
    esac
    exit "$rc" ;;
  "bcftools index "*" /genome/family/family.new.vcf.gz")
    [ -z "${STOP_AT_INDEX:-}" ] || exit 41
    echo index > "$(host_path /genome/family/family.new.vcf.gz).tbi"
    exit ;;
  "somalier relate "*)
    cp "${SOMALIER_TABLES}"/family.*.tsv "$(host_path /genome/family/somalier)/"
    exit ;;
  *'$2/family.vcf.gz'*)   # the panel's SNVs of the joint call: too few on every chromosome
    : > "$(host_path /genome/family/ibd)/chroms.txt"
    exit ;;
esac
exec "${CASE_WORK}/family-hook" "$@"
HOOK
chmod +x "${CASE_WORK}/check-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/check-hook" FAKE_DOCKER_MEM_BYTES=33252012032
# ibd_only CODE NAME: FAMILY_IBD_ONLY=true; on a refusal the earlier results stay as they were.
# A full run moves them to previous/, so each call puts one there first.
ibd_only() {
  : > "$FAKE_DOCKER_LOG"
  echo 'an earlier run' > "${F}/ibd_pairs.tsv"
  run_expect "$1" "$2" env FAMILY_IBD_ONLY=true "${SCRIPTS}/38-family.sh" family
  if [ "$1" -eq 0 ]; then
    docker_log_has 'og family ibd ' "$2: the shared segments did not run"
  else
    if grep -q 'og family ibd ' "$FAKE_DOCKER_LOG"; then fail "$2: the shared segments ran"; fi
    [ "$(cat "${F}/ibd_pairs.tsv")" = 'an earlier run' ] || fail "$2 changed the earlier ibd_pairs.tsv"
  fi
}
samples "${SWAPPED[@]}" > "${SOMALIER_TABLES}/family.samples.tsv"
# Couple tables of an earlier run: parent1 with parent2, and the child with a person outside the family
couple_table() { mkdir -p "${GENOME_DIR}/${1}/couple"; printf 'partner_a\tpartner_b\tgene\n%s\t%s\tCFTR\n' "$1" "$2" > "${GENOME_DIR}/${1}/couple/${1}_couple_carrier.tsv"; }
couple_table parent1 parent2; couple_table child outsider
run_expect 1 swap "${SCRIPTS}/38-family.sh" family
[ ! -e "${GENOME_DIR}/parent1/couple/parent1_couple_carrier.tsv" ] && [ -s "${GENOME_DIR}/parent1/couple.refused-family/parent1_couple_carrier.tsv" ] \
  || fail "the couple table of a refused family was not set aside"
[ -s "${GENOME_DIR}/child/couple/child_couple_carrier.tsv" ] || fail "a couple table with a person outside the family was moved"
grep -qF '**Refused.**' "${F}/family_report.md" || fail "the family report does not say that the check refused the family"
output_has swap 'parent2: declared male, but the reads look female; a sample swap with parent1'
[ -s "${F}/family.vcf.gz" ] || fail "the refused run left no joint call: this case no longer tests its reuse"
[ "$(awk -F'\t' '$2 == "mismatch"' "${F}/sex_check.tsv" 2>/dev/null | wc -l | tr -d ' ')" = 2 ] \
  || fail "the refused run did not keep its sex verdicts: $(cat "${F}/sex_check.tsv" 2>/dev/null)"
ibd_only 1 swap-ibd
output_has swap-ibd 'parent2: declared male, but the reads look female'
# Step 48 reads the same joint call: it stops too, and leaves an earlier ranking of the
# person's own VCF (no PED of a family) where it is
EX="${GENOME_DIR}/reference/exomiser-test"
mkdir -p "${EX}/1_hg38" "${EX}/1_phenotype" "${GENOME_DIR}/child/exomiser"
echo 'an earlier run' > "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv"
# exomiser NAME: step 48 on the family, with the exit code in RC
exomiser() {
  : > "$FAKE_DOCKER_LOG"
  run_rc "$1" env HPO=HP:0001250 EXOMISER_DATA="$EX" EXOMISER_FAMILY=family "${SCRIPTS}/48-exomiser.sh" child
}
exomiser swap-exomiser
expect_rc swap-exomiser 1
output_has swap-exomiser 'parent2: declared male, but the reads look female'
if grep -q 'og exomiser' "$FAKE_DOCKER_LOG"; then fail "step 48 ranked on a joint call the check refused"; fi
[ "$(cat "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv")" = 'an earlier run' ] || fail "step 48 removed its earlier result before the check"
[ ! -e "${GENOME_DIR}/child/exomiser.refused-family" ] || fail "step 48 moved a ranking of the person's own VCF"
# An empty PED is one person's run too (the pipeline publishes it so)
: > "${GENOME_DIR}/child/exomiser/child_exomiser.ped"
exomiser swap-exomiser-emptyped
[ -e "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv" ] || fail "step 48 moved a ranking with an empty PED"
# family_ranking TEXT: an earlier ranking of a family run
family_ranking() {
  echo "$1" > "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv"
  printf 'family\tchild\tparent2\tparent1\t2\t2\n' > "${GENOME_DIR}/child/exomiser/child_exomiser.ped"
  echo analysis > "${GENOME_DIR}/child/exomiser/child_analysis.yml"
}
ASIDE="${GENOME_DIR}/child/exomiser.refused-family"
# A ranking of an earlier family run is moved aside, out of the reports' folder; a later one replaces it
for text in 'family run 1' 'family run 2'; do
  family_ranking "$text"
  exomiser swap-exomiser-family
  expect_rc swap-exomiser-family 1
  output_has swap-exomiser-family 'The ranking of an earlier family run is now in .*/child/exomiser\.refused-family/'
  [ -z "$(ls -A "${GENOME_DIR}/child/exomiser")" ] || fail "a refused family's ranking is still there: $(ls "${GENOME_DIR}/child/exomiser")"
  [ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = "$text" ] || fail "the moved ranking is not '${text}'"
  [ -s "${ASIDE}/child_exomiser.ped" ] && [ -s "${ASIDE}/child_analysis.yml" ] || fail "the ranking was moved in part: $(ls "$ASIDE")"
done
# With nothing to move, the one moved before stays
exomiser swap-exomiser-none
expect_rc swap-exomiser-none 1
[ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = 'family run 2' ] || fail "a second refusal lost the moved ranking"
# A family run that stopped before its last part, the table of the top genes, left a PED, and maybe Exomiser's own
# variants.tsv: its files leave the reports' folder too, and the finished ranking moved before stays whole
for ranking in 'family run 2' none; do for part in terms.tsv variants.tsv; do
  [ "$ranking" != none ] || [ ! -e "$ASIDE" ] || mv "$ASIDE" "${CASE_WORK}/kept-aside"
  sep=_; [ "$part" != variants.tsv ] || sep=.
  family_ranking 'no ranking yet'
  mv "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv" "${GENOME_DIR}/child/exomiser/child_exomiser${sep}${part}"
  exomiser swap-exomiser-failed-run
  expect_rc swap-exomiser-failed-run 1
  [ -z "$(ls -A "${GENOME_DIR}/child/exomiser")" ] || fail "a failed family run's files are still there: $(ls "${GENOME_DIR}/child/exomiser")"
  [ -s "${ASIDE}.unfinished/child_exomiser${sep}${part}" ] || fail "the files of a failed family run are gone"
  output_has swap-exomiser-failed-run 'stopped before its ranking was complete: its files are now in .*/child/exomiser\.refused-family\.unfinished/'
  if [ "$ranking" = none ]; then [ ! -e "$ASIDE" ] || fail "a failed family run was kept as a ranking"
  else [ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = "$ranking" ] || fail "a failed family run with ${part} replaced the moved ranking"; fi
done; done
mv "${CASE_WORK}/kept-aside" "$ASIDE"
# A run that stopped before Exomiser's end leaves a PED and no table: it leaves
# the folder, and the complete ranking moved before stays. With a PED that names
# somebody outside the family only step 48 moves it, by the same rule.
for other in parent1 outsider; do
  printf 'family\tchild\tparent2\t%s\t2\t2\nfamily\t%s\t0\t0\t1\t1\n' "$other" "$other" > "${GENOME_DIR}/child/exomiser/child_exomiser.ped"
  exomiser "swap-exomiser-unfinished-${other}"
  expect_rc "swap-exomiser-unfinished-${other}" 1
  output_has "swap-exomiser-unfinished-${other}" 'stopped before its ranking was complete: its files are now in .*/child/exomiser\.refused-family\.unfinished/'
  [ -z "$(ls -A "${GENOME_DIR}/child/exomiser")" ] || fail "an unfinished ranking (${other}) is still there"
  [ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = 'family run 2' ] || fail "an unfinished ranking (${other}) replaced the complete one"
done
# A move that fails: the step says so, and the next refusal finishes it. The move renames
# three copies and then two folders.
mkdir -p "${CASE_WORK}/mv-stops"
cat > "${CASE_WORK}/mv-stops/mv" <<'MV'
#!/usr/bin/env bash
[ -s "${CASE_WORK:?}/mv-left" ] || exec "${REAL_MV:?}" "$@"
n=$(cat "${CASE_WORK}/mv-left")
[ "$n" -gt 0 ] || exit 1
echo $((n - 1)) > "${CASE_WORK}/mv-left"
exec "$REAL_MV" "$@"
MV
chmod +x "${CASE_WORK}/mv-stops/mv"
REAL_MV=$(command -v mv); export REAL_MV
stopped_move() {  # stopped_move NAME N: step 48 with an mv that fails after N calls
  echo "$2" > "${CASE_WORK}/mv-left"
  PATH="${CASE_WORK}/mv-stops:${PATH}" exomiser "$1"
  rm -f "${CASE_WORK}/mv-left"
  expect_rc "$1" 1
  output_has "$1" 'ERROR: could not move the files of the earlier family run'
}
for n in 0 1 2 3 4; do
  family_ranking "stopped at ${n}"
  stopped_move "stopped-move-${n}" "$n"
  exomiser "stopped-move-${n}-again"
  expect_rc "stopped-move-${n}-again" 1
  [ -z "$(ls -A "${GENOME_DIR}/child/exomiser")" ] || fail "stopped at ${n}: the ranking is still in the reports' folder: $(ls "${GENOME_DIR}/child/exomiser")"
  [ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = "stopped at ${n}" ] && [ -s "${ASIDE}/child_exomiser.ped" ] && [ -s "${ASIDE}/child_analysis.yml" ] \
    || fail "stopped at ${n}: the ranking was moved in part: $(ls "$ASIDE")"
done
# After such a stop, a ranking of the person's own VCF (the pipeline publishes it with an empty PED) is not moved
family_ranking 'stopped last'
stopped_move stopped-last 4
echo 'own ranking' > "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv"; : > "${GENOME_DIR}/child/exomiser/child_exomiser.ped"
exomiser stopped-last-own
[ "$(cat "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv")" = 'own ranking' ] || fail "a ranking of the person's own VCF was moved after a stopped move"
[ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = 'stopped last' ] || fail "the stopped move was not finished"
# A check that does not finish is no refusal: the ranking stays
family_ranking 'family run 3'
STOP_CHECK=125 exomiser stopped-exomiser
expect_rc stopped-exomiser 1
output_has stopped-exomiser 'the relationship check of .* did not finish \(exit 125'
[ "$(cat "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv")" = 'family run 3' ] || fail "a check that did not finish moved the ranking"
# A family folder that cannot be written: the message names that, not a failed check
if [ "$(id -u)" -ne 0 ]; then
  chmod 555 "$F"
  exomiser readonly-exomiser
  chmod 755 "$F"
  expect_rc readonly-exomiser 1
  output_has readonly-exomiser 'the relationship check writes relationships.tsv and sex_check.tsv in .*/family, which you cannot write to'
  output_lacks readonly-exomiser 'did not pass the relationship check'
  [ -e "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv" ] || fail "a folder that cannot be written moved the ranking"
fi
# A folder an older version left: no sex_check.tsv, and a relationships.tsv with every pair ok
rm -f "${F}/sex_check.tsv"
ibd_only 1 swap-ibd-old
output_has swap-ibd-old 'parent2: declared male, but the reads look female'
# Step 38 sets the family's ranking aside too, not only step 48
[ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = 'family run 3' ] || fail "step 38 refused the family and left its ranking"
# The pedigree changed to fit: the joint call was not checked, or reported, with it
cp "${F}/pedigree.tsv" "${CASE_WORK}/pedigree.tsv"
printf 'sample\tsex\tfather\tmother\nparent1\tmale\t.\t.\nparent2\tfemale\t.\t.\nchild\tfemale\tparent1\tparent2\n' > "${F}/pedigree.tsv"
# No verdict was made, so nobody's results move: not in step 38 and not in step 48
family_ranking 'before the change'; couple_table parent2 parent1
ibd_only 1 changed-ibd
output_has changed-ibd 'the pedigree changed for .* since'
exomiser changed-exomiser
expect_rc changed-exomiser 1
output_has changed-exomiser 'was not checked against the changed pedigree'
[ "$(cat "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv" 2>/dev/null)" = 'before the change' ] || fail "a changed pedigree moved the ranking, with no verdict made"
[ -s "${GENOME_DIR}/parent2/couple/parent2_couple_carrier.tsv" ] || fail "a changed pedigree moved the couple table, with no verdict made"
grep -qF '**Not checked.** The pedigree changed for' "${F}/family_report.md" || fail "the family report does not say that the pedigree changed: $(head -n 3 "${F}/family_report.md")"
rm -r "${GENOME_DIR}/parent2/couple"
cp "${CASE_WORK}/pedigree.tsv" "${F}/pedigree.tsv"
# The samples as declared: the shared segments run
samples "${AS_DECLARED[@]}" > "${F}/somalier/family.samples.tsv"
family_ranking 'family run 4'
exomiser ok-exomiser
output_has ok-exomiser 'parent2: sex ok'
docker_log_has 'og exomiser prepare ' 'step 48 did not go on after the family passed the check'
[ "$(cat "${ASIDE}/child_exomiser_top.tsv")" = 'family run 3' ] || fail "a good run touched the moved ranking"
if grep -q 'family run 4' "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv" 2>/dev/null; then fail "a good run left the ranking before it"; fi
docker_log_has 'og exomiser prepare .*/\.family-input\.[^/]*/family\.vcf\.gz ' "step 48 did not rank on its own link to the call"
# The check's container has the label of the family's lock. The ones after it do not: step 48 has given the lock back.
docker_log_has ' --label org\.owngenome\.lock=[^ ]*/\.og-family-lock\.family .*og family check ' "the check of step 48 has no label of the family's lock"
if grep -q 'org\.owngenome\.lock=.*og exomiser' "$FAKE_DOCKER_LOG"; then fail "step 48 ranked in a container with the label of a lock it no longer holds"; fi
no_copy() { [ -z "$(find "${GENOME_DIR}/child/exomiser" -name '.family-input*')" ] || fail "$1: step 48 left its links"; }
no_copy ok-exomiser
# While another step holds the family's folder, step 48 waits, and a stop leaves the lock to its owner
LOCK="${GENOME_DIR}/.og-family-lock.family"
mkdir "$LOCK"; echo $$ > "${LOCK}/pid"
: > "$FAKE_DOCKER_LOG"
HPO=HP:0001250 EXOMISER_DATA="$EX" EXOMISER_FAMILY=family "${SCRIPTS}/48-exomiser.sh" child > "${CASE_WORK}/waits.out" 2>&1 &
waiter=$!
for ((i = 0; i < 300; i++)); do ! grep -q 'Waiting for' "${CASE_WORK}/waits.out" || break; sleep 0.1; done
kill "$waiter"; wait "$waiter" || true
output_has waits 'Waiting for .*og-family-lock\.family'
if grep -q 'og family check' "$FAKE_DOCKER_LOG"; then fail "step 48 checked the family while another step held its folder"; fi
[ "$(cat "${LOCK}/pid")" = $$ ] || fail "a stopped step 48 took the lock away"
rm -r "$LOCK"
# Step 38 starts on the family while step 48 checks it, whatever the check said: no
# ranking, and the earlier one stays, because this is no refusal
cp -R "$F" "${CASE_WORK}/before"
rm -rf "$ASIDE"
for said in ok refused; do
  if [ "$said" = ok ]; then samples "${AS_DECLARED[@]}"; else samples "${SWAPPED[@]}"; fi > "${CASE_WORK}/before/somalier/family.samples.tsv"
  for what in tables call index members pedigree; do
    rm -rf "$F"; cp -R "${CASE_WORK}/before" "$F"
    family_ranking "before ${what}"
    DURING_CHECK=$what exomiser "during-${said}-${what}"
    expect_rc "during-${said}-${what}" 1
    output_has "during-${said}-${what}" 'step 38 is running on this family'
    if grep -q 'og exomiser' "$FAKE_DOCKER_LOG"; then fail "during-${said}-${what}: step 48 ranked"; fi
    [ "$(cat "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv")" = "before ${what}" ] || fail "during-${said}-${what}: the earlier ranking is gone"
    [ ! -e "$ASIDE" ] || fail "during-${said}-${what}: taken as a refusal"
    no_copy "during-${said}-${what}"
  done
done
# family.bcf goes only after the call and its index: with it, a run (of an earlier
# version too) stopped between the two; the same folder without it is ranked
samples "${AS_DECLARED[@]}" > "${CASE_WORK}/before/somalier/family.samples.tsv"
rm -rf "$F"; cp -R "${CASE_WORK}/before" "$F"
family_ranking 'before bcf'
echo bcf > "${F}/family.bcf"
exomiser with-bcf
expect_rc with-bcf 1
output_has with-bcf 'run scripts/38-family\.sh family again'
[ "$(cat "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv")" = 'before bcf' ] || fail "with-bcf: the earlier ranking is gone"
rm "${F}/family.bcf"
exomiser without-bcf
docker_log_has 'og exomiser prepare ' 'step 48 did not rank on a finished folder'
# No hard links here (another file system): a copy
mkdir -p "${CASE_WORK}/nolink"
printf '#!/bin/sh\nexit 1\n' > "${CASE_WORK}/nolink/ln"; chmod +x "${CASE_WORK}/nolink/ln"
PATH="${CASE_WORK}/nolink:${PATH}" exomiser no-links
docker_log_has 'og exomiser prepare .*/\.family-input\.' 'step 48 did not rank on a copy'
no_copy no-links
ibd_only 0 ok-ibd
output_has ok-ibd 'parent2: sex ok'
OTHER_MEMBERS='WARNING: .*family.vcf.gz holds the samples child,parent1,parent2, but members.tsv names'
if grep -qE -- "$OTHER_MEMBERS" "${CASE_WORK}/ok-ibd.out"; then fail "a normal run's joint call is called one of other members"; fi
# A copy of the folder may give every file another time, in any order: still no warning
cp -R "$F" "${CASE_WORK}/normal"
touch -t 202001010000 "${F}/family.vcf.gz" "${F}/family.vcf.gz.tbi"
ibd_only 0 copied-ibd
if grep -qE -- "$OTHER_MEMBERS" "${CASE_WORK}/copied-ibd.out"; then fail "a copied folder is called one of other members"; fi
# A folder an older version left when its joint call failed: the members and the
# pedigree are the new, shorter ones, the call and its tables the ones before
printf 'sample\tsex\tfather\tmother\nparent1\tfemale\t.\t.\nchild\tfemale\t.\tparent1\n' > "${F}/pedigree.tsv"
awk -F'\t' -v OFS='\t' '$1 == "parent2" { next } $1 == "child" { $3 = "" } { print }' "${F}/members.tsv" > "${CASE_WORK}/fewer.tsv"
cp "${CASE_WORK}/fewer.tsv" "${F}/members.tsv"
ibd_only 0 older-ibd
output_has older-ibd "${OTHER_MEMBERS} child,parent1"
output_has older-ibd 'Run step 38 again in full'
# Step 48 does not rank on it, and keeps the earlier ranking
family_ranking 'before other members'
exomiser older-exomiser
expect_rc older-exomiser 1
output_has older-exomiser 'Run step 38 again in full'
if grep -q 'og exomiser' "$FAKE_DOCKER_LOG"; then fail "older-exomiser: step 48 ranked on a call of other members"; fi
[ "$(cat "${GENOME_DIR}/child/exomiser/child_exomiser_top.tsv")" = 'before other members' ] || fail "older-exomiser: the earlier ranking is gone"
rm -rf "$F"
cp -R "${CASE_WORK}/normal" "$F"
# No somalier tables beside a joint call of this step: a run that stopped before the check
mv "${F}/somalier" "${CASE_WORK}/somalier.keep"
ibd_only 1 unchecked-ibd
output_has unchecked-ibd 'was never checked'
# A joint call this step did not make (no members.tsv): allowed, never called checked
rm -f "${F}/members.tsv"
ibd_only 0 own-ibd
output_has own-ibd 'WARNING: .*not checked'
# A new joint call never sits beside the somalier tables of the one before
mv "${CASE_WORK}/somalier.keep" "${F}/somalier"
cp "${F}/family.vcf.gz" "${CASE_WORK}/call.before"
echo 'index before' > "${F}/family.vcf.gz.tbi"
run_expect 41 killed env STOP_AT_INDEX=1 "${SCRIPTS}/38-family.sh" family
[ -z "$(find "$F" -maxdepth 1 -name '*.vcf.gz*')" ] || fail "a run that stopped before its index left a call"
P=$(dirname "$(grep -lx 'index before' "$F"/previous/*/family.vcf.gz.tbi)")
cmp "${CASE_WORK}/call.before" "${P}/family.vcf.gz" || fail "a run that stopped before its index lost the call before"
[ -z "$(find "$F" -name 'family.new*')" ] || fail "a run that stopped left its unfinished call"
[ ! -e "${F}/somalier/family.pairs.tsv" ] || fail "the somalier tables of the joint call before are beside the new one"

# --- a full run that does not finish ------------------------------------------------------
# It starts from a refused joint call (the parents' samples swapped), with the
# pedigree corrected to fit the data, or with a member left out: the old call
# and its tables must not pass under the new member list, wherever the run stops.
samples "${SWAPPED[@]}" > "${SOMALIER_TABLES}/family.samples.tsv"
run_expect 1 refused-again "${SCRIPTS}/38-family.sh" family
cp -R "$F" "${CASE_WORK}/refused"
rm -rf "${CASE_WORK}/refused/previous"   # so previous/ below holds only what the run under test moved
FITS='sample\tsex\tfather\tmother\nparent1\tmale\t.\t.\nparent2\tfemale\t.\t.\nchild\tfemale\tparent1\tparent2\n'
FEWER='sample\tsex\tfather\tmother\nparent1\tmale\t.\t.\nchild\tfemale\tparent1\t.\n'
# unfinished CODE NAME PEDIGREE [VAR=VALUE]: the refused folder, then a full run with PEDIGREE that ends with CODE
unfinished() {
  rm -rf "$F"
  cp -R "${CASE_WORK}/refused" "$F"
  # shellcheck disable=SC2059  # the pedigree is the format
  printf "$3" > "${F}/pedigree.tsv"
  # shellcheck disable=SC2016  # $$ and $0 belong to the inner bash
  run_expect "$1" "$2" env "${@:4}" bash -c 'echo "$$" > "${CASE_WORK}/step.pid"; exec "$0" family' "${SCRIPTS}/38-family.sh"
}
# never_checked NAME: the new call, whole or not there yet, is not used, and the
# call before is in previous/ with its own members and tables
never_checked() {
  ibd_only 1 "$1-ibd"
  output_has "$1-ibd" 'was never checked|which an earlier run of this step writes; it is not there'
  { cmp -s "${CASE_WORK}/refused/members.tsv" "${F}"/previous/*/members.tsv \
    && diff -r "${CASE_WORK}/refused/somalier" "${F}"/previous/*/somalier > /dev/null; } || fail "$1: the call before has not its own members and tables in previous/"
}
for at in glnexus view index extract relate; do
  unfinished 137 "killed-${at}" "$FITS" KILL_AT="$at"
  never_checked "killed-${at}"
done
unfinished 42 failed-glnexus "$FITS" FAIL_GLNEXUS=1
never_checked failed-glnexus
unfinished 42 failed-fewer "$FEWER" FAIL_GLNEXUS=1
never_checked failed-fewer
# Killed while og family prepare works, or refused by it: nothing changed, the call before keeps its members and tables
unfinished 137 killed-prepare "$FITS" KILL_AT=prepare
diff -r "${CASE_WORK}/refused/somalier" "${F}/somalier" || fail "killed-prepare: the somalier tables changed"
cmp "${CASE_WORK}/refused/members.tsv" "${F}/members.tsv" || fail "killed-prepare: members.tsv changed"
unfinished 2 failed-prepare 'sample\tsex\tfather\tmother\nparent1\tfemale\t.\t.\nparent2\tmale\t.\t.\nchild\tboy\tparent2\tparent1\n'
diff -r "${CASE_WORK}/refused/somalier" "${F}/somalier" || fail "failed-prepare: the somalier tables changed"
cmp "${CASE_WORK}/refused/members.tsv" "${F}/members.tsv" || fail "failed-prepare: members.tsv changed"
cp "${CASE_WORK}/pedigree.tsv" "${F}/pedigree.tsv"
ibd_only 1 failed-prepare-ibd
output_has failed-prepare-ibd 'parent2: declared male, but the reads look female'
# Killed once its own tables are whole, before its check: the recheck is that check
unfinished 137 killed-check "$FITS" KILL_AT=check
ibd_only 0 killed-check-ibd
output_has killed-check-ibd 'parent2: sex ok'
# A run that finishes its tables leaves none of the call before
{ [ "$(grep -c . "${F}/members.tsv")" -eq 4 ] && ! cmp -s "${CASE_WORK}/refused/members.tsv" "${F}/members.tsv"; } || fail "killed-check: members.tsv is not the new run's"

[ ! -e "${CASE_WORK}/lock-wrong" ] || fail "the family's lock: $(head -n 3 "${CASE_WORK}/lock-wrong")"
[ ! -e "$LOCK" ] || fail "a step left the family's lock"
echo "somalier reads the filtered gVCFs; a refused or unchecked joint call gives no shared segments and no family ranking: PASS"
