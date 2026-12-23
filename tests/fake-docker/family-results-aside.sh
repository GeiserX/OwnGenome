#!/usr/bin/env bash
# A refused family's earlier results leave the folders the reports read
# (family_results_aside of scripts/lib/family-check.sh). The ranking or couple
# table set aside before is replaced only by a complete one, and a move that is
# interrupted before any of its commands is finished by the next refusal, and by
# the next normal run of step 48 before it removes the files in exomiser/.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" PGP_ROOT=$REPO_ROOT OG_IMAGE=none
F="${GENOME_DIR}/family" C="${GENOME_DIR}/child"
# shellcheck source=../../scripts/lib/family-check.sh
. "${SCRIPTS}/lib/family-check.sh"

# put KIND TEXT: a complete result of a family run
put() {
  mkdir -p "${C}/$1"
  if [ "$1" = couple ]; then
    printf 'gene\tpartner_a\tpartner_b\n%s\tchild\tparent1\n' "$2" > "${C}/couple/child_couple_carrier.tsv"
  else
    unfinished "$2"
    echo "variants $2" > "${C}/exomiser/child_exomiser.variants.tsv"
    echo "$2" > "${C}/exomiser/child_exomiser_top.tsv"
    echo "words $2" > "${C}/exomiser/child_exomiser.txt"
  fi
}
# unfinished TEXT: what og exomiser prepare leaves when Exomiser stops
unfinished() {
  mkdir -p "${C}/exomiser"
  printf 'family\tchild\tparent1\t0\t2\t2\n' > "${C}/exomiser/child_exomiser.ped"
  echo "terms $1" > "${C}/exomiser/child_exomiser_terms.tsv"
  echo "analysis $1" > "${C}/exomiser/child_analysis.yml"
}
reset() {
  rm -rf "${GENOME_DIR:?}"
  mkdir -p "$F" "$C"
  printf 'sample\tsequenced\nchild\tyes\nparent1\tyes\n' > "${F}/members.tsv"
}
# own_run: step 48 on the person's own VCF. It stops at the first tool, after it removed the files of the run before.
own_run() {
  seed_reference "$GENOME_DIR"
  mkdir -p "${C}/vcf" "${GENOME_DIR}/reference/exomiser-test/1_hg38" "${GENOME_DIR}/reference/exomiser-test/1_phenotype"
  : > "${C}/vcf/child.vcf.gz"
  run_rc own-run env -u OG_IMAGE HPO=HP:0001250 EXOMISER_DATA="${GENOME_DIR}/reference/exomiser-test" "${SCRIPTS}/48-exomiser.sh" child
  [ ! -e "${C}/exomiser/child_exomiser_top.tsv" ] || fail "step 48 did not get to the removal of the old files: $(cat "${CASE_WORK}/own-run.out" 2>/dev/null)"
}
# whole KIND FOLDER: the TEXT of a complete result in FOLDER, nothing otherwise
whole() {
  local text
  if [ "$1" = couple ]; then
    [ ! -s "$2/child_couple_carrier.tsv" ] || awk -F'\t' 'NR == 2 { print $1 }' "$2/child_couple_carrier.tsv"
    return 0
  fi
  [ -s "$2/child_exomiser_top.tsv" ] && [ -s "$2/child_exomiser.ped" ] || return 0
  text=$(cat "$2/child_exomiser_top.tsv")
  if [ "$(cat "$2/child_exomiser.variants.tsv" "$2/child_exomiser.txt" "$2/child_exomiser_terms.tsv" "$2/child_analysis.yml" 2>/dev/null)" \
       = "$(printf 'variants %s\nwords %s\nterms %s\nanalysis %s' "$text" "$text" "$text" "$text")" ]; then echo "$text"; fi
}
top() { if [ "$1" = couple ]; then echo child_couple_carrier.tsv; else echo child_exomiser_top.tsv; fi; }
aside() { family_results_aside "$F" > "${CASE_WORK}/out" 2>&1; }
# stopped N: the same call, killed before its Nth command that changes a file. Returns 99 then.
stopped() (
  n=0 last=$1
  step() { n=$((n + 1)); [ "$n" -lt "$last" ] || exit 99; command "$@"; }
  mv() { step mv "$@"; }; cp() { step cp "$@"; }
  rm() { step rm "$@"; }; mkdir() { step mkdir "$@"; }
  family_results_aside "$F" > "${CASE_WORK}/out" 2>&1
)

bad=0
wrong() { echo "WRONG: $*" >&2; bad=1; }

for kind in exomiser couple; do
  A="${C}/${kind}.refused-family"
  # A first result, and a later complete one that replaces it
  reset
  for text in one two; do
    put "$kind" "$text"
    aside || wrong "${kind}: the move failed"
    [ -z "$(ls -A "${C}/${kind}")" ] || wrong "${kind} ${text}: files stayed in ${kind}/: $(ls "${C}/${kind}")"
    [ "$(whole "$kind" "$A")" = "$text" ] || wrong "${kind}: ${text} is not whole in ${A##*/}/"
  done
  [ "$(ls -d "${C}/${kind}"*)" = "$(printf '%s\n' "${C}/${kind}" "$A")" ] || wrong "${kind}: folders were left: $(ls "$C")"

  # An unfinished one leaves too, and the complete one stays as it was
  if [ "$kind" = exomiser ]; then unfinished three; else : > "${C}/couple/child_couple_carrier.tsv"; fi
  aside || wrong "${kind}: the move of an unfinished result failed"
  [ -z "$(ls -A "${C}/${kind}")" ] || wrong "${kind}: an unfinished result stayed in ${kind}/"
  [ "$(whole "$kind" "$A")" = two ] || wrong "${kind}: an unfinished result replaced the complete one"
  [ -n "$(ls -A "${A}.unfinished" 2>/dev/null)" ] || wrong "${kind}: the unfinished files are not in ${A##*/}.unfinished/"

  # Interrupted before each command, with and without a result set aside before
  for before in none old; do
    for state in complete unfinished; do
      [ "$kind-$state" != couple-unfinished ] || continue
      n=0 rc=99
      while [ "$rc" -eq 99 ]; do
        n=$((n + 1))
        [ "$n" -lt 60 ] || fail "the move never ended"
        reset
        [ "$before" = none ] || { put "$kind" old; aside; }
        if [ "$state" = complete ]; then put "$kind" new; want=new
        else unfinished new; want=$([ "$before" = none ] || echo old); fi
        rc=0; stopped "$n" || rc=$?
        at="${kind}, ${before} before, ${state}, stopped before command ${n}"
        found=$(for d in "${C}/${kind}" "$A" "${A}.new" "${A}.old"; do whole "$kind" "$d"; done)
        [ -z "$want" ] || grep -qx "$want" <<<"$found" || wrong "${at}: no complete '${want}' anywhere"
        if [ "$kind" = exomiser ] && [ -e "${C}/exomiser/$(top "$kind")" ] && [ ! -s "${C}/exomiser/child_exomiser.ped" ]; then
          wrong "${at}: the ranking is still shown, and no PED says whose it is"
        fi
        aside || wrong "${at}: the next refusal failed"
        [ -z "$(ls -A "${C}/${kind}")" ] || wrong "${at}: after the next refusal ${kind}/ holds $(ls "${C}/${kind}")"
        [ "$(whole "$kind" "$A")" = "$want" ] || wrong "${at}: after the next refusal '${want}' is not whole in ${A##*/}/"
        [ ! -e "${A}.new" ] && [ ! -e "${A}.old" ] || wrong "${at}: a folder of the move was left"
      done
      [ "$rc" -eq 0 ] || wrong "${at}: exit ${rc}"
      [ "$n" -gt 2 ] || fail "${kind} ${before} ${state}: the move was never interrupted"
      echo "${kind}, ${before} before, ${state}: interrupted at $((n - 1)) places"
    done
  done
done

# The next run after a stop is not a refusal but a normal run of step 48
for before in none old; do
  n=0 rc=99 begun=0
  while [ "$rc" -eq 99 ]; do
    n=$((n + 1)) A="${C}/exomiser.refused-family"
    reset
    [ "$before" = none ] || { put exomiser old; aside; }
    put exomiser new
    rc=0; stopped "$n" || rc=$?
    # Before its first folder the move has not begun: the run then replaces the files as it always does
    want=$([ "$before" = none ] || echo old)
    if [ -e "${A}.new" ] || [ -e "${A}.old" ] || [ "$(whole exomiser "$A")" = new ]; then want=new begun=$((begun + 1)); fi
    own_run
    [ "$(whole exomiser "$A")" = "$want" ] || wrong "normal run, ${before} before, stopped before command ${n}: '${want}' is not whole in ${A##*/}/"
    [ ! -e "${A}.new" ] && [ ! -e "${A}.old" ] || wrong "normal run, ${before} before, stopped before command ${n}: a folder of the move was left"
  done
  [ $((n - begun)) -le 1 ] || wrong "normal run, ${before} before: $((n - begun)) stops left no trace"
  echo "normal run, ${before} before: interrupted at $((n - 1)) places"
done
[ "$bad" -eq 0 ] || fail "see WRONG above"
