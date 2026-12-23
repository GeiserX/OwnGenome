#!/usr/bin/env bash
# run-all.sh with FAMILIES=<families file>: the file says who is related to
# whom, and run-all.sh runs the family steps when their members are ready.
#   1. partner_x of family_b (tests/fixtures/families/two_families.tsv) runs
#      first: og family plan writes GENOME_DIR/family_b/family_plan.tsv,
#      and steps 38 and 39 are recorded as skipped, waiting for partner_y's
#      gVCF; neither script runs;
#   2. partner_y runs next: both members have a gVCF and ClinVar hits, so
#      step 38 (38-family.sh family_b <file>) and step 39 run, and both are
#      recorded ok;
#   2b. partner_y again with a plan that cannot be written: steps 38 and 39
#      are recorded as skipped, and the older plan, which says runs, is
#      never acted on;
#   2c. partner_y again with a step 38 that fails: step 39 does not start, is
#      recorded as skipped with that reason, and the run exits 1;
#   2d. a step 38 the plan leaves waiting has no check to wait for: step 39
#      runs as before;
#   3. partner_x again with the sex the file contradicts: exit 2 before
#      nextflow starts;
#   4. the real 39-couple.sh given the families file writes family_b's own
#      rows to GENOME_DIR/family_b/pedigree.tsv and hands that file, not the
#      two-family one, to og couple screen.
# run-all.sh runs from a copy of the repository whose 38-family.sh and
# 39-couple.sh only log their arguments; og family runs for real (bin/og, the
# host build), through a hook on the fake docker.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
seed_reference "$G"
seed_clinvar "$G"
FAMS="${CASE_WORK}/families.tsv"  # outside GENOME_DIR, as a user may keep it
cp "${REPO_ROOT}/tests/fixtures/families/two_families.tsv" "$FAMS"

# The copy: tracked and new files, with the two family scripts logging their arguments.
R="${CASE_WORK}/repo"
mkdir -p "$R"
(cd "$REPO_ROOT" && git ls-files -z -co --exclude-standard | tar --null -T - -cf -) | tar -xf - -C "$R"
# og family plans the family: the built og (bin/.og, ignored by git) comes too.
cp -R "${REPO_ROOT}/bin/.og" "${R}/bin/" || fail "bin/.og is missing: build og first (scripts/setup.sh --og)"
for n in 38-family 39-couple; do
  printf '#!/usr/bin/env bash\necho "%s $*" >> "${CASE_WORK}/family-steps.log"\n' "${n%%-*}" > "${R}/scripts/${n}.sh"
done
echo "exit \"\${FAIL_STEP38:-0}\"" >> "${R}/scripts/38-family.sh"
STEPS_LOG="${CASE_WORK}/family-steps.log"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${*:2}" in
  "/pgp-bin/og family"*)
    if [ "${FAIL_STEP39_PLAN:-}" = 1 ]; then
      echo 'fake docker: cannot start the pedigree container' >&2
      exit 125
    fi
    # The real og family, on the host paths of every /... argument.
    shift
    mapped=()
    for a in "$@"; do
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("$h"); else mapped+=("$a"); fi
    done
    exec "${mapped[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

# member S: the BAM and VCF, the indexed companion with pair provenance, and step 06 hits
member() {
  seed_sample "$G" "$1"
  seed_fixture_pair "$G" "$1"
  mkdir -p "${G}/$1/clinvar"
  printf '##fileformat=VCFv4.2\n' > "${G}/$1/clinvar/$1_clinvar_hits.vcf"
}
status() { cat "${G}/$1/logs/run_status.tsv"; }
nf_runs() { grep -c '^nextflow :: .* run ' "$FAKE_DOCKER_LOG" || true; }
PLAN="${G}/family_b/family_plan.tsv"

# --- 1. the first member: the family steps wait -----------------------------------------
member partner_x
run_rc first env FAMILIES="$FAMS" "${R}/scripts/run-all.sh" partner_x male
[ "$RC" -le 1 ] || fail "the first run exited ${RC}, expected 0 or 1"
output_has first '^\[Family\] partner_x is in family family_b'
[ -s "$PLAN" ] || fail "no ${PLAN} after the first run"
grep -q $'^family_b\tjoint_call\tpartner_x,partner_y\twaiting\tpartner_y has no gVCF yet' "$PLAN" \
  || fail "the plan does not wait for partner_y's gVCF: $(cat "$PLAN" 2>/dev/null)"
status partner_x | grep $'^step\t38\tskipped (waiting: partner_y has no gVCF yet' > /dev/null \
  || fail "step 38 is not recorded as waiting for partner_y: $(status partner_x)"
status partner_x | grep -F $'step\t39\tskipped (waiting: partner_y has no ClinVar hits yet (step 06 writes clinvar/partner_y_clinvar_hits.vcf): run run-all.sh partner_y first)' > /dev/null \
  || fail "step 39 is not recorded as waiting for partner_y's ClinVar hits: $(status partner_x)"
[ ! -e "$STEPS_LOG" ] || fail "a family script ran while partner_y has no gVCF: $(cat "$STEPS_LOG")"
# run-all.sh never passes the other members to the pipeline
grep '^nextflow :: ' "$FAKE_DOCKER_LOG" | grep partner_y > /dev/null && fail "partner_y reached the pipeline of partner_x's run"
grep -q '^partner_x,' "${G}/partner_x/nextflow/samplesheet.csv" || fail "the samplesheet is not partner_x's"
[ "$(wc -l < "${G}/partner_x/nextflow/samplesheet.csv")" -eq 2 ] || fail "the samplesheet has more than partner_x's row"

# --- 2. the second member: both steps run --------------------------------------------------
member partner_y
run_rc second env FAMILIES="$FAMS" "${R}/scripts/run-all.sh" partner_y female
[ "$RC" -le 1 ] || fail "the second run exited ${RC}, expected 0 or 1"
grep -q $'^family_b\tjoint_call\tpartner_x,partner_y\truns\t' "$PLAN" || fail "the plan does not run the joint call: $(cat "$PLAN")"
grep -q $'^family_b\tcouple_carrier\tpartner_x,partner_y\truns\t' "$PLAN" || fail "the plan does not run the couple screen: $(cat "$PLAN")"
grep -qx "38 family_b ${FAMS}" "$STEPS_LOG" || fail "38-family.sh did not run on family_b with the file: $(cat "$STEPS_LOG" 2>/dev/null)"
grep -qx "39 family_b ${FAMS}" "$STEPS_LOG" || fail "39-couple.sh did not run on family_b with the file: $(cat "$STEPS_LOG" 2>/dev/null)"
status partner_y | grep $'^step\t38\tok$' > /dev/null || fail "step 38 is not recorded ok: $(status partner_y)"
status partner_y | grep $'^step\t39\tok$' > /dev/null || fail "step 39 is not recorded ok: $(status partner_y)"
if status partner_y | grep $'\tplanned$' > /dev/null; then fail "a planned row is left: $(status partner_y)"; fi
[ "$(grep -c '' "$STEPS_LOG")" -eq 2 ] || fail "the family scripts ran $(grep -c '' "$STEPS_LOG") times, want 2"

# --- 2b. a plan that fails: the family steps do not run from the older plan -----------------
# og writes the plan atomically (a new file renamed over the old one), so a
# read-only plan would be replaced: the family's folder is what cannot be written.
chmod 555 "${PLAN%/*}"
run_rc planfail env FAMILIES="$FAMS" "${R}/scripts/run-all.sh" partner_y female
chmod 755 "${PLAN%/*}"
[ "$RC" -eq 1 ] || fail "a failed plan exited ${RC}, expected 1"
[ "$(grep -c '' "$STEPS_LOG")" -eq 2 ] || fail "a family step ran from the older plan: $(cat "$STEPS_LOG")"
output_has planfail 'FAILED: og family plan; steps 38 and 39 not run'
status partner_y | grep $'^step\t38\tskipped (og family plan failed)$' > /dev/null \
  || fail "step 38 is not recorded as skipped after the failed plan: $(status partner_y)"
status partner_y | grep $'^step\t39\tskipped (og family plan failed)$' > /dev/null \
  || fail "step 39 is not recorded as skipped after the failed plan: $(status partner_y)"

# --- 2c. a step 38 that fails: the couple screen does not start -----------------------------
run_rc fail38 env FAIL_STEP38=1 FAMILIES="$FAMS" "${R}/scripts/run-all.sh" partner_y female
[ "$RC" -eq 1 ] || fail "a failed step 38 exited ${RC}, expected 1"
[ "$(grep -c '^38 ' "$STEPS_LOG")" -eq 2 ] || fail "step 38 did not run again: $(cat "$STEPS_LOG")"
[ "$(grep -c '^39 ' "$STEPS_LOG")" -eq 1 ] || fail "step 39 ran after a failed step 38: $(cat "$STEPS_LOG")"
output_has fail38 '39 Couple carrier screen: skipped: step 38 failed'
status partner_y | grep $'^step\t38\tfailed$' > /dev/null || fail "step 38 is not recorded as failed: $(status partner_y)"
status partner_y | grep $'^step\t39\tskipped (step 38 failed' > /dev/null \
  || fail "step 39 is not recorded as skipped after the failed step 38: $(status partner_y)"

# --- 2d. step 38 waits by the plan: the couple is screened as before ---------------------------
mv "${G}/partner_x/vcf/partner_x.g.vcf.gz.tbi" "${CASE_WORK}/kept.tbi"
run_rc waiting env FAMILIES="$FAMS" "${R}/scripts/run-all.sh" partner_y female
mv "${CASE_WORK}/kept.tbi" "${G}/partner_x/vcf/partner_x.g.vcf.gz.tbi"
[ "$RC" -le 1 ] || fail "the run with a waiting step 38 exited ${RC}, expected 0 or 1"
status partner_y | grep $'^step\t38\tskipped (waiting: partner_x has no gVCF yet' > /dev/null \
  || fail "step 38 does not wait for partner_x: $(status partner_y)"
status partner_y | grep $'^step\t39\tok$' > /dev/null || fail "step 39 did not run beside a waiting step 38: $(status partner_y)"
[ "$(sed -n '4,$p' "$STEPS_LOG")" = "39 family_b ${FAMS}" ] || fail "beside a waiting step 38: $(sed -n '4,$p' "$STEPS_LOG")"

# --- 3. a sex the file contradicts stops before nextflow -------------------------------------
before=$(nf_runs)
run_expect 2 badsex env FAMILIES="$FAMS" "${R}/scripts/run-all.sh" partner_x female
output_has badsex "the pedigree says 'partner_x' is male, the sex given to run-all.sh says female"
[ "$(nf_runs)" -eq "$before" ] || fail "nextflow ran although the sex contradicts the families file"
run_expect 2 nofile env FAMILIES="${CASE_WORK}/none.tsv" "${R}/scripts/run-all.sh" partner_x male
output_has nofile 'FAMILIES=.*no such file'

# --- 4. the real step 39 reads only its family's rows -----------------------------------------
rm -f "${G}/family_b/pedigree.tsv"
run_expect 0 couple "${REPO_ROOT}/scripts/39-couple.sh" family_b "$FAMS"
[ "$(cut -f1 "${G}/family_b/pedigree.tsv" 2>/dev/null | tr '\n' ' ')" = "sample partner_x partner_y " ] \
  || fail "family_b/pedigree.tsv is not family_b's rows: $(cat "${G}/family_b/pedigree.tsv" 2>/dev/null)"
cmp -s "$FAMS" "${G}/family_b/families.tsv" || fail "the families file was not kept beside it as families.tsv"
stage_path='/genome/\.og-couple\.[[:alnum:]]+'
docker_log_has " -v [^ ]+${stage_path}:${stage_path} .*--families ${stage_path}/input\.tsv --family family_b --write-pedigree ${stage_path}/selected " \
  "step 39 did not stage the selected pedigree in a writable work folder under GENOME_DIR"
docker_log_has '/pgp-bin/og couple screen --pedigree /genome/family_b/pedigree\.tsv ' \
  "og couple screen was not given family_b's own pedigree"
docker_log_has '--clinvar partner_y=/genome/partner_y/clinvar/partner_y_clinvar_hits\.vcf' \
  "step 39 did not hand partner_y's ClinVar hits over"
if grep 'og couple screen' "$FAKE_DOCKER_LOG" | grep child_a > /dev/null; then fail "step 39 handed family_a's child_a over"; fi

# --- 4b. a cDNA read check older than the hits: a warning, and the same screen -----------------
hits="${G}/partner_y/clinvar/partner_y_clinvar_hits.vcf" check="${G}/partner_y/clinvar/partner_y_clinvar_cdna_check.tsv"
last_screen() { grep 'og couple screen' "$FAKE_DOCKER_LOG" | tail -1 | sed 's/og-couple\.[[:alnum:]]*//g'; }
echo check > "$check"
# Newer, the same time, and 50 minutes older as after a slow copy: no warning.
for t in 202601021300 202601021200 202601021110; do
  touch -t 202601021200 "$hits"; touch -t "$t" "$check"
  run_expect 0 "couple_${t}" "${REPO_ROOT}/scripts/39-couple.sh" family_b "$FAMS"
  if grep 'may be from another run' "${CASE_WORK}/couple_${t}.out" > /dev/null; then fail "a check of ${t} was called another run's"; fi
done
screen=$(last_screen)
touch -t 202601011200 "$check"
run_expect 0 couple_old "${REPO_ROOT}/scripts/39-couple.sh" family_b "$FAMS"
output_has couple_old 'WARNING: partner_y: the cDNA read check is older than the ClinVar hits, so it may be from another run'
if grep 'WARNING: partner_x' "${CASE_WORK}/couple_old.out" > /dev/null; then fail "partner_x has no old check"; fi
[ "$(last_screen)" = "$screen" ] || fail "the warning changed the screen: $(last_screen)"
rm -f "$check"
run_expect 2 nofam "${REPO_ROOT}/scripts/39-couple.sh" family_c "$FAMS"
output_has nofam "has no family 'family_c'; its families are: family_a, family_b"

# A shared recipient cannot belong to both A–B and B–C. Both input formats
# must keep the existing family files and each sample's positive report copy.
AMBIGUOUS="${CASE_WORK}/ambiguous.tsv"
AMBIGUOUS_FAMILIES="${CASE_WORK}/ambiguous-families.tsv"
printf 'sample\tpartner\nA\tB\nB\t.\nC\tB\n' > "$AMBIGUOUS"
awk 'NR == 1 {print "family\t" $0; next} {print "family_b\t" $0}' "$AMBIGUOUS" > "$AMBIGUOUS_FAMILIES"

OLD_FILES=("${G}/family_b/pedigree.tsv" "${G}/family_b/families.tsv"
           "${G}/family_b/couple_A_B.tsv" "${G}/family_b/couple_A_B.md"
           "${G}/A/couple/A_couple_carrier.tsv" "${G}/B/couple/B_couple_carrier.tsv")
mkdir -p "${G}/A/couple" "${G}/B/couple"
for old in "${OLD_FILES[@]:2}"; do printf 'previous shared carrier finding\n' > "$old"; done
prior=$(cksum "${OLD_FILES[@]}")
for input in "$AMBIGUOUS" "$AMBIGUOUS_FAMILIES"; do
  : > "$FAKE_DOCKER_LOG"
  run_expect 2 ambiguous "${REPO_ROOT}/scripts/39-couple.sh" family_b "$input"
  output_has ambiguous "'B' is named as partner by both 'A' and 'C'"
  [ "$(cksum "${OLD_FILES[@]}")" = "$prior" ] || fail "step 39 changed existing outputs for ${input##*/}"
  if grep -q '/pgp-bin/og couple screen' "$FAKE_DOCKER_LOG"; then
    fail "step 39 started the couple screen for ${input##*/}"
  fi
done

FAIL_STEP39_PLAN=1 run_expect 2 plan-engine-error "${REPO_ROOT}/scripts/39-couple.sh" family_b "$FAMS"
output_has plan-engine-error 'cannot start the pedigree container'
output_has plan-engine-error 'Step 39 could not validate .*\(exit 125\)'
[ "$(cksum "${OLD_FILES[@]}")" = "$prior" ] || fail "step 39 changed existing outputs after a container error"
if compgen -G "${G}/.og-couple.*" >/dev/null; then fail 'step 39 did not remove its private staging folders'; fi
echo "FAMILIES: the family steps waited for the second member, then ran on family_b's own rows."
