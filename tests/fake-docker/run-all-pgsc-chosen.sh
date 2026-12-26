#!/usr/bin/env bash
# PGSC_CALC_DIR chooses the pgsc_calc checkout of step 25, and the pinned
# release never replaces it: run-all.sh passes the checkout as --pgsc_calc, or
# stops with exit 2 before the pipeline when its nf-schema plugin cannot be
# installed or it holds no main.nf. A --pgsc_calc option wins over
# PGSC_CALC_DIR, and a run without step 25 does not read it: neither stops.
# Step 25 is also out when the last --tools option leaves prs out, because
# Nextflow takes the last one.
# The copy setup.sh makes, not chosen, falls back to the download
# (run-all-pgsc-plugin.sh).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
seed_reference "$G"
use_output_hook
seed_sample "$G" sample1
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
PC="${G}/tools/pgsc_calc-${PGSC_CALC_VERSION}"
OWN="${CASE_WORK}/own-pgsc" EMPTY="${CASE_WORK}/no-pgsc"
PLUGIN="${HOME}/.nextflow/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}"
mkdir -p "${G}/prs_scores" "$PC" "$OWN" "$EMPTY"
printf 'placeholder\n' | gzip -c > "${G}/prs_scores/PGS000018.txt.gz"
: > "${PC}/main.nf"
: > "${OWN}/main.nf"
last() { grep '^nextflow :: ' "$FAKE_DOCKER_LOG" | tail -1; }
runs() { grep -c '^nextflow :: .* :: run ' "$FAKE_DOCKER_LOG" || true; }

# The plugin can be installed: the chosen checkout runs.
run_expect 0 kept env PGSC_CALC_DIR="$OWN" "${SCRIPTS}/run-all.sh" sample1 male
[ -d "$PLUGIN" ] || fail "the plugin was not installed for the chosen checkout"
grep -qF -- "--pgsc_calc $(printf '%q' "$OWN") " <<<"$(last)" || fail "the chosen checkout was not passed: $(last)"
[ "$(runs)" -eq 1 ] || fail "the log does not show the one pipeline start, so the checks below cannot fail"
rm -rf "$PLUGIN"

stops() {  # stops NAME DIR: PGSC_CALC_DIR=DIR ends with exit 2 and starts no pipeline
  run_expect 2 "$1" env PGSC_CALC_DIR="$2" FAKE_NEXTFLOW_PLUGIN_RC=1 "${SCRIPTS}/run-all.sh" sample1 male
  [ "$(runs)" -eq 1 ] || fail "$1: the pipeline started: $(last)"
}
stops no-plugin "$OWN"
output_has no-plugin "ERROR: PGSC_CALC_DIR=.* needs the nf-schema ${PGSC_CALC_NF_SCHEMA//./\\.} plugin"
output_has no-plugin "nextflow plugin install nf-schema@${PGSC_CALC_NF_SCHEMA//./\\.}"
if grep -q 'the PRS task fetches' "${CASE_WORK}/no-plugin.out"; then fail "a chosen checkout still announces the download"; fi
# setup.sh's own copy is a choice too when PGSC_CALC_DIR names it.
stops no-plugin-setup-copy "$PC"
stops no-main "$EMPTY"
output_has no-main "ERROR: PGSC_CALC_DIR=.* holds no main\\.nf"

# Not read: the option names the checkout, in both spellings, or step 25 is not in the run.
run_expect 0 option env PGSC_CALC_DIR="$OWN" FAKE_NEXTFLOW_PLUGIN_RC=1 "${SCRIPTS}/run-all.sh" sample1 male --pgsc_calc "$PC"
[ "$(grep -oF -- '--pgsc_calc ' <<<"$(last)" | wc -l)" -eq 1 ] || fail "not one --pgsc_calc: $(last)"
grep -qF -- "--pgsc_calc $(printf '%q' "$PC") " <<<"$(last)" || fail "the --pgsc_calc option was lost: $(last)"
run_expect 0 option-equals env PGSC_CALC_DIR="$EMPTY" "${SCRIPTS}/run-all.sh" sample1 male "--pgsc_calc=${PC}"
run_expect 0 no-prs env PGSC_CALC_DIR="$EMPTY" TOOLS=roh "${SCRIPTS}/run-all.sh" sample1 male
run_expect 0 option-tools env PGSC_CALC_DIR="$EMPTY" "${SCRIPTS}/run-all.sh" sample1 male --tools roh
run_expect 0 option-tools-equals env PGSC_CALC_DIR="$EMPTY" "${SCRIPTS}/run-all.sh" sample1 male --tools roh,prs --tools=roh
# A list with prs still reads it: the last one counts.
N=$(runs)
for o in "--tools=roh, prs" $'--tools=roh,\tprs' "--tools=prs"; do
  run_expect 2 option-tools-prs env PGSC_CALC_DIR="$EMPTY" "${SCRIPTS}/run-all.sh" sample1 male --tools roh "$o"
  output_has option-tools-prs "ERROR: PGSC_CALC_DIR=.* holds no main\\.nf"
done
[ "$(runs)" -eq "$N" ] || fail "a --tools list with prs started the pipeline: $(last)"
echo "run-all.sh keeps the pgsc_calc checkout PGSC_CALC_DIR chose, or stops."
