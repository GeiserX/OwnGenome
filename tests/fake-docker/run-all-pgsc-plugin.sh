#!/usr/bin/env bash
# With the pgsc_calc copy setup.sh makes, run-all.sh passes --pgsc_calc and
# the PRS task runs pgsc_calc offline: Nextflow then cannot fetch the
# nf-schema plugin pgsc_calc names, and step 25 stops with "Plugin with id
# nf-schema not found". So run-all.sh installs the pinned plugin into
# Nextflow's home (NXF_HOME, else ~/.nextflow) before the run when it is
# missing, and installs nothing when it is there. When the install fails it
# leaves --pgsc_calc out, and the PRS task fetches the release and the
# plugin itself.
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
PLUGIN="${HOME}/.nextflow/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}"
mkdir -p "${G}/prs_scores" "$PC"
printf 'placeholder\n' | gzip -c > "${G}/prs_scores/PGS000018.txt.gz"
: > "${PC}/main.nf"
last() { grep '^nextflow :: ' "$FAKE_DOCKER_LOG" | tail -1; }
installs() { grep -c -- " plugin install nf-schema@${PGSC_CALC_NF_SCHEMA} " "$FAKE_DOCKER_LOG" || true; }

# No plugin: installed before the run, with the pinned Nextflow, then --pgsc_calc.
run_expect 0 missing "${SCRIPTS}/run-all.sh" sample1 male
[ "$(installs)" -eq 1 ] || fail "nf-schema was not installed once: $(grep '^nextflow :: ' "$FAKE_DOCKER_LOG")"
grep -qF "NXF_VER=${NEXTFLOW_VERSION} :: plugin install" "$FAKE_DOCKER_LOG" || fail "the plugin install did not use NEXTFLOW_VERSION"
[ -d "$PLUGIN" ] || fail "no ${PLUGIN}"
grep -qF -- "--pgsc_calc $(printf '%q' "$PC") " <<<"$(last)" || fail "--pgsc_calc missing: $(last)"
output_has missing "Installing the nf-schema ${PGSC_CALC_NF_SCHEMA//./\\.} plugin pgsc_calc needs"

# Present: nothing installed.
run_expect 0 present "${SCRIPTS}/run-all.sh" sample1 male
[ "$(installs)" -eq 1 ] || fail "nf-schema was installed again although present"
grep -qF -- "--pgsc_calc " <<<"$(last)" || fail "--pgsc_calc missing: $(last)"

# NXF_HOME is Nextflow's home: the plugin under ~/.nextflow does not count.
run_expect 0 nxf-home env NXF_HOME="${CASE_WORK}/nxf" "${SCRIPTS}/run-all.sh" sample1 male
[ "$(installs)" -eq 2 ] || fail "nf-schema was not installed into NXF_HOME"
[ -d "${CASE_WORK}/nxf/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}" ] || fail "no plugin under NXF_HOME"

# NXF_PLUGINS_DIR overrides Nextflow's plugin directory: install and check there.
run_expect 0 nxf-plugins-dir env NXF_HOME="${CASE_WORK}/nxf-empty" NXF_PLUGINS_DIR="${CASE_WORK}/plugins" "${SCRIPTS}/run-all.sh" sample1 male
[ "$(installs)" -eq 3 ] || fail "nf-schema was not installed into NXF_PLUGINS_DIR"
[ -d "${CASE_WORK}/plugins/nf-schema-${PGSC_CALC_NF_SCHEMA}" ] || fail "no plugin under NXF_PLUGINS_DIR"
grep -qF -- "--pgsc_calc $(printf '%q' "$PC") " <<<"$(last)" || fail "--pgsc_calc missing with NXF_PLUGINS_DIR: $(last)"
run_expect 0 nxf-plugins-dir-present env NXF_HOME="${CASE_WORK}/nxf-empty" NXF_PLUGINS_DIR="${CASE_WORK}/plugins" "${SCRIPTS}/run-all.sh" sample1 male
[ "$(installs)" -eq 3 ] || fail "nf-schema was installed again although present in NXF_PLUGINS_DIR"
grep -qF -- "--pgsc_calc $(printf '%q' "$PC") " <<<"$(last)" || fail "--pgsc_calc missing when present in NXF_PLUGINS_DIR: $(last)"

# The install fails: a warning, and no --pgsc_calc, so the task fetches both.
rm -rf "$PLUGIN"
run_expect 0 failed env FAKE_NEXTFLOW_PLUGIN_RC=1 "${SCRIPTS}/run-all.sh" sample1 male
output_has failed "WARNING: could not install the nf-schema"
if grep -qF -- "--pgsc_calc " <<<"$(last)"; then fail "--pgsc_calc passed without its plugin: $(last)"; fi
grep -qF -- "--pgs_scoring " <<<"$(last)" || fail "PRS left out: $(last)"
echo "run-all.sh installs the nf-schema plugin pgsc_calc needs before an offline PRS run."
