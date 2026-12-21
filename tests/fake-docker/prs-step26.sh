#!/usr/bin/env bash
# Step 26 without the ancestry panel prints one line, exits 0, starts no
# container and downloads nothing. With a panel but no site list beside it,
# step 25 (which step 26 runs) stops before it starts pgsc_calc, naming
# setup.sh --ancestry-panel.
# Step 26 reruns step 25, which rewrites the PRS summary the report reads:
# it passes on the sex it was given, else the sex the existing summary was
# made with, and keeps that summary when step 25 fails. Before, it ran step
# 25 with no sex, so a man's summary lost its chrX rows and its sex check.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

G="${CASE_WORK}/genome"
mkdir -p "$G"
export GENOME_DIR="$G"
seed_sample "$G" sample1

# --- no panel ------------------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 no-panel "${SCRIPTS}/26-ancestry.sh" sample1
[ "$(grep -c . "${CASE_WORK}/no-panel.out")" -eq 1 ] || fail "step 26 without a panel printed more than one line: $(cat "${CASE_WORK}/no-panel.out")"
output_has no-panel '^Step 26 skipped: no ancestry reference panel at .*/reference/pgsc_calc/'"${PGSC_PANEL}"'\.tar\.zst; install it with scripts/setup\.sh --ancestry-panel '
if grep -qE '^(curl|wget|run) ' "$FAKE_DOCKER_LOG"; then
  fail "step 26 without a panel downloaded or started something: $(grep -E '^(curl|wget|run) ' "$FAKE_DOCKER_LOG" | head -3)"
fi
[ ! -e "${G}/sample1/ancestry" ] || fail "step 26 without a panel made ${G}/sample1/ancestry"

# ANCESTRY_PANEL=none skips too, even with a panel installed.
mkdir -p "${G}/reference/pgsc_calc"
printf 'placeholder\n' > "${G}/reference/pgsc_calc/${PGSC_PANEL}.tar.zst"
run_expect 0 panel-none env ANCESTRY_PANEL=none "${SCRIPTS}/26-ancestry.sh" sample1
output_has panel-none '^Step 26 skipped: '

# --- a panel without its site list ----------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 1 no-sites "${SCRIPTS}/26-ancestry.sh" sample1
output_has no-sites 'has no site list beside it'
output_has no-sites 'setup\.sh --ancestry-panel'
if grep -q '^nextflow ' "$FAKE_DOCKER_LOG"; then
  fail "step 25 started pgsc_calc although the panel has no site list"
fi

# --- the sex reaches step 25, and a failed rerun keeps the summary ----------------
# A copy of the scripts whose step 25 records its arguments, writes the
# ancestry table and, with STUB_FAIL=1, removes the summary and fails.
R="${CASE_WORK}/repo"
mkdir -p "$R"
cp -R "${REPO_ROOT}/scripts" "${REPO_ROOT}/versions.env" "$R"/
cat > "${R}/scripts/25-prs.sh" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" > "${GENOME_DIR}/step25.args"
if [ "${STUB_FAIL:-0}" = 1 ]; then rm -f "${GENOME_DIR}/$1/prs/$1_prs_summary.tsv"; exit 1; fi
mkdir -p "${GENOME_DIR}/$1/ancestry"
printf 'key\tvalue\npopulation\tEUR\n' > "${GENOME_DIR}/$1/ancestry/$1_ancestry.tsv"
STUB
chmod +x "${R}/scripts/25-prs.sh"
mkdir -p "${G}/reference/pgsc_calc" "${G}/sample1/prs"
S1="${G}/sample1/prs/sample1_prs_summary.tsv"
# A summary step 25 made for a man: the breast-cancer score, built for women,
# is not applicable to the declared sex.
printf 'Condition\tPGS_ID\tScore_SUM\tApplies_To\tSex_Check\nBreast cancer\tPGS000004\t0.5\tfemale\tnot applicable to the declared sex\nCoronary artery disease\tPGS000018\t0.5\tall\t\n' > "$S1"
cp "$S1" "${CASE_WORK}/male-summary.tsv"
args() { cat "${G}/step25.args"; }

run_expect 0 sex-from-summary "${R}/scripts/26-ancestry.sh" sample1
[ "$(args)" = "sample1 male" ] || fail "step 26 ran step 25 as '$(args)', not with the sex the summary was made with (male)"
output_has sex-from-summary '^NOTE: sex male, as step 25'

run_expect 0 sex-given "${R}/scripts/26-ancestry.sh" sample1 female
[ "$(args)" = "sample1 female" ] || fail "step 26 ran step 25 as '$(args)', not with the sex it was given"

rm -f "$S1"
run_expect 0 no-sex "${R}/scripts/26-ancestry.sh" sample1
[ "$(args)" = "sample1" ] || fail "step 26 with no sex and no summary ran step 25 as '$(args)'"

run_expect 2 bad-sex "${R}/scripts/26-ancestry.sh" sample1 M
output_has bad-sex "sex must be 'male' or 'female'"

cp "${CASE_WORK}/male-summary.tsv" "$S1"
STUB_FAIL=1 run_expect 1 failed-rerun "${R}/scripts/26-ancestry.sh" sample1
cmp -s "$S1" "${CASE_WORK}/male-summary.tsv" || fail "a failed step 25 lost the PRS summary step 26 found"
output_has failed-rerun 'step 25 failed; the PRS summary it had is kept'
if find "${G}/sample1/prs" -name '.prs_summary.kept.*' | grep . > /dev/null; then
  fail "step 26 left its copy of the summary behind"
fi
