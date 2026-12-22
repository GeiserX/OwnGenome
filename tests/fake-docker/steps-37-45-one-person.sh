#!/usr/bin/env bash
# Steps 37 and 45 read the sample's sex from step 16's indexcov ped. A file
# with several samples does not say whose row is the sample's:
#   - two samples, in either order, or parted by a bare carriage return, stop
#     both steps with an error that names them, before any container starts;
#   - one man goes on to the step's first container, with blank and CRLF lines;
#   - one woman is skipped with exit 0.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
mkdir -p "${GENOME_DIR}/reference/yleaf-${YLEAF_DATA_VERSION}/data/hg38" "${GENOME_DIR}/sample1/indexcov"
echo placeholder > "${GENOME_DIR}/reference/yleaf-${YLEAF_DATA_VERSION}/data/hg38/new_positions.txt"
PED="${GENOME_DIR}/sample1/indexcov/indexcov-indexcov.ped"
HEAD='#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY'
MAN='u\tann_b\t-9\t-9\t1\t-9\t1.00\t1.00'
WOMAN='u\tann_a\t-9\t-9\t2\t-9\t2.00\t0.00'
# ped FORMAT: write the file, FORMAT being printf's.
# shellcheck disable=SC2059  # the format is the file
ped() { printf "$1" > "$PED"; }

for step in 37-y-haplogroup 45-y-str; do
  n=${step%%-*}
  while IFS='|' read -r name rows people; do
    ped "$rows"
    : > "$FAKE_DOCKER_LOG"
    run_rc "${n}-${name}" "${SCRIPTS}/${step}.sh" sample1
    expect_rc "${n}-${name}" 1
    output_has "${n}-${name}" "ERROR: .*indexcov-indexcov\\.ped holds 2 samples \\(${people}\\); this step needs the sex check of sample1 alone"
    if grep ' run ' "$FAKE_DOCKER_LOG" > /dev/null; then fail "step ${n} started a container on a file of two samples (${name})"; fi
  done <<EOF
two|${HEAD}\\n${WOMAN}\\n${MAN}\\n|ann_a, ann_b
turned|${HEAD}\\n${MAN}\\n${WOMAN}\\n|ann_b, ann_a
cr|${HEAD}\\n${WOMAN}\\r${MAN}\\n|ann_a, ann_b
EOF
  ped "${HEAD}\\r\\n${MAN}\\r\\n \\n"
  : > "$FAKE_DOCKER_LOG"
  run_rc "${n}-man" "${SCRIPTS}/${step}.sh" sample1
  output_lacks "${n}-man" 'holds [0-9]+ samples'
  output_lacks "${n}-man" 'skipped: indexcov infers'
  grep ' run ' "$FAKE_DOCKER_LOG" > /dev/null || fail "step ${n} did not go on with one man: $(cat "${CASE_WORK}/${n}-man.out")"
  ped "${HEAD}\\n${WOMAN}\\n"
  run_expect 0 "${n}-woman" "${SCRIPTS}/${step}.sh" sample1
  output_has "${n}-woman" "Step ${n} skipped: indexcov infers female"
done
