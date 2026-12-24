#!/usr/bin/env bash
# Steps 37 and 45 read the sample's sex from step 16's indexcov ped. A file
# with several samples does not say whose row is the sample's:
#   - two samples, in either order, or parted by a bare carriage return, stop
#     both steps with an error that names them, before the step starts a tool,
#     and move the step's result of an earlier run, which the reports would
#     show as current, to previous/<time>/ with one line. Nothing is deleted,
#     no older copy is replaced, and every other file in the folder stays;
#   - one man goes on to the step's first container, with blank and CRLF lines,
#     and so does a man with 47,XYY;
#   - one woman is skipped with exit 0, and so are 45,X, which goleft's own sex
#     column calls male, and a slice of the genome.
# og qc infer-sex reads the sex, in a container of the step's image: the hook
# runs the host's bin/og for it, and it does not count as the step's start.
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
HEAD='#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.hi\tbins.in'
WGS='18602\t9291\t3053\t156808'
MAN="u\\tann_b\\t-9\\t-9\\t1\\t-9\\t1.00\\t1.00\\t${WGS}"
WOMAN="u\\tann_a\\t-9\\t-9\\t2\\t-9\\t2.00\\t0.00\\t${WGS}"
TURNER="u\\tann_c\\t-9\\t-9\\t1\\t-9\\t1.00\\t0.00\\t${WGS}"
XYY="u\\tann_e\\t-9\\t-9\\t1\\t-9\\t1.00\\t1.95\\t${WGS}"
SLICE='u\tann_d\t-9\t-9\t1\t-9\t1.00\t1.00\t10\t5\t0\t900'
# ped FORMAT: write the file, FORMAT being printf's.
# shellcheck disable=SC2059  # the format is the file
ped() { printf "$1" > "$PED"; }

use_output_hook
cat > "${CASE_WORK}/og-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
if [ "${2:-} ${3:-} ${4:-}" = "/pgp-bin/og qc infer-sex" ]; then
  shift 2
  args=()
  for a in "$@"; do case "$a" in /genome/*) args+=("$(host_path "$a")") ;; *) args+=("$a") ;; esac; done
  exec "${REPO_ROOT}/bin/og" "${args[@]}"
fi
HOOK
chmod +x "${CASE_WORK}/og-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/og-hook"
# started: a container other than the sex check's ran.
started() { awk '/ run / && !/ qc infer-sex / { n++ } END { exit !n }' "$FAKE_DOCKER_LOG"; }

for step in 37-y-haplogroup 45-y-str; do
  n=${step%%-*}
  case "$n" in
    37) dir=y_haplogroup own=(y_haplogroup.txt y_tree.txt y_tree_path.tsv y_private_snps.tsv) ;;
    45) dir=y_str own=(y_str.tsv y_str.csv y_str.vcf.gz y_str.log) ;;
  esac
  D="${GENOME_DIR}/sample1/${dir}"
  runs=0
  while IFS='|' read -r name rows people; do
    ped "$rows"
    mkdir -p "$D"
    runs=$((runs + 1))
    for f in "${own[@]}"; do echo "earlier run ${runs}" > "${D}/sample1_${f}"; done
    echo mine > "${D}/notes.txt"
    : > "$FAKE_DOCKER_LOG"
    run_rc "${n}-${name}" "${SCRIPTS}/${step}.sh" sample1
    expect_rc "${n}-${name}" 1
    output_has "${n}-${name}" "ERROR: .*indexcov-indexcov\\.ped holds 2 samples \\(${people}\\); this step needs the sex check of sample1 alone"
    left=$(find "$D" -type f -not -path '*/previous/*' | sed "s|^${D}/||" | sort | paste -sd' ' -)
    [ "$left" = notes.txt ] || fail "step ${n} (${name}) left an earlier run's files as current, or took another: ${left}"
    [ "$(grep -c '^Moved the earlier result to ' "${CASE_WORK}/${n}-${name}.out")" = 1 ] || fail "step ${n} (${name}) did not say once where the earlier result is"
    # Every earlier result so far is still there, each set in its own folder.
    for ((r = 1; r <= runs; r++)); do
      kept=$({ grep -rlx "earlier run ${r}" "${D}/previous" || true; } | sed 's|.*/sample1_||' | sort | paste -sd' ' -)
      [ "$kept" = "$(printf '%s\n' "${own[@]}" | sort | paste -sd' ' -)" ] || fail "step ${n} (${name}): of the result of run ${r}, previous/ holds: ${kept}"
    done
    [ "$(find "${D}/previous" -mindepth 1 -maxdepth 1 -type d | wc -l | tr -d ' ')" = "$runs" ] || fail "step ${n} (${name}): the sets share a folder"
    if started; then fail "step ${n} started a container on a file of two samples (${name})"; fi
  done <<EOF
two|${HEAD}\\n${WOMAN}\\n${MAN}\\n|ann_a, ann_b
turned|${HEAD}\\n${MAN}\\n${WOMAN}\\n|ann_b, ann_a
cr|${HEAD}\\n${WOMAN}\\r${MAN}\\n|ann_a, ann_b
EOF
  # A result that is a link: the link moves and still names the same file.
  ped "${HEAD}\\n${WOMAN}\\n${MAN}\\n"
  mkdir -p "${D}/store"
  echo linked > "${D}/store/a"
  ln -s store/a "${D}/sample1_${own[0]}"
  run_rc "${n}-link" "${SCRIPTS}/${step}.sh" sample1
  expect_rc "${n}-link" 1
  [ ! -L "${D}/sample1_${own[0]}" ] || fail "step ${n} left a linked result as current"
  [ "$(cat "${D}/store/a")" = linked ] || fail "step ${n} changed the file a link points to"
  moved=$(find "${D}/previous" -type l)
  [ -n "$moved" ] && [ "$(cat "$moved")" = linked ] || fail "step ${n}: the moved link does not name its file: ${moved}"
  # previous is a file: the result cannot move, and the step says so.
  mv "${D}/previous" "${D}/older"
  echo mine > "${D}/previous"
  echo "earlier run" > "${D}/sample1_${own[0]}"
  run_rc "${n}-stuck" "${SCRIPTS}/${step}.sh" sample1
  expect_rc "${n}-stuck" 1
  output_has "${n}-stuck" "ERROR: an earlier result is still in "
  [ "$(cat "${D}/previous") $(cat "${D}/sample1_${own[0]}")" = "mine earlier run" ] || fail "step ${n} lost a file when it could not move the result"
  rm -rf "${D}/previous" "${D}/sample1_${own[0]}"
  ped "${HEAD}\\r\\n${MAN}\\r\\n \\n"
  : > "$FAKE_DOCKER_LOG"
  run_rc "${n}-man" "${SCRIPTS}/${step}.sh" sample1
  output_lacks "${n}-man" 'holds [0-9]+ samples'
  output_lacks "${n}-man" 'skipped: indexcov infers'
  started || fail "step ${n} did not go on with one man: $(cat "${CASE_WORK}/${n}-man.out")"
  ped "${HEAD}\\n${XYY}\\n"
  : > "$FAKE_DOCKER_LOG"
  run_rc "${n}-xyy" "${SCRIPTS}/${step}.sh" sample1
  output_lacks "${n}-xyy" 'skipped: indexcov infers'
  started || fail "step ${n} did not go on with a man with 47,XYY: $(cat "${CASE_WORK}/${n}-xyy.out")"
  ped "${HEAD}\\n${WOMAN}\\n"
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "${n}-woman" "${SCRIPTS}/${step}.sh" sample1
  output_has "${n}-woman" "Step ${n} skipped: indexcov infers female"
  ped "${HEAD}\\n${TURNER}\\n"
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "${n}-turner" "${SCRIPTS}/${step}.sh" sample1
  output_has "${n}-turner" "Step ${n} skipped: indexcov infers unknown .*CNchrX 1\\.00, CNchrY 0\\.00; .*45,X"
  ped "${HEAD}\\n${SLICE}\\n"
  run_expect 0 "${n}-slice" "${SCRIPTS}/${step}.sh" sample1
  output_has "${n}-slice" "Step ${n} skipped: indexcov infers unknown .*not a whole genome"
  if started; then fail "step ${n} started a tool on a sample that is not a man's"; fi
done
