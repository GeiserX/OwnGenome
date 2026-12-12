#!/usr/bin/env bash
# Exercise the real stage driver with no network, case code or privileges.
set -euo pipefail
v=$PWD/scripts/ci/validation
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
scratch=$(cd "$scratch" && pwd)
# C1 runs without the serial base. Its input data must be selected even
# when the unrelated primary HLA result is produced by another job.
awk -F '\t' '$1 == "C1" {print $2}' "$v/OwnGenome-48905092164-placement.tsv" > "$scratch/c1"
grep -Fxq hla-second-caller-1-bash "$scratch/c1"
scripts/ci/e2e-run.sh --data-entries "$scratch/c1" | grep -Fxq hla || {
  echo "C1 did not request the HLA and GENCODE cache" >&2
  exit 1
}
export GITHUB_WORKSPACE=$scratch RUNNER_TEMP=$scratch/temp E2E_WORK=$scratch/work
export GITHUB_REPOSITORY=example/validation GITHUB_RUN_ATTEMPT=2 JOB=B GITHUB_OUTPUT=/dev/null
mkdir -p "$scratch"/{bin,rust,scripts/ci,temp,tests/fixtures} "$E2E_WORK/report"
ln -s "$v" "$scratch/scripts/ci/validation"
cd "$scratch"
export PATH="$scratch/bin:$PATH"
printf '%s\n' synthetic > tests/fixtures/VERSION
cat > bin/curl <<'EOF'
#!/usr/bin/env bash
[[ $* == *SHA256SUMS* ]] && { echo 'unused input' > SHA256SUMS; exit 0; }
echo 'ok' > input
EOF
cat > bin/sha256sum <<'EOF'
#!/usr/bin/env bash
[[ -s input ]]
EOF
cat > bin/sudo <<'EOF'
#!/usr/bin/env bash
if [[ $# == 5 && $1 == cp && $2 == -a && $3 == --reflink=auto ]]; then
  exec cp -a "$4" "$5"
fi
[[ $# == 5 && $1 == mv && $2 == -T && $3 == -- ]] || exit 1
mv "$4" "$5"
EOF
cat > bin/gh <<'EOF'
#!/usr/bin/env bash
touch "$RUNNER_TEMP/forbidden"
exit 1
EOF
echo '#!/usr/bin/env bash' > rust/og.sh
# shellcheck disable=SC2016
printf '%s\n' '#!/usr/bin/env bash' 'touch "$RUNNER_TEMP/built"' > scripts/setup.sh
chmod +x bin/* scripts/setup.sh rust/og.sh
cat > "$RUNNER_TEMP/phase.sh" <<'EOF'
set -eu
[[ -z $E2E_BASE_IN ]]
echo "$PHASE $PROBE" >> "$RUNNER_TEMP/sequence"
touch "$E2E_WORK/.layout-done"
awk '{print $1 "\tpass"}' "$E2E_CASES" > "$E2E_WORK/report/results.tsv"
EOF
for part in first second third finish; do bash "$v/stage.sh" "$part"; done
diff "$RUNNER_TEMP/sequence" - <<'EOF'
Base false
B1 true
A1 false
B2 true
A2 false
B3 true
B4 true
EOF
[[ -e $RUNNER_TEMP/built && ! -e $RUNNER_TEMP/forbidden ]]
echo 'Attempt two rebuilt all three producers without a previous artifact.'

for attempt in 1 2; do
  : > "$RUNNER_TEMP/sequence"
  rm -f "$RUNNER_TEMP/built"
  for part in first second finish; do
    JOB=C LOCAL_REBUILD=$([[ $attempt == 1 ]] && echo true || echo false) \
      GITHUB_RUN_ATTEMPT=$attempt bash "$v/stage.sh" "$part"
  done
  diff "$RUNNER_TEMP/sequence" - <<'EOF'
Base false
C1 true
A1 false
C2 true
EOF
  [[ -e $RUNNER_TEMP/built && ! -e $RUNNER_TEMP/forbidden ]]
done

# Sentinels test both sides of each report boundary.
export GENOME_DIR=$E2E_WORK/genome SAMPLE=synthetic HOLD=$E2E_WORK-private PHASE=B1 PROBE=false
export V=$v REPO=$scratch OUT=$RUNNER_TEMP/hashes
# shellcheck source=/dev/null
source "$v/hooks.sh"
hla_dir="$GENOME_DIR/$SAMPLE/hla_t1k"
nf_dir="$GENOME_DIR/nf-results"
mkdir -p "$HOLD" "$hla_dir" "$nf_dir" "$GENOME_DIR/hla" "$GENOME_DIR/t1k_idx" "$REPO/tests/e2e"
export FIXTURE_DIR=$scratch/tests/fixtures E2E_NOTES=$scratch/notes.md
cat > "$REPO/tests/e2e/lib.sh" <<'LIB'
PYPGX_BUNDLE_VERSION=synthetic
pypgx_bundle() {
  [[ $1 == synthetic ]] || return 1
  mkdir -p "$2"
  touch "$2/installed"
}
LIB
bundle=$GENOME_DIR/reference/pypgx-bundle
touch "$GENOME_DIR/hla/database" "$GENOME_DIR/t1k_idx/index"
touch "$hla_dir/original" "$nf_dir/original"
exec 3>/dev/null
case_after bash-step-08-hla pass 1
PHASE=B2
case_after 60-nextflow pass 1
PHASE=B3
[[ ! -e $hla_dir && ! -e $nf_dir ]]
case_before 50-html-report-24
[[ ! -e $GENOME_DIR/hla && ! -e $GENOME_DIR/t1k_idx && -f $bundle/installed ]] || {
  echo 'Report sees a premature HLA install or lacks the pinned bundle' >&2
  exit 1
}
for dir in hla t1k_idx; do
  mkdir "$GENOME_DIR/$dir"
  set +e
  (set -e; case_before 51-text-report)
  rc=$?
  set -e
  [[ $rc -ne 0 ]]
  rmdir "$GENOME_DIR/$dir"
done
# A leaked HLA directory must fail before either report starts.
mkdir "$hla_dir"
set +e
(set -e; case_before 50-html-report-24)
rc=$?
set -e
[[ $rc -ne 0 ]]
if hidden "$HOLD/hla" "$hla_dir"; then exit 1; fi
rmdir "$hla_dir"
mv "$bundle" "$HOLD/test-bundle"
set +e
(set -e; case_before 51-text-report)
rc=$?
set -e
[[ $rc -ne 0 ]]
mv "$HOLD/test-bundle" "$bundle"
manifest="$GENOME_DIR/$SAMPLE/run_manifest.tsv"
printf 'data\tpypgx_bundle\tnot installed\ndata\thla_database\tnot installed (setup.sh installs it)\n' > "$manifest"
set +e
(set -e; case_after 50-html-report-24 pass 1)
rc=$?
set -e
[[ $rc -ne 0 ]]
printf 'data\tpypgx_bundle\tsynthetic\ndata\thla_database\tnot installed (setup.sh installs it)\n' > "$manifest"
case_after 50-html-report-24 pass 1
case_before 51-text-report
case_after 51-text-report pass 1
case_before 90-report-assets
[[ -f $nf_dir/original && ! -e $hla_dir ]]
case_after 90-report-assets pass 1
[[ -f $hla_dir/original && -f $nf_dir/original ]]
[[ -f $GENOME_DIR/hla/database && -f $GENOME_DIR/t1k_idx/index && ! -e $bundle ]]
echo 'Report visibility and restoration checks passed.'

PHASE=B4
mkdir -p "$nf_dir/$SAMPLE"
for root in "$GENOME_DIR/$SAMPLE" "$nf_dir/$SAMPLE"; do
  echo baseline > "$root/source"
  touch -t 202001010000 "$root/source"
done
touch -t 202001010001 "$HOLD/time"
case_before reports-and-pgx-correctness-clinical
for root in "$GENOME_DIR/$SAMPLE" "$nf_dir/$SAMPLE"; do
  [[ $(cat "$root/source") == baseline ]]
  echo rewritten > "$root/source"
done
case_after reports-and-pgx-correctness-clinical pass 1
case_before reports-and-pgx-correctness-reports
[[ $(cat "$GENOME_DIR/$SAMPLE/source") == rewritten && $(cat "$nf_dir/$SAMPLE/source") == rewritten ]]
case_after reports-and-pgx-correctness-reports pass 1
for root in "$GENOME_DIR/$SAMPLE" "$nf_dir/$SAMPLE"; do
  [[ $(cat "$root/source") == baseline && $root/source -ot $HOLD/time ]]
done
echo 'Ref5 rewrites reach their reader and leave Ref6 inputs intact.'
