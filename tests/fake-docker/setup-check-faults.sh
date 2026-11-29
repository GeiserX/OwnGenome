#!/usr/bin/env bash
# Plant one setup fault at a time so another check cannot mask it.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
fasta="$GENOME_DIR/reference/GRCh38_no_alt_analysis_set.fasta"
validator="${SCRIPTS}/validate-setup.sh"
check=(env OG_SETUP=og "$validator")

if [ "$(id -u)" -ne 0 ]; then
  chmod 000 "$fasta"
  run_expect 1 unreadable-fasta "${check[@]}"
  output_has unreadable-fasta 'cannot read reference FASTA.*Permission denied'
  output_lacks unreadable-fasta '\[OK\].*GRCh38 FASTA:'
  chmod 600 "$fasta"

  chmod 000 "$fasta.fai"
  run_expect 2 unreadable-index "${check[@]}"
  output_has unreadable-index 'cannot read FASTA index.*Permission denied'
  output_lacks unreadable-index 'FASTA index \(\.fai\) present|Reference has no ALT'
  chmod 600 "$fasta.fai"
fi

engine="${CASE_WORK}/engine"
cat > "$engine" <<'ENGINE'
#!/usr/bin/env bash
if [ "$1" = --version ]; then
  echo 'unusable client'
  exit 42
fi
exec docker "$@"
ENGINE
chmod +x "$engine"
run_expect 0 engine-info "$engine" info
CONTAINER_ENGINE=$engine run_expect 42 failed-version "${check[@]}"
output_lacks failed-version 'Docker installed|Docker daemon is running'

raw=$(printf '\377')
raw_engine="$engine-$raw"
cp -p "$engine" "$raw_engine"
CONTAINER_ENGINE=$raw_engine run_expect 42 raw-engine-path "${check[@]}"
PATH="$CASE_WORK:$PATH" CONTAINER_ENGINE="${raw_engine##*/}" \
  run_expect 42 raw-engine-command "${check[@]}"
output_lacks raw-engine-path 'Docker installed|Docker daemon is running'
output_lacks raw-engine-command 'Docker installed|Docker daemon is running'

dict="${fasta%.fasta}.dict"
printf '@SQ\tSN:chr2\tLN:1234\n' > "$dict"
run_expect 1 dictionary-mismatch "${check[@]}"
grep -Fx "  [FAIL]  The sequence dictionary $dict does not list the names and lengths of $fasta.fai: it was made from another FASTA" \
  "$CASE_WORK/dictionary-mismatch.out" || fail 'the dictionary diagnostic did not name the FASTA index path'
rm -f "$dict"

copy="${CASE_WORK}/checkout"
mkdir -p "$copy/scripts" "$copy/assets" "$copy/rust"
cp -R "${SCRIPTS}/lib" "$copy/scripts/"
cp "$REPO_ROOT/assets/pgs_scores.tsv" "$copy/assets/"
cp "$REPO_ROOT/rust/og.sh" "$copy/rust/"
ln -s "$REPO_ROOT/bin" "$copy/bin"
check_copy=(env PGP_ROOT="$copy" "$REPO_ROOT/bin/og" setup check)

for pin in ROH_AF_PANEL_URL KIR_DB_RELEASE; do
  sed "/^$pin=/d" "$REPO_ROOT/versions.env" > "$copy/versions.env"
  run_expect 1 "$pin" "${check_copy[@]}"
  output_has "$pin" "setup check configuration: $pin"
  output_lacks "$pin" '\[OK\]|Setup validation'
done
cp "$REPO_ROOT/versions.env" "$copy/"

REF_FASTA="${fasta}-$raw" run_expect 1 raw-fasta "${check[@]}"
output_has raw-fasta 'REF_FASTA.*not valid UTF-8'
output_lacks raw-fasta '\[OK\].*GRCh38 FASTA:'
run_expect 2 raw-sample "${check[@]}" "sample-$raw"
LC_ALL=C grep -aqF "invalid sample name 'sample-$raw'" "$CASE_WORK/raw-sample.out" ||
  fail 'the invalid sample name was not reported'

if [ "$(id -u)" -ne 0 ]; then
  chmod 000 "$copy/assets/pgs_scores.tsv"
  run_expect 0 unreadable-pgs "${check_copy[@]}"
  output_has unreadable-pgs 'cannot read PGS manifest.*Permission denied'
  output_lacks unreadable-pgs 'all 0 of assets/pgs_scores.tsv'
  chmod 600 "$copy/assets/pgs_scores.tsv"
fi
rm -f "$copy/assets/pgs_scores.tsv"
run_expect 0 missing-pgs "${check_copy[@]}"
output_has missing-pgs 'cannot read PGS manifest.*No such file'
output_lacks missing-pgs 'all 0 of assets/pgs_scores.tsv'

# An older og lists setup verbs and returns 0 for unknown-verb help.
legacy="${CASE_WORK}/og-before-check"
cat > "$legacy" <<'OG'
#!/usr/bin/env bash
if [ "$*" = 'setup check --help' ]; then
  printf 'usage: og setup fetch URL DEST\n       og setup plan [--all]\n'
  exit 0
fi
exit 2
OG
chmod +x "$legacy"
OG="$legacy" run_expect 0 legacy-fallback "$validator"
output_has legacy-fallback 'FASTA index \(\.fai\) present'
OG="$legacy" run_expect 1 legacy-explicit "${check[@]}"
output_has legacy-explicit 'cannot run og setup check'
