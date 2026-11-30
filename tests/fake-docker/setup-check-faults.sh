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

# Bash runs a shebang-free shell executable and preserves pipefail for
# a version client that gets SIGPIPE when head closes the pipe.
no_shebang="${CASE_WORK}/no-shebang"
printf 'exit 42\n' > "$no_shebang"
chmod +x "$no_shebang"
verbose="${CASE_WORK}/verbose-engine"
cat > "$verbose" <<'ENGINE'
#!/usr/bin/env bash
if [ "$1" = --version ]; then
  echo 'client version'
  # Restore default SIGPIPE so runners that start steps with SIGPIPE ignored still exit 141.
  exec env --default-signal=PIPE sh -c 'head -c 1048576 /dev/zero | tr "\000" x'
fi
exec docker "$@"
ENGINE
chmod +x "$verbose"
for mode in bash og; do
  run_expect 42 "$mode-no-shebang" env OG_SETUP="$mode" CONTAINER_ENGINE="$no_shebang" "$validator"
  run_expect 141 "$mode-verbose-version" env OG_SETUP="$mode" CONTAINER_ENGINE="$verbose" "$validator"
  run_expect 1 "$mode-malformed-arches" env OG_SETUP="$mode" OG_ARCHES=bad-arch "$validator"
  output_has "$mode-malformed-arches" 'OG_ARCHES may name x86_64 and aarch64'
done

raw=$(printf '\377')
raw_engine="$engine-$raw"
cp -p "$engine" "$raw_engine"
for setting in CONTAINER_ENGINE OG_ARCHES TOOLS THREADS READ_COUNT_CHECK HLA_DB_RELEASE GENOME_DIR REF_FASTA OG_DOWNLOADS NXF_WORK PATH; do
  value=$raw
  case "$setting" in
    CONTAINER_ENGINE) value=$raw_engine ;;
    PATH) value="$PATH/$raw:$PATH" ;;
  esac
  n_calls=$(wc -l < "$FAKE_DOCKER_LOG")
  run_expect 1 "raw-$setting" env "$setting=$value" "${check[@]}"
  output_has "raw-$setting" "setup check configuration: $setting is not valid UTF-8"
  output_lacks "raw-$setting" 'System Requirements|\[OK\]'
  [ "$n_calls" -eq "$(wc -l < "$FAKE_DOCKER_LOG")" ] || fail "$setting was checked after an engine call"
done
raw_checkout="${CASE_WORK}/checkout-$raw"
ln -s "$REPO_ROOT" "$raw_checkout"
run_expect 1 raw-checkout-bash env OG_SETUP=bash "$raw_checkout/scripts/validate-setup.sh"
output_has raw-checkout-bash 'setup check configuration: PGP_ROOT is not valid UTF-8'
run_expect 1 raw-checkout-og env OG_SETUP=og "$raw_checkout/scripts/validate-setup.sh"
output_has raw-checkout-og 'setup check configuration: PGP_ROOT is not valid UTF-8'
output_lacks raw-checkout-og 'System Requirements|\[OK\]'

dict="${fasta%.fasta}.dict"
printf '@SQ\tSN:chr2\tLN:1234\n' > "$dict"
run_expect 1 dictionary-mismatch "${check[@]}"
grep -Fx "  [FAIL]  The sequence dictionary $dict does not list the names and lengths of $fasta.fai: it was made from another FASTA" \
  "$CASE_WORK/dictionary-mismatch.out" || fail 'the dictionary diagnostic did not name the FASTA index path'
cp "$fasta.fai" "$fasta.fai-original"
printf 'chr\377\t248956422\t6\t60\t61\n' > "$fasta.fai"
printf '@SQ\tSN:chr\376\tLN:248956422\n' > "$dict"
run_expect 1 dictionary-bytes-bash env OG_SETUP=bash "$validator"
run_expect 1 dictionary-bytes-og "${check[@]}"
# gawk can also warn about invalid multibyte input in a UTF-8 locale.
for mode in bash og; do
  grep -Fx "  [FAIL]  The sequence dictionary $dict does not list the names and lengths of $fasta.fai: it was made from another FASTA" \
    "$CASE_WORK/dictionary-bytes-$mode.out" || fail "$mode did not diagnose the byte mismatch"
done
mv "$fasta.fai-original" "$fasta.fai"
if [ "$(id -u)" -ne 0 ]; then
  printf '@SQ\tSN:chr1\tLN:248956422\n' > "$dict"
  chmod 000 "$dict"
  run_expect 2 dictionary-unreadable-bash env OG_SETUP=bash "$validator"
  run_expect 2 dictionary-unreadable-og "${check[@]}"
  output_has dictionary-unreadable-og 'cannot read sequence dictionary.*Permission denied'
  output_lacks dictionary-unreadable-og 'does not list the names and lengths'
fi
rm -f "$dict"

# With no build in this header, an inconclusive reference comparison must
# not hide the planted REF mismatch, even when the FASTA contains a quote.
mkdir -p "$GENOME_DIR/sample1/vcf"
printf 'fixture\n' > "$GENOME_DIR/sample1/vcf/sample1.vcf.gz"
touch "$GENOME_DIR/sample1/vcf/sample1.vcf.gz.tbi"
quoted_fasta="$GENOME_DIR/reference/GRCh38's.fasta"
ln -s "$fasta" "$quoted_fasta"
ln -s "$fasta.fai" "$quoted_fasta.fai"
cat > "${CASE_WORK}/vcf-hook" <<'HOOK'
#!/usr/bin/env bash
shift
case "$1:$2:$3" in
  bcftools:view:-h)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  sh:-c:*)
    sh -n -c "$3" || exit
    [ "${5:-}" = /genome/sample1/vcf/sample1.vcf.gz ] || exit 3
    [ "${6:-}" = "/genome/reference/GRCh38's.fasta" ] || exit 4
    echo '1000 262' ;;
esac
HOOK
chmod +x "${CASE_WORK}/vcf-hook"
for mode in bash og; do
  run_expect 1 "apostrophe-$mode" env OG_SETUP="$mode" \
    REF_FASTA="$quoted_fasta" FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/vcf-hook" "$validator" sample1
  output_has "apostrophe-$mode" 'VCF REF bases differ from the reference in 738 of the first 1000 records'
done

copy="${CASE_WORK}/checkout"
mkdir -p "$copy/scripts" "$copy/assets" "$copy/rust"
cp -R "${SCRIPTS}/lib" "$copy/scripts/"
cp "${SCRIPTS}/validate-setup.sh" "$copy/scripts/"
[ ! -f "${SCRIPTS}/validate-setup.real.sh" ] || cp "${SCRIPTS}/validate-setup.real.sh" "$copy/scripts/"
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
printf '# bad config comment: \377\n' > "$copy/scripts/setup.sh"
run_expect 1 raw-settings-file "${check_copy[@]}"
output_has raw-settings-file 'setup check configuration: cannot read .*scripts/setup.sh'
output_lacks raw-settings-file 'System Requirements|\[OK\]'
rm "$copy/scripts/setup.sh"


run_expect 2 raw-sample "${check[@]}" "sample-$raw"
LC_ALL=C grep -aqF "invalid sample name 'sample-$raw'" "$CASE_WORK/raw-sample.out" ||
  fail 'the invalid sample name was not reported'

if [ "$(id -u)" -ne 0 ]; then
  chmod 000 "$copy/assets/pgs_scores.tsv"
  for mode in bash og; do
    run_expect 0 "unreadable-pgs-$mode" env OG_SETUP="$mode" "$copy/scripts/validate-setup.sh"
    output_has "unreadable-pgs-$mode" '\[WARN\].*PGS Catalog manifest missing or unreadable:.*assets/pgs_scores\.tsv'
    output_lacks "unreadable-pgs-$mode" 'all 0 of assets/pgs_scores.tsv'
  done
  chmod 600 "$copy/assets/pgs_scores.tsv"
fi
rm -f "$copy/assets/pgs_scores.tsv"
for mode in bash og; do
  run_expect 0 "missing-pgs-$mode" env OG_SETUP="$mode" "$copy/scripts/validate-setup.sh"
  output_has "missing-pgs-$mode" '\[WARN\].*PGS Catalog manifest missing or unreadable:.*assets/pgs_scores\.tsv'
  output_lacks "missing-pgs-$mode" 'all 0 of assets/pgs_scores.tsv'
done

# --help works identically in both bash and og modes.
for mode in bash og; do
  run_expect 0 "help-$mode" env OG_SETUP="$mode" "$validator" --help
  output_has "help-$mode" 'usage: og setup check \[SAMPLE\]'
done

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
run_expect 0 legacy-fallback env -u OG_SETUP OG="$legacy" "$validator"
output_has legacy-fallback 'FASTA index \(\.fai\) present'
OG="$legacy" run_expect 1 legacy-explicit "${check[@]}"
output_has legacy-explicit 'cannot run og setup check'

# Trailing-newline REF_FASTA with no trimmed-name alias: both Bash and Rust
# preserve REF_FASTA_C and catch the REF mismatch.
nl_fasta="$GENOME_DIR/reference/GRCh38_nl.fasta"$'\n'
ln -s "$fasta" "$nl_fasta"
ln -s "$fasta.fai" "${nl_fasta}.fai"
cat > "${CASE_WORK}/vcf-nl-hook" <<'HOOK'
#!/usr/bin/env bash
shift
case "$1:$2:$3" in
  bcftools:view:-h)
    printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' ;;
  sh:-c:*)
    want="/genome/reference/GRCh38_nl.fasta"$'\n'
    [ "${6:-}" = "$want" ] || exit 4
    echo '5 1' ;;
esac
HOOK
chmod +x "${CASE_WORK}/vcf-nl-hook"
for mode in bash og; do
  run_expect 1 "trailing-nl-ref-$mode" env OG_SETUP="$mode"     REF_FASTA="$nl_fasta" FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/vcf-nl-hook" "$validator" sample1
  output_has "trailing-nl-ref-$mode" 'VCF REF bases differ from the reference in 4 of the first 5 records'
done

# Non-UTF-8 resolved work dir is refused up front in both Bash and Rust.
raw_fe=$(printf '\376')
mkdir -p "${CASE_WORK}/wdir-${raw}" "${CASE_WORK}/wdir-${raw_fe}"
touch "${CASE_WORK}/wdir-${raw_fe}/task1"
ln -s "${CASE_WORK}/wdir-${raw}" "${CASE_WORK}/wlink-a"
ln -s "${CASE_WORK}/wdir-${raw_fe}" "${CASE_WORK}/wlink-b"
for mode in bash og; do
  n_calls=$(wc -l < "$FAKE_DOCKER_LOG")
  run_expect 1 "raw-workdir-$mode" env OG_SETUP="$mode" NXF_WORK="${CASE_WORK}/wlink-b" "$validator" sample1
  output_has "raw-workdir-$mode" 'setup check configuration: work directory is not valid UTF-8'
  output_lacks "raw-workdir-$mode" 'System Requirements|\[OK\]'
  [ "$n_calls" -eq "$(wc -l < "$FAKE_DOCKER_LOG")" ] || fail "raw-workdir-$mode called engine before refusal"
done

# Invalid UTF-8 in a settings file precedes outside REF_FASTA (exit 1, not 2).
printf '# bad config comment: \377\n' > "$copy/scripts/setup.sh"
n_calls=$(wc -l < "$FAKE_DOCKER_LOG")
run_expect 1 raw-settings-before-ref env REF_FASTA="/outside/ref.fasta" "${check_copy[@]}"
output_has raw-settings-before-ref 'setup check configuration: cannot read .*scripts/setup.sh'
output_lacks raw-settings-before-ref 'outside GENOME_DIR'
[ "$n_calls" -eq "$(wc -l < "$FAKE_DOCKER_LOG")" ] || fail "raw-settings-before-ref called engine before refusal"
rm -f "$copy/scripts/setup.sh"

# Stale index with a non-UTF-8 filename warns in both Bash and Rust.
mkdir -p "$GENOME_DIR/sample1/aligned"
touch -d '2020-01-01 00:00:00 UTC' "$GENOME_DIR/sample1/aligned/bad-${raw}.bam.bai"
printf 'bam\n' > "$GENOME_DIR/sample1/aligned/bad-${raw}.bam"
for mode in bash og; do
  run_expect 0 "stale-raw-index-$mode" env OG_SETUP="$mode" "$validator" sample1
  LC_ALL=C grep -aqF "Index older than its data file: sample1/aligned/bad-${raw}.bam.bai" "$CASE_WORK/stale-raw-index-$mode.out" ||
    fail "stale-raw-index-$mode did not warn for raw-byte stale index"
done
rm -f "$GENOME_DIR/sample1/aligned/bad-${raw}.bam" "$GENOME_DIR/sample1/aligned/bad-${raw}.bam.bai"
