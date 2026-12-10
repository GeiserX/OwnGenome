#!/usr/bin/env bash
# Step 50 without a declared sex must let MEGAnE estimate it (-sex auto, its
# default) instead of passing -sex unknown, which reads chrX and chrY as
# diploid; a declared sex is passed as it is. The bash step and the MEI
# process alike.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "${GENOME_DIR}/reference/megane"
printf 'kmers\n' > "${GENOME_DIR}/reference/megane/GRCh38_no_alt_analysis_set.mk"
printf '1\n' > "${GENOME_DIR}/reference/megane/GRCh38_no_alt_analysis_set.mi"
cat > "${CASE_WORK}/mei-hook" <<HOOK
#!/usr/bin/env bash
# The samtools pass writes the chromosomes MEGAnE reads; stop at MEGAnE itself.
case " \$* " in
  *" call_genotype_38 "*) exit 33 ;;
  *_mei_mainchr.txt*) printf 'chr1\nchrX\nchrY\n' > "${GENOME_DIR}/sample1/mei/sample1_mei_mainchr.txt" ;;
esac
HOOK
chmod +x "${CASE_WORK}/mei-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/mei-hook"

run_expect 33 mei-no-sex "${SCRIPTS}/50-mei.sh" sample1
docker_log_has '^run image=[^ ]*megane[^ ]* :: .* call_genotype_38 .* -sex auto ' \
  "step 50 without a sex did not pass -sex auto to MEGAnE"
if grep -qE 'call_genotype_38 .* -sex unknown ' "$FAKE_DOCKER_LOG"; then
  fail "step 50 without a sex passed -sex unknown, which reads chrX and chrY as diploid"
fi
grep -q 'Sex: not declared' "${CASE_WORK}/mei-no-sex.out" \
  || fail "step 50 without a sex did not say MEGAnE estimates it"

: > "$FAKE_DOCKER_LOG"
run_expect 33 mei-male "${SCRIPTS}/50-mei.sh" sample1 male
docker_log_has '^run image=[^ ]*megane[^ ]* :: .* call_genotype_38 .* -sex male ' \
  "step 50 did not pass the declared sex to MEGAnE"

# The MEI process maps a blank samplesheet sex the same way.
grep -qE "def sex = meta.sex in \['male', 'female'\] \? meta.sex : 'auto'$" "${REPO_ROOT}/modules/local/mei/main.nf" \
  || fail "the MEI process does not pass -sex auto for a blank sex"
