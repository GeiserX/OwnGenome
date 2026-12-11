#!/usr/bin/env bash
# Steps 23 and 31 on a VEP VCF with no PASS record. Raw GATK HaplotypeCaller
# and FreeBayes calls carry FILTER '.', and the PASS-only tiers would report
# zero findings and exit 0. The steps must stop with a message instead, read
# '.' as PASS with ALLOW_UNFILTERED=1 or for an array export of chip-to-vcf,
# and keep reading PASS only when the VCF has a PASS record. When they read
# '.' as PASS they write <sample>_unfiltered.tsv with the reason, so the
# reports and Live carry the caveat; a later PASS-only run removes it once
# its summary has replaced the earlier one, so a PASS rerun that fails first
# leaves the earlier results with their note.
# The hook answers the FILTER check with FILTER_ANSWER ("PASS DOT OTHER
# CHIP": 1 when a record of that kind exists, CHIP 1 for the chip-to-vcf
# header), `bcftools +split-vep -l` with a CSQ field list, and creates the
# files the other calls write. With FAKE_BCF_MODE set it runs the check's own
# script instead, with the fake bcftools below on its PATH: a reader error must
# stop the step, never read as a VCF without records.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/sample1/vep"
printf '##fileformat=VCFv4.2\n' | gzip -c > "${GENOME_DIR}/sample1/vep/sample1_vep.vcf.gz"
: > "${GENOME_DIR}/sample1/vep/sample1_vep.vcf.gz.tbi"
use_output_hook

cat > "${CASE_WORK}/filter-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
case " $* " in
  *OwnGenome-chip-to-vcf*)
    if [ -n "${FAKE_BCF_MODE:-}" ]; then
      shift   # the image
      PATH="${CASE_WORK:?}/fake-bcftools:${PATH}" exec "$@"
    fi
    echo "${FILTER_ANSWER:?}"; exit 0 ;;
  *" +split-vep -l "*)
    # FAKE_NO_CSQ: a VCF without VEP's CSQ, which stops either step.
    [ -n "${FAKE_NO_CSQ:-}" ] && exit 0
    printf '0\tAllele\n1\tConsequence\n2\tIMPACT\n3\tSYMBOL\n4\tCLIN_SIG\n5\tMAX_AF\n' ;;
esac
exec "${CASE_WORK:?}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/filter-hook"
# The fake bcftools of FAKE_BCF_MODE: missing (no file to open), body (the
# header reads, the records do not) or many-pass (records without end, so
# bcftools dies of SIGPIPE once head has the first one, as with a real VCF).
mkdir -p "${CASE_WORK}/fake-bcftools"
cat > "${CASE_WORK}/fake-bcftools/bcftools" <<'FAKE'
#!/usr/bin/env bash
header() { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'; }
case "${FAKE_BCF_MODE:?}" in
  missing) echo "[E::hts_open_format] Failed to open file \"${*: -1}\" : No such file or directory" >&2; exit 1 ;;
  body)
    if [ "$2" = -h ]; then header; exit 0; fi
    echo "[E::bgzf_read] Read block operation failed with error 4 after 0 of 4 bytes" >&2; exit 1 ;;
  many-pass)
    if [ "$2" = -h ]; then header; exit 0; fi
    if [ "$3 $4" = "-f PASS" ]; then while :; do printf 'chr1\t1\t.\tA\tG\t.\tPASS\t.\n'; done; fi
    exit 0 ;;
esac
FAKE
chmod +x "${CASE_WORK}/fake-bcftools/bcftools"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/filter-hook"

# no_tier_ran NAME: no tier read the VCF after the refusal. The fake docker
# logs the arguments shell-quoted, so ',' can show as '\,'.
no_tier_ran() {
  if grep -qE 'bcftools view -f [.,\\]*PASS (-T |/genome)' "$FAKE_DOCKER_LOG"; then
    fail "$1 read the VCF's tiers after it found no PASS record"
  fi
}

# unnamed NAME: the FILTER check's messages name "the VCF", never the
# sample's file.
unnamed() {
  output_lacks "$1" "sample1_vep[.]vcf[.]gz (has no PASS|is an array)|FILTER column of [^ ]*sample1"
  output_has "$1" "the VCF (has no PASS|is an array)|FILTER column of the VCF"
}

# note_is STEP DIR REASON: the step's unfiltered note holds REASON.
note_is() {
  local f="${GENOME_DIR}/sample1/$2/sample1_unfiltered.tsv"
  [ -f "$f" ] || fail "$1 wrote no unfiltered note after reading '.' as PASS"
  [ "$(cat "$f" 2>/dev/null)" = "$(printf 'reason\n%s' "$3")" ] || fail "$1 unfiltered note is not reason $3: $(cat "$f" 2>/dev/null)"
}

for step in 23-clinical-filter 31-slivar; do
  case "$step" in 23-*) dir=clinical ;; *) dir=slivar ;; esac
  # Unfiltered calls, no opt-in: refused, nothing read.
  : > "$FAKE_DOCKER_LOG"
  export FILTER_ANSWER="0 1 0 0"
  run_rc "${step}-dot" "${SCRIPTS}/${step}.sh" sample1
  unnamed "${step}-dot"
  expect_rc "${step}-dot" 1
  output_has "${step}-dot" "has no PASS record: its calls are unfiltered \(FILTER '\.'\)"
  output_has "${step}-dot" 'ALLOW_UNFILTERED=1'
  no_tier_ran "$step"

  # Every record failed a filter: refused too.
  : > "$FAKE_DOCKER_LOG"
  export FILTER_ANSWER="0 0 1 0"
  run_rc "${step}-failed" "${SCRIPTS}/${step}.sh" sample1
  expect_rc "${step}-failed" 1
  output_has "${step}-failed" 'every record failed a filter'
  no_tier_ran "$step"

  # A non-chip VCF with the opt-in: '.' read as PASS, with a warning.
  : > "$FAKE_DOCKER_LOG"
  export FILTER_ANSWER="0 1 0 0"
  ALLOW_UNFILTERED=1 run_rc "${step}-optin" "${SCRIPTS}/${step}.sh" sample1
  unnamed "${step}-optin"
  output_has "${step}-optin" "ALLOW_UNFILTERED is set, so FILTER '\.' \(unfiltered\) records are read as PASS"
  docker_log_has 'bcftools view -f \.\\?,PASS /genome/sample1/vep/sample1_vep\.vcf\.gz' "${step} did not read '.,PASS' with ALLOW_UNFILTERED=1"
  note_is "${step}-optin" "$dir" allow_unfiltered

  # An array export of chip-to-vcf: '.' read as PASS without the opt-in.
  : > "$FAKE_DOCKER_LOG"
  export FILTER_ANSWER="0 1 0 1"
  run_rc "${step}-chip" "${SCRIPTS}/${step}.sh" sample1
  unnamed "${step}-chip"
  output_has "${step}-chip" 'is an array export'
  docker_log_has 'bcftools view -f \.\\?,PASS /genome/sample1/vep/sample1_vep\.vcf\.gz' "${step} did not read '.,PASS' for a chip-to-vcf export"
  note_is "${step}-chip" "$dir" array_export

  # A PASS rerun that fails before it replaces the results (no CSQ): no
  # earlier summary is left without its note. Step 23 keeps the chip run's
  # table and its note; step 31 removes its summary before anything else.
  summary="${GENOME_DIR}/sample1/${dir}/sample1_${dir}_summary.tsv"
  printf 'CHROM\tPOS\nchr1\t100\n' > "$summary"
  : > "$FAKE_DOCKER_LOG"
  export FILTER_ANSWER="1 0 0 0"
  FAKE_NO_CSQ=1 run_rc "${step}-rerun-fails" "${SCRIPTS}/${step}.sh" sample1
  expect_rc "${step}-rerun-fails" 1
  output_has "${step}-rerun-fails" 'No CSQ'
  if [ -f "$summary" ]; then
    note_is "${step}-rerun-fails" "$dir" array_export
    [ "$(cat "$summary")" = "$(printf 'CHROM\tPOS\nchr1\t100')" ] || fail "${step}-rerun-fails changed the earlier table"
  fi
  if [ "$dir" = clinical ] && [ ! -f "$summary" ]; then fail "${step}-rerun-fails removed the earlier table"; fi

  # bcftools cannot read the VCF, or only its header: the step stops before
  # any tier, never reading it as a VCF without records.
  for mode in missing body; do
    : > "$FAKE_DOCKER_LOG"
    FAKE_BCF_MODE=$mode run_rc "${step}-read-${mode}" "${SCRIPTS}/${step}.sh" sample1
    unnamed "${step}-read-${mode}"
    expect_rc "${step}-read-${mode}" 1
    output_has "${step}-read-${mode}" 'could not read the FILTER column'
    output_lacks "${step}-read-${mode}" 'no PASS record'
    no_tier_ran "${step} (${mode})"
  done

  # The check's own script on a VCF with PASS records without end: bcftools
  # dies of SIGPIPE after the first, which is no error. PASS only.
  : > "$FAKE_DOCKER_LOG"
  FAKE_BCF_MODE=many-pass run_rc "${step}-sigpipe" "${SCRIPTS}/${step}.sh" sample1
  output_lacks "${step}-sigpipe" 'could not read the FILTER column'
  docker_log_has 'bcftools view -f PASS /genome/sample1/vep/sample1_vep\.vcf\.gz' "${step} did not read PASS records after the SIGPIPE"

  # Unfiltered and failed records, no PASS: refused, and said so.
  : > "$FAKE_DOCKER_LOG"
  export FILTER_ANSWER="0 1 1 0"
  run_rc "${step}-mixed" "${SCRIPTS}/${step}.sh" sample1
  expect_rc "${step}-mixed" 1
  output_has "${step}-mixed" "some calls are unfiltered \(FILTER '\.'\) and the others failed a filter"
  no_tier_ran "$step"

  # A VCF with a PASS record: PASS only, as before.
  : > "$FAKE_DOCKER_LOG"
  export FILTER_ANSWER="1 0 0 0"
  run_rc "${step}-pass" "${SCRIPTS}/${step}.sh" sample1
  output_lacks "${step}-pass" 'no PASS record'
  docker_log_has 'bcftools view -f PASS /genome/sample1/vep/sample1_vep\.vcf\.gz' "${step} did not read PASS records"
  if grep -qE 'view -f \.\\?,PASS' "$FAKE_DOCKER_LOG"; then fail "${step} read '.' records of a VCF that has PASS records"; fi
  if [ -e "${GENOME_DIR}/sample1/${dir}/sample1_unfiltered.tsv" ]; then fail "${step} kept the unfiltered note of the earlier run on a VCF with PASS records"; fi
done
