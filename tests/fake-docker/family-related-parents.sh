#!/usr/bin/env bash
# Step 38 with parents who are related: a correct family goes on with a
# warning, a wrong sample far from the expected number stops the step, and the
# warning says in family_report.md what the check cannot rule out.
# The last part runs the step again on a family of two partners, refused before or
# passed before: while it runs, and after its joint call failed or the run was
# killed, their couple screen is held. Only a check that ends and passes shows it.
# og family runs for real. somalier's tables are written here: the numbers are
# what its formula gives on simulated genotypes, no real person's data.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS GLNEXUS_MEM=8 FAKE_DOCKER_MEM_BYTES=33252012032
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/reference/somalier"
printf 'sites\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
for member in gf kid k1 k2 fa; do
  seed_sample "$GENOME_DIR" "$member"
  seed_fixture_pair "$GENOME_DIR" "$member"
done
use_output_hook
cat > "${CASE_WORK}/family-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
if [ "${2:-}" = bash ] && [ "${3:-}" = /pgp-input-validation.sh ]; then
  shift 3
  fake_input_check "$@"
  exit
fi
case "${*:2}" in
  glnexus_cli*)
    case "${GLNEXUS_DOES:-}" in
      fail) exit 1 ;;
      wait) : > "${CASE_WORK}/joint-call"
        for _ in $(seq 600); do [ ! -e "${CASE_WORK}/joint-call-go" ] || break; sleep 0.1; done ;;
    esac
    printf 'BCF\n'; exit 0 ;;
  "bcftools view -Oz -o /genome/family/family.new.vcf.gz "*)
    # The joint call: a header with the two members, and the BGZF end-of-file block.
    { { printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n'
        printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\t%s\n' "$MEMBER_A" "$MEMBER_B"; } | gzip -c
      printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
    } > "$(host_path /genome/family/family.new.vcf.gz)"
    exit 0 ;;
  *"/somalier-gvcf-sites.awk"*)
    while [ "$1" != _ ]; do shift; done
    printf '##fileformat=VCFv4.2\n' | gzip -c > "$(host_path "$4")"
    : > "$(host_path "$4").tbi"
    exit 0 ;;
  "somalier relate "*)
    cp "${SOMALIER_TABLES}"/family.*.tsv "$(host_path /genome/family/somalier)/"
    exit ;;
  "/pgp-bin/og family "*)
    shift
    mapped=()
    for a in "$@"; do
      k=""
      case "$a" in [A-Za-z0-9]*=/*) k="${a%%=*}=" a=${a#*=} ;; esac
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("${k}${h}"); else mapped+=("${k}${a}"); fi
    done
    exec "${mapped[@]}" ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/family-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/family-hook" SOMALIER_TABLES="${CASE_WORK}/somalier-tables"
mkdir -p "$SOMALIER_TABLES"
F="${GENOME_DIR}/family"
CANNOT="This check cannot rule out that a close relative's sample is in this place. Check the samples."

# The two sequenced members of each family are the last names of its function.
cousins() {   # the parents are first cousins: grandfather and child, 0.375 in the pedigree, 0.323 for somalier
  MEMBER_A=gf MEMBER_B=kid
  printf '%s\n' 'a male . .' 'b female . .' 'gf male a b' 'ga female a b' 'gm female . .' 'gh male . .' \
    'dad male gf gm' 'mum female gh ga' 'kid male dad mum'
}
three_quarter() {   # one father, two mothers who are sisters: the children, 0.375 for both
  MEMBER_A=k1 MEMBER_B=k2
  printf '%s\n' 'a male . .' 'b female . .' 's1 female a b' 's2 female a b' 'dad male . .' 'k1 male dad s1' 'k2 male dad s2'
}
siblings() {   # the parents are brother and sister: father and child, 0.75 in the pedigree, 0.571 for somalier
  MEMBER_A=fa MEMBER_B=kid
  printf '%s\n' 'a male . .' 'b female . .' 'fa male a b' 'mum female a b' 'kid male fa mum'
}

# step NAME FAMILY RELATEDNESS IBS0 EXIT: the whole step on FAMILY, with somalier's numbers for its two members
step() {
  rm -rf "$F"
  mkdir -p "$F"
  "$2" > "${CASE_WORK}/pedigree.txt"
  { echo 'sample sex father mother'; cat "${CASE_WORK}/pedigree.txt"; } | tr ' ' '\t' > "${F}/pedigree.tsv"
  export MEMBER_A MEMBER_B
  printf '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n%s\t%s\t%s\t%s\t5000\t17000\n' \
    "$MEMBER_A" "$MEMBER_B" "$3" "$4" > "${SOMALIER_TABLES}/family.pairs.tsv"
  { printf '#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n'
    printf 'family\t%s\t30\t0.01\t350\t0\t200\t40\t15\n' "$MEMBER_A" "$MEMBER_B"; } > "${SOMALIER_TABLES}/family.samples.tsv"
  : > "$FAKE_DOCKER_LOG"
  run_expect "$5" "$1" "${SCRIPTS}/38-family.sh" family
}
# goes_on NAME FAMILY RELATEDNESS IBS0: the step ends, and the log and the report carry the warning
goes_on() {
  step "$@" 0
  output_has "$1" 'WARNING: '
  output_has "$1" "$CANNOT"
  grep -qF -- "$CANNOT" "${F}/family_report.md" || fail "$1: family_report.md does not say what the check cannot rule out"
}
# stops NAME FAMILY RELATEDNESS IBS0: exit 1 before any phasing, and the report is the refusal
stops() {
  step "$@" 1
  awk -F'\t' '/\tmismatch\t/ { bad = 1 } END { exit !bad }' "${F}/relationships.tsv" || fail "$1: relationships.tsv names no wrong pair"
  grep -qF '**Refused.**' "${F}/family_report.md" || fail "$1: the report of a stopped family is not the refusal"
}

# The three correct families
goes_on correct-cousins       cousins       0.323 765
goes_on correct-three-quarter three_quarter 0.340 779
goes_on correct-siblings      siblings      0.571 0
# One wrong sample of each kind
stops unrelated-cousins       cousins       -0.056 2043   # an unrelated person as the grandfather
stops unrelated-three-quarter three_quarter -0.003 1936   # an unrelated person as one child
stops unrelated-siblings      siblings      0.014 1875    # an unrelated person as the child
stops uncle-as-child          siblings      0.454 657     # the father's brother as the child
stops one-sample-twice        siblings      1.000 0       # the father's sample as the child too
stops father-as-child         cousins       0.500 0       # the grandfather's own son as his grandchild
# What relatedness cannot see: the child's brother as the child, a warning only
goes_on brother-as-child      cousins       0.337 640

# --- the step runs again ------------------------------------------------------------------
# partners RELATEDNESS IBS0: two partners, with somalier's numbers for them
partners() {
  MEMBER_A=fa MEMBER_B=gf
  printf 'sample\tsex\tfather\tmother\tpartner\nfa\tfemale\t.\t.\tgf\ngf\tmale\t.\t.\tfa\n' > "${CASE_WORK}/partners.tsv"
  printf '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\nfa\tgf\t%s\t%s\t5000\t17000\n' "$1" "$2" > "${SOMALIER_TABLES}/family.pairs.tsv"
  { printf '#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n'
    printf 'family\tfa\t30\t0.01\t350\t150\t200\t40\t0.1\nfamily\tgf\t30\t0.01\t350\t0\t200\t40\t15\n'; } > "${SOMALIER_TABLES}/family.samples.tsv"
}
again() { run_expect "$1" "$2" "${SCRIPTS}/38-family.sh" family "${CASE_WORK}/partners.tsv"; }
# screen WANT WHEN: the couple screen of the two on the family's page: held or shown
screen() {
  local got
  got=$("${REPO_ROOT}/bin/og" live family state "$F" | jq -er '.couples[0].held | if . == true then "held" elif . == false then "shown" else error("no answer") end') || got=error
  [ "$got" = "$1" ] || fail "$2: the couple screen is ${got}, not $1"
}
refuse() { partners 0.500 0; again 1 "$1"; screen held "$1"; }

rm -rf "$F"
mkdir -p "$F"
partners -0.003 1936
again 0 partners-pass
screen shown partners-pass
refuse partners-refused
[ -f "${F}/relationships.tsv" ] || fail "the refused check left no relationships.tsv"

GLNEXUS_DOES=fail again 1 joint-call-fails
[ ! -e "${F}/relationships.tsv" ] && [ -e "${F}/members.tsv" ] || fail "the failed run left another folder than this case is about: $(ls "$F")"
screen held "after a joint call that failed"
GLNEXUS_DOES=fail again 1 joint-call-fails-twice
screen held "after a second one that failed"

# The pipeline moves the check's tables alone, and publishes the new members.tsv later.
refuse pipeline-refused
mkdir -p "${F}/previous/29990101T000000Z"
mv "${F}"/{relationships,sex_check}.tsv "${F}/family_report.md" "${F}/previous/29990101T000000Z/"
screen held "a pipeline run that did not end"
printf '\n' >> "${F}/members.tsv"
screen held "a pipeline run that did not end, with its new members"
rm -rf "${F}/previous"

refuse killed-refused
rm -f "${CASE_WORK}/joint-call"
GLNEXUS_DOES="wait" "${SCRIPTS}/38-family.sh" family "${CASE_WORK}/partners.tsv" > "${CASE_WORK}/killed.out" 2>&1 &
step_pid=$!
for _ in $(seq 600); do [ ! -e "${CASE_WORK}/joint-call" ] || break; sleep 0.2; done
[ -e "${CASE_WORK}/joint-call" ] || fail "the step did not get to its joint call: $(cat "${CASE_WORK}/killed.out")"
screen held "while the step runs"
kill -KILL "$step_pid"
wait "$step_pid" 2>/dev/null || true
: > "${CASE_WORK}/joint-call-go"
screen held "after the step was killed"

# The way out: a run that ends, with a check that passes.
partners -0.003 1936
again 0 partners-pass-again
screen shown "after a new check that passed"
GLNEXUS_DOES=fail again 1 joint-call-fails-after-a-pass
screen held "after a joint call that failed, with an earlier check that passed"
again 0 partners-pass-once-more
screen shown "after a check that ended"
