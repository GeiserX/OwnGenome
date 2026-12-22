#!/usr/bin/env bash
# Step 38: before somalier extract, each member's gVCF goes through
# scripts/lib/somalier-gvcf-sites.awk (reference blocks and records with a
# site's own two alleles only), and somalier extracts from that copy, not
# from the gVCF: somalier reads the first two AD values of any record with
# <*> at a site, and DeepVariant writes <*> on its calls of another ALT too.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS GLNEXUS_MEM=8
seed_reference "$GENOME_DIR"
mkdir -p "${GENOME_DIR}/reference/somalier" "${GENOME_DIR}/family"
printf 'sites\n' > "${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz"
printf 'sample\tsex\nparent1\tfemale\nparent2\tmale\nchild\tfemale\n' > "${GENOME_DIR}/family/pedigree.tsv"
for member in parent1 parent2 child; do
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
case "$*" in
  *" glnexus_cli "*) printf 'BCF\n'; exit 0 ;;
  *"bcftools view -Oz -o /genome/family/family.vcf.gz "*)
    # A finished family VCF: a header and the BGZF end-of-file block.
    { printf '##fileformat=VCFv4.2\n' | gzip -c
      printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
    } > "$(host_path /genome/family/family.vcf.gz)"
    exit 0 ;;
  *"/somalier-gvcf-sites.awk"*)
    # The filtered gVCF ($3 after the _) and its index.
    while [ "$1" != _ ]; do shift; done
    printf '##fileformat=VCFv4.2\n' | gzip -c > "$(host_path "$4")"
    : > "$(host_path "$4").tbi"
    exit 0 ;;
  # Stop after the extracts: only their inputs matter here.
  *" somalier relate "*) exit 33 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/family-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/family-hook"

: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=33252012032 run_expect 33 family-somalier "${SCRIPTS}/38-family.sh" family
for member in parent1 parent2 child; do
  docker_log_has "/somalier-gvcf-sites\\.awk:ro .* _ /genome/reference/somalier/sites\\.hg38\\.vcf\\.gz /genome/[^ ]*/${member}\\.g\\.vcf\\.gz /genome/family/somalier/gvcf/${member}\\.g\\.vcf\\.gz" \
    "step 38 did not keep only reference blocks and site-allele records of ${member}'s gVCF for somalier"
  docker_log_has "somalier extract .* /genome/family/somalier/gvcf/${member}\\.g\\.vcf\\.gz *\$" \
    "step 38 ran somalier extract on ${member}'s gVCF instead of the filtered copy"
done
if awk '/somalier extract / && !/ \/genome\/family\/somalier\/gvcf\/[a-z0-9]+\.g\.vcf\.gz *$/ { bad = 1 } END { exit !bad }' "$FAKE_DOCKER_LOG"; then
  fail "step 38 ran somalier extract on a member's gVCF as it came"
fi

# --- FAMILY_IBD_ONLY and the relationship check ------------------------------------------
# A run whose check stops it (here the parents' samples swapped: every pair
# keeps its relatedness, the reads show the other sex) has already written
# its joint call. The shared segments alone must not publish results from it.
# og family runs for real; somalier relate's tables are written here.
F="${GENOME_DIR}/family"
PANEL="${GENOME_DIR}/reference/ancestry_fine/test"
mkdir -p "${PANEL}/panel" "${PANEL}/maps"
echo installed > "${PANEL}/panel/DONE"
export ANCESTRY_FINE_DIR="$PANEL"
printf 'sample\tsex\tfather\tmother\nparent1\tfemale\t.\t.\nparent2\tmale\t.\t.\nchild\tfemale\tparent2\tparent1\n' > "${F}/pedigree.tsv"
export SOMALIER_TABLES="${CASE_WORK}/somalier-tables"
mkdir -p "$SOMALIER_TABLES"
printf '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\nparent1\tchild\t0.5\t0\t4000\t5000\nparent2\tchild\t0.5\t0\t4000\t5000\nparent1\tparent2\t0.0\t600\t2000\t5000\n' > "${SOMALIER_TABLES}/family.pairs.tsv"
# samples P1_X_HET P1_Y P2_X_HET P2_Y: somalier's samples table for the parents' chrX and chrY
samples() {
  printf '#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n'
  printf 'family\tparent1\t30\t0.01\t350\t%s\t200\t40\t%s\nfamily\tparent2\t30\t0.01\t350\t%s\t200\t40\t%s\n' "$@"
  printf 'family\tchild\t30\t0.01\t350\t150\t200\t40\t0.1\n'
}
AS_DECLARED=(150 0.1 0 15) SWAPPED=(0 15 150 0.1)
cat > "${CASE_WORK}/check-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
# kill_at POINT: with KILL_AT=POINT, the step dies here (kill -9), as when the machine goes down
kill_at() {
  [ "${KILL_AT:-}" = "$1" ] || return 0
  kill -9 "$(cat "${CASE_WORK}/step.pid")"
  exit 1
}
COMMAND="${*:2}"
case "$COMMAND" in
  glnexus_cli*) [ -z "${FAIL_GLNEXUS:-}" ] || exit 42; kill_at glnexus ;;
  "bcftools view -Oz -o /genome/family/family.vcf.gz "*)
    [ "${KILL_AT:-}" != view ] || printf 'half' > "$(host_path /genome/family/family.vcf.gz)"
    kill_at view ;;
  "bcftools index "*" /genome/family/family.vcf.gz") kill_at index ;;
  "somalier extract "*) kill_at extract ;;
  "somalier relate "*)
    if [ "${KILL_AT:-}" = relate ]; then
      cp "${SOMALIER_TABLES}/family.pairs.tsv" "$(host_path /genome/family/somalier)/"
      head -n 1 "${SOMALIER_TABLES}/family.samples.tsv" > "$(host_path /genome/family/somalier)/family.samples.tsv"
    fi
    kill_at relate ;;
  "/pgp-bin/og family check "*) kill_at check ;;
esac
case "${*:2}" in
  "/pgp-bin/og family check "*|"/pgp-bin/og family ibd "*|"/pgp-bin/og family prepare "*)
    shift
    mapped=()
    for a in "$@"; do
      k=""
      case "$a" in [A-Za-z0-9]*=/*) k="${a%%=*}=" a=${a#*=} ;; esac
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("${k}${h}"); else mapped+=("${k}${a}"); fi
    done
    rc=0
    "${mapped[@]}" || rc=$?
    case "$COMMAND" in "/pgp-bin/og family prepare "*) kill_at prepare ;; esac
    exit "$rc" ;;
  "bcftools index "*" /genome/family/family.vcf.gz")
    [ -z "${STOP_AT_INDEX:-}" ] || exit 41
    echo index > "$(host_path /genome/family/family.vcf.gz).tbi"
    exit ;;
  "somalier relate "*)
    cp "${SOMALIER_TABLES}"/family.*.tsv "$(host_path /genome/family/somalier)/"
    exit ;;
  *'$2/family.vcf.gz'*)   # the panel's SNVs of the joint call: too few on every chromosome
    : > "$(host_path /genome/family/ibd)/chroms.txt"
    exit ;;
esac
exec "${CASE_WORK}/family-hook" "$@"
HOOK
chmod +x "${CASE_WORK}/check-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/check-hook" FAKE_DOCKER_MEM_BYTES=33252012032
echo 'an earlier run' > "${F}/ibd_pairs.tsv"
# ibd_only CODE NAME: FAMILY_IBD_ONLY=true; on a refusal the earlier results stay as they were
ibd_only() {
  : > "$FAKE_DOCKER_LOG"
  run_expect "$1" "$2" env FAMILY_IBD_ONLY=true "${SCRIPTS}/38-family.sh" family
  if [ "$1" -eq 0 ]; then
    docker_log_has 'og family ibd ' "$2: the shared segments did not run"
    echo 'an earlier run' > "${F}/ibd_pairs.tsv"
  else
    if grep -q 'og family ibd ' "$FAKE_DOCKER_LOG"; then fail "$2: the shared segments ran"; fi
    [ "$(cat "${F}/ibd_pairs.tsv")" = 'an earlier run' ] || fail "$2 changed the earlier ibd_pairs.tsv"
  fi
}
samples "${SWAPPED[@]}" > "${SOMALIER_TABLES}/family.samples.tsv"
run_expect 1 swap "${SCRIPTS}/38-family.sh" family
output_has swap 'parent2: declared male, but the reads look female; a sample swap with parent1'
[ -s "${F}/family.vcf.gz" ] || fail "the refused run left no joint call: this case no longer tests its reuse"
[ "$(awk -F'\t' '$2 == "mismatch"' "${F}/sex_check.tsv" 2>/dev/null | wc -l | tr -d ' ')" = 2 ] \
  || fail "the refused run did not keep its sex verdicts: $(cat "${F}/sex_check.tsv" 2>/dev/null)"
ibd_only 1 swap-ibd
output_has swap-ibd 'parent2: declared male, but the reads look female'
# A folder an older version left: no sex_check.tsv, and a relationships.tsv with every pair ok
rm -f "${F}/sex_check.tsv"
ibd_only 1 swap-ibd-old
output_has swap-ibd-old 'parent2: declared male, but the reads look female'
# The pedigree changed to fit: the joint call was not checked, or reported, with it
cp "${F}/pedigree.tsv" "${CASE_WORK}/pedigree.tsv"
printf 'sample\tsex\tfather\tmother\nparent1\tmale\t.\t.\nparent2\tfemale\t.\t.\nchild\tfemale\tparent1\tparent2\n' > "${F}/pedigree.tsv"
ibd_only 1 changed-ibd
output_has changed-ibd 'the pedigree changed for .* since'
cp "${CASE_WORK}/pedigree.tsv" "${F}/pedigree.tsv"
# The samples as declared: the shared segments run
samples "${AS_DECLARED[@]}" > "${F}/somalier/family.samples.tsv"
ibd_only 0 ok-ibd
output_has ok-ibd 'parent2: sex ok'
# No somalier tables beside a joint call of this step: a run that stopped before the check
mv "${F}/somalier" "${CASE_WORK}/somalier.keep"
ibd_only 1 unchecked-ibd
output_has unchecked-ibd 'was never checked'
# A joint call this step did not make (no members.tsv): allowed, never called checked
rm -f "${F}/members.tsv"
ibd_only 0 own-ibd
output_has own-ibd 'WARNING: .*not checked'
# A new joint call never sits beside the somalier tables of the one before
mv "${CASE_WORK}/somalier.keep" "${F}/somalier"
run_expect 41 killed env STOP_AT_INDEX=1 "${SCRIPTS}/38-family.sh" family
[ ! -e "${F}/somalier/family.pairs.tsv" ] || fail "the somalier tables of the joint call before are beside the new one"

# --- a full run that does not finish ------------------------------------------------------
# It starts from a refused joint call (the parents' samples swapped), with the
# pedigree corrected to fit the data, or with a member left out: the old call
# and its tables must not pass under the new member list, wherever the run stops.
samples "${SWAPPED[@]}" > "${SOMALIER_TABLES}/family.samples.tsv"
run_expect 1 refused-again "${SCRIPTS}/38-family.sh" family
cp -R "$F" "${CASE_WORK}/refused"
FITS='sample\tsex\tfather\tmother\nparent1\tmale\t.\t.\nparent2\tfemale\t.\t.\nchild\tfemale\tparent1\tparent2\n'
FEWER='sample\tsex\tfather\tmother\nparent1\tmale\t.\t.\nchild\tfemale\tparent1\t.\n'
# unfinished CODE NAME PEDIGREE [VAR=VALUE]: the refused folder, then a full run with PEDIGREE that ends with CODE
unfinished() {
  rm -rf "$F"
  cp -R "${CASE_WORK}/refused" "$F"
  # shellcheck disable=SC2059  # the pedigree is the format
  printf "$3" > "${F}/pedigree.tsv"
  # shellcheck disable=SC2016  # $$ and $0 belong to the inner bash
  run_expect "$1" "$2" env "${@:4}" bash -c 'echo "$$" > "${CASE_WORK}/step.pid"; exec "$0" family' "${SCRIPTS}/38-family.sh"
}
never_checked() {
  ibd_only 1 "$1-ibd"
  output_has "$1-ibd" 'was never checked'
}
for at in prepare glnexus view index extract relate; do
  unfinished 137 "killed-${at}" "$FITS" KILL_AT="$at"
  never_checked "killed-${at}"
  [ -s "${F}/somalier.earlier/family.pairs.tsv" ] || fail "killed-${at}: the somalier tables of the call before are gone"
done
unfinished 42 failed-glnexus "$FITS" FAIL_GLNEXUS=1
never_checked failed-glnexus
unfinished 42 failed-fewer "$FEWER" FAIL_GLNEXUS=1
never_checked failed-fewer
# A pedigree og family prepare refuses changes nothing: the call before keeps its members and tables
unfinished 2 failed-prepare 'sample\tsex\tfather\tmother\nparent1\tfemale\t.\t.\nparent2\tmale\t.\t.\nchild\tboy\tparent2\tparent1\n'
diff -r "${CASE_WORK}/refused/somalier" "${F}/somalier" || fail "failed-prepare: the somalier tables changed"
cmp "${CASE_WORK}/refused/members.tsv" "${F}/members.tsv" || fail "failed-prepare: members.tsv changed"
cp "${CASE_WORK}/pedigree.tsv" "${F}/pedigree.tsv"
ibd_only 1 failed-prepare-ibd
output_has failed-prepare-ibd 'parent2: declared male, but the reads look female'
# Killed once its own tables are whole, before its check: the recheck is that check
unfinished 137 killed-check "$FITS" KILL_AT=check
ibd_only 0 killed-check-ibd
output_has killed-check-ibd 'parent2: sex ok'
# A run that finishes its tables leaves none of the call before
[ ! -e "${F}/somalier.earlier" ] || fail "killed-check: somalier.earlier is still there"

echo "somalier reads the filtered gVCFs; a refused or unchecked joint call gives no shared segments: PASS"
