#!/usr/bin/env bash
# Steps 38 and 39 keep a pedigree.tsv or families.tsv of the user in the family's folder: another one goes to
# previous/<time>/ first, by hand and in a full run. The same content is not moved, and a refused input changes nothing.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS SKIP_VALIDATION=true FAKE_DOCKER_MEM_BYTES=68719476736
G=$GENOME_DIR F="${GENOME_DIR}/family_b"
seed_reference "$G"
seed_clinvar "$G"
mkdir -p "${G}/reference/somalier"
printf 'sites\n' > "${G}/reference/somalier/sites.hg38.vcf.gz"
for m in partner_x partner_y; do
  seed_sample "$G" "$m"
  seed_fixture_pair "$G" "$m"
  mkdir -p "${G}/${m}/clinvar"
  printf '##fileformat=VCFv4.2\n' > "${G}/${m}/clinvar/${m}_clinvar_hits.vcf"
done
FAMS="${CASE_WORK}/families.tsv"
cp "${REPO_ROOT}/tests/fixtures/families/two_families.tsv" "$FAMS"

# og family runs for real; step 38 stops in GLnexus, after its inputs are accepted.
use_output_hook
cat > "${CASE_WORK}/family-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
if [ "${2:-}" = bash ] && [ "${3:-}" = /pgp-input-validation.sh ]; then shift 3; fake_input_check "$@"; exit; fi
if [ "${2:-}" = glnexus_cli ]; then exit 33; fi
if [[ "${*:2}" = "/pgp-bin/og family"* ]]; then
  shift
  mapped=()
  for a in "$@"; do
    if [[ "$a" = *=/* ]] && h=$(host_path "${a#*=}"); then mapped+=("${a%%=*}=${h}")
    elif [[ "$a" = /* ]] && h=$(host_path "$a"); then mapped+=("$h"); else mapped+=("$a"); fi
  done
  exec "${mapped[@]}"
fi
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/family-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/family-hook"

own() {  # the user's two files in the family's folder, and no other
  rm -rf "$F"; mkdir -p "$F"
  printf 'sample\tsex\tnote\npartner_x\tmale\tmy own rows\n' > "${F}/pedigree.tsv"
  printf 'family\tsample\tsex\nfamily_b\tpartner_x\tmale\nfamily_z\tmy_own\tmale\n' > "${F}/families.tsv"
  mkdir -p "${CASE_WORK}/own-files"; cp "${F}"/{pedigree,families}.tsv "${CASE_WORK}/own-files/"
}
kept() {  # kept NAME N: N copies of each file in previous/, the first one the user's
  local f all
  for f in pedigree.tsv families.tsv; do
    all=$({ compgen -G "${F}/previous/*/${f}" || true; } | LC_ALL=C sort)  # oldest first; compgen does not sort
    [ "$(grep -c . <<< "$all")" -eq "$2" ] || fail "$1: $2 copies of ${f} expected in previous/: ${all:-none}"
    cmp -s "$(head -1 <<< "$all")" "${CASE_WORK}/own-files/${f}" || fail "$1: the user's ${f} is lost"
  done
}
step() {  # step NUMBER NAME INPUT...: run it, exit code in RC
  local n=$1 name=$2 want; shift 2
  case "$n" in 38) set -- 38-family.sh family_b "$@"; want=33 ;; 39) set -- 39-couple.sh family_b "$@"; want=0 ;; esac
  run_expect "$want" "$name" "${SCRIPTS}/$1" "${@:2}"
}
# the same couple written another way, and inputs the steps refuse
awk '{ print } END { print "family_c\tsomeone\tmale\t.\t.\t." }' "$FAMS" > "${CASE_WORK}/other.tsv"
sed -i 's/^family_b\tpartner_x\tmale\t\.\t\.\t/family_b\tpartner_x\tmale\told_dad\t.\t/' "${CASE_WORK}/other.tsv"
printf 'family\tsample\tpartner\nfamily_b\tA\tB\nfamily_b\tB\t.\nfamily_b\tC\tB\n' > "${CASE_WORK}/bad-families.tsv"
printf 'sample\tsex\tfather\npartner_x\tmale\tpartner_y\npartner_y\tfemale\t.\n' > "${CASE_WORK}/bad-pedigree.tsv"
everything() { (cd "$G" && find . -type f -not -path './*/logs/*' -exec cksum {} + | LC_ALL=C sort -k3; find . -name previous -o -name '.og-*'); }

for n in 38 39; do
  own; before=$(everything)
  for bad in bad-families bad-pedigree; do
    run_rc "refused-${n}-${bad}" "${SCRIPTS}/$([ "$n" = 38 ] && echo 38-family.sh || echo 39-couple.sh)" family_b "${CASE_WORK}/${bad}.tsv"
    [ "$RC" -ne 0 ] && [ "$RC" -ne 33 ] || fail "step ${n} took ${bad}.tsv (exit ${RC})"
    [ "$(everything)" = "$before" ] || fail "step ${n}, refused ${bad}.tsv: files changed: $(diff <(echo "$before") <(everything))"
  done
  step "$n" "first-${n}" "$FAMS"; kept "first-${n}" 1
  [ "$(grep -c '^NOTE: .* had other content .*previous/' "${CASE_WORK}/first-${n}.out")" -eq 2 ] || fail "step ${n}: not one line for each moved file"
  cmp -s "$FAMS" "${F}/families.tsv" && [ "$(cut -f1 "${F}/pedigree.tsv" | tr '\n' ' ')" = "sample partner_x partner_y " ] \
    || fail "step ${n}: the family's files are not this run's"
  step "$n" "same-${n}" "$FAMS"; kept "same-${n}" 1
  step "$n" "default-${n}"; kept "default-${n}" 1   # the input is the file in the folder itself
  step "$n" "other-${n}" "${CASE_WORK}/other.tsv"; kept "other-${n}" 2
  [ -z "$(compgen -G "${G}/.og-*")" ] || fail "step ${n} left its staging folder"
  # A link to a file elsewhere: that file keeps its bytes, and the moved link still points at it.
  own; mkdir -p "${G}/mine"; mv "${F}/pedigree.tsv" "${G}/mine/p.tsv"; ln -s ../mine/p.tsv "${F}/pedigree.tsv"
  step "$n" "link-${n}" "$FAMS"; kept "link-${n}" 1
  cmp -s "${G}/mine/p.tsv" "${CASE_WORK}/own-files/pedigree.tsv" || fail "step ${n} wrote through a link"
  # previous/ that cannot be made: the user's files stay.
  own; echo file > "${F}/previous"
  run_rc "no-previous-${n}" "${SCRIPTS}/$([ "$n" = 38 ] && echo 38-family.sh || echo 39-couple.sh)" family_b "$FAMS"
  if [ "$RC" -eq 0 ] || [ "$RC" -eq 33 ]; then fail "step ${n} went on without previous/"; fi
  cmp -s "${F}/pedigree.tsv" "${CASE_WORK}/own-files/pedigree.tsv" || fail "step ${n} lost the user's pedigree.tsv"
done

# A full run with FAMILIES set: one move, and none on the next run. Step 38 stops after its joint call here, so step 39
# does not start.
own
run_rc full env FAMILIES="$FAMS" "${SCRIPTS}/run-all.sh" partner_y female
grep -qE $'^step\t39\tskipped .*step 38 failed' "${G}/partner_y/logs/run_status.tsv" || fail "the full run started step 39 after a failed step 38: $(cat "${G}/partner_y/logs/run_status.tsv")"
kept full 1
run_rc full-again env FAMILIES="$FAMS" "${SCRIPTS}/run-all.sh" partner_y female; kept full-again 1
echo "Steps 38 and 39 keep the user's pedigree.tsv and families.tsv."
