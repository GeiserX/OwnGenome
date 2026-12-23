#!/usr/bin/env bash
# Steps 38 and 39 never destroy a file they cannot know to be their own: a
# pedigree or a families file written by hand in the family folder, a report
# or a table the user keeps there, and the file a link there points to. og
# family and og couple run for real; the other tools are stand-ins.
# An input og refuses changes nothing, and a stopped run keeps the earlier
# results. Every case is counted, so one run names all that fail.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=variant-pair-fixture.bash
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"

export GENOME_DIR="${CASE_WORK}/genome" GLNEXUS_PRESET=DeepVariantWGS GLNEXUS_MEM=8 FAKE_DOCKER_MEM_BYTES=33252012032 ANCESTRY_FINE_DIR=none
G=$GENOME_DIR F="${GENOME_DIR}/fam"
seed_reference "$G"
seed_clinvar "$G"
mkdir -p "${G}/reference/somalier" "$F"
printf 'sites\n' > "${G}/reference/somalier/sites.hg38.vcf.gz"
for m in ann bob; do
  seed_sample "$G" "$m"
  seed_fixture_pair "$G" "$m"
  mkdir -p "${G}/${m}/clinvar"
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$m" > "${G}/${m}/clinvar/${m}_clinvar_hits.vcf"
done
export TABLES="${CASE_WORK}/tables"
mkdir -p "$TABLES"
printf '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\nann\tbob\t0.0\t600\t2000\t5000\n' > "${TABLES}/family.pairs.tsv"
printf '#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\nfam\tann\t30\t0.01\t350\t150\t200\t40\t0.1\nfam\tbob\t30\t0.01\t350\t0\t200\t40\t15\n' > "${TABLES}/family.samples.tsv"

use_output_hook
cat > "${CASE_WORK}/keep-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
. "${REPO_ROOT}/tests/fake-docker/variant-pair-fixture.bash"
if [ "${2:-}" = bash ] && [ "${3:-}" = /pgp-input-validation.sh ]; then shift 3; fake_input_check "$@"; exit; fi
case "${*:2}" in
  "/pgp-bin/og family report "*)
    if [ -n "${EDIT_ASIDE:-}" ]; then   # the user edits what this run has just moved away
      echo EDITED-ASIDE >> "$(ls -d "$(host_path /genome/fam)"/previous/*/family_report.md)"
      echo NEW-NOTE > "$(ls -d "$(host_path /genome/fam)"/previous/*/somalier)/note.txt"
    fi
    echo '# family report' > "$(host_path /genome/fam/family_report.md)"
    echo 'made' > "$(host_path /genome/fam/ann_segments.tsv)"; exit "${FAKE_REPORT_RC:-0}" ;;
  "/pgp-bin/og family "*|"/pgp-bin/og couple "*)
    if [ "$4" = check ] && [ -n "${FAKE_CHECK_RC:-}" ]; then exit "$FAKE_CHECK_RC"; fi
    shift
    mapped=()
    for a in "$@"; do
      k=""
      case "$a" in [A-Za-z0-9]*=/*) k="${a%%=*}=" a=${a#*=} ;; esac
      if [[ "$a" == /* ]] && h=$(host_path "$a"); then mapped+=("${k}${h}"); else mapped+=("${k}${a}"); fi
    done
    rc=0; "${mapped[@]}" || rc=$?
    if [ "$3" = check ] && [ -n "${STOP_AFTER_CHECK:-}" ]; then kill -TERM "$(cat "${CASE_WORK}/step.pid")"; fi
    exit "$rc" ;;
  "bcftools index "*" /genome/fam/family.new.vcf.gz") echo index > "$(host_path /genome/fam/family.new.vcf.gz).tbi"; exit 0 ;;
  *'$2/family.vcf.gz'*) : > "$(host_path /genome/fam/ibd)/chroms.txt"; exit 0 ;;   # too few of the panel's SNVs
  "glnexus_cli "*) printf 'BCF\n'; exit 0 ;;
  "bcftools view -Oz -o /genome/fam/family.new.vcf.gz "*)
    { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tann\tbob\n' | gzip -c
      printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
    } > "$(host_path /genome/fam/family.new.vcf.gz)"
    exit 0 ;;
  *"/somalier-gvcf-sites.awk"*) while [ "$1" != _ ]; do shift; done
    printf '##fileformat=VCFv4.2\n' | gzip -c > "$(host_path "$4")"; : > "$(host_path "$4").tbi"; exit 0 ;;
  "somalier relate "*) cp "${TABLES}"/family.*.tsv "$(host_path /genome/fam/somalier)/"; exit 0 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/keep-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/keep-hook"

lost=0
bad() { echo "LOST: $*"; lost=$((lost + 1)); }
good() { echo "ok: $*"; }
# kept WHAT TEXT: a file under the family folder still holds TEXT
kept() { if grep -rqF -- "$2" "$F" 2>/dev/null; then good "$1"; else bad "$1"; fi; }
ped() { printf 'sample\tsex\tfather\tmother\tpartner\nann\tfemale\t.\t.\tbob\nbob\tmale\t.\t.\tann\n'; }
PED="${CASE_WORK}/given.tsv"; ped > "$PED"
FAMS="${CASE_WORK}/families.tsv"; awk 'NR == 1 {print "family\t" $0; next} {print "fam\t" $0}' "$PED" > "$FAMS"
fresh() { rm -rf "$F"; mkdir -p "$F"; }

for n in 38-family 39-couple; do
  s=${n%%-*}
  for input in "$PED" "$FAMS"; do
    i=$(basename "$input" .tsv)
    fresh
    { echo '# HAND-PEDIGREE: my own notes'; ped; } > "${F}/pedigree.tsv"
    printf '# HAND-FAMILIES\n' > "${F}/families.tsv"
    run_expect 0 "${s}-${i}" "${SCRIPTS}/${n}.sh" fam "$input"
    kept "step ${s} with ${i}: a pedigree written by hand" HAND-PEDIGREE
    [ "$input" = "$PED" ] || kept "step ${s} with ${i}: a families file written by hand" HAND-FAMILIES
    # the file a link points to, outside the family folder
    fresh
    printf '# MASTER\n' > "${CASE_WORK}/master.tsv"
    ln -s "${CASE_WORK}/master.tsv" "${F}/pedigree.tsv"; ln -s "${CASE_WORK}/master.tsv" "${F}/families.tsv"
    run_expect 0 "${s}-${i}-link" "${SCRIPTS}/${n}.sh" fam "$input"
    if [ "$(cat "${CASE_WORK}/master.tsv")" = '# MASTER' ]; then good "step ${s} with ${i}: the file behind a link"; else bad "step ${s} with ${i}: the file behind a link was replaced"; fi
  done
done

fresh
echo 'HAND-NOTES' > "${F}/couple_notes.md"; echo 'HAND-TABLE' > "${F}/couple_ideas.tsv"; echo 'EDITED-REPORT' > "${F}/couple_ann_bob.md"
run_expect 0 39-reports "${SCRIPTS}/39-couple.sh" fam "$PED"
kept "step 39: the user's couple_notes.md" HAND-NOTES
kept "step 39: the user's couple_ideas.tsv" HAND-TABLE
kept "step 39: a couple report of unknown origin" EDITED-REPORT
fresh
echo 'HAND-SEGMENTS' > "${F}/dad_segments.tsv"
mkdir -p "${F}/ibd" "${F}/somalier"
echo 'HAND-PED' > "${F}/family.ped"; echo 'HAND-IBD' > "${F}/ibd/notes.txt"; echo 'HAND-SOMALIER' > "${F}/somalier/notes.txt"; echo 'HAND-BCF' > "${F}/family.bcf"
run_expect 0 38-segments "${SCRIPTS}/38-family.sh" fam "$PED"
kept "step 38: the user's dad_segments.tsv" HAND-SEGMENTS
kept "step 38: a family.ped of the user" HAND-PED
kept "step 38: a note in ibd/" HAND-IBD
run_expect 0 38-segments2 "${SCRIPTS}/38-family.sh" fam "$PED"
kept "step 38: a note in somalier/, after two runs" HAND-SOMALIER
kept "step 38: a family.bcf of the user" HAND-BCF

fresh
echo 'HAND-CALL' > "${F}/family.vcf.gz"
run_expect 0 38-call "${SCRIPTS}/38-family.sh" fam "$PED"
kept "step 38: a family.vcf.gz of the user" HAND-CALL

# A rerun of the steps' own files leaves no copy behind but the pedigree it replaced (place_copy keeps each one).
fresh
sed 's/^ann/# a comment\nann/' "$PED" > "${CASE_WORK}/changed.tsv"
for input in "$FAMS" "$FAMS" "$PED" "${CASE_WORK}/changed.tsv" "$PED"; do
  for n in 38-family 39-couple; do
    run_expect 0 "rerun-${n}" "${SCRIPTS}/${n}.sh" fam "$input"
    kept=$(find "${F}/previous" -type f ! -name pedigree.tsv ! -name families.tsv 2>/dev/null | head -n 3 | tr '\n' ' ' || true)
    rm -rf "${F}/previous"
    if [ -n "$kept" ]; then bad "${n}: a rerun kept its own older files: ${kept}"; else good "${n}: a rerun replaces its own files"; fi
  done
done
# run-all.sh starts both steps by itself, with a family_plan.tsv it has just written. Results of an
# earlier version, which left no record, do not stop them.
rm "${F}/.og-written.sha256"; echo 'plan' > "${F}/family_plan.tsv"
for n in 38-family 39-couple; do run_expect 0 "auto-${n}" "${SCRIPTS}/${n}.sh" fam "$FAMS"; done
if [ "$(find "${F}/previous" -name family.vcf.gz | wc -l)" -eq 1 ]; then good "results without a record are kept once"; else bad "results without a record are not in previous/"; fi
rm -rf "${F}/previous"
# A run that stops keeps the results of the run before, out of the way of the reports.
echo 'FIRST' >> "${F}/family_report.md"
run_rc stops env FAKE_REPORT_RC=1 "${SCRIPTS}/38-family.sh" fam "$PED"
if [ "$RC" != 0 ] && grep -rqF FIRST "${F}/previous" && [ "$(find "${F}/previous" -name family.vcf.gz | wc -l)" -eq 1 ]; then good "a stopped run keeps the earlier results"; else bad "a stopped run (exit ${RC}) lost the earlier results"; fi

# The shared segments alone (FAMILY_IBD_ONLY). The check does not write its tables when the joint call is not step 38's
# (no members.tsv) or when og stops first. Then tables of the user must not become the step's own, which the next full
# run would delete.
PANEL="${G}/reference/ancestry_fine/test"
mkdir -p "${PANEL}/panel" "${PANEL}/maps"; echo installed > "${PANEL}/panel/DONE"
ibd_only() { env FAMILY_IBD_ONLY=true ANCESTRY_FINE_DIR="$PANEL" "${@:2}" bash -c 'echo "$$" > "${CASE_WORK}/step.pid"; exec "$0" fam' "${SCRIPTS}/38-family.sh" > "${CASE_WORK}/$1.out" 2>&1; }
own_tables() { for f in relationships.tsv sex_check.tsv family_report.md; do echo "HAND-${f}" > "${F}/${f}"; done; }
for case in no-members og-stops; do
  fresh
  run_expect 0 "${case}-first" "${SCRIPTS}/38-family.sh" fam "$PED"
  [ "$case" = og-stops ] || rm "${F}/members.tsv"
  own_tables
  for n in 1 2; do
    rc=0; ibd_only "${case}-${n}" FAKE_CHECK_RC="$([ "$case" = no-members ] || echo 125)" || rc=$?
    if [ "$rc" -eq "$([ "$case" = no-members ] && echo 0 || echo 1)" ]; then good "${case}: shared segments alone, try ${n}: exit ${rc}"; else bad "${case}, try ${n}: exit ${rc}: $(grep ERROR "${CASE_WORK}/${case}-${n}.out")"; fi
  done
  if [ ! -e "${F}/previous" ]; then good "${case}: files that were not written leave no copy"; else bad "${case}: previous/ holds $(find "${F}/previous" -type f | tr '\n' ' ')"; fi
  run_expect 0 "${case}-full" "${SCRIPTS}/38-family.sh" fam "$PED"
  for f in relationships.tsv sex_check.tsv family_report.md; do kept "${case}: the user's ${f} after a full run" "HAND-${f}"; done
done
# The check refuses the family and writes all three, and the run is stopped at once: the user's own are in previous/.
fresh
run_expect 0 stopped-first "${SCRIPTS}/38-family.sh" fam "$PED"
own_tables
sed 's/\t0\.0\t/\t0.5\t/' "${TABLES}/family.pairs.tsv" > "${F}/somalier/family.pairs.tsv"
rc=0; ibd_only stopped-check STOP_AFTER_CHECK=1 || rc=$?
if [ "$rc" -eq 143 ] && grep -qF '**Refused.**' "${F}/family_report.md"; then good "the run stopped after the check had written (control)"; else bad "the run did not stop after the check: exit ${rc}: $(grep ERROR "${CASE_WORK}/stopped-check.out")"; fi
for f in relationships.tsv sex_check.tsv family_report.md; do kept "a stopped check: the user's ${f}" "HAND-${f}"; done

# A result that the user edits after the run moved it is no longer only the step's: it stays when the run ends.
fresh
run_expect 0 aside-first "${SCRIPTS}/38-family.sh" fam "$PED"
run_expect 0 aside-edited env EDIT_ASIDE=1 "${SCRIPTS}/38-family.sh" fam "$PED"
kept "a report edited in previous/ during the run" EDITED-ASIDE
kept "a note put into previous/*/somalier/ during the run" NEW-NOTE
if [ -z "$(find "${F}/previous" -name family.vcf.gz -o -name .og-written.sha256 -path '*/previous/*/.og-*' ! -path '*/somalier/*')" ]; then good "what nobody edited is gone"; else bad "previous/ still holds $(find "${F}/previous" -type f | tr '\n' ' ')"; fi

# The record is written anew in a file of its own, never in one that is there.
fresh
echo '# MASTER' > "${CASE_WORK}/master.tsv"; ln -s "${CASE_WORK}/master.tsv" "${F}/.og-written.sha256.new"
run_expect 0 record "${SCRIPTS}/38-family.sh" fam "$PED"
if [ "$(cat "${CASE_WORK}/master.tsv")" = '# MASTER' ]; then good "a file named like the record's old temporary file"; else bad "the record was written over a file of the user"; fi
if [ -z "$(find "$F" -name '.og-written.sha256.??????')" ]; then good "no temporary record is left"; else bad "a temporary record was left"; fi

# previous/ itself is never written over, a moved link still finds its file, and each file gets one line.
fresh
for k in 1 2 3; do
  echo "HAND-${k}" > "${F}/couple_notes.md"
  run_expect 0 "again-${k}" "${SCRIPTS}/39-couple.sh" fam "$PED"
  if [ "$(grep -c '^Moved .*couple_notes' "${CASE_WORK}/again-${k}.out")" -eq 1 ]; then good "one line for one file"; else bad "not one line for couple_notes.md"; fi
done
for k in 1 2 3; do kept "previous/ keeps version ${k}" "HAND-${k}"; done
echo '# RELATIVE' > "${G}/mine.tsv"; rm -f "${F}/pedigree.tsv"; ln -s ../mine.tsv "${F}/pedigree.tsv"
run_expect 0 rel "${SCRIPTS}/39-couple.sh" fam "$PED"
if [ "$(cat "${F}"/previous/*/pedigree.tsv 2>/dev/null)" = '# RELATIVE' ]; then good "a moved relative link"; else bad "a moved relative link points nowhere"; fi
# A link that already reads the same stays as it is.
rm -f "${F}/pedigree.tsv"; ln -s "$PED" "${F}/pedigree.tsv"
run_expect 0 same "${SCRIPTS}/39-couple.sh" fam
if [ -L "${F}/pedigree.tsv" ]; then good "a link the step reads stays"; else bad "a link the step reads was replaced"; fi
# A families file og refuses changes nothing.
fresh
echo HAND-PEDIGREE > "${F}/pedigree.tsv"; echo HAND-FAMILIES > "${F}/families.tsv"
printf 'family\tsample\tpartner\nfam\tA\tB\nfam\tB\t.\nfam\tC\tB\n' > "${CASE_WORK}/refused.tsv"
run_expect 2 refused "${SCRIPTS}/38-family.sh" fam "${CASE_WORK}/refused.tsv"
kept "a refused families file: the pedigree" HAND-PEDIGREE; kept "a refused families file: the families file" HAND-FAMILIES
if [ "$(find "$F" -mindepth 1 | sed "s|^${F}/||" | sort | paste -sd' ' -)" = 'families.tsv pedigree.tsv' ]; then good "a refused families file changes nothing"; else bad "a refused families file left: $(find "$F" -mindepth 1)"; fi
# So does a pedigree og family refuses: it names a woman as a father.
printf 'sample\tsex\tfather\tmother\tpartner\nann\tmale\tbob\t.\t.\nbob\tfemale\t.\t.\t.\n' > "${CASE_WORK}/refused-ped.tsv"
for n in 38-family 39-couple; do
  fresh; echo HAND-PEDIGREE > "${F}/pedigree.tsv"; echo HAND-PED > "${F}/family.ped"
  run_rc "refused-${n}" "${SCRIPTS}/${n}.sh" fam "${CASE_WORK}/refused-ped.tsv"
  if [ "$RC" != 0 ] && [ "$(cat "${F}/pedigree.tsv" "${F}/family.ped")" = $'HAND-PEDIGREE\nHAND-PED' ] && [ "$(find "$F" -mindepth 1 | wc -l)" -eq 2 ]; then good "${n}: a refused pedigree changes nothing"
  else bad "${n}: a refused pedigree (exit ${RC}) left: $(find "$F" -mindepth 1 | tr '\n' ' ')"; fi
done

[ "$lost" -eq 0 ] || fail "${lost} file(s) of the user were lost"
echo "steps 38 and 39 keep what is not theirs"
