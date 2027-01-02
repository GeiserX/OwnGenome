#!/usr/bin/env bash
# The PGx steps of package pgx-outside-calls-and-paralogs, against the fake docker:
#   setup.sh --cyrius   installs Cyrius from scripts/cyrius-constraints.txt
#                       with hashes (--require-hashes --no-deps
#                       --only-binary), with network, into tools/cyrius-<v>
#   step 21             records a no-call before that install, and after it runs
#                       every container with --network none (Cyrius from the
#                       install, not from PyPI)
#   step 36             writes the outside calls with og pgx outside-calls
#   step 07             gives PharmCAT -po with a non-empty outside-call file,
#                       and no -po with an empty one; puts the array warning
#                       at the top of PharmCAT's HTML report when the VCF's
#                       header is chip-to-vcf.sh's, and only then
#   step 35             refuses to run before its data is installed, and says
#                       how to install it
#   steps 21 and 32     run the CYP2D6 depth check with og (og pgx cyp2d6-bed,
#                       -measure in step 32, -check) from their output
#                       directory with relative outputs. The bed and check
#                       use OG_IMAGE. The measurement runs in PYPGX_IMAGE.
#                       Mark a CYP2D6 call when the depth check fails. A
#                       caller that stops after writing its result leaves no
#                       call where step 36 reads it
#   step 32             runs og pgx pypgx-depth on the other bam genes from
#                       its output directory and gives the summary its table
#   steps 21 and 32     on a long-read BAM with no depth to be had, read
#                       the platform first: no short-read depth, header or
#                       ALT check, no Cyrius (not even its install check),
#                       and step 36 then passes no CYP2D6 call (control: the
#                       same agreeing calls with a passed depth check are)
#   step 27             passes step 36's table, even a missing one, to the
#                       parser when PharmCAT's report has outside calls, so
#                       outside calls step 36 no longer confirms get no
#                       drug guidance; it leaves out step 06's ClinVar hits
#                       when they are older than the VCF
#                       and reads the source from the paired HTML for
#                       both standalone and pipeline reports
# Files in CASE_WORK steer the hook: depth-status (the depth check's verdict,
# ok by default), interrupt (the caller writes its result, then fails),
# long-read (the BAM's header names long reads), no-depth (mosdepth and
# the depth measurement fail) and real-outside (step 36 runs the real og).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"
use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
args="${*:2}"
opt() {
  local -a w
  read -r -d '' -a w <<<"$args" || true
  local i
  for ((i = 0; i < ${#w[@]} - 1; i++)); do
    if [ "${w[i]}" = "$1" ]; then printf '%s' "${w[i + 1]//[\'\"]/}"; return 0; fi
  done
  return 1
}
put() {
  local h p=$1
  # A relative path is relative to the container's -w, which only the log
  # line of this call (the last one) shows: the hook gets no docker options.
  case "$p" in /*) ;; *) p="$(tail -n 1 "$FAKE_DOCKER_LOG" | sed -n 's/.* -w \([^ ]*\) .*/\1/p')/${p}" ;; esac
  h=$(host_path "$p")
  mkdir -p "$(dirname "$h")"
  printf '%b' "$2" > "$h"
}
case "$args" in
  *"/pgp-bin/og pgx cyp2d6-check "*)
    # As og: the platform first. Long reads get unsupported_platform with or
    # without depth; on short reads --bam alone writes nothing.
    if [ -e "${CASE_WORK}/long-read" ]; then
      put "$(opt --out)" "metric\\tvalue\\nstatus\\tunsupported_platform\\nmessage\\tfake long reads\\n"
    elif opt --all > /dev/null; then
      put "$(opt --out)" "metric\\tvalue\\nstatus\\t$(cat "${CASE_WORK}/depth-status" 2>/dev/null || echo ok)\\nmessage\\tfake\\n"
    fi ;;
  "mosdepth "*|*"/pgp-bin/og pgx cyp2d6-measure "*)
    [ ! -e "${CASE_WORK}/no-depth" ] || exit 1 ;;
  *"/pgp-bin/og pgx outside-calls "*)
    if [ -e "${CASE_WORK}/real-outside" ]; then
      mapped=()
      for w in "${@:5}"; do
        case "$w" in /genome/*) mapped+=("$(host_path "$w")") ;; *) mapped+=("$w") ;; esac
      done
      exec "${OG:-${REPO_ROOT}/bin/og}" pgx outside-calls "${mapped[@]}"
    fi ;;
  *"-m cyrius"*)
    # bash -c SCRIPT _ INSTALL BAM PREFIX OUTDIR
    if [ -e "${CASE_WORK}/interrupt" ]; then
      called='*1/*2'
      put "${@: -1}${@: -2:1}.tsv" "Sample\\tGenotype\\tFilter\\nsample1\\t${called}\\tPASS\\n"
      exit 1
    fi
    put "${@: -1}${@: -2:1}.tsv" 'Sample\tGenotype\tFilter\nsample1\tNone\tNot_assigned_to_haplotypes\n' ;;
  *"/pharmcat/pharmcat.jar "*"-reporterHtml"*)
    # Each invocation produces a fresh report, including the outside-call controls.
    if [ -e "${CASE_WORK}/real-cpic" ]; then
      put "$(opt -o)$(opt -bf).report.json" \
        '{"genes":{"DPYD":{"geneSymbol":"DPYD","callSource":"MATCHER","sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}},"drugs":{}}'
    fi
    put "$(opt -o)$(opt -bf).report.html" '<html><body>\n<h1>DPYD</h1>\n</body></html>\n' ;;
  "bcftools view "*" -o "*"/.input-check."*)
    # A step's checked copy keeps the supplied file's header, as bcftools
    # writes it: the array warning reads that copy, not the supplied VCF.
    "${CASE_WORK}/hook-outputs" "$@"
    src=$(host_path "${@: -1}") out=$(host_path "$(opt -o)")
    if [ -s "$src" ]; then cp "$src" "$out"; fi
    exit 0 ;;
  *"/pgp-bin/og pgx html-warning "*)
    # The real marker, on the host's copies of the VCF and the HTML report.
    exec "${OG:-${REPO_ROOT}/bin/og}" pgx html-warning --vcf "$(host_path "$(opt --vcf)")" \
      --html "$(host_path "$(opt --html)")" ;;
  *"/pgp-bin/og pgx origin "*|*"/pgp-bin/og pgx cpic-report "*)
    if [ -e "${CASE_WORK}/real-cpic" ]; then
      mapped=()
      for w in "${@:5}"; do
        case "$w" in /genome/*|/pgp-assets/*) mapped+=("$(host_path "$w")") ;; *) mapped+=("$w") ;; esac
      done
      exec "${OG:-${REPO_ROOT}/bin/og}" pgx "$4" "${mapped[@]}"
    fi ;;
  *"og pgx step36-outside"*)
    # The lister on the report: the real one, OG or the host's bin/og (the
    # Guard fake-docker job builds it into bin/.og).
    exec "${OG:-${REPO_ROOT}/bin/og}" pgx step36-outside --report "$(host_path "$(opt --report)")" ;;
  *"/pgp-bin/og pgx pypgx-depth "*)
    # Step 32's depth check of the other bam genes, at the path it names with
    # --out, in og's format (og-bam pypgx_depth.rs): one row per gene of
    # --genes, each fit for a copy-number call.
    genes= out= rows='gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1\n'
    while [ "$#" -gt 1 ]; do
      case "$1" in --genes) genes=$2 ;; --out) out=$2 ;; esac
      shift
    done
    for g in $genes; do rows+="${g}\\tok\\t${g} depth is fit for a copy-number call\\t30.00\\t30.00\\t30.00\\t30.00\\n"; done
    put "$out" "$rows" ;;
  *"/pgp-bin/og pgx pypgx-summary "*)
    # Step 32's summary, at the path it names with --out.
    put "$(opt --out)" \
      'Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\nCYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\tcalled\n'
    [ ! -e "${CASE_WORK}/interrupt" ] || exit 1 ;;
esac
exec "${CASE_WORK}/hook-outputs" "$@"
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"
run_lines() { grep "^run image=[^ ]*$1" "$FAKE_DOCKER_LOG" || true; }

# --- Cyrius: nothing before the install, then the hash-locked install --------------
run_expect 0 noinstall "${SCRIPTS}/21-cyrius.sh" sample1
output_has noinstall 'not_installed.*setup.sh --cyrius'
grep -q $'\tNone\tnot_installed$' "${G}/sample1/cyrius/sample1_cyp2d6.tsv" || fail "missing Cyrius no-call"
if grep -q mosdepth "$FAKE_DOCKER_LOG"; then fail "missing Cyrius requested depth"; fi
cyrius_image=python
if [ -n "$(run_lines "$cyrius_image")" ]
then
  fail "step 21 started a container before Cyrius was installed"
fi

: > "$FAKE_DOCKER_LOG"
run_expect 0 install "${SCRIPTS}/setup.sh" --cyrius "$G"
output_has install 'PolyForm Strict'
INSTALL=$(run_lines "$cyrius_image")
if [ "$(grep -c . <<<"$INSTALL")" -ne 1 ]; then
  fail "setup.sh --cyrius ran $(grep -c . <<<"$INSTALL") containers for the interpreter image, expected 1"
fi
grep -qE -- '--require-hashes --no-deps --only-binary :all: --target /genome/tools/cyrius-[0-9.]+\.part -r /lock\.txt' <<<"$INSTALL" \
  || fail "the install is not hash-locked from the lock file: ${INSTALL}"
grep -qE -- "-v ${REPO_ROOT}/scripts/cyrius-constraints\.txt:/lock\.txt:ro" <<<"$INSTALL" \
  || fail "the install does not read scripts/cyrius-constraints.txt: ${INSTALL}"
! grep -q -- '--network none' <<<"$INSTALL" || fail "the install has no network to download with"
[ -s "${G}/tools/cyrius-${CYRIUS_VERSION}/INSTALLED" ] || fail "no INSTALLED stamp"
grep -c -- '--hash=sha256:' "${REPO_ROOT}/scripts/cyrius-constraints.txt" >/dev/null || fail "the lock file has no hashes"
run_expect 0 again "${SCRIPTS}/setup.sh" --cyrius "$G"
output_has again 'already installed'

: > "$FAKE_DOCKER_LOG"
run_expect 0 cyrius "${SCRIPTS}/21-cyrius.sh" sample1
RUNS=$(grep '^run image=' "$FAKE_DOCKER_LOG")
[ "$(grep -c . <<<"$RUNS")" -ge 4 ] || fail "step 21 ran fewer containers than the depth check and Cyrius need: ${RUNS}"
if grep -v -- '--network none' <<<"$RUNS"; then fail "a container of step 21 had network"; fi
grep -q 'mosdepth' <<<"$RUNS" || fail "step 21 ran no depth check before Cyrius"
if ! grep -q -- 'python3 -m cyrius' <<<"$RUNS"
then
  fail "step 21 did not run Cyrius from the install"
fi
if grep -q 'pip install' <<<"$RUNS"
then
  fail "grep found that step 21 still installs with pip"
fi
og_runs() {  # og_runs STEP OUTDIR: the depth check runs og from OUTDIR, never the Python
  local verb
  for verb in bed check; do
    grep -Fq -- "-w ${2} ${OG_IMAGE} /pgp-bin/og pgx cyp2d6-${verb} " <<<"$RUNS" \
      || fail "$1 did not run og pgx cyp2d6-${verb} from ${2} in OG_IMAGE: ${RUNS}"
  done
  grep -q -- "--all cyp2d6_depth/q0.regions.bed.gz --mapq1 cyp2d6_depth/q1.regions.bed.gz" <<<"$RUNS" \
    || fail "$1 did not give og pgx cyp2d6-check relative inputs"
  if grep -q 'cyp2d6_depth_check\.py' <<<"$RUNS"; then fail "$1 still calls bin/cyp2d6_depth_check.py"; fi
}
og_runs "step 21" /genome/sample1/cyrius

# --- step 36 and step 07 ----------------------------------------------------------
: > "$FAKE_DOCKER_LOG"
run_expect 0 consensus "${SCRIPTS}/36-pgx-consensus.sh" sample1
grep -q "^run image=${OG_IMAGE//./\\.} :: .*/pgp-bin/og pgx outside-calls --calls /genome/sample1/pgx_consensus/sample1_outside_calls\.tsv" \
  "$FAKE_DOCKER_LOG" || fail "step 36 did not run og pgx outside-calls"
grep -q -- '--cyrius /genome/sample1/cyrius/sample1_cyp2d6.tsv' "$FAKE_DOCKER_LOG" || fail "step 36 did not read Cyrius's TSV"

OUT="${G}/sample1/pgx_consensus/sample1_outside_calls.tsv"
: > "$OUT"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pharmcat-empty "${SCRIPTS}/07-pharmacogenomics.sh" sample1
if grep 'pharmcat.jar' "$FAKE_DOCKER_LOG" | grep -- ' -po ' > /dev/null; then fail "an empty outside-call file reached PharmCAT"; fi
printf 'HLA-A\t*02:01/*24:02\n' > "$OUT"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pharmcat-po "${SCRIPTS}/07-pharmacogenomics.sh" sample1
grep 'pharmcat.jar' "$FAKE_DOCKER_LOG" | grep -- "-v ${OUT}:/outside_calls.tsv:ro .*-po /outside_calls.tsv" > /dev/null \
  || fail "PharmCAT did not get the outside calls: $(grep pharmcat.jar "$FAKE_DOCKER_LOG")"

# PharmCAT's own HTML report gets step 27's array warning when the VCF's
# header is chip-to-vcf.sh's; a sequencing header leaves it as PharmCAT wrote it.
V="${G}/sample1/vcf/sample1.vcf.gz"
HTML="${G}/sample1/vcf/sample1.report.html"
VCF_HEAD='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
for src in OwnGenome-chip-to-vcf DeepVariant; do
  printf "##fileformat=VCFv4.2\n##source=%s\n${VCF_HEAD}" "$src" > "$V"
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "pharmcat-html-${src}" "${SCRIPTS}/07-pharmacogenomics.sh" sample1
  # The container gets step 07's checked copy, never the supplied VCF.
  grep -qE -- '/pgp-bin/og pgx html-warning --vcf /genome/sample1/vcf/\.input-check\.[^ ]*/sample1\.vcf\.gz --html /data/sample1\.report\.html' \
    "$FAKE_DOCKER_LOG" || fail "step 07 did not run og pgx html-warning on its checked copy of the VCF and the HTML report"
  case "$src" in
    OwnGenome-chip-to-vcf)
      grep -q '<body><div id="og-call-source-warning" role="alert"[^>]*>WARNING: The input VCF holds genotyping array (chip) calls\.' "$HTML" \
        || fail "a chip-to-vcf.sh VCF left PharmCAT's HTML report without the array warning: $(cat "$HTML")" ;;
    *)
      if grep -q 'og-call-source-warning' "$HTML"; then fail "a sequencing VCF marked PharmCAT's HTML report as array data"; fi ;;
  esac
done
# With a companion gVCF, PharmCAT reads that file in place of the VCF, so its
# header decides, also when the VCF's says the other thing.
GV="${G}/sample1/vcf/sample1.g.vcf.gz"
GV_BEFORE=false
if [ -e "$GV" ]; then GV_BEFORE=true; cp -p "$GV" "${CASE_WORK}/gvcf-before"; fi
: > "${CASE_WORK}/real-cpic"
printf 'synthetic pair record\n' > "${GV}.pair.tsv"
for src in OwnGenome-chip-to-vcf DeepVariant; do
  : > "${GV}.tbi"
  other=DeepVariant
  [ "$src" != DeepVariant ] || other=OwnGenome-chip-to-vcf
  printf "##fileformat=VCFv4.2\n##source=%s\n${VCF_HEAD}" "$other" > "$V"
  printf "##fileformat=VCFv4.2\n##source=%s\n${VCF_HEAD}" "$src" > "$GV"
  run_expect 0 "pharmcat-html-gvcf-${src}" "${SCRIPTS}/07-pharmacogenomics.sh" sample1
  marked=false
  if grep -q 'og-call-source-warning' "$HTML"; then marked=true; fi
  case "${src}:${marked}" in
    OwnGenome-chip-to-vcf:true|DeepVariant:false) ;;
    *) fail "step 07 did not read the call source from the gVCF (${src}) PharmCAT read: $(cat "$HTML")" ;;
  esac
  # Changing companion selection after step 07 cannot change the published source.
  table="${G}/sample1/cpic/sample1_phenotypes.tsv"
  for change in disabled unindexed; do
    if [ "$change" = disabled ]; then
      COMPANION_GVCF=none run_expect 0 "cpic-${src}-$change" "${SCRIPTS}/27-cpic-lookup.sh" sample1
    else
      rm -f "${GV}.tbi"
      run_expect 0 "cpic-${src}-$change" "${SCRIPTS}/27-cpic-lookup.sh" sample1
    fi
    if $marked; then
      grep -q $'^DPYD\t.*\tgenotyping array$' "$table" || fail "$change: step 27 lost the companion's array label"
    else
      grep -q $'^Gene\tDiplotype\tPhenotype\tStatus$' "$table" || fail "$change: step 27 relabelled a sequencing report"
    fi
  done
  rm -f "${HTML%.html}.pair.tsv"
  run_expect 0 "cpic-${src}-missing-pair" "${SCRIPTS}/27-cpic-lookup.sh" sample1
  grep -q $'^DPYD\t.*\tunknown$' "$table" || fail "step 27 guessed the source without the pair"
done
rm -f "${CASE_WORK}/real-cpic" "${HTML%.html}.json" "${G}/sample1/vcf/sample1.pharmcat_run.tsv"
rm -f "$GV" "${GV}.tbi" "${GV}.pair.tsv"
if $GV_BEFORE; then mv "${CASE_WORK}/gvcf-before" "$GV"; fi
printf 'placeholder\n' > "$V"
rm -f "$HTML"

# --- opt-in data not installed ---------------------------------------------------
run_expect 1 paralogs "${SCRIPTS}/35-paralogs.sh" sample1
output_has paralogs 'scripts/setup.sh --parascopy-data '
# --- a failed depth check marks the call; a caller that stops publishes nothing -------
CY_TSV="${G}/sample1/cyrius/sample1_cyp2d6.tsv"
echo unreliable > "${CASE_WORK}/depth-status"
run_expect 0 cyrius-unreliable "${SCRIPTS}/21-cyrius.sh" sample1
[ "$(awk -F'\t' 'NR == 2 {print $3}' "$CY_TSV" 2>/dev/null)" = CYP2D6_depth_unreliable ] \
  || fail "step 21 did not mark the Cyrius call after a failed depth check: $(cat "$CY_TSV" 2>/dev/null)"
[ ! -e "${G}/sample1/cyrius/partial" ] || fail "step 21 left its partial directory behind"
touch "${CASE_WORK}/interrupt"
run_rc cyrius-interrupted "${SCRIPTS}/21-cyrius.sh" sample1
[ "$RC" -ne 0 ] || fail "step 21 exited 0 when Cyrius failed"
[ ! -e "$CY_TSV" ] || fail "Cyrius stopped after writing its TSV and step 21 left that unchecked call for step 36: $(cat "$CY_TSV")"
rm -f "${CASE_WORK}/interrupt"

BUNDLE="${G}/reference/pypgx-bundle"
mkdir -p "$BUNDLE"
git -C "$BUNDLE" -c user.name=case -c user.email=case@example.invalid -c init.defaultBranch=main init -q
git -C "$BUNDLE" -c user.name=case -c user.email=case@example.invalid commit -q --allow-empty -m bundle
git -C "$BUNDLE" tag "$PYPGX_BUNDLE_VERSION"
SUMMARY="${G}/sample1/pypgx/sample1_pypgx_summary.tsv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 pypgx-unreliable "${SCRIPTS}/32-pypgx.sh" sample1
RUNS=$(grep '^run image=' "$FAKE_DOCKER_LOG")
og_runs "step 32" /genome/sample1/pypgx
grep -Fq -- "-v ${REPO_ROOT}/bin:/pgp-bin:ro -w /genome/sample1/pypgx/cyp2d6_depth ${PYPGX_IMAGE} /pgp-bin/og pgx cyp2d6-measure --bam /genome/sample1/aligned/sample1_sorted.bam --out mapq_shares.tsv" <<<"$RUNS" \
  || fail "step 32 did not run og pgx cyp2d6-measure in the pypgx image from cyp2d6_depth: ${RUNS}"
[ "$(awk -F'\t' '$1 == "CYP2D6" {print $2 "|" $6}' "$SUMMARY" 2>/dev/null)" = "Indeterminate|no call (CYP2D6 depth check)" ] \
  || fail "step 32 did not mark CYP2D6 Indeterminate after a failed depth check: $(cat "$SUMMARY" 2>/dev/null)"
[ ! -e "${SUMMARY}.partial" ] || fail "step 32 left its partial summary behind"
DEPTH_TSV="${G}/sample1/pypgx/sample1_pypgx_depth_check.tsv"
grep -Fq -- "-w /genome/sample1/pypgx ${OG_IMAGE} /pgp-bin/og pgx pypgx-depth --bam /genome/sample1/aligned/sample1_sorted.bam --genes " <<<"$RUNS" \
  || fail "step 32 did not run og pgx pypgx-depth from its output directory in OG_IMAGE: ${RUNS}"
output_lacks pypgx-unreliable 'depth check of the bam genes failed'
if ! { [ "$(head -n 1 "$DEPTH_TSV" 2>/dev/null)" = "$(printf 'gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1')" ] \
  && awk -F'\t' 'NR > 1 {n++; if ($2 != "ok" || $1 == "CYP2D6") bad = 1} END {exit bad || !n}' "$DEPTH_TSV"; }
then
  fail "step 32 did not leave the depth check of its bam genes, every gene but CYP2D6 ok: $(cat "$DEPTH_TSV" 2>/dev/null)"
fi
grep -Fq -- "--depth-check /genome/sample1/pypgx/sample1_pypgx_depth_check.tsv" <<<"$RUNS" \
  || fail "step 32 did not give its summary the depth check of the bam genes: ${RUNS}"
touch "${CASE_WORK}/interrupt"
run_rc pypgx-interrupted "${SCRIPTS}/32-pypgx.sh" sample1
[ "$RC" -ne 0 ] || fail "step 32 exited 0 when its summary failed"
[ ! -e "$SUMMARY" ] || fail "step 32 stopped after writing its summary and left that unchecked CYP2D6 call for step 36: $(cat "$SUMMARY")"
rm -f "${CASE_WORK}/interrupt" "${CASE_WORK}/depth-status"

# --- long reads with no depth to be had: the platform comes first ------------------
touch "${CASE_WORK}/long-read" "${CASE_WORK}/no-depth" "${CASE_WORK}/real-outside"
STAMP="${G}/tools/cyrius-${CYRIUS_VERSION}/INSTALLED"
mv "$STAMP" "${STAMP}.away"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cyrius-long "${SCRIPTS}/21-cyrius.sh" sample1
mv "${STAMP}.away" "$STAMP"
[ "$(awk -F'\t' 'NR == 2 {print $2 "|" $3}' "$CY_TSV" 2>/dev/null)" = "None|not_run_long_reads" ] \
  || fail "step 21 on long reads wrote no not_run_long_reads no-call: $(cat "$CY_TSV" 2>/dev/null)"
RUNS=$(grep '^run image=' "$FAKE_DOCKER_LOG")
if grep -E 'mosdepth|cyp2d6-measure|-m cyrius' <<<"$RUNS"; then
  fail "step 21 measured short-read depth or ran Cyrius on a long-read BAM"
fi
: > "$FAKE_DOCKER_LOG"
run_expect 0 pypgx-long "${SCRIPTS}/32-pypgx.sh" sample1
RUNS=$(grep '^run image=' "$FAKE_DOCKER_LOG")
if grep -E 'mosdepth|cyp2d6-measure|samtools view -H|og cn check-bam|og bam contigs' <<<"$RUNS"; then
  fail "step 32 did short-read work on a long-read BAM"
fi
grep -q -- '/pgp-bin/og pgx pypgx-summary .*--long-read' <<<"$RUNS" || fail "step 32 did not give the summary --long-read"
DC="${G}/sample1/pypgx/sample1_cyp2d6_depth_check.tsv"
[ "$(awk -F'\t' '$1 == "status" {print $2}' "$DC" 2>/dev/null)" = unsupported_platform ] \
  || fail "step 32's depth check does not say unsupported_platform: $(cat "$DC" 2>/dev/null)"
# Step 36 passes no CYP2D6 call even when Cyrius and pypgx agree; the same
# calls with a passed depth check are passed on (the control).
OUTSIDE="${G}/sample1/pgx_consensus/sample1_outside_calls.tsv"
{
  printf 'Sample\tGenotype\tFilter\n%s\t' sample1
  printf '*1/*2\tPASS\n'
} > "$CY_TSV"
run_expect 0 consensus-long "${SCRIPTS}/36-pgx-consensus.sh" sample1
if grep -q '^CYP2D6' "$OUTSIDE" 2>/dev/null; then fail "step 36 passed a CYP2D6 call from a long-read BAM: $(cat "$OUTSIDE")"; fi
printf 'metric\tvalue\nstatus\tok\nmessage\tfake\n' > "$DC"
run_expect 0 consensus-short "${SCRIPTS}/36-pgx-consensus.sh" sample1
grep -q '^CYP2D6' "$OUTSIDE" 2>/dev/null \
  || fail "control: step 36 passed no CYP2D6 call from two agreeing callers and a passed depth check: $(cat "$OUTSIDE" 2>/dev/null)"
rm -f "${CASE_WORK}/long-read" "${CASE_WORK}/no-depth" "${CASE_WORK}/real-outside" "$DC" "$CY_TSV" "$OUTSIDE" \
  "${G}/sample1/pgx_consensus/sample1_pgx_consensus.tsv"

# --- step 27 after a caller step ran again (step 36's table removed) ---------------
CONS="${G}/sample1/pgx_consensus/sample1_pgx_consensus.tsv"
REPORT_JSON="${G}/sample1/pharmcat/sample1.report.json"
rm -f "$CONS" "${G}"/sample1/pharmcat/*.report.json "${G}"/sample1/pharmcat/*_pharmcat.json "${G}"/sample1/vcf/*.report.json
mkdir -p "${G}/sample1/pharmcat"
printf '{"genes": {"HLA-B": {"callSource": "MATCHER"}}}\n' > "$REPORT_JSON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-no-outside "${SCRIPTS}/27-cpic-lookup.sh" sample1
if grep 'og pgx cpic-report' "$FAKE_DOCKER_LOG" | grep -- '--consensus' > /dev/null; then
  fail "step 27 passed a consensus table that does not exist for a report without outside calls"
fi
# outside_report GENE LABEL: a report whose only gene is an outside call of GENE.
outside_report() {
  printf '{"genes": {"%s": {"callSource": "OUTSIDE", "sourceDiplotypes": [{"label": "%s", "phenotypes": ["n/a"], "allele1": {"name": "%s"}, "allele2": null}]}}}\n' \
    "$1" "$2" "$2" > "$REPORT_JSON"
}
outside_report HLA-B '*57:01'
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-stale-outside "${SCRIPTS}/27-cpic-lookup.sh" sample1
grep 'og pgx cpic-report' "$FAKE_DOCKER_LOG" | grep -- '--consensus /genome/sample1/pgx_consensus/sample1_pgx_consensus.tsv' > /dev/null \
  || fail "step 27 did not pass step 36's missing table for a report with outside calls: $(grep "og pgx" "$FAKE_DOCKER_LOG")"
output_has cpic-stale-outside "PharmCAT's report has outside calls from step 36 \\(HLA-B\\), but step 36's consensus is missing"
# MT-RNR1's outside call comes from step 20's chrM calls (step 07), never from
# step 36: it does not ask for step 36 or pass its missing table.
outside_report MT-RNR1 m.1555A\>G
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-mtrnr1-outside "${SCRIPTS}/27-cpic-lookup.sh" sample1
if grep 'og pgx cpic-report' "$FAKE_DOCKER_LOG" | grep -- '--consensus' > /dev/null; then
  fail "step 27 passed step 36's missing table for a report whose only outside call is MT-RNR1"
fi
output_lacks cpic-mtrnr1-outside "consensus is missing"
# A report the lister cannot read still reaches the parser, which writes the
# PARSING FAILED report, instead of stopping the step before it.
printf 'not json\n' > "$REPORT_JSON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-unreadable-report "${SCRIPTS}/27-cpic-lookup.sh" sample1
grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG" \
  || fail "step 27 stopped before the parser on a report step36-outside cannot read"

# A sample directory can retain a report from each execution mode. The
# shell lookup and summary should agree when either layout is the newest.
BASH_JSON="${G}/sample1/vcf/sample1.report.json"
PHENO="${G}/sample1/cpic/sample1_phenotypes.tsv"
REC="${G}/sample1/cpic/sample1_cpic_recommendations.txt"
PGX_SUMMARY="${CASE_WORK}/pgx-summary.json"
printf '{"genes":{"CYP2C19":{"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}\n' > "$REPORT_JSON"
printf '{"genes":{"CYP2C19":{"sourceDiplotypes":[{"label":"*1/*2","phenotypes":["Intermediate Metabolizer"]}]}}}\n' > "$BASH_JSON"
touch -t 202601011200 "$REPORT_JSON"
touch -t 202601011203 "$BASH_JSON"

collect_pgx() {
  "${OG:-${REPO_ROOT}/bin/og}" summary collect --sample sample1 --sample-dir "${G}/sample1" \
    --only b --out "$PGX_SUMMARY"
}

mkdir -p "$(dirname "$PHENO")"
printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n' > "$PHENO"
touch -t 202601011201 "$PHENO"
collect_pgx
jq -e '.sections.pharmcat.source == "vcf/sample1.report.json"
       and .sections.cpic.state == "unreadable"
       and (.sections.cpic.note | contains("predates the selected PharmCAT report"))' "$PGX_SUMMARY" > /dev/null \
  || fail "summary did not select the newer Bash report and discard CPIC from before it"
summary="${G}/sample1/pypgx/sample1_pypgx_summary.tsv"
mkdir -p "${summary%/*}"
printf 'Gene\tDiplotype\tPhenotype\tDefining_variants\nCYP2C19\tIndeterminate\tIndeterminate (CYP2C19 rs4244285-A needs diplotype review)\trs4244285-A observed (1 copy)\n' > "$summary"
# The documented order 32, 36, 07, 27 leaves the summary older than the
# report. With step 32's BAM and VCF unchanged since, it is current: step 27
# passes it, and with it the CYP2C19 review hold.
BAM="${G}/sample1/aligned/sample1_sorted.bam"
VCF="${G}/sample1/vcf/sample1.vcf.gz"
touch -t 202601011100 "$BAM" "$VCF"
touch -t 202601011202 "$summary"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-bash-newer "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-bash-newer 'Input: .*vcf/sample1\.report\.json$'
docker_log_has 'og pgx cpic-report .*--pypgx /genome/sample1/pypgx/sample1_pypgx_summary.tsv' \
  "step 27 dropped a PyPGx summary made from unchanged inputs before the PharmCAT report"
docker_log_has 'og pgx cpic-report .*--pharmcat-html /genome/sample1/vcf/sample1\.report\.html' \
  "step 27 did not use the HTML report beside the local JSON"
# A BAM or VCF newer than the summary makes it stale. Step 27 stops before
# the parser and removes its earlier CYP2C19 result (here a normal one),
# so no result is left without the summary's review hold.
for input in "$VCF" "$BAM"; do
  name="cpic-stale-pypgx-${input##*.}"
  printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n' > "$PHENO"
  printf 'CPIC recommendations\n' > "$REC"
  touch -t 202601011203 "$input"
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$name" "${SCRIPTS}/27-cpic-lookup.sh" sample1
  output_has "$name" "PyPGx summary .* is older than its input ${input}"
  output_has "$name" 'Run step 32 again'
  if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then
    fail "step 27 ran the parser with a PyPGx summary older than ${input}"
  fi
  [ ! -e "$PHENO" ] && [ ! -e "$REC" ] \
    || fail "step 27 left an earlier CYP2C19 result after refusing a PyPGx summary older than ${input}"
  touch -t 202601011100 "$input"
done
touch -t 202601011204 "$summary"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-current-pypgx "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report .*--pypgx /genome/sample1/pypgx/sample1_pypgx_summary.tsv' \
  "step 27 dropped a current PyPGx summary"

# An exome (MODEL_TYPE=WES) has no PyPGx summary: step 27 reads the CYP2C19
# marker from the VCF instead. A whole genome without step 32 does not, and a
# summary that is there still comes first.
: > "$FAKE_DOCKER_LOG"
MODEL_TYPE=WES run_expect 0 cpic-wes-summary "${SCRIPTS}/27-cpic-lookup.sh" sample1
if grep -q -- '--marker-vcf' "$FAKE_DOCKER_LOG"; then
  fail "step 27 passed the exome marker beside a PyPGx summary"
fi
mv "$summary" "${summary}.aside"
: > "$FAKE_DOCKER_LOG"
MODEL_TYPE=WES run_expect 0 cpic-wes-marker "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-wes-marker 'Exome: checking CYP2C19 against rs4244285'
docker_log_has 'og pgx cpic-report .*--marker-vcf /genome/sample1/vcf/sample1\.vcf\.gz' \
  "step 27 on an exome did not pass the VCF for the CYP2C19 marker"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-wgs-no-summary "${SCRIPTS}/27-cpic-lookup.sh" sample1
if grep -q -- '--marker-vcf' "$FAKE_DOCKER_LOG"; then
  fail "step 27 passed the exome marker on a whole genome"
fi
mv "${summary}.aside" "$summary"

# Step 06's ClinVar hits older than the VCF come from another call set:
# step 27 leaves them out of the contraindication screen and says to run
# step 06 again. Hits newer than the VCF are passed.
HITS="${G}/sample1/clinvar/sample1_clinvar_hits.vcf"
mkdir -p "${HITS%/*}"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > "$HITS"
touch -t 202601011000 "$HITS"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-stale-clinvar-hits "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-stale-clinvar-hits 'ClinVar hits \(step 06\) .* are older than .*sample1\.vcf\.gz: run step 06 again'
if grep -q -- '--clinvar-hits' "$FAKE_DOCKER_LOG"; then
  fail "step 27 passed ClinVar hits older than the VCF to the contraindication screen"
fi
touch -t 202601011101 "$HITS"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-current-clinvar-hits "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_lacks cpic-current-clinvar-hits 'run step 06 again'
docker_log_has 'og pgx cpic-report .*--clinvar-hits /genome/sample1/clinvar/sample1_clinvar_hits\.vcf' \
  "step 27 dropped ClinVar hits newer than the VCF"
rm -f "$HITS"

# A replaced VCF invalidates an older PharmCAT report even without step 36
# and regardless of whether step 32 just refreshed the comparison inputs.
COMPARISON="${summary%/*}/sample1_pharmcat_comparison.tsv"
mv -f "$summary" "$summary.saved"
touch -t 202601011206 "$VCF"
for mode in absent refreshed; do
  if [ "$mode" = refreshed ]; then
    mv -f "$summary.saved" "$summary"
    touch -t 202601011207 "$summary"
  fi
  name="cpic-stale-pharmcat-$mode"
  printf 'earlier CPIC output\n' > "$PHENO"
  printf 'earlier recommendations\n' > "$REC"
  printf 'earlier comparison\n' > "$COMPARISON"
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$name" "${SCRIPTS}/27-cpic-lookup.sh" sample1
  output_has "$name" 'PharmCAT report .* is older than its input .*sample1\.vcf\.gz'
  output_has "$name" 'Run step 07 again before step 27'
  if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then
    fail "step 27 ran the parser with a PharmCAT report from before the VCF"
  fi
  [ ! -e "$PHENO" ] && [ ! -e "$REC" ] && [ ! -e "$COMPARISON" ] \
    || fail "step 27 left an earlier CPIC result or comparison after refusing stale PharmCAT"
done
touch -t 202601011208 "$BASH_JSON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-fresh-pharmcat "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report .*--pypgx /genome/sample1/pypgx/sample1_pypgx_summary.tsv' \
  "step 27 did not resume with a fresh report and a current PyPGx summary"
# Step 07 reads the companion gVCF only when it has an index (.tbi or .csi)
# and a non-empty .pair.tsv provenance record: a usable gVCF or its index
# added or replaced after the report makes the report stale, with the VCF
# unchanged.
GVCF="${G}/sample1/vcf/sample1.g.vcf.gz"
had_gvcf=false
[ -e "$GVCF" ] && had_gvcf=true
: > "$GVCF"
: > "${GVCF}.tbi"
printf 'synthetic pair record\n' > "${GVCF}.pair.tsv"
touch -t 202601011100 "$GVCF" "${GVCF}.tbi" "${GVCF}.pair.tsv"
for input in "$GVCF" "${GVCF}.tbi"; do
  name="cpic-stale-pharmcat-${input##*.}"
  printf 'earlier recommendations\n' > "$REC"
  touch -t 202601011209 "$input"
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$name" "${SCRIPTS}/27-cpic-lookup.sh" sample1
  output_has "$name" "PharmCAT report .* is older than its input ${input}"
  output_has "$name" 'Run step 07 again before step 27'
  if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then
    fail "step 27 ran the parser with a PharmCAT report from before ${input}"
  fi
  [ ! -e "$REC" ] || fail "step 27 left earlier recommendations after refusing a report older than ${input}"
  touch -t 202601011100 "$input"
done
# Step 07 also accepts a .csi index for the companion gVCF: a newer .csi
# invalidates the report, while an older .csi keeps it current.
rm -f "${GVCF}.tbi"
: > "${GVCF}.csi"
printf 'earlier recommendations\n' > "$REC"
touch -t 202601011209 "${GVCF}.csi"
: > "$FAKE_DOCKER_LOG"
run_expect 1 cpic-stale-pharmcat-csi "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-stale-pharmcat-csi "PharmCAT report .* is older than its input ${GVCF}\\.csi"
output_has cpic-stale-pharmcat-csi 'Run step 07 again before step 27'
if grep -q 'og pgx cpic-report' "$FAKE_DOCKER_LOG"; then
  fail "step 27 ran the parser with a PharmCAT report from before ${GVCF}.csi"
fi
[ ! -e "$REC" ] || fail "step 27 left earlier recommendations after refusing a report older than ${GVCF}.csi"
touch -t 202601011100 "${GVCF}.csi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-fresh-pharmcat-csi "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report' "step 27 rejected a report newer than ${GVCF}.csi"
docker_log_has 'og pgx cpic-report .*--pharmcat-html /genome/sample1/vcf/sample1\.report\.html' \
  "step 27 did not use the HTML report beside the local JSON"
# Step 07 ignores a companion gVCF that lacks an index or a non-empty .pair.tsv
# provenance file, reading the VCF instead. Those ignored companions must not
# invalidate a current PharmCAT report.
rm -f "${GVCF}.csi" "${GVCF}.tbi"
touch -t 202601011209 "$GVCF"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-ignored-gvcf-no-index "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report' "step 27 rejected a report over an unindexed companion ${GVCF}"
: > "${GVCF}.tbi"
rm -f "${GVCF}.pair.tsv"
touch -t 202601011209 "$GVCF" "${GVCF}.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-ignored-gvcf-no-pair "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report' "step 27 rejected a report over a companion without .pair.tsv"
: > "${GVCF}.pair.tsv"
touch -t 202601011209 "$GVCF" "${GVCF}.tbi" "${GVCF}.pair.tsv"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-ignored-gvcf-empty-pair "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report' "step 27 rejected a report over a companion with an empty .pair.tsv"
# An orphan index with no companion gVCF is ignored by step 07 and must not
# invalidate a current PharmCAT report.
rm -f "$GVCF" "${GVCF}.csi" "${GVCF}.tbi" "${GVCF}.pair.tsv"
: > "${GVCF}.tbi"
touch -t 202601011209 "${GVCF}.tbi"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-orphan-gvcf-tbi "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report' "step 27 rejected a report over an orphan ${GVCF}.tbi"
rm -f "${GVCF}.tbi" "${GVCF}.pair.tsv"
if $had_gvcf; then
  : > "$GVCF"
  touch -t 202601011100 "$GVCF"
fi
touch -t 202601011100 "$VCF"
touch -t 202601011203 "$BASH_JSON"
touch -t 202601011204 "$summary"

"${OG:-${REPO_ROOT}/bin/og}" pgx cpic-report --sample sample1 --report "$BASH_JSON" --outdir "$(dirname "$PHENO")" > /dev/null
touch -t 202601011204 "$PHENO" "$REC" "${G}/sample1/cpic/sample1_cpic.proof"
collect_pgx
jq -e '.sections.cpic.data.genes[0].diplotype == "*1/*2"' "$PGX_SUMMARY" > /dev/null \
  || fail "summary did not read CPIC from after the selected PharmCAT report"

touch -t 202601011205 "$REPORT_JSON"
collect_pgx
jq -e '.sections.pharmcat.source == "pharmcat/sample1.report.json"
       and .sections.cpic.state == "unreadable"' "$PGX_SUMMARY" > /dev/null \
  || fail "summary did not select the newer Nextflow report after switching back"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-nextflow-newer "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-nextflow-newer 'Input: .*pharmcat/sample1\.report\.json$'
# The pipeline can have read another VCF than the one in vcf/: the call source
# is the one recorded in its HTML report.
docker_log_has 'og pgx cpic-report .*--pharmcat-html /genome/sample1/pharmcat/sample1\.report\.html' \
  "step 27 did not pass the HTML report beside the pipeline's PharmCAT report"
if grep 'og pgx cpic-report' "$FAKE_DOCKER_LOG" | grep -- ' --vcf ' > /dev/null; then
  fail "step 27 read vcf/sample1.vcf.gz as the input of the pipeline's PharmCAT report"
fi

touch -r "$REPORT_JSON" "$BASH_JSON"
printf 'Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n' > "$PHENO"
collect_pgx
jq -e '.sections.pharmcat.state == "unreadable" and .sections.cpic.state == "unreadable"' \
  "$PGX_SUMMARY" > /dev/null || fail "summary used reports that tie for newest but disagree"
run_expect 1 cpic-tied-reports "${SCRIPTS}/27-cpic-lookup.sh" sample1
output_has cpic-tied-reports 'Conflicting PharmCAT reports have the same newest modification time'
[ ! -e "$PHENO" ] || fail "step 27 left an old phenotype table after refusing the tied reports"


# The record still decides when the input VCF is absent.
rm -f "$VCF"
touch -t 202601011206 "$BASH_JSON"
: > "$FAKE_DOCKER_LOG"
run_expect 0 cpic-missing-vcf "${SCRIPTS}/27-cpic-lookup.sh" sample1
docker_log_has 'og pgx cpic-report.*--pharmcat-html ' "step 27 omitted --pharmcat-html when the input VCF was absent"

echo "Cyrius installs hash-locked with network and runs without; step 07 passes only non-empty outside calls."
