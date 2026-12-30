#!/usr/bin/env bash
# Step 48's family mode in the Nextflow pipeline (--exomiser_family): Exomiser
# ranks on the family's joint call, with the members' status, and the report
# names each member's genotype. Four layers, each with a control:
#
#   1. The arguments. Wrong combinations stop the run at launch, each with
#      its own message, before the joint call takes hours.
#   2. The wiring, in a -stub run of main.nf. With --exomiser_family
#      EXOMISER_PREPARE gets the family's VCF, its index and pedigree.tsv,
#      EXOMISER gets the analysis and the PED, EXOMISER_REPORT gets the PED,
#      and the PED is published beside the ranking. The run on one person's
#      VCF is the control: no family VCF, and an empty PED. Run in the same
#      --outdir after a family run it must replace that run's PED (publishDir
#      never deletes a file), and the HTML report's input folder gets the PED.
#   3. The real scripts of the three processes (no -stub), with the real og and
#      a stand-in for Exomiser that fails unless the family VCF, its index and
#      the PED are in its directory and the analysis names them. The PED must
#      give the status asked for (the proband and --exomiser_affected 2,
#      --exomiser_unaffected 1) and the words the report writes must name each
#      member's genotype. The run on one person's VCF is again the control.
#   4. The relationship check that Exomiser's family mode, phasing, the report
#      and the shared segments wait for. A refusal stops the run, and its own
#      tables are published, also over an earlier pass and with -resume.
#   5. The end of a run: main.nf's own publish_run writes the time into the
#      snapshot of each of two samples.
#
# Needs nextflow, and og on PATH's OG_BIN, rust/target/release/og or
# bin/.og/og-linux-<arch>. The Guard unit-test job has none, so there it says
# SKIP; nextflow.yml runs it with EXOMISER_FAMILY_REQUIRE=1, where a missing
# tool is a failure.
#
# Run: bash tests/test_exomiser_family_nf.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# Guard also runs these checks on workers without Nextflow.
errors=0
if grep -Eq 'params\.exomiser_(un)?affected[[:space:]]*\?:' "$REPO/main.nf"; then
  echo "FAIL: a false member name must not fall back to an empty list"
  errors=1
fi
if ! awk '/ch_exomiser_input = exomiser_family/ {family=1; next}
          family && /: ch_vcf/ {exit}
          family && /\.combine\(FAMILY\.out\.relationships\)/ {gate=1}
          END {exit !gate}' "$REPO/main.nf"; then
  echo "FAIL: family Exomiser must wait for FAMILY_CHECK relationships"
  errors=1
fi
# FAMILY_CHECK passes on a refusal, so only FAMILY_CHECK_VERDICT may read its tables.
early=$(grep -nE 'FAMILY_CHECK\.out\.' "$REPO/workflows/family.nf" | grep -vE 'ch_verdict_members = |FAMILY_CHECK\.out\.versions' || true)
if [ -n "$early" ] || ! grep -q 'ch_verdict_members = .*FAMILY_CHECK\.out\.' "$REPO/workflows/family.nf"; then
  echo "FAIL: what follows the relationship check must read FAMILY_CHECK_VERDICT, not FAMILY_CHECK: ${early}"
  errors=1
fi
[ "$errors" = 0 ] || exit 1
echo "ok:   family member defaults and relationship dependency"

need() {
  if [ "${EXOMISER_FAMILY_REQUIRE:-}" = 1 ]; then echo "FAIL: $1 and EXOMISER_FAMILY_REQUIRE=1"; exit 1; fi
  echo "SKIP: $1 (nextflow.yml runs this test)"; exit 0
}
command -v nextflow > /dev/null 2>&1 || need "nextflow is not on PATH"
OG=${OG_BIN:-}
if [ -z "$OG" ]; then
  for c in "${REPO}/rust/target/release/og" "${REPO}/bin/.og/og-linux-$(uname -m)"; do
    if [ -x "$c" ]; then OG=$c; break; fi
  done
fi
{ [ -n "$OG" ] && [ -x "$OG" ]; } || need "no og binary (set OG_BIN)"
# absolute, so the link to it under ${WORK}/bin resolves (a relative OG_BIN would not)
OG="$(cd "$(dirname "$OG")" && pwd)/$(basename "$OG")"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }
S="${REPO}/assets/stub"

# --- 1. the arguments ---------------------------------------------------------
stub_run() { # outdir workdir args...  (PEDIGREE=none runs with no --pedigree, TOOLS names the tools, STUB=no drops -stub)
  local out=$1 work=$2; shift 2
  local ped=(--pedigree "${PEDIGREE:-assets/stub/pedigree.tsv}")
  [ "${PEDIGREE:-}" = none ] && ped=()
  local stub=(-stub)
  [ "${STUB:-}" = no ] && stub=()
  (cd "$REPO" && nextflow -q run main.nf -profile test "${stub[@]}" -ansi-log false -work-dir "$work" --outdir "$out" \
     "${ped[@]}" --tools "${TOOLS:-exomiser}" --hpo HP:0001250 --exomiser_data "${S}/db" \
     --somalier_sites "${S}/db/somalier_sites.vcf.gz" "$@") 2>&1
}
refused() { # label message args...
  local label=$1 msg=$2; shift 2
  local rc=0 log
  rm -rf "${WORK}/w-bad"
  log=$(stub_run "${WORK}/o-bad" "${WORK}/w-bad" "$@") || rc=$?
  # refused at launch: no task (so no joint call) was ever created
  if [ "$rc" -ne 0 ] && [[ "$log" == *"$msg"* ]] && [ -z "$(ls -d "${WORK}"/w-bad/*/*/ 2> /dev/null)" ]; then
    pass "$label"
  else
    fail "$label (exit ${rc}, wanted: ${msg})"; echo "$log" | tail -5
  fi
}
refused "--exomiser_affected without --exomiser_family" "add --exomiser_family" \
  --exomiser_proband stub_fastq --exomiser_affected stub_bam
refused "--exomiser_unaffected without --exomiser_family" "add --exomiser_family" \
  --exomiser_proband stub_fastq --exomiser_unaffected stub_bam
refused "a proband outside the pedigree" "is not a member of the family" \
  --exomiser_proband stub_sample --exomiser_family
refused "a member the family does not have" "names nobody, not a member" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_unaffected nobody
# JSON forces a Boolean even on Nextflow versions that parse CLI false as text.
for option in exomiser_affected exomiser_unaffected; do
  printf '{"%s":false}\n' "$option" > "${WORK}/false.json"
  refused "Boolean false in --$option" "--$option names false, not a member" \
    -params-file "${WORK}/false.json" --exomiser_proband stub_fastq --exomiser_family
done
refused "the same member affected and unaffected" "named both in --exomiser_affected and --exomiser_unaffected" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_affected stub_bam --exomiser_unaffected stub_bam
refused "the proband unaffected" "it cannot be unaffected" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_unaffected stub_fastq
refused "a member the family does not have, as affected" "names nobody, not a member" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_affected nobody
PEDIGREE=none refused "--exomiser_family with no --pedigree" "give --pedigree" \
  --exomiser_proband stub_fastq --exomiser_family
# On the command line false arrives as the string 'false', which Groovy reads
# as true: it must turn the family mode off, so the lists are refused.
refused "--exomiser_family false is off" "add --exomiser_family" \
  --exomiser_proband stub_fastq --exomiser_family false --exomiser_affected stub_bam
refused "--exomiser_family with a value that is not true or false" "--exomiser_family takes no value" \
  --exomiser_proband stub_fastq --exomiser_family maybe
# A status list given but naming nobody is a mistake, with or without the
# family mode; left out, the option is fine (the family run below).
refused "--exomiser_affected that names no member" "--exomiser_affected names no member" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_affected ,
refused "--exomiser_unaffected that names no member" "--exomiser_unaffected names no member" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_unaffected ' , '
refused "an empty --exomiser_unaffected" "--exomiser_unaffected names no member" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_unaffected ''
refused "an empty --exomiser_affected without --exomiser_family" "--exomiser_affected names no member" \
  --exomiser_proband stub_fastq --exomiser_affected ''
# Outside a stub run, the run's start marks each sample's published report as
# not ready yet (logs/run_snapshot.json). A launch refused for a family option
# must not get that far: the samples keep the reports they had.
rm -rf "${WORK}/o-bad"
STUB=no refused "a refused launch outside a stub run" "named both in --exomiser_affected and --exomiser_unaffected" \
  --exomiser_proband stub_fastq --exomiser_family --exomiser_affected stub_bam --exomiser_unaffected stub_bam
if [ -z "$(ls "${WORK}"/o-bad/*/logs/run_snapshot.json 2> /dev/null)" ]; then
  pass "a refused launch publishes no run start"
else
  fail "a refused launch published a run start: $(ls "${WORK}"/o-bad/*/logs/run_snapshot.json)"
fi

# --- 2. the wiring, in a stub run --------------------------------------------
# task_dir PROCESS RUN_WORK: the work directory of the process's task.
task_dir() {
  local f
  # the name whole: EXOMISER must not match EXOMISER_PREPARE (ERE, so BSD grep agrees)
  f=$(grep -lE "### name: .*[^A-Za-z0-9_]$1([^A-Za-z0-9_]|\$)" "$2"/*/*/.command.run 2> /dev/null | head -1) || true
  if [ -n "$f" ]; then dirname "$f"; fi
}
has() { [ -e "$1/$2" ] || [ -L "$1/$2" ]; }

if stub_run "${WORK}/o-fam" "${WORK}/w-fam" --exomiser_proband stub_fastq --exomiser_family \
     --exomiser_unaffected stub_bam > "${WORK}/fam.log"; then
  for p in EXOMISER_PREPARE EXOMISER; do
    t=$(task_dir "$p" "${WORK}/w-fam")
    if [ -n "$t" ] && has "$t" family.vcf.gz && has "$t" family.vcf.gz.tbi; then
      pass "family run: ${p} gets the joint call and its index"
    else
      fail "family run: ${p} lacks family.vcf.gz or its index"
    fi
  done
  t=$(task_dir EXOMISER_PREPARE "${WORK}/w-fam")
  if [ -n "$t" ] && has "$t" pedigree.tsv && has "$t" stub_fastq_exomiser.ped; then
    pass "family run: EXOMISER_PREPARE gets pedigree.tsv and writes the PED"
  else
    fail "family run: EXOMISER_PREPARE lacks the pedigree or the PED"
  fi
  t=$(task_dir EXOMISER "${WORK}/w-fam")
  if [ -n "$t" ] && has "$t" stub_fastq_exomiser.ped && has "$t" stub_fastq_analysis.yml; then
    pass "family run: EXOMISER gets the analysis and the PED"
  else
    fail "family run: EXOMISER lacks the PED"
  fi
  t=$(task_dir EXOMISER_REPORT "${WORK}/w-fam")
  if [ -n "$t" ] && has "$t" members.ped && [ -f "$t/stub_fastq_exomiser.ped" ] && [ ! -L "$t/stub_fastq_exomiser.ped" ]; then
    pass "family run: EXOMISER_REPORT gets the PED and keeps a real copy beside the ranking"
  else
    fail "family run: EXOMISER_REPORT lacks the PED copy"
  fi
  if [ -s "${WORK}/o-fam/stub_fastq/exomiser/stub_fastq_exomiser.ped" ]; then
    pass "family run: the PED is published with the ranking"
  else
    fail "family run: no PED published"
  fi
else
  cat "${WORK}/fam.log"; fail "the family stub run exited non-zero"
fi
# The control: one person's VCF.
if stub_run "${WORK}/o-one" "${WORK}/w-one" --exomiser_proband stub_sample > "${WORK}/one.log"; then
  t=$(task_dir EXOMISER "${WORK}/w-one")
  if [ -n "$t" ] && ! has "$t" family.vcf.gz && ! has "$t" stub_sample_exomiser.ped; then
    pass "one-person run: EXOMISER has no family VCF and no PED"
  else
    fail "one-person run: EXOMISER has family files"
  fi
  if [ -e "${WORK}/o-one/stub_sample/exomiser/stub_sample_exomiser.ped" ] && [ ! -s "${WORK}/o-one/stub_sample/exomiser/stub_sample_exomiser.ped" ]; then
    pass "one-person run: an empty PED is published"
  else
    fail "one-person run: the PED is missing or not empty"
  fi
  if [ -s "${WORK}/o-one/stub_sample/exomiser/stub_sample_exomiser_top.tsv" ]; then
    pass "one-person run: the ranking is published as before"
  else
    fail "one-person run: no ranking"
  fi
else
  cat "${WORK}/one.log"; fail "the one-person stub run exited non-zero"
fi

# The same --outdir, a family run and then one on the proband's VCF: the second
# must not leave the first's PED beside its ranking (the reports read a PED as a
# family). Control: after the family run the PED holds the members.
if stub_run "${WORK}/o-same" "${WORK}/w-same1" --exomiser_proband stub_fastq --exomiser_family > /dev/null; then
  ped_file="${WORK}/o-same/stub_fastq/exomiser/stub_fastq_exomiser.ped"
  if [ -s "$ped_file" ]; then
    pass "same outdir: the family run's PED holds the members (control)"
  else
    fail "same outdir: the family run left no PED"
  fi
  if stub_run "${WORK}/o-same" "${WORK}/w-same2" --exomiser_proband stub_fastq > /dev/null; then
    if [ -e "$ped_file" ] && [ ! -s "$ped_file" ]; then
      pass "same outdir: the run on the proband's VCF replaces the PED with an empty one"
    else
      fail "same outdir: the family run's PED is still there after the run on the proband's VCF"
    fi
  else
    fail "same outdir: the second run exited non-zero"
  fi
else
  fail "same outdir: the family run exited non-zero"
fi
# The PED reaches the report: HTML_REPORT's input folder (the layout og summary
# collect reads) holds it. The proband needs a VCF for the report to run, so this
# pedigree is stub_sample's with stub_fastq.
printf 'sample\tsex\tfather\tmother\tpartner\nstub_sample\tfemale\t.\t.\t.\nstub_fastq\tmale\t.\t.\t.\n' > "${WORK}/ped2.tsv"
if PEDIGREE="${WORK}/ped2.tsv" TOOLS=exomiser,html_report stub_run "${WORK}/o-html" "${WORK}/w-html" --glnexus_preset DeepVariantWGS \
     --exomiser_proband stub_sample --exomiser_family --exomiser_unaffected stub_fastq > "${WORK}/html.log"; then
  found=0
  while IFS= read -r f; do
    if [ -e "$(dirname "$f")/layout/stub_sample/exomiser/stub_sample_exomiser.ped" ]; then found=1; fi
  done < <(grep -l "### name: .*HTML_REPORT" "${WORK}"/w-html/*/*/.command.run 2> /dev/null || true)
  if [ "$found" -eq 1 ]; then
    pass "family run: HTML_REPORT's input folder holds the PED"
  else
    fail "family run: the PED did not reach HTML_REPORT"
  fi
else
  cat "${WORK}/html.log"; fail "the family run with the HTML report exited non-zero"
fi

# --- 3. the real scripts -----------------------------------------------------
IN="${REPO}/tests/parity/inputs/exomiser"
mkdir -p "${WORK}/bin" "${WORK}/data/2602_phenotype" "${WORK}/data/2602_hg38" "${WORK}/in"
ln -s "$OG" "${WORK}/bin/og"
cp "${IN}/hp.obo" "${WORK}/data/2602_phenotype/hp.obo"
cp "${IN}/fam.vcf.gz" "${IN}/one.vcf.gz" "${IN}/pedigree.tsv" "${WORK}/in/"
: > "${WORK}/in/fam.vcf.gz.tbi"
# Exomiser's stand-in: reads the analysis, fails unless what it names is there,
# and writes the variants table of the parity case (genotypes of three members).
cat > "${WORK}/bin/exomiser" << 'STANDIN'
#!/usr/bin/env bash
set -eu
{ [ "$1" = analyse ] && [ "$2" = --analysis ]; } || { echo "exomiser stand-in: unexpected arguments $*" >&2; exit 2; }
a=$3
vcf=$(sed -n 's/.*"vcf": "\(.*\)".*/\1/p' "$a")
ped=$(sed -n 's/.*"ped": "\(.*\)".*/\1/p' "$a")
out=$(sed -n 's/.*"outputFileName": "\(.*\)".*/\1/p' "$a")
[ -e "$vcf" ] || { echo "the VCF $vcf is not in $PWD" >&2; exit 3; }
if [ -n "$ped" ]; then
  [ -e "$ped" ] || { echo "the PED $ped is not in $PWD" >&2; exit 4; }
  [ -e "$vcf.tbi" ] || { echo "the index of $vcf is not in $PWD" >&2; exit 5; }
  echo "family: $vcf $ped" > exomiser-standin.log
else
  [ ! -e "$vcf.tbi" ] || { echo "an index came with one person's VCF" >&2; exit 6; }
  echo "single: $vcf" > exomiser-standin.log
fi
mkdir -p results
cp "$EXOMISER_STANDIN_TABLE" "results/${out}.variants.tsv"
# Two diseases tie at the top score; the table links the second by id.
printf '%s\n' '{"geneSymbol":"GENEA","geneScores":[{"modeOfInheritance":"AUTOSOMAL_DOMINANT","compatibleDiseaseMatches":[{"score":0.8,"model":{"diseaseId":"ORPHA:7","diseaseName":"Tied two"}},{"score":0.8,"model":{"diseaseId":"OMIM:9","diseaseName":"Tied one"}}]}]}' > "results/${out}.jsonl"
STANDIN
chmod +x "${WORK}/bin/exomiser"
awk -F'\t' -v OFS='\t' 'NR == 1 {for (i = 1; i <= NF; i++) k[$i] = i}
  NR > 1 {$k["EXOMISER_ACMG_DISEASE_ID"] = "ORPHA:7"; $k["EXOMISER_ACMG_DISEASE_NAME"] = "Tied two"} {print}' \
  "${IN}/family.tsv" > "${WORK}/in/family.tsv"
# What Exomiser writes for one person: the same row with one genotype
sed 's#0/0:0/1:0/1#0/1#' "${WORK}/in/family.tsv" > "${WORK}/in/one.tsv"
# The tasks run og on Bash, so they take the image versions.env gives og.
# shellcheck source=../versions.env
. "${REPO}/versions.env"
: "${OG_IMAGE:?versions.env sets no OG_IMAGE}"
cat > "${WORK}/real.config" << EOF
params.exomiser_assembly = 'hg38'
params.publish_dir_mode = 'copy'
process.container = '${OG_IMAGE}'
process.resourceLimits = [ cpus: 2, memory: '4.GB', time: '1.h' ]
EOF
real_run() { # name table args...
  local name=$1 table=$2; shift 2
  (cd "${WORK}/in" && EXOMISER_STANDIN_TABLE="${WORK}/in/${table}" PATH="${WORK}/bin:$PATH" \
     nextflow -q run "${REPO}/tests/nf/exomiser_real.nf" -ansi-log false -c "${WORK}/real.config" \
     -work-dir "${WORK}/w-${name}" --outdir "${WORK}/o-${name}" --t_data "${WORK}/data" "$@") 2>&1
}
rc=0
log=$(real_run rfam family.tsv --t_sample S1 --t_vcf "${WORK}/in/fam.vcf.gz" --t_vcf_index "${WORK}/in/fam.vcf.gz.tbi" \
  --t_pedigree "${WORK}/in/pedigree.tsv" --t_affected SIB --t_unaffected DAD) || rc=$?
if [ "$rc" -ne 0 ]; then echo "$log" | tail -20; fail "the real family run exited ${rc}"; fi
out="${WORK}/o-rfam/S1/exomiser"
if [ -s "${out}/S1_exomiser.ped" ]; then
  # MUM is in the pedigree but not in the family VCF, so she is no member and the children's mother is 0
  want=$'family\tS1\tDAD\t0\t2\t2\nfamily\tSIB\tDAD\t0\t1\t2\nfamily\tDAD\t0\t0\t1\t1'
  got=$(cat "${out}/S1_exomiser.ped")
  if [ "$got" = "$want" ]; then
    pass "real family run: the PED gives the proband and --affected 2, --unaffected 1"
  else
    fail "real family run: the PED differs"; echo "$got"
  fi
else
  fail "real family run: no PED published"
fi
if grep -q "S1 does not carry it, SIB heterozygous, DAD heterozygous" "${out}/S1_exomiser.txt" 2> /dev/null; then
  pass "real family run: the report names each member's genotype"
else
  fail "real family run: genotypes not named"; head -4 "${out}/S1_exomiser.txt" 2> /dev/null || true
fi
if grep -q "linked disease Tied one (OMIM:9)" "${out}/S1_exomiser.txt" 2> /dev/null && [ -s "${out}/S1_exomiser.jsonl" ]; then
  pass "real family run: the report reads the tied diseases from Exomiser's JSON, which is published"
else
  fail "real family run: the linked disease is Exomiser's own pick, or its JSON is not published"
fi
if grep -q "^family: fam.vcf.gz S1_exomiser.ped" "${WORK}"/w-rfam/*/*/exomiser-standin.log 2> /dev/null; then
  pass "real family run: Exomiser read the family VCF, its index and the PED"
else
  fail "real family run: Exomiser did not get the family files"
fi
# The control: one person's VCF, as before.
rc=0
log=$(real_run rone one.tsv --t_sample S1 --t_vcf "${WORK}/in/one.vcf.gz") || rc=$?
if [ "$rc" -ne 0 ]; then echo "$log" | tail -20; fail "the real one-person run exited ${rc}"; fi
out="${WORK}/o-rone/S1/exomiser"
if [ -s "${out}/S1_exomiser_top.tsv" ] && [ -e "${out}/S1_exomiser.ped" ] && [ ! -s "${out}/S1_exomiser.ped" ]; then
  pass "real one-person run: ranking published, empty PED"
else
  fail "real one-person run: wrong files"
fi
# one person's genotype is in words, with no member named (a family's is "[S1 ..., SIB ...]")
if grep -q "heterozygous" "${out}/S1_exomiser.txt" 2> /dev/null && ! grep -q -E "\[[A-Za-z0-9._-]+ (does not carry|heterozygous|homozygous)" "${out}/S1_exomiser.txt"; then
  pass "real one-person run: the genotype is in words and no member is named"
else
  fail "real one-person run: the genotype is missing or members were named"; grep -m2 "chr10" "${out}/S1_exomiser.txt" 2> /dev/null || true
fi
# and the script of EXOMISER_PREPARE passed no pedigree. ERE, so BSD grep reads the
# alternation too; the family run's script, which passes both, is the red control.
passes_pedigree() { grep -qE -- '--pedigree|--ped ' "$1"; }
t=$(grep -l "EXOMISER_PREPARE" "${WORK}"/w-rone/*/*/.command.run 2> /dev/null | head -1) || true
if [ -n "$t" ] && ! passes_pedigree "$(dirname "$t")/.command.sh"; then
  pass "real one-person run: EXOMISER_PREPARE ran with no --pedigree and no --ped"
else
  fail "real one-person run: EXOMISER_PREPARE was given a pedigree"
fi
t=$(grep -l "EXOMISER_PREPARE" "${WORK}"/w-rfam/*/*/.command.run 2> /dev/null | head -1) || true
if [ -n "$t" ] && passes_pedigree "$(dirname "$t")/.command.sh"; then
  pass "real family run: the same check sees EXOMISER_PREPARE's --pedigree (control)"
else
  fail "real family run: the check does not see EXOMISER_PREPARE's --pedigree"
fi

# A run taken from the cache (-resume) publishes without overwriting unless the
# publishDir says overwrite: the same --outdir gets a one-person run, then a
# family run, then the first run resumed. Its EXOMISER_REPORT comes from the
# cache and its empty PED must still replace the family run's.
cache_run() { # workdir table args...: real scripts, one --outdir for all three runs
  local w=$1 table=$2; shift 2
  (cd "${WORK}/in" && EXOMISER_STANDIN_TABLE="${WORK}/in/${table}" PATH="${WORK}/bin:$PATH" \
     nextflow run "${REPO}/tests/nf/exomiser_real.nf" -ansi-log false -c "${WORK}/real.config" \
     -work-dir "${WORK}/${w}" --outdir "${WORK}/o-cache" --t_data "${WORK}/data" "$@") > "${WORK}/cache.log" 2>&1
}
ped_file="${WORK}/o-cache/S1/exomiser/S1_exomiser.ped"
if cache_run w-cache1 one.tsv -name one_first --t_sample S1 --t_vcf "${WORK}/in/one.vcf.gz" \
   && cache_run w-cache2 family.tsv --t_sample S1 --t_vcf "${WORK}/in/fam.vcf.gz" \
        --t_vcf_index "${WORK}/in/fam.vcf.gz.tbi" --t_pedigree "${WORK}/in/pedigree.tsv" --t_unaffected DAD \
   && [ -s "$ped_file" ] \
   && sid=$(cd "${WORK}/in" && nextflow log 2> /dev/null | awk '/one_first/ {for (i = 1; i <= NF; i++) if ($i ~ /^[0-9a-f]{8}-[0-9a-f]{4}-/) print $i}' | head -1) \
   && [ -n "$sid" ] \
   && cache_run w-cache1 one.tsv -resume "$sid" --t_sample S1 --t_vcf "${WORK}/in/one.vcf.gz"; then
  if grep -q 'Cached process > EXOMISER_REPORT' "${WORK}/cache.log"; then
    pass "resumed one-person run: EXOMISER_REPORT comes from the cache (control)"
  else
    fail "resumed one-person run: EXOMISER_REPORT did not come from the cache, so this proves nothing"
  fi
  if [ -e "$ped_file" ] && [ ! -s "$ped_file" ]; then
    pass "resumed one-person run: its empty PED replaces the family run's"
  else
    fail "resumed one-person run: the family run's PED is still published"
  fi
else
  tail -20 "${WORK}/cache.log"; fail "the one-person, family, resumed one-person runs did not all run"
fi

# --- 4. a refused relationship check -------------------------------------------
# The real FAMILY workflow with the real og; stand-ins for the other tools. The
# sites file carries the two tables somalier would write, so each case has its
# own, and -resume sees a changed input. All cases share one --outdir.
FB="${WORK}/fam-bin"; FI="${WORK}/fam-in"
mkdir -p "$FB" "$FI" "${WORK}/fam"
ln -s "${REPO}/scripts" "${WORK}/fam/scripts"
cat > "${FB}/og" << EOF
#!/usr/bin/env bash
# family report and couple screen: stand-ins, because the joint call here holds no variant
case "\$1 \$2" in
  "family report") touch de_novo.tsv compound_het.tsv trio_sites.tsv && echo report > family_report.md; exit ;;
  "couple screen") # with the three files of the family's own check, under the names og reads
    case " \$* " in *" --family-dir check "*) ;; *) exit 9 ;; esac
    for f in members relationships sex_check; do [ -s "check/\$f.tsv" ] || exit 9; done
    touch couple_dad_kid.tsv couple_dad_kid.md dad_couple_carrier.tsv; exit ;;
esac
exec "$OG" "\$@"
EOF
printf '#!/usr/bin/env bash\necho bcf\n' > "${FB}/glnexus_cli"
cat > "${FB}/bcftools" << 'STANDIN'
#!/usr/bin/env bash
# view -o FILE writes a file, index writes its .tbi; index -s names no contig
set -eu
last=${!#}
case "$1" in
  index) case " $* " in *" -s "*) ;; *) : > "${last}.tbi" ;; esac ;;
  view) [ -t 0 ] || cat > /dev/null
    while [ $# -gt 0 ]; do [ "$1" != -o ] || echo vcf > "$2"; shift; done ;;
esac
STANDIN
cat > "${FB}/somalier" << 'STANDIN'
#!/usr/bin/env bash
set -eu
case "$1" in
  extract) while [ "$1" != -d ]; do shift; done; echo x > "$2/$RANDOM$RANDOM.somalier" ;;
  relate) grep '^pairs' somalier.sites | cut -f2- > family.pairs.tsv
    grep '^samples' somalier.sites | cut -f2- > family.samples.tsv ;;
esac
STANDIN
chmod +x "$FB"/*
for s in kid dad; do
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$s" | gzip -c > "${FI}/${s}.g.vcf.gz"
  : > "${FI}/${s}.g.vcf.gz.tbi"
done
printf 'sample\tsex\tfather\tmother\ndad\tmale\t.\t.\nkid\tfemale\tdad\t.\n' > "${FI}/pedigree.tsv"
mkdir -p "${FI}/panel"; : > "${FI}/par.bed"; : > "${FI}/dad_sex.ped"; echo '>chr1' > "${FI}/ref.fa"; : > "${FI}/ref.fa.fai"
# sites_file NAME RELATEDNESS IBS0 DAD_X_HET DAD_Y [PARTNER]
sites_file() {
  mkdir -p "${FI}/$1"
  { printf 'pairs\t#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\npairs\t%s\tkid\t%s\t%s\t4000\t5000\n' "${6:-dad}" "$2" "$3"
    printf 'samples\t#family_id\tsample_id\tgt_depth_mean\tp_middling_ab\tX_n\tX_het\tX_hom_alt\tY_n\tY_depth_mean\n'
    printf 'samples\tfamily\tdad\t30\t0.01\t350\t%s\t200\t40\t%s\n' "$4" "$5"
    printf 'samples\tfamily\tkid\t30\t0.01\t350\t150\t200\t40\t0.1\n'
  } > "${FI}/$1/somalier.sites"
}
sites_file good 0.5 0 0 15
sites_file pair 0.0 600 0 15
sites_file sex 0.5 0 150 0.1
sites_file broken 0.5 0 0 15 nobody   # somalier has no row for the pair: no verdict
cat > "${WORK}/fam/main.nf" << EOF
include { FAMILY } from '${REPO}/workflows/family'
def one(name) { Channel.value(file("${FI}/\${name}")) }
workflow {
    FAMILY(
        Channel.of('dad', 'kid').map { s -> [[id: s, sex: ''], file("${FI}/\${s}.g.vcf.gz"), file("${FI}/\${s}.g.vcf.gz.tbi")] },
        Channel.empty(), one('pedigree.tsv'), Channel.value([]), one("\${params.t_case}/somalier.sites"),
        one('ref.fa'), one('ref.fa.fai'), one('par.bed'), Channel.of(file("${FI}/dad_sex.ped")), one('par.bed'), Channel.value([]),
        one('panel'), Channel.value('DeepVariantWGS')
    )
    // main.nf's own writer of process_status.tsv
    def run_info = workflow
    def status_file = file("\${workflow.launchDir}/process_status.tsv")
$(sed -n '/^    def write_whole = /,/^    }/p' "${REPO}/main.nf")
    run_info.onComplete {
$(sed -n "/^ *write_whole\.call(status_file, /,/}\.join(''))/p" "${REPO}/main.nf")
    }
}
EOF
grep -q 'write_whole.call(status_file, ' "${WORK}/fam/main.nf" || fail "family: main.nf no longer writes process_status.tsv as this test reads it"
cat > "${WORK}/fam.config" << EOF
params.max_cpus = 1
params.max_memory = '1.GB'
params.max_time = '1.h'
includeConfig '${REPO}/conf/base.config'
params.publish_dir_mode = 'copy'
params.family_name = 'fam'
params.ancestry_fine_panel = 'panel'
params.annotsv_annotations = null
process.container = '${OG_IMAGE}'
trace { enabled = true; overwrite = true; file = 'trace.txt'; fields = 'task_id,hash,native_id,process,tag,name,status,exit,submit,start,complete,duration,realtime' }
EOF
FO="${WORK}/o-family/fam"
family_run() { # case args...: RC, and the log in fam-<case>.log; each case has its own launch and work folder
  local c=$1; shift
  mkdir -p "${WORK}/l-${c}"
  RC=0
  (cd "${WORK}/l-${c}" && PATH="${FB}:$PATH" nextflow run "${WORK}/fam/main.nf" -ansi-log false -c "${WORK}/fam.config" \
     -work-dir "${WORK}/w-family-${c}" --outdir "${WORK}/o-family" --t_case "$c" "$@") > "${WORK}/fam-${c}.log" 2>&1 || RC=$?
}
expect() { # label command...
  local label=$1; shift
  if "$@"; then pass "$label"; else fail "$label"; tail -15 "${WORK}/fam-${CASE}.log"; fi
}
verdicts() { # PAIR SEX: the verdicts of the one pair and of dad's sex in the published tables
  [ "$(cut -f10 "${FO}/relationships.tsv" 2> /dev/null | tail -1) $(awk -F'\t' '$1 == "dad" {print $2}' "${FO}/sex_check.tsv" 2> /dev/null)" = "$1 $2" ]
}
stopped() { # REASON: the run failed with og's own reason, and nothing after the check started
  [ "$RC" -ne 0 ] && grep -q "$1" "${WORK}/fam-${CASE}.log" || return 1
  ! grep -qE 'process > ([A-Za-z_]+:)*(WHATSHAP_PED|FAMILY_REPORT|FAMILY_IBD_[A-Z]+|COUPLE_CARRIER)' "${WORK}/fam-${CASE}.log"
}
CASE=good; family_run good
# shellcheck disable=SC2016  # eval expands it, after the run
expect "family: a good run passes and publishes both tables and the report" \
  eval '[ "$RC" -eq 0 ] && verdicts ok ok && [ -s "${FO}/family_report.md" ]'
started=$(grep -oE '(WHATSHAP_PED|FAMILY_REPORT|FAMILY_IBD_[A-Z]+|COUPLE_CARRIER)( |$)' "${WORK}/fam-good.log" | tr -d ' ' | sort -u | wc -l | tr -d ' ') || true
expect "family: the good run started all seven tasks that wait for the check (control, ${started})" [ "$started" -eq 7 ]
CASE=pair; family_run pair
expect "family: a pair that disagrees stops the run with og's reason" stopped 'dad and kid: declared parent-child'
expect "family: the refused run's tables replace the earlier pass" verdicts mismatch ok
expect "family: the refusal is not tried again" [ "$(grep -c 'FAMILY_CHECK_VERDICT' "${WORK}/l-pair/trace.txt")" -eq 1 ]
# step 38 of the run's state (the run list and the live page read it), from the run's own files
step38() {
  mkdir -p "${WORK}/st-$1/nextflow"; cp "${WORK}/l-$1/process_status.tsv" "${WORK}/st-$1/nextflow/"
  "$OG" run state --sample dad --sample-dir "${WORK}/st-$1" --steps "${REPO}/assets/steps.tsv" --trace "${WORK}/l-$1/trace.txt" 2> /dev/null | grep '^38 '
}
expect "family: step 38 is failed after a refusal ($(step38 pair || true))" eval 'step38 pair | grep -w failed > /dev/null'
expect "family: step 38 is done after a pass ($(step38 good || true))" eval 'step38 good | grep -w done > /dev/null'
CASE=good; family_run good -resume
# shellcheck disable=SC2016  # eval expands it, after the run
expect "family: a good run from the cache replaces the refusal" eval '[ "$RC" -eq 0 ] && verdicts ok ok && grep -q "Cached process > FAMILY:FAMILY_CHECK" "${WORK}/fam-good.log"'
# A report the user wrote over the pipeline's: the next run moves it, and the run after that must not replace it.
echo 'HAND-REPORT' > "${FO}/family_report.md"
CASE=pair; family_run pair -resume
# shellcheck disable=SC2016  # eval expands it, after the run
expect "family: a run moves the user's own report to a new folder in previous/ (control)" eval 'grep -rqx HAND-REPORT "${FO}/previous"'
expect "family: a refusal from the cache stops the run again" stopped 'dad and kid: declared parent-child'
# shellcheck disable=SC2016  # eval expands it, after the run
expect "family: a refusal from the cache replaces the pass" eval 'verdicts mismatch ok && grep -q "Cached process > FAMILY:FAMILY_CHECK" "${WORK}/fam-pair.log"'
CASE=sex; family_run sex
expect "family: a member's sex that disagrees stops the run with og's reason" stopped 'dad: declared male, but the reads look female'
expect "family: the sex refusal is published" verdicts ok mismatch
# shellcheck disable=SC2016  # eval expands it, after the run
expect "family: the user's own report is still in previous/ after a second run" eval 'grep -rqx HAND-REPORT "${FO}/previous"'
one_stream() { # og's lines are all in .command.err: with two streams the log can lose the reason, about once in 60 refusals
  local f n=0
  for f in "${WORK}/w-family-sex"/*/*/.command.sh; do
    grep -q 'og family check' "$f" || continue
    n=$((n + 1))
    [ ! -s "${f%/*}/.command.out" ] && grep -q 'kid: sex ok' "${f%/*}/.command.err" && grep -q 'ERROR: ' "${f%/*}/.command.err" || return 1
  done
  [ "$n" -gt 0 ]
}
expect "family: og family check writes its lines and its reason as one stream" one_stream
CASE=broken; family_run broken
# shellcheck disable=SC2016  # eval expands it, after the run
expect "family: a check that cannot be made fails in FAMILY_CHECK" \
  eval 'stopped "somalier relate has no row for dad and kid" && grep -qE "Error executing process > .([A-Za-z_]+:)*FAMILY_CHECK([^_A-Za-z]|$)" "${WORK}/fam-broken.log"'
# The run sets the tables of the run before (the sex refusal) aside when it starts, and leaves none of its own.
# shellcheck disable=SC2016  # eval expands it, after the run
expect "family: a check that cannot be made publishes no table and leaves no earlier one as its own" \
  eval '[ ! -e "${FO}/relationships.tsv" ] && [ ! -e "${FO}/sex_check.tsv" ] && (FO=$(ls -d "${FO}"/previous/*/ | sort | tail -n 1); verdicts ok mismatch)'

# --- 5. the end of a run --------------------------------------------------------
P="${WORK}/publish"
mkdir -p "${P}/tree/bin" "${P}/run"
for d in scripts assets versions.env; do ln -s "${REPO}/${d}" "${P}/tree/${d}"; done
printf '#!/bin/sh\nexec "%s" "$@"\n' "$OG" > "${P}/tree/bin/og"
chmod +x "${P}/tree/bin/og"
mkdir -p "${P}"/genomes/{one,two}
cat > "${P}/main.nf" << EOF
$(sed -n '/^def publish_run(/,/^}/p' "${REPO}/main.nf")
workflow {
    def run_info = workflow
    def publisher = file("${P}/tree/scripts/publish-run.sh")
    def report_destinations = [one: file("${P}/genomes/one"), two: file("${P}/genomes/two")]
    def report_run_id = 'run-1'
    def standalone_report = true
    report_destinations.values().each { sample -> publish_run(publisher, 'start', sample, report_run_id) }
    run_info.onComplete {
$(sed -n '/^        if (standalone_report) {/,/^        }/p' "${REPO}/main.nf")
    }
}
EOF
grep -q "publish_run(publisher, 'finish', " "${P}/main.nf" || fail "main.nf no longer ends a run as this test reads it"
rc=0; (cd "${P}/run" && nextflow run "${P}/main.nf" -ansi-log false) > "${P}/log" 2>&1 || rc=$?
ended=$(grep -lF 'finished_utc' "${P}"/genomes/{one,two}/logs/run_snapshot.json 2> /dev/null | wc -l | tr -d ' ') || true
if [ "$rc" -eq 0 ] && [ "$ended" -eq 2 ]; then
  pass "the end of a run is in the snapshot of both samples"
else
  fail "the end of a run is in the snapshot of ${ended} of 2 samples (exit ${rc})"; tail -15 "${P}/log"
fi

echo
if [ "$FAILS" -eq 0 ]; then echo "All checks passed."; else echo "${FAILS} check(s) failed."; exit 1; fi
