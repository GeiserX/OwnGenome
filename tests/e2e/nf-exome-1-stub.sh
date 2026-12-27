#!/usr/bin/env bash
# --model_type WES on the Nextflow path: stub runs of main.nf (profile
# test_all, no containers) on the stub BAM-only row, so DEEPVARIANT calls it.
# The stubs of DEEPVARIANT, MOSDEPTH and MANTA print the options their
# scripts pass, so each task's .command.sh shows them:
#   1. WES: DeepVariant gets the exome model and the capture BED as its
#      regions, mosdepth the capture BED as its windows, Manta --exome;
#      INDEXCOV does not run and somalier (sample_qc) does, without
#      mosdepth's regions (the capture regions are not sex-loss windows);
#      CNVpytor, ROH, TelomereHunter, archaic, MoChA, viral, Cyrius,
#      Parascopy, Locityper, MEI and duphold do not run and the log says
#      "not run: exome"; AnnotSV runs on Manta's calls; mito_variants runs,
#      MITO_DELETIONS (the mtDNA copy number) does not;
#      survivor_merge keeps its two callers, Manta and Delly;
#   1b. WES with cpic: CPIC_LOOKUP reads the CYP2C19 marker from the VCF in
#      place of PyPGx's summary, also when pypgx is not in --tools
#      (run-all.sh leaves it out of an exome's); a whole genome still gets
#      the summary;
#   2. WES with Manta and CNVpytor as the only callers: survivor_merge goes
#      with CNVpytor, and the run still starts; WES with duphold and no Manta
#      starts too, since duphold is not run on an exome;
#   3. the default (WGS): the WGS model, no regions, 500 bp windows, no
#      --exome, INDEXCOV and the whole-genome steps run, and AnnotSV reads
#      duphold's filtered calls;
#   4. the stops: WES without --capture_bed, --capture_bed without WES, an
#      unknown model, WES without sample_qc, WES with --intervals, a capture
#      BED whose contigs are not the reference's (plain and bgzipped), one
#      whose targets miss the GRCh38 coding exons, and one that og read in part.
# The options checked in 1 and 3 are built by one function per module that
# both the script and the stub call, so a change to what runs shows here.
# The stubs only touch files; nothing here needs a database or an image.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

ST="${REPO}/assets/stub"
BED="${CASE_TMP}/capture_regions.bed"
printf 'chr1\t1000\t2000\tEXON1\nchr2\t5000\t5300\tEXON2\n' > "$BED"
# The same regions named as b37 names them ('1', not 'chr1')
NOCHR="${CASE_TMP}/capture_nochr.bed"
printf '1\t1000\t2000\tEXON1\n2\t5000\t5300\tEXON2\n' > "$NOCHR"
gzip -c "$NOCHR" > "${NOCHR}.gz"
WES_TOOLS=mosdepth,manta,delly,survivor_merge,sample_qc,hla_typing,cnvpytor,roh,telomere_hunter,archaic,mocha,viral,mito_variants,cyrius,parascopy,locityper,mei,duphold,annotsv,pypgx,ancestry_fine,ancient
# stub_run NAME [ARGS...]: one stub run in its own launch directory; sets RC, LOG and DIR
stub_run() {
  local name=$1
  shift
  DIR="${CASE_TMP}/${name}"
  rm -rf "$DIR"
  mkdir -p "$DIR"
  printf 'sample,bam,bam_index,sex\nex1,%s,%s,male\n' "${ST}/sample.bam" "${ST}/sample.bam.bai" > "${DIR}/samplesheet.csv"
  echo "+ nextflow run main.nf -profile test_all -stub (${name}) $*"
  ( cd "$DIR" && nextflow run "${REPO}/main.nf" -profile test_all -stub -ansi-log false \
      -work-dir "${DIR}/work" --input "${DIR}/samplesheet.csv" --outdir "${DIR}/out" "$@" ) > "${DIR}/run.log" 2>&1
  RC=$?
  LOG=$(cat "${DIR}/run.log")
  echo "$LOG"
  cp "${DIR}/.nextflow.log" "${E2E_WORK}/logs/${CASE_NAME}.${name}.nextflow.log" 2>/dev/null
}
# task_sh TEXT: the .command.sh of the run's task whose script holds TEXT
task_sh() { find "${DIR}/work" -name .command.sh -exec grep -l -- "$1" {} + 2>/dev/null | head -n 1; }
# exome_line: the run log's "not run: exome" line
exome_line() { grep -- '--model_type WES: not run: exome:' "${DIR}/run.log" | head -n 1; }

# --- 1. an exome -------------------------------------------------------------------------
stub_run wes --model_type WES --capture_bed "$BED" --tools "$WES_TOOLS"
check_eq "WES: the run exits 0" "$RC" 0
DV_SH=$(task_sh 'run_deepvariant options:')
MD_SH=$(task_sh 'mosdepth options:')
MT_SH=$(task_sh 'configManta.py options:')
check "WES: DeepVariant's task ran" test -n "$DV_SH"
check "WES: DeepVariant runs the exome model on the capture BED" \
  grep -q -- 'run_deepvariant options: --model_type=WES --regions capture_regions.bed' "${DV_SH:-/dev/null}"
check "WES: mosdepth measures the capture BED, merged" grep -q -- 'mosdepth options: --by og_capture/merged.bed' "${MD_SH:-/dev/null}"
check "WES: the capture BED is merged first" \
  grep -qF -- 'mosdepth capture: mkdir -p og_capture && merge-bed capture_regions.bed > og_capture/merged.bed' "${MD_SH:-/dev/null}"
check "WES: Manta runs with --exome" grep -q -- 'configManta.py options: .*--exome' "${MT_SH:-/dev/null}"
check "WES: indexcov does not run" test -z "$(find "${DIR}/work" -name .command.sh -exec grep -l 'goleft' {} + 2>/dev/null)"
check "WES: no sex check file from indexcov" test ! -e "${DIR}/out/ex1/ex1_sex_check.tsv"
check "WES: somalier's sex check runs (SAMPLE_QC)" test -e "${DIR}/out/ex1/qc/ex1_sample_qc.tsv"
QC_SH=$(task_sh 'sex_check_reason')
check "WES: SAMPLE_QC's task ran" test -n "$QC_SH"
check "WES: SAMPLE_QC gets no mosdepth regions (capture regions are not sex-loss windows)" \
  test -n "$QC_SH" -a ! -e "$(dirname "${QC_SH:-/x}")/ex1.regions.bed.gz"
L=$(exome_line)
check "WES: the log says which steps are not run: exome" test -n "$L"
# run-all.sh reads the names it records as 'not run: exome' from exome_skipped_tools() of workflows/exome.nf
# (tests/fake-docker/i411-nf-exome-mode-run-all.sh): the names this run left out must be exactly that list, so
# a step main.nf drops some other way, or one the list names that main.nf keeps, shows here.
EXOME_LIST=$(awk '/^def exome_skipped_tools\(\)/ {f = 1; next} f && /^}/ {exit} f' "${REPO}/workflows/exome.nf" \
  | grep -oE "'[a-z0-9_]+'" | tr -d "'" | sort | tr '\n' ' ')
for t in cnvpytor roh telomere_hunter archaic mocha viral cyrius parascopy locityper mei duphold pypgx ancestry_fine ancient; do
  check "WES: the not-run line names ${t}" has "[ ,]${t}([,.]|\$)" "$L"
  check "WES: exome_skipped_tools() lists ${t}" has "(^| )${t} " "$EXOME_LIST"
done
DROPPED=$(sed -e 's/.*not run: exome: //' -e 's/\. These steps.*//' <<< "$L" | tr -d ' ' | tr ',' '\n' | sort | tr '\n' ' ')
check_eq "WES: the steps left out are exactly exome_skipped_tools() of workflows/exome.nf" "$DROPPED" "$EXOME_LIST"
check "WES: survivor_merge keeps Manta and Delly, so it is not named" lacks 'survivor_merge' "$L"
for p in CNVPYTOR ROH TELOMERE_HUNTER ARCHAIC_GENOTYPES MOCHA_PREP VIRAL_READS MITO_DELETIONS INDEXCOV \
         CYRIUS PARASCOPY LOCITYPER MEI_DEPTH DUPHOLD DUPHOLD_FILTER PYPGX ANCESTRY_FINE_GENOTYPE ANCIENT_GENO; do
  check "WES: no ${p} task" test -z "$(grep -E "(^|[ :>])${p} " "${DIR}/run.log")"
done
check "WES: MITO_VARIANTS still runs" test -n "$(grep -E '[ :>]MITO_VARIANTS ' "${DIR}/run.log")"
# duphold's depth ratios are whole-genome measures: AnnotSV takes Manta's calls as they are.
AS_SH=$(task_sh 'ex1_sv_annotated.tsv ex1_sv_class4_5.tsv')
check "WES: ANNOTSV's task ran" test -n "$AS_SH"
check "WES: ANNOTSV reads Manta's diploidSV.vcf.gz, not a duphold-filtered VCF" \
  test -n "$AS_SH" -a -e "$(dirname "${AS_SH:-/x}")/diploidSV.vcf.gz" -a ! -e "$(dirname "${AS_SH:-/x}")/ex1_sv_filtered.vcf.gz"
check "WES: SURVIVOR_MERGE still runs" test -n "$(grep -E '[ :>]SURVIVOR_MERGE ' "${DIR}/run.log")"
check "WES: the mito line says what is not run" has 'mito_variants: not run: exome: the mtDNA copy number' "$LOG"
check "WES: no mtDNA copy number is published" test -z "$(find "${DIR}/out/ex1" -name '*_mtdna_copies.tsv' 2>/dev/null)"

# --- 1b. an exome with the CPIC lookup ----------------------------------------------------
# PyPGx does not run, so CPIC_LOOKUP gets the VCF, with its index, to read the
# CYP2C19 marker PyPGx would have held a result with (#2215).
CPIC_TOOLS=mosdepth,sample_qc,hla_typing,pharmcat,cpic
stub_run wes-cpic --model_type WES --capture_bed "$BED" --tools "${CPIC_TOOLS},pypgx"
check_eq "WES, cpic: the run exits 0" "$RC" 0
CP_SH=$(task_sh 'cpic-report options:')
check "WES, cpic: CPIC_LOOKUP gets the VCF for the CYP2C19 marker" \
  grep -qE -- 'cpic-report options: --marker-vcf [^ ]+[.]vcf[.]gz"' "${CP_SH:-/dev/null}"
MV=$(sed -nE 's/.*cpic-report options: --marker-vcf ([^ "]+)".*/\1/p' "${CP_SH:-/dev/null}" | head -n 1)
check "WES, cpic: the VCF and its index are staged" \
  test -n "$MV" -a -e "$(dirname "${CP_SH:-/x}")/${MV}" -a -e "$(dirname "${CP_SH:-/x}")/${MV}.tbi"
stub_run wes-cpic-only --model_type WES --capture_bed "$BED" --tools "$CPIC_TOOLS"
check_eq "WES, cpic without pypgx in --tools: the run exits 0" "$RC" 0
CP_SH=$(task_sh 'cpic-report options:')
check "WES, cpic without pypgx in --tools, as run-all.sh runs it: the marker check too" \
  grep -qE -- 'cpic-report options: --marker-vcf [^ ]+[.]vcf[.]gz"' "${CP_SH:-/dev/null}"
stub_run wgs-cpic --tools "${CPIC_TOOLS},pypgx"
check_eq "WGS, cpic: the run exits 0" "$RC" 0
CP_SH=$(task_sh 'cpic-report options:')
check "WGS, cpic: CPIC_LOOKUP gets PyPGx's summary, not the VCF" \
  grep -qE -- 'cpic-report options: --pypgx [^ ]+ --comparison [^ ]+"' "${CP_SH:-/dev/null}"

# --- 2. an exome where CNVpytor was one of survivor_merge's two callers ------------------
stub_run wes-two --model_type WES --capture_bed "$BED" --tools mosdepth,manta,cnvpytor,survivor_merge,sample_qc,hla_typing
check_eq "WES, Manta and CNVpytor: the run exits 0" "$RC" 0
L=$(exome_line)
check "WES, Manta and CNVpytor: the not-run line names survivor_merge" has 'survivor_merge' "$L"
check "WES, Manta and CNVpytor: no SURVIVOR_MERGE task" test -z "$(grep -E '[ :>]SURVIVOR_MERGE ' "${DIR}/run.log")"
check "WES, Manta and CNVpytor: Manta still runs" test -n "$(task_sh 'configManta.py options:')"

# An exome does not run duphold, so duphold's need for Manta does not stop it.
stub_run wes-duphold --model_type WES --capture_bed "$BED" --tools mosdepth,sample_qc,hla_typing,duphold
check_eq "WES, duphold without Manta: the run exits 0" "$RC" 0
check "WES, duphold without Manta: the not-run line names duphold" has '[ ,]duphold([,.]|$)' "$(exome_line)"
check "WES, duphold without Manta: no stop for a missing Manta" lacks "Tool 'duphold' requires 'manta'" "$LOG"
check "WES, duphold without Manta: no DUPHOLD task" test -z "$(grep -E '(^|[ :>])DUPHOLD ' "${DIR}/run.log")"

# --- 3. a whole genome, the default --------------------------------------------------------
stub_run wgs --tools "$WES_TOOLS"
check_eq "WGS: the run exits 0" "$RC" 0
DV_SH=$(task_sh 'run_deepvariant options:')
MD_SH=$(task_sh 'mosdepth options:')
MT_SH=$(task_sh 'configManta.py options:')
check "WGS: DeepVariant runs the WGS model" grep -q -- 'run_deepvariant options: --model_type=WGS' "${DV_SH:-/dev/null}"
check "WGS: DeepVariant calls the whole genome (no --regions)" test -n "$DV_SH" -a -z "$(grep -- '--regions' "${DV_SH:-/dev/null}")"
check "WGS: mosdepth uses 500 bp windows" grep -q -- 'mosdepth options: --by 500' "${MD_SH:-/dev/null}"
check "WGS: Manta runs without --exome" test -n "$MT_SH" -a -z "$(grep -- '--exome' "${MT_SH:-/dev/null}")"
check "WGS: indexcov runs" test -e "${DIR}/out/ex1/ex1_sex_check.tsv"
QC_SH=$(task_sh 'sex_check_reason')
check "WGS: SAMPLE_QC gets mosdepth's regions" test -n "$QC_SH" -a -e "$(dirname "${QC_SH:-/x}")/ex1.regions.bed.gz"
check "WGS: no not-run line" test -z "$(exome_line)"
for p in CNVPYTOR ROH TELOMERE_HUNTER ARCHAIC_GENOTYPES MOCHA_PREP VIRAL_READS MITO_DELETIONS \
         CYRIUS PARASCOPY LOCITYPER MEI_DEPTH DUPHOLD DUPHOLD_FILTER PYPGX ANCESTRY_FINE_GENOTYPE ANCIENT_GENO; do
  check "WGS: ${p} runs" test -n "$(grep -E "[ :>]${p} " "${DIR}/run.log")"
done
AS_SH=$(task_sh 'ex1_sv_annotated.tsv ex1_sv_class4_5.tsv')
check "WGS: ANNOTSV reads the duphold-filtered VCF" test -e "$(dirname "${AS_SH:-/x}")/ex1_sv_filtered.vcf.gz"

# --- 4. the stops ------------------------------------------------------------------------
stub_run no-bed --model_type WES --tools mosdepth,sample_qc,hla_typing
check "WES without --capture_bed: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES without --capture_bed: the message names it" has '--model_type WES needs --capture_bed' "$LOG"

stub_run bed-only --capture_bed "$BED" --tools mosdepth,hla_typing
check "--capture_bed without WES: the run stops (exit ${RC})" test "$RC" -ne 0
check "--capture_bed without WES: the message says to add the model" has '--capture_bed holds the capture regions of an exome: add --model_type WES' "$LOG"

stub_run bad-model --model_type PACBIO --tools mosdepth,hla_typing
check "--model_type PACBIO: the run stops (exit ${RC})" test "$RC" -ne 0
check "--model_type PACBIO: the message names the two values" has "--model_type must be WGS .* or WES .*, got 'PACBIO'" "$LOG"

stub_run no-qc --model_type WES --capture_bed "$BED" --tools mosdepth,hla_typing
check "WES without sample_qc: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES without sample_qc: the message says to add it" has '--model_type WES takes the sex check from somalier: add sample_qc' "$LOG"

stub_run intervals --model_type WES --capture_bed "$BED" --intervals chr1:1-5000 --tools mosdepth,sample_qc,hla_typing
check "WES with --intervals: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES with --intervals: the message says why" has '--intervals and --capture_bed both set' "$LOG"

# Regions in another form than contig or contig:start-end, and --intervals with no value after it
stub_run intervals-comma --tools mosdepth,hla_typing --intervals chr1,chr2
check "--intervals with a comma: the run stops (exit ${RC})" test "$RC" -ne 0
check "--intervals with a comma: the message names the text" has "--intervals: 'chr1,chr2' is not a region" "$LOG"
stub_run intervals-bare --tools mosdepth,hla_typing --intervals
check "--intervals without a value: the run stops (exit ${RC})" test "$RC" -ne 0
check "--intervals without a value: the message says so" has "--intervals: 'true' is not a region" "$LOG"
stub_run intervals-spaces --tools mosdepth,hla_typing --intervals ' chr20:1-100   chr22 '
check_eq "--intervals with extra spaces: the run exits 0" "$RC" 0
check "--intervals with extra spaces: DeepVariant gets both regions" \
  grep -q -- '--regions "*chr20:1-100 chr22"*$' "$(task_sh 'run_deepvariant options:')"

stub_run nochr --model_type WES --capture_bed "$NOCHR" --tools mosdepth,sample_qc,hla_typing
check "WES, a BED named 1 not chr1: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a BED named 1 not chr1: the message names the contigs" has "none of its contigs \\(1, 2\\) is in the reference" "$LOG"

stub_run nochr-gz --model_type WES --capture_bed "${NOCHR}.gz" --tools mosdepth,sample_qc,hla_typing
check "WES, a bgzipped BED named 1 not chr1: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a bgzipped BED named 1 not chr1: the message names the contigs" has "none of its contigs \\(1, 2\\) is in the reference" "$LOG"

# A kit whose targets lie 61 kb off the coding exons, as a GRCh37 kit's do:
# its names are the reference's, its coordinates are not (og setup capture-bed).
GRCH37="${CASE_TMP}/capture_grch37.bed"
awk -F'\t' -v OFS='\t' '!/^#/ && $1 != "exon" && ++n <= 3000 { print $4, $5 + 61000, $5 + 61120 }' \
  "${REPO}/assets/callability_exons.tsv" > "$GRCH37"
stub_run grch37 --model_type WES --capture_bed "$GRCH37" --tools mosdepth,sample_qc,hla_typing
check "WES, a GRCh37 BED with chr names: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a GRCh37 BED with chr names: the message says so" has "capture BED ${GRCH37}: is not on GRCh38" "$LOG"

# All that og says reaches the user: 2000 lines before og reads the BED, more
# than a pipe holds, and 2000 after it, when the run waits for og to end.
cat > "${CASE_TMP}/og-long" <<'LONG'
#!/usr/bin/env bash
say() { awk -v from="$1" 'BEGIN { for (i = from; i < from + 2000; i++) printf "refused row %04d %060d\n", i, 0 }' >&2; }
echo "ERROR: a long refusal" >&2
say 1
cat > /dev/null
say 2001
exit 1
LONG
chmod +x "${CASE_TMP}/og-long"
OG="${CASE_TMP}/og-long" stub_run long-refusal --model_type WES --capture_bed "$GRCH37" --tools mosdepth,sample_qc,hla_typing > /dev/null
check "WES, a long refusal: the run stops (exit ${RC})" test "$RC" -ne 0
check_eq "WES, a long refusal: every line of it is in the log" "$(grep -oE 'refused row [0-9]{4}' "${DIR}/run.log" | sort -u | wc -l | tr -d ' ')" 4000

# An og that reads the start of the BED only and reports no fault: the rest of
# the BED, more than a pipe holds, was never checked.
awk 'BEGIN { for (i = 0; i < 50000; i++) printf "chr1\t%d\t%d\n", i * 200, i * 200 + 120 }' > "${CASE_TMP}/capture_long.bed"
printf '#!/usr/bin/env bash\nhead -n 1 > /dev/null\necho "capture BED: ok"\n' > "${CASE_TMP}/og-short"
chmod +x "${CASE_TMP}/og-short"
OG="${CASE_TMP}/og-short" stub_run part-read --model_type WES --capture_bed "${CASE_TMP}/capture_long.bed" --tools mosdepth,sample_qc,hla_typing
check "WES, a BED that og read in part: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a BED that og read in part: the message says so" has 'og setup capture-bed did not get the whole file' "$LOG"

for n in no-bed bed-only bad-model no-qc intervals nochr nochr-gz grch37 long-refusal part-read; do
  check_eq "${n}: no task ran" "$(find "${CASE_TMP}/${n}/work" -name .command.run 2>/dev/null | wc -l | tr -d ' ')" 0
done

finish
