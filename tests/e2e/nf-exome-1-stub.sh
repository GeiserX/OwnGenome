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
#      Parascopy, Locityper and MEI do not run and the log says
#      "not run: exome"; mito_variants runs, MITO_DELETIONS (the mtDNA copy
#      number) does not;
#      survivor_merge keeps its two callers, Manta and Delly;
#   2. WES with Manta and CNVpytor as the only callers: survivor_merge goes
#      with CNVpytor, and the run still starts;
#   3. the default (WGS): the WGS model, no regions, 500 bp windows, no
#      --exome, INDEXCOV and the whole-genome steps run;
#   4. the stops: WES without --capture_bed, --capture_bed without WES, an
#      unknown model, WES without sample_qc, WES with --intervals, a capture
#      BED whose contigs are not the reference's (plain and bgzipped), and a
#      chr-named BED of another build: an interval past the end of its
#      contig in the reference (also served over HTTP, as a BED in object
#      storage is read), a header that names hg19, or a track line that
#      declares db=hg19 while its description names hg38;
#   5. the exome's thin-depth warning in the run's log (the stub's summary
#      reads 0x over the capture regions), not for a whole genome;
#   6. with --gencode_exons, a capture BED that fits the reference's contigs
#      but lies off the exons (as an hg19 BED does) is warned of and the run
#      goes on, and MOSDEPTH publishes the warning beside its summary for the
#      reports; --capture_bed_panel skips the warning; a BED on the exons gets
#      none.
# The options checked in 1 and 3 are built by one function per module that
# both the script and the stub call, so a change to what runs shows here.
# The stubs only touch files; nothing here needs a database or an image.
. "$(dirname "$0")/lib.sh"

command -v nextflow >/dev/null || { fail "nextflow is not on PATH"; finish; }

ST="${REPO}/assets/stub"
BED="${CASE_TMP}/capture_regions.bed"
# The stub reference has one contig, chr1 of 10 bp; chr2 is not in it.
printf 'chr1\t2\t8\tEXON1\nchr2\t5000\t5300\tEXON2\n' > "$BED"
# chr names, but intervals past chr1's end in the reference (another build)
PAST="${CASE_TMP}/capture_past_end.bed"
printf 'chr1\t1000\t2000\tEXON1\nchr2\t5000\t5300\tEXON2\n' > "$PAST"
# chr names and intervals that fit, under a track line that names hg19
TAGGED="${CASE_TMP}/capture_hg19_tag.bed"
printf 'track name=kit db=hg19\nchr1\t2\t8\tEXON1\n' > "$TAGGED"
# a track line that declares hg19, with hg38 named only in its description
DECLARED="${CASE_TMP}/capture_db_hg19.bed"
printf 'track name=kit db=hg19 description="convert to hg38"\nchr1\t2\t8\tEXON1\n' > "$DECLARED"
# The same regions named as b37 names them ('1', not 'chr1')
NOCHR="${CASE_TMP}/capture_nochr.bed"
printf '1\t1000\t2000\tEXON1\n2\t5000\t5300\tEXON2\n' > "$NOCHR"
gzip -c "$NOCHR" > "${NOCHR}.gz"
WES_TOOLS=mosdepth,manta,delly,survivor_merge,sample_qc,hla_typing,cnvpytor,roh,telomere_hunter,archaic,mocha,viral,mito_variants,cyrius,parascopy,locityper,mei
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
check "WES: mosdepth measures the capture BED" grep -q -- 'mosdepth options: --by capture_regions.bed' "${MD_SH:-/dev/null}"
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
for t in cnvpytor roh telomere_hunter archaic mocha viral cyrius parascopy locityper mei; do
  check "WES: the not-run line names ${t}" has "[ ,]${t}([,.]|\$)" "$L"
  check "WES: exome_skipped_tools() lists ${t}" has "(^| )${t} " "$EXOME_LIST"
done
DROPPED=$(sed -e 's/.*not run: exome: //' -e 's/\. These steps.*//' <<< "$L" | tr -d ' ' | tr ',' '\n' | sort | tr '\n' ' ')
check_eq "WES: the steps left out are exactly exome_skipped_tools() of workflows/exome.nf" "$DROPPED" "$EXOME_LIST"
check "WES: survivor_merge keeps Manta and Delly, so it is not named" lacks 'survivor_merge' "$L"
for p in CNVPYTOR ROH TELOMERE_HUNTER ARCHAIC_GENOTYPES MOCHA_PREP VIRAL_READS MITO_DELETIONS INDEXCOV \
         CYRIUS PARASCOPY LOCITYPER MEI_DEPTH; do
  check "WES: no ${p} task" test -z "$(grep -E "(^|[ :>])${p} " "${DIR}/run.log")"
done
check "WES: MITO_VARIANTS still runs" test -n "$(grep -E '[ :>]MITO_VARIANTS ' "${DIR}/run.log")"
check "WES: SURVIVOR_MERGE still runs" test -n "$(grep -E '[ :>]SURVIVOR_MERGE ' "${DIR}/run.log")"
check "WES: the mito line says what is not run" has 'mito_variants: not run: exome: the mtDNA copy number' "$LOG"
check "WES: the log warns of the thin exome from MOSDEPTH's summary" \
  has 'mosdepth: the mean depth over the capture regions is 0.00x, under 10x' "$LOG"
check "WES: the thin-exome warning does not print the sample's id" lacks 'ex1: mosdepth:' "$LOG"
check "WES: the thin-exome warning names the possible causes" has 'Low depth there has more than one cause' "$LOG"
check "WES: without --gencode_exons the share of exons is not checked" \
  has "without --gencode_exons the share of its bases on GENCODE's exons" "$LOG"
check "WES: no mtDNA copy number is published" test -z "$(find "${DIR}/out/ex1" -name '*_mtdna_copies.tsv' 2>/dev/null)"

# --- 2. an exome where CNVpytor was one of survivor_merge's two callers ------------------
stub_run wes-two --model_type WES --capture_bed "$BED" --tools mosdepth,manta,cnvpytor,survivor_merge,sample_qc,hla_typing
check_eq "WES, Manta and CNVpytor: the run exits 0" "$RC" 0
L=$(exome_line)
check "WES, Manta and CNVpytor: the not-run line names survivor_merge" has 'survivor_merge' "$L"
check "WES, Manta and CNVpytor: no SURVIVOR_MERGE task" test -z "$(grep -E '[ :>]SURVIVOR_MERGE ' "${DIR}/run.log")"
check "WES, Manta and CNVpytor: Manta still runs" test -n "$(task_sh 'configManta.py options:')"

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
check "WGS: no thin-exome warning" lacks 'mean depth over the capture regions' "$LOG"
for p in CNVPYTOR ROH TELOMERE_HUNTER ARCHAIC_GENOTYPES MOCHA_PREP VIRAL_READS MITO_DELETIONS \
         CYRIUS PARASCOPY LOCITYPER MEI_DEPTH; do
  check "WGS: ${p} runs" test -n "$(grep -E "[ :>]${p} " "${DIR}/run.log")"
done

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

stub_run nochr --model_type WES --capture_bed "$NOCHR" --tools mosdepth,sample_qc,hla_typing
check "WES, a BED named 1 not chr1: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a BED named 1 not chr1: the message names the contigs" has "none of its contigs \\(1, 2\\) is in the reference" "$LOG"

stub_run nochr-gz --model_type WES --capture_bed "${NOCHR}.gz" --tools mosdepth,sample_qc,hla_typing
check "WES, a bgzipped BED named 1 not chr1: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a bgzipped BED named 1 not chr1: the message names the contigs" has "none of its contigs \\(1, 2\\) is in the reference" "$LOG"

stub_run past-end --model_type WES --capture_bed "$PAST" --tools mosdepth,sample_qc,hla_typing
check "WES, a chr-named BED past chr1's end: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a chr-named BED past chr1's end: the message names the interval" \
  has "end past the end of their contig in the reference, the first chr1:1000-2000" "$LOG"
check "WES, a chr-named BED past chr1's end: the message names liftOver" has "hg19ToHg38 chain" "$LOG"

stub_run hg19-tag --model_type WES --capture_bed "$TAGGED" --tools mosdepth,sample_qc,hla_typing
check "WES, a BED whose header names hg19: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a BED whose header names hg19: the message says so" has "its header declares another build" "$LOG"

stub_run db-hg19 --model_type WES --capture_bed "$DECLARED" --tools mosdepth,sample_qc,hla_typing
check "WES, db=hg19 with hg38 in the description: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, db=hg19 with hg38 in the description: the message names the line" \
  has 'its header declares another build than the reference \(GRCh38\): "track name=kit db=hg19' "$LOG"

# A BED that is not a local file (object storage, here HTTP) is checked too.
PORT_FILE="${CASE_TMP}/http.port"
rm -f "$PORT_FILE"
python3 -c '
import http.server, socketserver, sys, functools
handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=sys.argv[1])
handler.log_message = lambda *a: None
with socketserver.TCPServer(("127.0.0.1", 0), handler) as httpd:
    open(sys.argv[2], "w").write(str(httpd.server_address[1]))
    httpd.serve_forever()
' "$CASE_TMP" "$PORT_FILE" &
HTTP_PID=$!
for _ in $(seq 50); do [ -s "$PORT_FILE" ] && break; sleep 0.1; done
stub_run past-end-http --model_type WES --capture_bed "http://127.0.0.1:$(cat "$PORT_FILE")/capture_past_end.bed" \
  --tools mosdepth,sample_qc,hla_typing
kill "$HTTP_PID" 2>/dev/null || true
wait "$HTTP_PID" 2>/dev/null || true
check "WES, a BED past chr1's end over HTTP: the run stops (exit ${RC})" test "$RC" -ne 0
check "WES, a BED past chr1's end over HTTP: the message names the interval" \
  has "end past the end of their contig in the reference, the first chr1:1000-2000" "$LOG"

# --- 6. the share of the capture BED on GENCODE's exons (--gencode_exons) ----------------
# The stub reference's chr1 has 10 bp; the BED's chr1:2-8 fits it.
EXONS_ON="${CASE_TMP}/exons_on.bed"
printf 'chr1\t0\t9\tEXON1\n' > "$EXONS_ON"
EXONS_OFF="${CASE_TMP}/exons_off.bed"
printf 'chr1\t8\t10\tEXON1\n' > "$EXONS_OFF"
SHARE_TOOLS=mosdepth,sample_qc,hla_typing
# NOTE_FILE: the warning MOSDEPTH publishes beside its summary for the reports
NOTE_FILE() { echo "${DIR}/out/ex1/coverage/ex1_capture_bed_exons.txt"; }
stub_run exons-off --model_type WES --capture_bed "$BED" --gencode_exons "$EXONS_OFF" --tools "$SHARE_TOOLS"
check_eq "WES, a BED off the exons: the run exits 0 (a warning, not a stop)" "$RC" 0
check "WES, a BED off the exons: the log warns of its share of exons" \
  has "capture BED ${BED}: only 0.0% of its bases \\(0 of 6 bp on contigs with GENCODE exons\\)" "$LOG"
check "WES, a BED off the exons: the warning names --capture_bed_panel" has 'Nextflow: --capture_bed_panel' "$LOG"
check "WES, a BED off the exons: mosdepth still measures it" \
  grep -q -- 'mosdepth options: --by capture_regions.bed' "$(task_sh 'mosdepth options:' || echo /dev/null)"
check "WES, a BED off the exons: MOSDEPTH publishes the warning beside its summary" \
  grep -q -- 'only 0.0% of its bases' "$(NOTE_FILE)"
stub_run exons-panel --model_type WES --capture_bed "$BED" --gencode_exons "$EXONS_OFF" --capture_bed_panel \
  --tools "$SHARE_TOOLS"
check_eq "WES, --capture_bed_panel: the run exits 0" "$RC" 0
check "WES, --capture_bed_panel: no warning on the share of exons" lacks "GENCODE" "$LOG"
check "WES, --capture_bed_panel: no warning file beside the summary" test ! -e "$(NOTE_FILE)"
stub_run exons-on --model_type WES --capture_bed "$BED" --gencode_exons "$EXONS_ON" --tools "$SHARE_TOOLS"
check_eq "WES, a BED on the exons: the run exits 0" "$RC" 0
check "WES, a BED on the exons: no warning on the share of exons" lacks "GENCODE" "$LOG"
check "WES, a BED on the exons: no warning file beside the summary" test ! -e "$(NOTE_FILE)"
check "WES, a BED on the exons: MOSDEPTH still publishes its summary" test -s "${DIR}/out/ex1/coverage/ex1.mosdepth.summary.txt"

for n in no-bed bed-only bad-model no-qc intervals nochr nochr-gz past-end hg19-tag db-hg19 past-end-http; do
  check_eq "${n}: no task ran" "$(find "${CASE_TMP}/${n}/work" -name .command.run 2>/dev/null | wc -l | tr -d ' ')" 0
done

finish
