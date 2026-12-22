#!/usr/bin/env bash
# A raw pair whose R2 is cut short stops step 01b and the FASTP task before
# alignment. fastp 1.4.0 warns "different read numbers", stops at the end of
# the shorter file and writes two trimmed files of the same length, so the
# alignment read count (step 02, ALIGN_MINIMAP2), which compares the BAM with
# the trimmed pair, passes while the extra reads of R1 are gone. Both now
# count the raw R1 and R2 beside fastp:
#   - R2 cut by 10 records: exit 1, both counts named, no trimmed pair kept;
#   - READ_COUNT_CHECK=warn (ext.read_count_check = 'warn'): a warning, and
#     the trimmed pair is kept;
#   - a trimmed pair kept that way is judged again by each later run: without
#     READ_COUNT_CHECK=warn, step 01b does not reuse it and steps 02 and 02a do
#     not align it, also when it has no record of its counts (then the raw
#     files are counted once) and when the raw files are gone;
#   - an equal pair: trimmed as before.
# The FASTP process runs from its script block, rendered as Nextflow would
# for a sample, with a fake fastp on PATH. The fake fastp behaves as 1.4.0
# does on an unequal pair: it writes the first min(R1, R2) records of each.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
S="${GENOME_DIR}/s1"
RAW="${S}/fastq" TRIM="${S}/fastq_trimmed"
# fastq N: N four-line records
fastq() { local i; for ((i = 0; i < $1; i++)); do printf '@r%d\nACGT\n+\nIIII\n' "$i"; done; }
records() { gzip -cd "$1" | awk 'END { printf "%.0f\n", NR / 4 }'; }

# --- a fake fastp, as fastp 1.4.0 handles an unequal pair --------------------------
mkdir -p "${CASE_WORK}/fastp-bin"
cat > "${CASE_WORK}/fastp-bin/fastp" <<'FAKE'
#!/usr/bin/env bash
set -euo pipefail
i="" I="" o="" O="" j="" h=""
while [ $# -gt 0 ]; do
  case "$1" in -i) i=$2 ;; -I) I=$2 ;; -o) o=$2 ;; -O) O=$2 ;; -j) j=$2 ;; -h) h=$2 ;; esac
  shift
done
n1=$(gzip -cd "$i" | awk 'END { print NR / 4 }')
n2=$(gzip -cd "$I" | awk 'END { print NR / 4 }')
n=$n1
if [ "$n1" -ne "$n2" ]; then
  echo "WARNING: different read numbers of the 1 pack. Read1: ${n1}, Read2: ${n2}. Ignore the unmatched reads" >&2
  [ "$n2" -ge "$n1" ] || n=$n2
fi
gzip -cd "$i" | head -n $((n * 4)) | gzip -c > "$o"
gzip -cd "$I" | head -n $((n * 4)) | gzip -c > "$O"
printf '{"summary":{"after_filtering":{"total_reads":%d}}}\n' $((2 * n)) > "$j"
: > "$h"
FAKE
chmod +x "${CASE_WORK}/fastp-bin/fastp"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
case " $* " in
  *" fastp "*)
    shift   # the word fastp
    a=()
    for w in "$@"; do case "$w" in /genome/*) a+=("$(host_path "$w")") ;; *) a+=("$w") ;; esac; done
    exec "${CASE_WORK}/fastp-bin/fastp" "${a[@]}" ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

# --- step 01b: R2 cut by 10 records --------------------------------------------------
mkdir -p "$RAW"
fastq 13 | gzip -c > "${RAW}/s1_R1.fastq.gz"
fastq 3 | gzip -c > "${RAW}/s1_R2.fastq.gz"
run_expect 1 trim-cut "${SCRIPTS}/01b-fastp-qc.sh" s1
output_has trim-cut 'ERROR: fastq/s1_R1.fastq.gz holds 13 records but fastq/s1_R2.fastq.gz holds 3'
output_has trim-cut 'the 10 extra reads of the other'
output_has trim-cut 'the trimmed pair was not kept'
[ ! -e "$TRIM" ] || fail "step 01b kept a trimmed pair of a cut R2: $(ls "$TRIM")"
[ ! -e "${TRIM}.part" ] || fail "step 01b left ${TRIM}.part"

run_expect 0 trim-cut-warn env READ_COUNT_CHECK=warn "${SCRIPTS}/01b-fastp-qc.sh" s1
output_has trim-cut-warn 'WARNING: fastq/s1_R1.fastq.gz holds 13 records but fastq/s1_R2.fastq.gz holds 3'
output_has trim-cut-warn 'READ_COUNT_CHECK=warn: going on'
[ "$(records "${TRIM}/s1_R1.fastq.gz" 2>/dev/null)" = 3 ] || fail "READ_COUNT_CHECK=warn did not keep the trimmed pair"
[ ! -e "${TRIM}/.R1.count" ] || fail "step 01b left its count files in ${TRIM}"

# --- the pair kept under warn, read again -----------------------------------------------
COUNTS="${TRIM}/s1_raw_records.tsv"
ran() { grep -qE -- "$1" "$FAKE_DOCKER_LOG"; }
kept=$(cat "${TRIM}/s1_R1.fastq.gz" "${TRIM}/s1_R2.fastq.gz" | cksum)
# refused NAME SCRIPT: SCRIPT stops on the kept pair and runs no tool on it
refused() {
  : > "$FAKE_DOCKER_LOG"
  run_expect 1 "$1" "${SCRIPTS}/$2" s1
  output_has "$1" 'ERROR: fastq/s1_R1.fastq.gz holds 13 records but fastq/s1_R2.fastq.gz holds 3'
  output_has "$1" 'fastq_trimmed/ was trimmed from this pair'
  if ran ' (fastp|minimap2|bwa-mem2) '; then fail "$1: a tool ran on the pair: $(cat "$FAKE_DOCKER_LOG")"; fi
  [ "$(cat "${TRIM}/s1_R1.fastq.gz" "${TRIM}/s1_R2.fastq.gz" | cksum)" = "$kept" ] || fail "$1 changed the trimmed pair"
}
refused cached-default 01b-fastp-qc.sh
refused align-default 02-alignment.sh
refused align-default-bwamem2 02a-alignment-bwamem2.sh
: > "$FAKE_DOCKER_LOG"
run_expect 0 cached-warn env READ_COUNT_CHECK=warn "${SCRIPTS}/01b-fastp-qc.sh" s1
output_has cached-warn 'WARNING: fastq/s1_R1.fastq.gz holds 13 records but fastq/s1_R2.fastq.gz holds 3'
output_has cached-warn 'already exist'
if ran ' fastp '; then fail "READ_COUNT_CHECK=warn trimmed the same pair again"; fi
run_rc align-warn env READ_COUNT_CHECK=warn "${SCRIPTS}/02-alignment.sh" s1
output_has align-warn 'WARNING: fastq/s1_R1.fastq.gz holds 13 records but fastq/s1_R2.fastq.gz holds 3'
output_has align-warn 'Using trimmed FASTQs from fastp'
# A pair trimmed before the counts were recorded: counted, and recorded, once
for step in 01b-fastp-qc.sh 02-alignment.sh; do
  rm -f "$COUNTS"
  refused "unrecorded-${step%%-*}" "$step"
  output_has "unrecorded-${step%%-*}" 'counting the raw R1 and R2 once'
  [ "$(cut -f2 "$COUNTS" 2>/dev/null | paste -sd, -)" = 13,3 ] || fail "${step} did not record the counts: $(cat "$COUNTS" 2>/dev/null)"
done
# FASTQ_SUBDIR=fastq_trimmed set by hand names the same pair: judged the same
for step in 02-alignment.sh 02a-alignment-bwamem2.sh; do
  FASTQ_SUBDIR=fastq_trimmed refused "explicit-${step%%-*}" "$step"
done
# A pair step 01b did not make has no record of any raw files: nothing to judge
mv "$COUNTS" "${COUNTS}.away"
mv "${TRIM}/s1_fastp_inputs.tsv" "${CASE_WORK}/inputs.away"
run_rc explicit-own env FASTQ_SUBDIR=fastq_trimmed "${SCRIPTS}/02-alignment.sh" s1
output_has explicit-own 'Building minimap2 index'
if grep -q 'counting the raw' "${CASE_WORK}/explicit-own.out"; then fail "step 02 counted raw files the pair is not known to come from"; fi
mv "${COUNTS}.away" "$COUNTS"
mv "${CASE_WORK}/inputs.away" "${TRIM}/s1_fastp_inputs.tsv"
# The raw files are gone: the record still says what the pair lacks
mv "$RAW" "${RAW}.away"
refused align-no-raw 02-alignment.sh
mv "${RAW}.away" "$RAW"

# --- step 01b: an equal pair ---------------------------------------------------------
rm -rf "$TRIM"
run_expect 1 trim-bad-mode env READ_COUNT_CHECK=maybe "${SCRIPTS}/01b-fastp-qc.sh" s1
output_has trim-bad-mode "READ_COUNT_CHECK must be 'fail' or 'warn', got 'maybe'"
[ ! -e "$TRIM" ] || fail "step 01b trimmed with a bad READ_COUNT_CHECK"
fastq 13 | gzip -c > "${RAW}/s1_R2.fastq.gz"
run_expect 0 trim-equal "${SCRIPTS}/01b-fastp-qc.sh" s1
output_has trim-equal 'Raw pair: R1 and R2 hold 13 records each'
[ "$(records "${TRIM}/s1_R2.fastq.gz" 2>/dev/null)" = 13 ] || fail "step 01b did not keep the trimmed pair of an equal pair"
[ -s "${TRIM}/s1_fastp_inputs.tsv" ] || fail "step 01b wrote no s1_fastp_inputs.tsv for an equal pair"
# It is reused, from its record or, without one, after one count
[ "$(cut -f2 "$COUNTS" 2>/dev/null | paste -sd, -)" = 13,13 ] || fail "step 01b did not record the counts: $(cat "$COUNTS" 2>/dev/null)"
for n in recorded unrecorded recorded-again; do
  [ "$n" != unrecorded ] || rm -f "$COUNTS"
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "equal-${n}" "${SCRIPTS}/01b-fastp-qc.sh" s1
  output_has "equal-${n}" 'already exist'
  if ran ' fastp '; then fail "step 01b trimmed an equal pair again (${n})"; fi
  counted=no; ! grep -q 'counting the raw R1 and R2 once' "${CASE_WORK}/equal-${n}.out" || counted=yes
  [ "$counted" = "$([ "$n" = unrecorded ] && echo yes || echo no)" ] || fail "equal pair, ${n}: counted=${counted}"
done

# --- the FASTP process, rendered ----------------------------------------------------
MOD="${REPO_ROOT}/modules/local/fastp/main.nf"
# render MODE: the script block as Nextflow runs it for sample s1, with
# task.ext.read_count_check MODE. The code before the string must be the
# lines this knows, so a change there is seen here.
render() {
  awk -v mode="$1" -v raw1="$RAW1" -v raw2="$RAW2" '
    function die(m) { print m > "/dev/stderr"; bad = 1; exit 1 }
    state == 0 && /^[ \t]*script:[ \t]*$/ { state = 1; next }
    state == 1 && /^[ \t]*"""[ \t]*$/ { state = 2; next }
    state == 1 && /^[ \t]*def count_awk = '\''.*'\''[ \t]*$/ {
      v["count_awk"] = $0; sub(/^[^'\'']*'\''/, "", v["count_awk"]); sub(/'\''[ \t]*$/, "", v["count_awk"])
      gsub(/\\\\/, "\\", v["count_awk"]); next }
    state == 1 && /^[ \t]*(\/\/.*)?$/ { next }
    state == 1 && /^[ \t]*def read_count_check = task\.ext\.read_count_check \?: '\''fail'\''[ \t]*$/ { next }
    state == 1 && /^[ \t]*if \(!\(read_count_check in \['\''fail'\'', '\''warn'\''\]\)\) \{[ \t]*$/ { next }
    state == 1 && /^[ \t]*error "FASTP: ext\.read_count_check must be/ { next }
    state == 1 && /^[ \t]*\}[ \t]*$/ { next }
    state == 1 { die("script: code before the string is not rendered here: " $0) }
    state == 2 && /^[ \t]*"""[ \t]*$/ { state = 3; exit }
    state == 2 { s = s (n++ ? "\n" : "") $0 }
    END {
      if (bad) exit 1
      if (state != 3) die("no script: block with a triple-quoted string in " FILENAME)
      v["read_count_check"] = mode; v["meta.id"] = "s1"; v["task.cpus"] = 2
      v["fastq_1"] = raw1; v["fastq_2"] = raw2
      v["task.process"] = "FASTP"; v["task.container.replaceFirst(/^[^:@]+[:@]/, '\'''\'')"] = "1.4.0"
      out = ""
      for (i = 1; i <= length(s); i++) {
        c = substr(s, i, 1)
        if (c == "\\" && i < length(s)) { out = out substr(s, i + 1, 1); i++ }
        else if (substr(s, i, 2) == "${") {
          j = index(substr(s, i), "}")
          if (!j) die("script: unclosed ${ in the string")
          e = substr(s, i + 2, j - 3)
          if (!(e in v)) die("script: unknown Groovy expression ${" e "}")
          out = out v[e]; i += j - 1
        } else if (c == "$" && substr(s, i + 1, 1) ~ /[A-Za-z_]/) die("script: unescaped $" substr(s, i + 1, 19) ": Groovy would read it as a variable")
        else out = out c
      }
      print out
    }' "$MOD"
}
# The raw files' names in the task directory, where Nextflow links them.
RAW1=s1_R1.fastq.gz RAW2=s1_R2.fastq.gz
# task NAME MODE R2_RECORDS: run the rendered task in its own directory on 13
# R1 and R2_RECORDS R2 records; TASK_RC and TASK_OUT hold its exit and output.
task() {
  local d="${CASE_WORK}/task-$1"
  mkdir -p "$d"
  render "$2" > "${d}/.command.sh" || fail "could not render the FASTP script block"
  fastq 13 | gzip -c > "${d}/raw1"
  fastq "$3" | gzip -c > "${d}/raw2"
  ln -s raw1 "${d}/${RAW1}"
  ln -s raw2 "${d}/${RAW2}"
  TASK_RC=0
  TASK_OUT=$(cd "$d" && PATH="${CASE_WORK}/fastp-bin:${PATH}" bash -ue .command.sh 2>&1) || TASK_RC=$?
  TASK_DIR=$d
}
task_has() { grep -qE -- "$2" <<<"$TASK_OUT" || fail "FASTP task $1: no '$2' in its output: ${TASK_OUT}"; }

task cut fail 3
[ "$TASK_RC" -eq 1 ] || fail "FASTP task on a cut R2 exited ${TASK_RC}, want 1: ${TASK_OUT}"
task_has cut 'ERROR: s1_R1.fastq.gz holds 13 records but s1_R2.fastq.gz holds 3'
task_has cut 'the 10 extra reads of the other'
task_has cut "ext.read_count_check = 'warn' on FASTP goes on anyway"

task cut-warn warn 3
[ "$TASK_RC" -eq 0 ] || fail "FASTP task with ext.read_count_check = 'warn' exited ${TASK_RC}, want 0: ${TASK_OUT}"
task_has cut-warn 'WARNING: s1_R1.fastq.gz holds 13 records but s1_R2.fastq.gz holds 3'
task_has cut-warn "ext.read_count_check = 'warn': going on"
[ -s "${TASK_DIR}/fastq_trimmed/s1_R1.fastq.gz" ] || fail "FASTP task with warn wrote no trimmed R1"

task equal fail 13
[ "$TASK_RC" -eq 0 ] || fail "FASTP task on an equal pair exited ${TASK_RC}, want 0: ${TASK_OUT}"
task_has equal 'Raw pair: R1 and R2 hold 13 records each'
[ "$(records "${TASK_DIR}/fastq_trimmed/s1_R2.fastq.gz" 2>/dev/null)" = 13 ] || fail "FASTP task on an equal pair: trimmed R2 is not 13 records"
[ -z "$(find "$TASK_DIR" -name '*.count')" ] || fail "FASTP task left its counts: $(find "$TASK_DIR" -name '*.count')"

# A raw file may have any name (main.nf checks no ending): the counts are never written over one through its link
RAW1=r1.count RAW2=r2.count
task named-count fail 13
[ "$TASK_RC" -eq 0 ] || fail "FASTP task on raw files named r1.count and r2.count exited ${TASK_RC}: ${TASK_OUT}"
[ "$(records "${TASK_DIR}/raw1")" = 13 ] && [ "$(records "${TASK_DIR}/raw2")" = 13 ] || fail "FASTP task overwrote a raw file"
[ -L "${TASK_DIR}/r1.count" ] || fail "FASTP task removed a raw file's link"

echo "a cut R2 stops step 01b and the FASTP task before alignment; warn goes on; a pair kept under warn is judged again; an equal pair is trimmed and reused: PASS"
