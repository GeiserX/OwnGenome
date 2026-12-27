#!/usr/bin/env bash
# A published index can be trusted beside its data file: with publishDir in mode
# copy (the default), both keep the bytes and the times the task gave them. So an
# index the task wrote after its data is never older than it, whatever order the
# parallel copies finish in, and samtools, htslib and og read it as current.
#
# tests/nf/publish_copy_index.nf writes a BAM, a VCF and a CRAM with their indexes
# and publishes them as the modules do, under the pipeline's own nextflow.config:
#   1. each published file is a copy (no link into work/) with the task's bytes
#      and time, and each index is newer than its data;
#   2. a -resume run that publishes the cached task's files into an empty folder
#      gives the same bytes and times.
# Controls, each of which must fail the same check: a run with
# workflow.output.copyAttributes = false, one changed byte in a published index,
# an index set older than its data, and a hard link in the place of the copy.
#
# main.nf's completion handler, which repairs the times when a copy could not keep
# them, is covered by tests/e2e/run-all-sample-qc-and-stale-index-1-index-times.sh.
#
# Needs nextflow on PATH. The Guard unit-test job has none, so there it checks the
# settings alone and says SKIP; nextflow.yml runs it with PUBLISH_COPY_REQUIRE=1,
# where a missing nextflow is a failure.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
fails=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*" >&2; fails=$((fails + 1)); }

if grep -Eq "^ *publish_dir_mode += 'copy'" "${REPO}/nextflow.config" \
   && grep -Fxq 'workflow.output.copyAttributes = true' "${REPO}/nextflow.config"; then
  ok "nextflow.config publishes by copy and keeps the times"
else
  bad "nextflow.config no longer publishes by copy with copyAttributes on"
fi
if ! command -v nextflow > /dev/null 2>&1; then
  [ "${PUBLISH_COPY_REQUIRE:-}" != 1 ] || bad "nextflow is not on PATH and PUBLISH_COPY_REQUIRE=1"
  [ "$fails" -eq 0 ] || exit 1
  echo "SKIP: nextflow is not on PATH (nextflow.yml runs this test)"; exit 0
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
mtime() { stat -L -c %Y "$1" 2> /dev/null || stat -L -f %m "$1"; }
links() { stat -c %h "$1" 2> /dev/null || stat -f %l "$1"; }

# run LAUNCH NAME ARGS...: the workflow into ${WORK}/NAME, started in the folder
# LAUNCH with its work folder there. A -c in ARGS wins over the pipeline's config.
run() {
  local launch=${WORK}/$1 name=$2; shift 2
  mkdir -p "$launch"
  (cd "$launch" && nextflow -q run "${REPO}/tests/nf/publish_copy_index.nf" -c "${REPO}/nextflow.config" \
    -ansi-log false -with-trace "${WORK}/${name}.trace" -work-dir "${launch}/w" --outdir "${WORK}/${name}" "$@") > "${WORK}/${name}.log" 2>&1 \
    || { bad "the run ${name} failed:"; tail -n 20 "${WORK}/${name}.log" >&2; return 1; }
}

# trusted TASK_DIR OUT: prints what makes a published pair unfit; nothing when every
# published file is the task's file and every index is newer than its data.
trusted() {
  local task=$1 out=$2/made_up/pairs i d f
  for i in made_up_sorted.bam.bai made_up.vcf.gz.tbi made_up.cram.crai; do
    d=${i%.*}
    for f in "$d" "$i"; do
      if [ ! -f "${out}/${f}" ]; then echo "${f}: not published"; continue; fi
      if [ -L "${out}/${f}" ] || [ "$(links "${out}/${f}")" -ne 1 ]; then echo "${f}: a link, not a copy"; fi
      cmp -s "${task}/${f}" "${out}/${f}" || echo "${f}: other bytes than the task's"
      [ "$(mtime "${task}/${f}")" = "$(mtime "${out}/${f}")" ] || echo "${f}: another time than the task's"
    done
    [ "${out}/${i}" -nt "${out}/${d}" ] || echo "${i}: not newer than ${d}"
  done
}
# refuses WHAT TASK_DIR OUT: a control, which the check must fail for the reason WHAT.
refuses() {
  local found; found=$(trusted "$2" "$3")
  if [[ "$found" == *"$1"* ]]; then ok "control: the check sees \"$1\""; else bad "control: the check missed \"$1\" (${found:-nothing})"; fi
}
task_dir() { dirname "$(find "$1" -name made_up_sorted.bam -type f)"; }
passes() { # what task out
  local found; found=$(trusted "$2" "$3")
  if [ -z "$found" ]; then ok "$1"; else bad "$1:"; echo "$found" >&2; fi
}

# The control run has its own launch folder, so the two can go at the same time.
printf 'workflow.output.copyAttributes = false\n' > "${WORK}/off.config"
run control off -c "${WORK}/off.config" & off=$!
run main first || true
wait "$off" || bad "the control run failed"
T=$(task_dir "${WORK}/main/w")
passes "the published pairs have the task's bytes and times, each index newer than its data" "$T" "${WORK}/first"

run main again -resume || true
if awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "status") c = i} NR == 2 {s = $c} END {exit s != "CACHED"}' "${WORK}/again.trace"; then
  passes "a resumed run publishes the cached files with the same bytes and times" "$T" "${WORK}/again"
else
  bad "the resumed run did the task again: $(cat "${WORK}/again.trace")"
fi

refuses "another time than the task's" "$(task_dir "${WORK}/control/w")" "${WORK}/off"
P=${WORK}/again/made_up/pairs
chmod u+w "$P"/*
printf 'x' >> "${P}/made_up.vcf.gz.tbi"
TZ=UTC0 touch -t 202001010000.00 "${P}/made_up_sorted.bam.bai"
rm "${P}/made_up.cram"; ln "${T}/made_up.cram" "${P}/made_up.cram"
refuses "made_up.vcf.gz.tbi: other bytes than the task's" "$T" "${WORK}/again"
refuses "made_up_sorted.bam.bai: not newer than made_up_sorted.bam" "$T" "${WORK}/again"
refuses "made_up.cram: a link, not a copy" "$T" "${WORK}/again"

[ "$fails" -eq 0 ] || { echo "${fails} check(s) failed" >&2; exit 1; }
echo "Published copies keep their indexes trusted."
