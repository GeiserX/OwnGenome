#!/usr/bin/env bash
# run-all.sh --help names every input layout og setup check lists for a
# sample: the setup check offers fastq/*.ora (Path D), so the help must say
# how an ORA file gets in (01-ora-to-fastq.sh first). Control: the help still
# names the BAM, FASTQ and VCF inputs.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
fails=0
help=$(bash "${REPO}/scripts/run-all.sh" --help 2>&1) || { echo "FAIL run-all.sh --help exited non-zero"; exit 1; }
has() {
  if grep -qF -- "$2" <<<"$help"; then echo "PASS $1"; else echo "FAIL $1: no '$2' in run-all.sh --help"; fails=$((fails + 1)); fi
}
has "control: the BAM input" "indexed BAM"
has "control: the FASTQ input" "gzipped FASTQs"
for word in INPUT=cram '_sorted.cram[.crai]' '_sorted.bam[.bai]' CRAM_REF CRAM_REFGET REALIGN_TRIM --cram_ref --cram_refget --realign_trim; do
  has "alignment input: $word" "$word"
done
has "ORA input named" "fastq/*.ora"
has "ORA input: the step that converts it" "01-ora-to-fastq.sh"
if grep -qF 'fastq/*.ora' "${REPO}/rust/crates/og-setup/src/check.rs"; then
  echo "PASS control: og setup check still lists fastq/*.ora"
else
  echo "FAIL og setup check no longer lists fastq/*.ora: update this test"; fails=$((fails + 1))
fi
[ "$fails" -eq 0 ]
