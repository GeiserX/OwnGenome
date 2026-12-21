#!/usr/bin/env bash
# VERIFYBAMID2's panel choice (modules/local/verifybamid2/main.nf) as
# Nextflow runs it: under bash -euo pipefail (conf/base.config). The lines
# from UD="" to the "VerifyBamID2 panel:" echo are cut out of the module,
# with ${exome} and ${panel} filled in as Nextflow fills them, and run on a
# made-up panel folder:
#   - --model_type WES with no exome/ (the default install) keeps the
#     genome-wide panel and does not stop the task;
#   - --model_type WES with exome/ uses the exome panel, unless exome/ holds
#     the .UD alone (an install cut short);
#   - a whole genome keeps the genome-wide panel even with exome/;
#   - a folder with no .UD file stops with the error.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
MODULE="${REPO}/modules/local/verifybamid2/main.nf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0

# The module's lines, as a script: \$ becomes $, ${exome} and ${panel} the
# values Nextflow gives them.
awk '/^    UD=""$/ { on = 1 } on { print } on && /VerifyBamID2 panel:/ { exit }' "$MODULE" > "${WORK}/snippet.nf"
grep -q 'VerifyBamID2 panel:' "${WORK}/snippet.nf" || { echo "FAIL: the panel lines were not found in ${MODULE}"; exit 1; }

# choose EXOME PANEL_DIR: run the lines; prints their output, sets rc.
choose() {
  sed -e "s|\${exome}|$1|g" -e "s|\${panel}|$2|g" -e 's|\\\$|$|g' "${WORK}/snippet.nf" > "${WORK}/snippet.sh"
  rc=0
  out=$(cd "$WORK" && bash -euo pipefail "${WORK}/snippet.sh" 2>&1) || rc=$?
}

# expect NAME EXOME PANEL_DIR WANT: the lines exit 0 and pick prefix WANT.
expect() {
  choose "$2" "$3"
  if [ "$rc" -eq 0 ] && printf '%s\n' "$out" | grep -xF "VerifyBamID2 panel: $4" > /dev/null; then
    echo "PASS: $1"
  else
    printf '%s\n' "$out"; echo "FAIL: $1 (exit ${rc}, want ${4})"; fails=$((fails + 1))
  fi
}

P="${WORK}/panel"
mkdir -p "$P"
for e in UD mu bed V; do : > "${P}/1000g.phase3.100k.b38.vcf.gz.dat.${e}"; done
expect "WES with no exome/ keeps the genome-wide panel" true "$P" "${P}/1000g.phase3.100k.b38.vcf.gz.dat"

mkdir -p "${P}/exome"
: > "${P}/exome/1000g.phase3.10k.b38.exome.vcf.gz.dat.UD"
expect "WES with an exome/ install cut short (.UD alone) keeps the genome-wide panel" true "$P" "${P}/1000g.phase3.100k.b38.vcf.gz.dat"
for e in UD mu bed V; do : > "${P}/exome/1000g.phase3.10k.b38.exome.vcf.gz.dat.${e}"; done
expect "WES with exome/ uses the exome panel" true "$P" "${P}/exome/1000g.phase3.10k.b38.exome.vcf.gz.dat"
expect "a whole genome keeps the genome-wide panel" false "$P" "${P}/1000g.phase3.100k.b38.vcf.gz.dat"

E="${WORK}/empty"
mkdir -p "$E"
choose true "$E"
if [ "$rc" -eq 1 ] && printf '%s\n' "$out" | grep 'holds no .UD file' > /dev/null; then
  echo "PASS: a folder with no .UD file stops with the error"
else
  printf '%s\n' "$out"; echo "FAIL: a folder with no .UD file: exit ${rc}"; fails=$((fails + 1))
fi

[ "$fails" -eq 0 ]
