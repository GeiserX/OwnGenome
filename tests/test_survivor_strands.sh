#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# Step 22 keeps a junction that Manta and Delly both report, whatever its
# orientation. Runs the step's three commands (og sv survivor-prep, SURVIVOR
# 1.0.7, og sv consensus-check) on invented calls laid out as the two callers
# write them: Manta's breakends as a pair of records with the orientation in
# the ALT brackets only, Delly's as one record with CT.
#
# SURVIVOR reads a breakend without CT or STRANDS as ++, so before
# survivor-prep wrote STRANDS only the 3to3 junction merged. The cases: the
# four orientations between two chromosomes, INV3 and INV5 on one chromosome
# (Manta's converted <INV> and its breakend pair), and a reciprocal
# translocation (3to5 and 5to3, both kept). Two callers that report opposite
# orientations at one place must not merge.
# Needs og (the og-musl job of guard.yml), and SURVIVOR from PATH, else
# SURVIVOR_IMAGE through docker.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "${REPO}/versions.env"
OG_BIN="${REPO}/bin/og"
if ! "$OG_BIN" version > /dev/null 2>&1; then
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: og is not built (scripts/setup.sh --og)"; exit 1; fi
  echo "[SKIP] og is not built for this machine (scripts/setup.sh --og): the og-musl job of guard.yml runs this test"
  exit 0
fi
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
if command -v SURVIVOR > /dev/null 2>&1; then
  survivor() { ( cd "$WORK" && SURVIVOR "$@" ); }
elif docker info > /dev/null 2>&1; then
  survivor() { docker run --rm --user "$(id -u):$(id -g)" -v "${WORK}:/w" -w /w "$SURVIVOR_IMAGE" SURVIVOR "$@"; }
elif [ -n "${OG_REQUIRED:-}" ]; then
  echo "FAIL: neither SURVIVOR nor docker is here"; exit 1
else
  echo "[SKIP] neither SURVIVOR nor docker is here"
  exit 0
fi

fails=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; fails=$((fails + 1)); }

head_of() {
  printf '##fileformat=VCFv4.2\n##contig=<ID=chr5,length=181538259>\n##contig=<ID=chr9,length=138394717>\n'
  printf '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n'
}
# alt CHROM POS CT: the ALT of a breakend joined to CHROM:POS, REF G
alt() {
  case "$3" in
    3to3) echo "G]$1:$2]" ;;
    3to5) echo "G[$1:$2[" ;;
    5to3) echo "]$1:$2]G" ;;
    5to5) echo "[$1:$2[G" ;;
  esac
}
mirror() { echo "${1:3:1}to${1:0:1}"; }
rec() { printf '%s\t%s\t%s\tG\t%s\t200\tPASS\t%s\tGT\t0/1\n' "$@"; }
# manta_bnd ID CHROM POS CHROM2 POS2 CT: both records of the junction
manta_bnd() {
  rec "$2" "$3" "$1:0" "$(alt "$4" "$5" "$6")" "SVTYPE=BND;MATEID=$1:1"
  rec "$4" "$5" "$1:1" "$(alt "$2" "$3" "$(mirror "$6")")" "SVTYPE=BND;MATEID=$1:0"
}
# delly_bnd ID CHROM POS CHROM2 POS2 CT
delly_bnd() { rec "$2" "$3" "$1" "$(alt "$4" "$5" "$6")" "PRECISE;SVTYPE=BND;END=$(($3 + 1));CHR2=$4;POS2=$5;CT=$6"; }

# expect NAME N: the step's three commands on manta.in and delly.in keep N records
expect() {
  local c got
  for c in manta delly; do
    { head_of; sort -k1,1 -k2,2n "${WORK}/${c}.in"; } > "${WORK}/${c}.raw.vcf"
    "$OG_BIN" sv survivor-prep --caller "$c" "${WORK}/${c}.raw.vcf" "${WORK}/${c}.vcf" 2> /dev/null
  done
  printf 'manta.vcf\ndelly.vcf\n' > "${WORK}/list"
  survivor merge list 1000 2 1 1 0 50 merged.vcf > /dev/null 2>&1
  ( cd "$WORK" && "$OG_BIN" sv consensus-check --callers list merged.vcf out.vcf 2> /dev/null )
  got=$(grep -vc '^#' "${WORK}/out.vcf" || true)
  if [ "$got" = "$2" ]; then ok "$1: ${got} records"; else bad "$1: ${got} records, want $2"; fi
}

for ct in 3to3 3to5 5to3 5to5; do
  manta_bnd M chr9 21000000 chr5 60000000 "$ct" > "${WORK}/manta.in"
  delly_bnd D chr9 21000004 chr5 60000003 "$ct" > "${WORK}/delly.in"
  expect "one ${ct} junction between two chromosomes" 1
done

for ct in 3to3 5to5; do
  flag=INV3
  if [ "$ct" = 5to5 ]; then flag=INV5; fi
  rec chr9 30000000 M '<INV>' "END=30020000;SVTYPE=INV;SVLEN=20000;${flag}" > "${WORK}/manta.in"
  rec chr9 30000004 D '<INV>' "PRECISE;SVTYPE=INV;END=30020003;CT=${ct}" > "${WORK}/delly.in"
  expect "one ${flag} junction of 20 kb" 1
  # From 1 Mb up Manta's inversion stays a pair of breakends.
  manta_bnd M chr9 30000000 chr9 35000000 "$ct" > "${WORK}/manta.in"
  rec chr9 30000004 D '<INV>' "PRECISE;SVTYPE=INV;END=35000003;CT=${ct}" > "${WORK}/delly.in"
  expect "one ${ct} junction of 5 Mb on one chromosome" 1
done

{
  manta_bnd M1 chr9 21000000 chr5 60000000 3to5
  manta_bnd M2 chr9 21000010 chr5 60000010 5to3
} > "${WORK}/manta.in"
{
  delly_bnd D1 chr9 21000002 chr5 60000002 3to5
  delly_bnd D2 chr9 21000012 chr5 60000012 5to3
} > "${WORK}/delly.in"
expect "a reciprocal translocation, 3to5 and 5to3" 2

# Controls: opposite orientations at one place are two events.
manta_bnd M chr9 21000000 chr5 60000000 3to5 > "${WORK}/manta.in"
delly_bnd D chr9 21000004 chr5 60000003 5to3 > "${WORK}/delly.in"
expect "Manta 3to5 and Delly 5to3" 0
rec chr9 30000000 M '<INV>' 'END=30020000;SVTYPE=INV;SVLEN=20000;INV5' > "${WORK}/manta.in"
rec chr9 30000004 D '<INV>' 'PRECISE;SVTYPE=INV;END=30020003;CT=3to3' > "${WORK}/delly.in"
expect "Manta INV5 and Delly 3to3" 0

[ "$fails" -eq 0 ] || exit 1
