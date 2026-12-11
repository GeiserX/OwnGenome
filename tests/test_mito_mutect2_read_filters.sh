#!/usr/bin/env bash
# Step 20 calls chrM with Mutect2 twice: on the linear chrM, and on chrM
# rotated by 8000 bp for the control region. Broad's mitochondria pipeline
# (AlignAndCall.wdl, task M2) runs Mutect2 with
#   --read-filter MateOnSameContigOrNoMappedMateReadFilter
#   --read-filter MateUnmappedAndUnmappedReadFilter
#   --max-reads-per-alignment-start 75
# because Mutect2's own filters keep a read whose mate maps to a nuclear
# chromosome, the typical read of a NuMT, whose bases look like low-level
# heteroplasmy. The linear pass used to run without them.
#
# This checks that every Mutect2 command of scripts/20-mtoolbox.sh and of
# the Nextflow MITO_VARIANTS module carries all three, and that each file
# has its two passes, so bash and Nextflow call with the same reads.
# Control: a command without them is caught, so the check can fail.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

NEED=(
  "--read-filter MateOnSameContigOrNoMappedMateReadFilter"
  "--read-filter MateUnmappedAndUnmappedReadFilter"
  "--max-reads-per-alignment-start 75"
)

# commands FILE: each `gatk Mutect2` command of FILE on one line, its
# continuation lines (ending in \) joined, runs of spaces made one.
commands() {
  awk '
    on { cmd = cmd " " $0 }
    !on && /gatk Mutect2( |\\|$)/ { on = 1; cmd = $0 }
    on && !/\\[[:space:]]*$/ { print cmd; on = 0 }
  ' "$1" | sed -e 's/\\//g' -e 's/[[:space:]][[:space:]]*/ /g'
}

# check_file FILE N: FILE has N Mutect2 commands, each with every option.
check_file() {
  local file=$1 want=$2 n=0 cmd opt
  while IFS= read -r cmd; do
    n=$((n + 1))
    for opt in "${NEED[@]}"; do
      if [[ "$cmd" == *"$opt"* ]]; then pass "${file} Mutect2 #${n}: ${opt}"; else fail "${file} Mutect2 #${n} lacks ${opt}: ${cmd}"; fi
    done
  done < <(commands "${REPO}/${file}")
  if [ "$n" -eq "$want" ]; then pass "${file}: ${n} Mutect2 commands"; else fail "${file}: ${n} Mutect2 commands, want ${want}"; fi
}

check_file scripts/20-mtoolbox.sh 2
check_file modules/local/mito_variants/main.nf 2

# Control: a Mutect2 command with none of the options is caught.
CTRL=$(mktemp)
trap 'rm -f "$CTRL"' EXIT
printf 'gatk Mutect2 \\\n  -R ref.fa \\\n  --mitochondria-mode \\\n  -O out.vcf.gz\n' > "$CTRL"
cmd=$(commands "$CTRL")
missing=0
for opt in "${NEED[@]}"; do [[ "$cmd" == *"$opt"* ]] || missing=$((missing + 1)); done
if [ "$missing" -eq 3 ]; then pass "control: a command without the filters is caught"; else fail "control: the check missed a command without the filters (${cmd})"; fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed."
