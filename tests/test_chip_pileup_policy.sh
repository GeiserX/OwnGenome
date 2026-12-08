#!/usr/bin/env bash
# Step 49 counts the depth behind each CHIP gene's read-support limit with
# bcftools mpileup. Without -A, mpileup skips every read of a pair that lacks
# the properly-paired flag, which Mutect2 reads, so the limit read higher
# than the run's. Both entry points must count with the same read policy:
#
#   - scripts/49-chip.sh and the Nextflow CHIP_ANNOTATE process each run
#     mpileup with -A and an explicit --ff UNMAP,SECONDARY,QCFAIL,DUP;
#   - the two mpileup option lists are the same.
#
#   1. Control: the check run on a planted copy without -A fails.
#   2. The real files pass.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }

# options FILE: the options of the file's one mpileup call, from -q to -a,
# with the paths left out.
options() {
  grep -o 'bcftools mpileup .* -a FORMAT/DP' "$1" | grep -o ' -q .* -a FORMAT/DP'
}

# check SCRIPT MODULE: 0 when both count orphans with the explicit flags and agree.
check() {
  local a b
  a=$(options "$1") || return 1
  b=$(options "$2") || return 1
  [ "$(printf '%s\n' "$a" | wc -l)" -eq 1 ] && [ "$(printf '%s\n' "$b" | wc -l)" -eq 1 ] || return 1
  case "$a" in *" -A "*) ;; *) return 1 ;; esac
  case "$a" in *" --ff UNMAP,SECONDARY,QCFAIL,DUP "*) ;; *) return 1 ;; esac
  [ "$a" = "$b" ]
}

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sed 's/ -B -A / -B /' "${REPO}/scripts/49-chip.sh" > "${work}/49-chip.sh"
if check "${work}/49-chip.sh" "${REPO}/modules/local/chip/main.nf"; then
  bad "control: a step script without -A passes the check"
else
  ok "control: a step script without -A fails the check"
fi

if check "${REPO}/scripts/49-chip.sh" "${REPO}/modules/local/chip/main.nf"; then
  ok "both entry points count improperly paired reads (-A) with the same options: $(options "${REPO}/scripts/49-chip.sh")"
else
  bad "the mpileup options of scripts/49-chip.sh and CHIP_ANNOTATE: '$(options "${REPO}/scripts/49-chip.sh")' and '$(options "${REPO}/modules/local/chip/main.nf")'"
fi

[ "$fails" -eq 0 ] || { echo "${fails} check(s) failed"; exit 1; }
echo "All checks passed"
