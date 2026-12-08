#!/usr/bin/env bash
# Step 42 and the Nextflow TRAITS_SITES module add the phase set (PS) to the
# genotypes they read when the gVCF declares FORMAT/PS, so og traits can read
# a double heterozygote from the input's own phase. Runs the "phase set
# column" block of each against a stub bcftools that prints a header.
# Requires neither Docker, bcftools nor Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
STEP=${1:-${REPO}/scripts/42-traits.sh}
MODULE=${2:-${REPO}/modules/local/traits/main.nf}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# The block between the markers. In the module, Groovy turns \\ into \ and
# \$ into $; any other escape is refused, so it cannot be misread.
# shellcheck disable=SC2016  # the dollar signs are awk's
block() {
  awk -v groovy="$2" '
    { text = text $0 "\n" }
    END {
      begin = "# >>> phase set column"; end = "# <<< phase set column"
      b = index(text, begin)
      if (!b) { print "no phase set column block in " FILENAME > "/dev/stderr"; exit 1 }
      rest = substr(text, b + length(begin))
      e = index(rest, end)
      if (!e) { print "no phase set column block end in " FILENAME > "/dev/stderr"; exit 1 }
      block = substr(rest, 1, e - 1)
      nl = index(block, "\n")
      block = nl ? substr(block, nl + 1) : ""
      if (!groovy) { print block; exit }
      out = ""
      for (i = 1; i <= length(block); i++) {
        c = substr(block, i, 1)
        if (c == "\\") {
          nxt = substr(block, i + 1, 1)
          if (nxt != "\\" && nxt != "$") { print "unexpected Groovy escape \\" nxt > "/dev/stderr"; exit 1 }
          out = out nxt; i++
        } else out = out c
      }
      print out
    }' "$1"
}
block "$STEP" 0 > "${WORK}/step.sh"
block "$MODULE" 1 > "${WORK}/module.sh"

header() { # header NAME FORMAT_LINES: a VCF header in a file
  printf '##fileformat=VCFv4.2\n%b#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n' "$2" > "${WORK}/$1.g.vcf"
}
GT='##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
header phased "${GT}"'##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
header unphased "${GT}"'##FORMAT=<ID=PSX,Number=1,Type=Integer,Description="Not a phase set">\n'

# The query format each block chooses; bcftools view -h prints the header.
format() { # format step|module VCF
  local v="${WORK}/$2.g.vcf"
  local stub='bcftools() { [ "$1 $2" = "view -h" ] && cat "$3"; }'
  if [ "$1" = step ]; then
    bash -euo pipefail -c "${stub}; set -- ref sites '$v'; source '${WORK}/step.sh'; printf '%s' \"\$fmt\""
  else
    gvcf=$v bash -eu -c "${stub}; source '${WORK}/module.sh'; printf '%s' \"\$fmt\""
  fi
}

check() { # check NAME WANT GOT
  if [ "$2" = "$3" ]; then echo "ok:   $1"; else echo "FAIL: $1: want $2, got $3"; FAILS=$((FAILS + 1)); fi
}

BASE='%CHROM\t%POS\t%REF\t%ALT\t[%TGT]\t[%GQ]\t%FILTER'
for side in step module; do
  check "$side: a gVCF with FORMAT/PS adds the PS column" "${BASE}\t[%PS]" "$(format "$side" phased)"
  check "$side: a gVCF without FORMAT/PS keeps seven columns" "$BASE" "$(format "$side" unphased)"
done

# Both query with the chosen format.
check "step: the query uses the chosen format" 1 "$(grep -c 'bcftools query -u -f "${fmt}\\n"' "$STEP")"
check "module: the query uses the chosen format" 1 "$(grep -c 'bcftools query -u -f "\\${fmt}\\\\n"' "$MODULE")"

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
