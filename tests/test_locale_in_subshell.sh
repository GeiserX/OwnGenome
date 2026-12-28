#!/usr/bin/env bash
# Three checks need the C locale for one command and can run in a subshell:
# process_table_whole and depth_filtered (scripts/lib/common.sh), and
# has_own_names (scripts/lib/input-validation.sh). With no LANG set, the bash
# of Homebrew can crash (exit 139) in a subshell that puts its own locale back
# after "LC_ALL=C command". A whole file then looked cut short, about 1 time in
# 10. So env sets the locale there. This test checks:
#   1. that none of the three lets bash set it, on every system;
#   2. that whole files pass each time, over enough calls to meet the crash on
#      a Mac (it does not happen on Linux);
#   3. that a file cut short is still refused.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
COMMON="${ROOT}/scripts/lib/common.sh"
CHECK="${ROOT}/scripts/lib/input-validation.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# --- 1. env sets the locale ---------------------------------------------------
# "| LC_ALL=C sort" is safe: bash becomes that command and has no locale to put back.
for one in "process_table_whole $COMMON" "depth_filtered $COMMON" "has_own_names $CHECK"; do
  name=${one%% *}
  body=$(awk -v start="${name}() " 'index($0, start) == 1 { on = 1 } on { print } on && /^[})]/ { exit }' "${one#* }")
  if ! grep -q 'env LC_ALL=C ' <<< "$body"; then
    fail "${name} sets no locale with env"
  elif grep -nE '(^|[;&({])[[:space:]]*LC_ALL=' <<< "$body"; then
    fail "${name} lets bash set the locale"
  else
    pass "${name} sets the locale with env"
  fi
done

# --- 2. whole files pass each time --------------------------------------------
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nWGS:MANTA\t1\t0\t0\t0\t0\n' > "$WORK/table.tsv"
{
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdemo\n'
  printf 'chr1\t%s\t.\tA\t<DEL>\t50\tPASS\tEND=90000;SVTYPE=DEL\tGT:PR\t0/1:3,4\n' {1000..3000}
} > "$WORK/calls.vcf"
gzip -c "$WORK/calls.vcf" > "$WORK/calls.vcf.gz"
cat > "$WORK/once.sh" <<'EOF'
source "$1"
set +e
while read -r line; do printf '%s ' "$line"; done < <(! process_table_whole "$3/table.tsv" || echo table)
(depth_filtered "$3/calls.vcf.gz" "$3/calls.vcf" "$3/calls.vcf.gz") && printf 'depth '
bash "$2" own-names "$3/calls.vcf.gz" "$3/none.vcf.gz" tbi && printf 'names '
echo
EOF
TIMES=60
for ((i = 0; i < TIMES; i++)); do echo "$i"; done |
  env -u LANG -u LC_ALL -u LC_CTYPE xargs -P 4 -I '{}' \
    bash "$WORK/once.sh" "$COMMON" "$CHECK" "$WORK" > "$WORK/out" 2> "$WORK/err"
for word in table depth names; do
  # Words, not lines: the runs write at the same time, so their lines mix.
  n=$({ grep -o "$word " "$WORK/out" || true; } | wc -l)
  n=$((n))
  if [ "$n" -eq "$TIMES" ]; then
    pass "${word}: a whole file passed ${n} times of ${TIMES}"
  else
    fail "${word}: a whole file passed only ${n} times of ${TIMES}: $(head -n 1 "$WORK/err" | cut -c 1-200)"
  fi
done

# --- 3. a file cut short is refused ---------------------------------------------
size=$(wc -c < "$WORK/calls.vcf.gz")
head -c "$((size / 2))" "$WORK/calls.vcf.gz" > "$WORK/cut.vcf.gz"
rc=0
bash "$CHECK" own-names "$WORK/cut.vcf.gz" "$WORK/none.vcf.gz" tbi 2> "$WORK/err" || rc=$?
if [ "$rc" -ne 0 ] && grep -qF "could not read $WORK/cut.vcf.gz to the end" "$WORK/err"; then
  pass "own-names refuses a VCF cut short"
else
  fail "own-names on a VCF cut short: exit ${rc}, $(cat "$WORK/err")"
fi
if bash -c 'source "$1"; depth_filtered "$2/cut.vcf.gz" "$2/calls.vcf" "$2/calls.vcf.gz"' _ "$COMMON" "$WORK" 2> /dev/null; then
  fail "depth_filtered took a list cut short"
else
  pass "depth_filtered refuses a list cut short"
fi
head -c "$(($(wc -c < "$WORK/table.tsv") - 3))" "$WORK/table.tsv" > "$WORK/cut.tsv"
if bash -c 'source "$1"; process_table_whole "$2/cut.tsv"' _ "$COMMON" "$WORK"; then
  fail "process_table_whole took a table cut short"
else
  pass "process_table_whole refuses a table cut short"
fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
