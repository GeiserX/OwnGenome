#!/usr/bin/env bash
# The Nextflow run log names a couple screen's unresolved genes and partner
# gaps, as counts and with no sample ID (workflows/family.nf subscribes to
# COUPLE_CARRIER's table with couple_warnings of modules/local/couple/main.nf).
# The subscription is read from workflows/family.nf and run in a small
# pipeline on invented couple tables.
#   1. A one-partner row whose other partner was not fully assessed and an
#      unresolved row: one WARN line with both counts in the run log, and no
#      sample ID (the sentinels DEMO-SENTINEL-1 and DEMO-SENTINEL-2).
#   2. Control: a plain one-partner row gives no such line.
#   3. Red control: a module whose couple_warnings says nothing loses the line.
# Needs nextflow on PATH; skips cleanly when absent unless COUPLE_NF_REQUIRE=1.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v nextflow > /dev/null 2>&1; then
  if [ "${COUPLE_NF_REQUIRE:-}" = 1 ]; then
    echo "FAIL: nextflow is not on PATH and COUPLE_NF_REQUIRE=1" >&2
    exit 1
  fi
  echo "SKIP: nextflow is not on PATH"
  exit 0
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0
ok() { echo "PASS $*"; }
bad() {
  echo "FAIL $*" >&2
  fails=$((fails + 1))
}

# The subscription of workflows/family.nf, on a channel of this test.
SUB=$(grep -F 'couple_warnings(' "${REPO}/workflows/family.nf" | grep -F 'subscribe' | sed 's/^ *//')
case "$SUB" in
  "COUPLE_CARRIER.out.table"*) ;;
  *)
    echo "FAIL: workflows/family.nf sends no couple warning to the run log: '${SUB}'" >&2
    exit 1
    ;;
esac
SUB=${SUB/COUPLE_CARRIER.out.table/ch_table}

HEAD=$'gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\tgenotype_model'
A=DEMO-SENTINEL-1
B=DEMO-SENTINEL-2
GAP=$'FXN\tAR\tACMG\tFriedreich ataxia\tone_partner\tone partner with a finding; the other partner not fully assessed\t'"$A"$'\ta-expansion\t'"$B"$'\t.\tFXN was not fully assessed for '"$B"$'.\t.'
UNRESOLVED=$'HBB\t.\tACMG\tBeta thalassemia\tunresolved\tcondition-specific review\t'"$A"$'\ta-unresolved\t'"$B"$'\t.\tThe HBB call of '"$A"$' is unresolved.\t.'
PLAIN=$'GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\t'"$A"$'\ta-only\t'"$B"$'\t.\tx\t.'

# run NAME MODULE TABLE-ROWS...: the subscription on couple_A_B.tsv. Sets
# LOG to the run log.
run() {
  local name=$1 module=$2 d="${WORK}/$1"
  shift 2
  mkdir -p "${d}/project"
  printf '%s\n' "$HEAD" "$@" > "${d}/couple_${A}_${B}.tsv"
  cat > "${d}/project/main.nf" <<NF
include { couple_warnings } from '${module}'
workflow {
    ch_table = Channel.of(file(params.table))
    ${SUB}
}
NF
  cat > "${d}/project/nextflow.config" <<'NF'
params.outdir = 'out'
params.publish_dir_mode = 'copy'
params.family_name = 'family'
NF
  LOG="${d}/run.log"
  (cd "${d}/project" && nextflow -log "$LOG" -q run main.nf -ansi-log false -work-dir "${d}/work" \
    --table "${d}/couple_${A}_${B}.tsv") > "${d}/console.txt" 2>&1 || {
    cat "${d}/console.txt" >&2
    bad "${name}: nextflow failed"
  }
}

MODULE="${REPO}/modules/local/couple/main.nf"
WANT="Couple carrier screen: 1 gene where the other partner was not fully assessed and 1 gene with unresolved findings, not counted as a change"

run gaps "$MODULE" "$GAP" "$UNRESOLVED" "$PLAIN"
if grep -F "WARN" "$LOG" | grep -F "$WANT" >/dev/null; then ok "1: the run log warns with both counts"; else bad "1: no warning in the run log"; fi
# The test's own command line names the table file; the warnings must not.
if grep -F "WARN" "$LOG" | grep -F "DEMO-SENTINEL" >/dev/null; then
  bad "1: a run-log warning names a sample"
else
  ok "1: no sample ID in the run-log warnings"
fi

# The same unresolved row can also have an assessment gap.
run combined "$MODULE" "${GAP/one_partner/unresolved}"
if grep -F "WARN" "$LOG" | grep -F "$WANT" >/dev/null; then ok "combined row warns with both counts"; else bad "combined row lost a warning"; fi

run plain "$MODULE" "$PLAIN"
if grep -qF "Couple carrier screen:" "$LOG"; then bad "2: a warning for a fully assessed couple"; else ok "2: control has no warning"; fi

# 3. A module whose couple_warnings returns nothing.
mkdir -p "${WORK}/silent"
sed 's/^    return parts ? .*$/    return []/' "$MODULE" > "${WORK}/silent/main.nf"
if cmp -s "$MODULE" "${WORK}/silent/main.nf"; then
  bad "3: the red control did not change the module"
else
  run silent "${WORK}/silent/main.nf" "$GAP" "$UNRESOLVED"
  if grep -qF "$WANT" "$LOG"; then bad "3: red control still warns"; else ok "3: red control loses the warning"; fi
fi

[ "$fails" -eq 0 ] || exit 1
echo "all couple run-log checks passed"
