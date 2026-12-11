#!/usr/bin/env bash
# FAMILY_REPORT (modules/local/whatshap_ped/main.nf) on a child whose
# candidates read FILTER '.' as PASS (CLINICAL_FILTER's meta.unfiltered). The
# module's real script runs through a small pipeline (no -stub, no Docker)
# with og on the task PATH, on the family parity inputs. The reasons are
# built from the candidates' meta by the expression workflows/family.nf uses,
# read from that file.
#   1. meta.unfiltered allow_unfiltered: every pair in the published
#      compound_het.tsv carries it, and family_report.md says the caveat.
#   2. Control: no meta.unfiltered, no reason and no caveat.
#   3. Red control: a copy of the module that drops the reasons loses the
#      caveat.
# Needs nextflow and og (OG, else bin/og) on PATH; skips cleanly when either
# is absent unless FAMILY_NF_REQUIRE=1.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
OG=${OG:-${REPO}/bin/og}
skip() {
  if [ "${FAMILY_NF_REQUIRE:-}" = 1 ]; then
    echo "FAIL: $1 and FAMILY_NF_REQUIRE=1" >&2
    exit 1
  fi
  echo "SKIP: $1"
  exit 0
}
command -v nextflow > /dev/null 2>&1 || skip "nextflow is not on PATH"
"$OG" --tree-hash > /dev/null 2>&1 || skip "og ($OG) does not run"

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0
ok() { echo "PASS $*"; }
bad() {
  echo "FAIL $*" >&2
  fails=$((fails + 1))
}

IN="${REPO}/tests/parity/inputs/family"
# The reasons of workflows/family.nf, as it builds them from the candidates.
UNF=$(grep -F 'r[0].unfiltered' "${REPO}/workflows/family.nf" | sed 's/^ *//; s/,$//')
case "$UNF" in
  "ch_cands.map {"*) ;;
  *) echo "FAIL: workflows/family.nf builds no reasons from meta.unfiltered: '${UNF}'" >&2; exit 1 ;;
esac

# run NAME MODULE REASON: FAMILY_REPORT on kid's candidates, meta.unfiltered
# REASON (none: no key). Sets RC; the outputs are in $WORK/NAME/out/family.
run() {
  local module=$2 reason=$3 d="${WORK}/$1"
  mkdir -p "${d}/project/bin"
  ln -s "$OG" "${d}/project/bin/og"
  : > "${d}/trio.vcf.tbi"
  cat > "${d}/project/main.nf" <<NF
include { FAMILY_REPORT } from '${module}'
workflow {
    def meta = params.reason == 'none' ? [id: 'kid'] : [id: 'kid', unfiltered: params.reason]
    ch_cands = Channel.of([meta, file(params.cand)]).toSortedList { a, b -> a[0].id <=> b[0].id }
    FAMILY_REPORT(
        Channel.value(file(params.members)), Channel.value(file(params.rel)),
        Channel.value([file(params.vcf), file(params.idx)]), Channel.value([]),
        ch_cands.map { rows -> rows.collect { r -> r[0].id } },
        ch_cands.map { rows -> rows.collect { r -> r[1] } },
        ${UNF},
        Channel.value(file(params.par)))
}
NF
  # A container name for versions.yml; no container engine is enabled.
  cat > "${d}/project/nextflow.config" <<'NF'
process.container = 'ubuntu:24.04'
params.publish_dir_mode = 'copy'
params.family_name = 'family'
NF
  RC=0
  (cd "${d}/project" && nextflow -q run main.nf -ansi-log false -work-dir "${d}/work" \
    --outdir "${d}/out" --reason "$reason" --members "${IN}/members-trio.tsv" --rel "${IN}/rel.tsv" \
    --vcf "${IN}/trio.vcf" --idx "${d}/trio.vcf.tbi" --cand "${IN}/kid_clinical.vcf" --par "${IN}/par.bed") \
    > "${d}/nextflow.log" 2>&1 || RC=$?
}

# reasons NAME: the unfiltered column of NAME's published compound_het.tsv, sorted and unique.
reasons() {
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "unfiltered") c = i; next } { print (c ? $c : "no column") }' \
    "${WORK}/$1/out/family/compound_het.tsv" 2> /dev/null | sort -u | paste -sd, -
}
caveat() { grep -qF "Unfiltered input for kid: the candidate variants come from a VCF with no PASS record" "${WORK}/$1/out/family/family_report.md" 2> /dev/null; }

MODULE="${REPO}/modules/local/whatshap_ped/main.nf"

# 1. The child's candidates read FILTER '.' as PASS.
run unfiltered "$MODULE" allow_unfiltered
if [ "$RC" -ne 0 ]; then bad "FAMILY_REPORT failed (exit ${RC}): $(tail -20 "${WORK}/unfiltered/nextflow.log")"; fi
if [ "$(reasons unfiltered)" = allow_unfiltered ]; then ok "every pair carries the reason"; else
  bad "the pairs do not carry the reason: $(reasons unfiltered)"; fi
if caveat unfiltered; then ok "family_report.md says the caveat"; else bad "family_report.md has no caveat"; fi

# 2. Control: no meta.unfiltered.
run plain "$MODULE" none
if [ "$RC" -ne 0 ]; then bad "control: FAMILY_REPORT failed (exit ${RC}): $(tail -20 "${WORK}/plain/nextflow.log")"; fi
if [ "$(reasons plain)" = . ]; then ok "control: no reason on the pairs"; else bad "control: the pairs carry $(reasons plain)"; fi
if caveat plain; then bad "control: family_report.md has the caveat"; else ok "control: no caveat"; fi

# 3. Red control: the module without the reasons.
RED="${WORK}/red-module/main.nf"
mkdir -p "${WORK}/red-module"
# shellcheck disable=SC2016  # the module's own Groovy ${unf}, taken out as text
sed 's/ \${unf} / /' "$MODULE" > "$RED"
if cmp -s "$MODULE" "$RED"; then bad "red control: the module passes no reasons to take out"; fi
run red "$RED" allow_unfiltered
if caveat red; then bad "red control: the module without the reasons still gave the caveat"; else
  ok "red control: without the reasons the caveat is gone"; fi

if [ "$fails" -gt 0 ]; then
  echo "${fails} check(s) failed"
  exit 1
fi
echo "All checks passed."
