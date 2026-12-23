#!/usr/bin/env bash
# The Nextflow MultiQC reports keep one row per sample, whatever the names.
#
# Runs the command modules/local/multiqc/main.nf gives MULTIQC and
# MULTIQC_COHORT, with the real MultiQC, on the mosdepth summaries of two
# invented samples at a time (mean coverage 30 and 12). Each report must have
# two rows, each with its own sample's name and coverage. MultiQC's default
# name cleaning gives the pairs marked below one row, with one person's
# coverage. The control runs the command without --cl-config and must merge X
# and X.mosdepth.1, or this test could not fail.
# Uses multiqc from PATH, else MULTIQC_IMAGE through docker.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "${REPO}/versions.env"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

if command -v multiqc > /dev/null 2>&1; then
  run_command() { ( cd "$1" && bash "$2" ); }
elif docker info > /dev/null 2>&1; then
  run_command() {
    docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
      -v "$1:/work" -v "$2:/command.sh:ro" -w /work "$MULTIQC_IMAGE" bash /command.sh
  }
else
  echo "[SKIP] neither multiqc nor docker is here"
  exit 0
fi

fails=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; fails=$((fails + 1)); }

# The module's command, with Groovy's escapes undone (\\ is \, \$ is $).
awk '/^def multiqc_script/ {on = 1} on && /^    multiqc / {take = 1} take && /^$/ {exit} take' \
  "${REPO}/modules/local/multiqc/main.nf" | sed -e 's/\\\([\\$]\)/\1/g' > "${WORK}/command.sh"
grep -q -- '--title' "${WORK}/command.sh" || { echo "FAIL: cannot read the command of modules/local/multiqc/main.nf"; exit 1; }
grep -v -- '--cl-config' "${WORK}/command.sh" > "${WORK}/default.sh"

# rows COMMAND NAME NAME: "name=coverage" of each row of the report, in one line
rows() {
  local dir="${WORK}/run" i=0 mean name
  rm -rf "$dir"
  for name in "$2" "$3"; do
    i=$((i + 1))
    mean=30
    if [ "$i" = 2 ]; then mean=12; fi
    # Nextflow stages each file in a numbered folder (stageAs "?/*").
    mkdir -p "${dir}/${i}"
    printf 'chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t1000\t%s000\t%s\t0\t99\ntotal\t1000\t%s000\t%s\t0\t99\n' \
      "$mean" "$mean" "$mean" "$mean" > "${dir}/${i}/${name}.mosdepth.summary.txt"
  done
  run_command "$dir" "$1" > "${WORK}/run.log" 2>&1 || { cat "${WORK}/run.log" >&2; return 1; }
  awk -F'\t' 'NR == 1 {for (i = 2; i <= NF; i++) if ($i ~ /mean_coverage$/) c = i; next}
    {printf "%s%s=%d", (NR > 2 ? " " : ""), $1, $c}' "${dir}/multiqc_report_data/multiqc_general_stats.txt"
}

while read -r a b; do
  got=$(rows "${WORK}/command.sh" "$a" "$b") || got="multiqc failed"
  want=$(printf '%s\n' "${a}=30" "${b}=12" | LC_ALL=C sort | paste -sd' ' -)
  got=$(tr ' ' '\n' <<<"$got" | LC_ALL=C sort | paste -sd' ' -)
  if [ "$got" = "$want" ]; then ok "${a} and ${b}: two rows"; else bad "${a} and ${b}: got '${got}', want '${want}'"; fi
done <<'PAIRS'
S1 S10
X X.mosdepth.1
X X.sorted
X X_
HG002 HG002.dedup
smith smith.father
garcia.samuel garcia.samantha
ana_R1 ana_R2
a.mosdepth.summary.txt.b a
PAIRS

got=$(rows "${WORK}/default.sh" X X.mosdepth.1) || got="multiqc failed"
case "$got" in
  X=30 | X=12) ok "control: MultiQC's own name cleaning gives X and X.mosdepth.1 one row (${got})" ;;
  *) bad "control: without --cl-config the rows are '${got}', want one row X" ;;
esac

[ "$fails" -eq 0 ] || exit 1
